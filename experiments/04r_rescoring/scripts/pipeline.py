"""Experiment 4r: Oktoberfest + DLOmix rescoring of the colleague's searches with the 0.4.0 model arms -> comparisons.

Per PTM x analyzer (the searches and mzML are read in place, nothing is searched):
  msf_perc       the colleague's MSFragger-only Percolator baseline, linked (read only)
  prep           model-independent Oktoberfest steps (search conversion + annotation) once, in shared/
  okt/<arm>      Oktoberfest + DLOmix rescoring with one model arm; reuses shared/ msms/ + annotated data/*.mzml.hdf5.
                 Arms before fine-tuning (initial-*, base) and new-tokens-best-fit reuse the CE calibration and the
                 "original" Percolator of a fine-tuned arm (REUSE; plan item 12), so only prediction, features and
                 the rescore Percolator run
  merged/<arm>   Oktoberfest + MSFragger features Percolator             (2 cores)
  compare/<arm>  compare_levels.py at 1% and 0.1% FDR                    (1 core)

Jobs start only when the core and RAM budgets allow it (CPU only, under nice/ionice; plan, compute budget).
Finished steps are detected from their outputs, so the pipeline can be restarted. Every job runs under
/usr/bin/time -v (peak RSS in <job log>.time). State is logged to <out>/pipeline.log; versions to <out>/run_info.json.

usage: python pipeline.py --out rescoring [--arms best-fit,...] [--ptms Kmod_Biotinyl] [--analyzers OT]
       [--threads 4] [--max-cores 12] [--max-ram 64] [--okt-ram 10]
"""
import argparse
import datetime
import json
import os
import subprocess
import sys
import time

from make_rescoring_config import ROOT, STRATEGIES

SCRIPTS = os.path.dirname(os.path.abspath(__file__))
# arm -> the fine-tuned arm whose CE calibration and original Percolator it reuses
REUSE = {"initial-best-fit": "best-fit", "initial-mean": "mean", "initial-random": "random",
         "base": "best-fit", "new-tokens-best-fit": "best-fit"}
ARMS = ("best-fit", "mean", "random", "initial-best-fit", "initial-mean", "initial-random", "base",
        "new-tokens-best-fit")
THREAD_VARS = ("TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
               "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")


class Job:
    def __init__(self, name, cmd, cores, ram, done_file, deps=(), cwd=None, env=None, priority=1):
        self.name, self.cmd, self.cores, self.ram = name, cmd, cores, ram
        self.done_file, self.deps, self.cwd, self.env, self.priority = done_file, list(deps), cwd, env, priority
        self.proc, self.state = None, "done" if os.path.exists(done_file) else "pending"


def phase_jobs(source, out_root, py, okt_ram, threads, ptms, analyzers, arms):
    jobs = []
    logs = f"{out_root}/logs"
    os.makedirs(logs, exist_ok=True)
    env = {k: str(threads) for k in THREAD_VARS}
    for analyzer in analyzers:
        for ptm in ptms:
            sd = f"{source}/fragger_results_nonspecific/{analyzer}/{ptm}"
            rd = f"{out_root}/{analyzer}/{ptm}"
            tag = f"{analyzer}/{ptm}"
            cfg = (f"{py} {SCRIPTS}/make_rescoring_config.py {analyzer} {ptm} --out-root {out_root} "
                   f"--source {source} --threads {threads}")
            jobs.append(Job(f"{tag}:msf_perc",
                            f"mkdir -p {rd} && ln -sfn {source}/rescoring_nonspecific/{analyzer}/{ptm}/msfragger_percolator "
                            f"{rd}/msfragger_percolator",
                            0, 0, f"{rd}/msfragger_percolator/results/percolator/msfragger.percolator.peptides.txt"))
            # model-independent Oktoberfest steps (search conversion + annotation) run once in <rd>/shared
            shared = f"{rd}/shared"
            jobs.append(Job(f"{tag}:prep",
                            f"{cfg} --strategy best-fit && mkdir -p {shared} && "
                            f"cp {rd}/best-fit/config.json {shared}/config.json && cd {shared} && "
                            f"{py} {SCRIPTS}/okt_prepare_shared.py config.json > prep.log 2>&1",
                            threads, okt_ram, f"{shared}/prep.done", env=env))
            for st in arms:
                od = f"{rd}/{st}"
                reuse, deps = "", [f"{tag}:prep"]
                if st in REUSE:
                    # reuse the CE calibration of the matching fine-tuned run (same CE per raw file for both
                    # models; the library is re-predicted) and its model-independent original Percolator run,
                    # so only prediction, features and rescore Percolator run
                    ft = f"{rd}/{REUSE[st]}"
                    deps.append(f"{tag}:okt/{REUSE[st]}")
                    reuse = (f"rm -rf proc/* data/*.pred.hdf5 results && cp {ft}/data/*.mzml.pred.hdf5 data/ && "
                             f"cp {shared}/proc/preprocessing_search.done proc/ && cp {ft}/proc/ce_calib.*.done proc/ && "
                             f"mkdir -p results/ce_calibration results/percolator && "
                             f"cp {ft}/results/ce_calibration/*_ce.txt results/ce_calibration/ && "
                             f"cp {ft}/results/percolator/original.* results/percolator/ && "
                             f"cp {ft}/proc/percolator_original.done proc/ && ")
                jobs.append(Job(f"{tag}:okt/{st}",
                                f"{cfg} --strategy {st} && cd {od} && "
                                f"mkdir -p proc data && cp -r {shared}/msms . && "
                                f"cp {shared}/proc/preprocessing_search.done proc/ && cp {shared}/data/*.mzml.hdf5 data/ && {reuse}"
                                f"{py} -c \"from oktoberfest.runner import run_job; "
                                f"run_job('config.json')\" > rescoring.log 2>&1",
                                threads, okt_ram, f"{od}/results/percolator/rescore.percolator.peptides.txt",
                                deps, env=env))
                jobs.append(Job(f"{tag}:merged/{st}",
                                f"{py} {SCRIPTS}/add_msfragger_features.py {od} {sd} {od}/with_msfragger_features 2",
                                2, 4, f"{od}/with_msfragger_features/results/percolator/rescore.percolator.peptides.txt",
                                [f"{tag}:okt/{st}"]))
                jobs.append(Job(f"{tag}:compare/{st}",
                                f"ln -sfn ../msfragger_percolator {od}/msfragger_percolator && "
                                f"{py} {SCRIPTS}/compare_levels.py {od} {ptm} 0.01 > {od}/compare_fdr0.01.log 2>&1 && "
                                f"{py} {SCRIPTS}/compare_levels.py {od} {ptm} 0.001 > {od}/compare_fdr0.001.log 2>&1",
                                1, 4, f"{od}/comparison_fdr0.001/gain_loss.tsv",
                                [f"{tag}:msf_perc", f"{tag}:okt/{st}", f"{tag}:merged/{st}"]))
    for j in jobs:
        j.log = f"{logs}/{j.name.replace('/', '_')}.log"
    return jobs


def run_info(py, args):
    """Versions behind the run (Oktoberfest, dlomix, ...), the git commit and the arguments."""
    probe = ("import importlib.metadata as m, json, sys; print(json.dumps({'python': sys.version.split()[0], "
             "**{p: m.version(p) for p in ('oktoberfest', 'dlomix', 'spectrum_fundamentals', 'tensorflow', 'keras')}}))")
    info = {"started": f"{datetime.datetime.now():%F %T}", "args": vars(args),
            "packages": json.loads(subprocess.run([py, "-c", probe], capture_output=True, text=True, check=True).stdout),
            "percolator": subprocess.run("percolator --help 2>&1 | grep -m1 -i version", shell=True,
                                         capture_output=True, text=True).stdout.strip(),
            "git_commit": subprocess.run(["git", "-C", SCRIPTS, "rev-parse", "HEAD"], capture_output=True,
                                         text=True).stdout.strip()}
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output root (rescoring/, git-ignored)")
    ap.add_argument("--source", default=ROOT, required=ROOT is None, help="the colleague's folder: searches, mzML, baseline (read only)")
    ap.add_argument("--python", default=sys.executable, help="the Oktoberfest environment's python (.venv-okt-0.4)")
    ap.add_argument("--arms", default=",".join(ARMS), help=f"model arms, from {', '.join(STRATEGIES)}")
    ap.add_argument("--ptms", default=None, help="comma-separated pools (default: every searched pool)")
    ap.add_argument("--analyzers", default="OT,IT")
    ap.add_argument("--threads", type=int, default=4, help="threads per Oktoberfest job (plan item 13)")
    ap.add_argument("--max-cores", type=int, default=12)
    ap.add_argument("--max-ram", type=float, default=64, help="GB")
    ap.add_argument("--okt-ram", type=float, default=10, help="RAM (GB) reserved per Oktoberfest job")
    a = ap.parse_args()
    out, source = os.path.abspath(a.out), os.path.abspath(a.source)
    if out == source or out.startswith(source + os.sep):
        sys.exit(f"--out {out} is inside the read-only source {source}")
    arms = a.arms.split(",")
    unknown = set(arms) - set(STRATEGIES)
    if unknown:
        sys.exit(f"unknown arms: {sorted(unknown)}")
    for st in arms:  # an arm that reuses a fine-tuned arm's calibration needs that arm in the same run
        if st in REUSE and REUSE[st] not in arms:
            sys.exit(f"arm {st} reuses {REUSE[st]}'s CE calibration: add {REUSE[st]} to --arms")
    ptms = a.ptms.split(",") if a.ptms else sorted(os.listdir(f"{source}/fragger_results/mzml/OT"))
    os.makedirs(out, exist_ok=True)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""  # CPU only (docs/reruns.md, experiment 4r)
    with open(f"{out}/run_info.json", "a") as f:
        f.write(json.dumps(run_info(a.python, a)) + "\n")
    pipe_log = open(f"{out}/pipeline.log", "a", buffering=1)
    MAX_CORES, MAX_RAM = a.max_cores, a.max_ram

    def log(msg):
        pipe_log.write(f"{datetime.datetime.now():%F %T} {msg}\n")

    jobs = phase_jobs(source, out, a.python, a.okt_ram, a.threads, ptms, a.analyzers.split(","), arms)
    log(f"start: {len(jobs)} jobs ({sum(j.state == 'done' for j in jobs)} already done), {a.threads} threads per "
        f"Oktoberfest job, budget {MAX_CORES} cores / {MAX_RAM:g} GB")

    while True:
        by_name = {j.name: j for j in jobs}
        for j in jobs:  # collect finished jobs
            if j.state == "running" and j.proc.poll() is not None:
                ok = j.proc.returncode == 0 and os.path.exists(j.done_file)
                j.state = "done" if ok else "failed"
                log(f"{'DONE  ' if ok else 'FAILED'} {j.name} (exit {j.proc.returncode}) | {progress(jobs)}")
        for j in jobs:  # propagate failures
            if j.state == "pending" and any(by_name[d].state in ("failed", "skipped") for d in j.deps):
                j.state = "skipped"
                log(f"SKIP   {j.name} (dependency failed)")

        running = [j for j in jobs if j.state == "running"]
        cores = sum(j.cores for j in running)
        ram = sum(j.ram for j in running)
        ready = [j for j in jobs if j.state == "pending" and all(by_name[d].state == "done" for d in j.deps)]
        for j in ready:
            if os.path.exists(j.done_file):  # finished outside the pipeline since startup
                j.state = "done"
                log(f"DONE   {j.name} (output already present)")
                continue
            if cores + j.cores > MAX_CORES or ram + j.ram > MAX_RAM:
                continue
            env = {**os.environ, **(j.env or {})}
            j.proc = subprocess.Popen(f"/usr/bin/time -v -o {j.log}.time nice -n 19 ionice -c3 "
                                      f"bash -c {sh_quote(j.cmd)} >> {j.log} 2>&1", shell=True, env=env)
            j.state = "running"
            cores += j.cores
            ram += j.ram
            log(f"START  {j.name} (cores {cores}/{MAX_CORES}, RAM {ram:g}/{MAX_RAM:g} GB)")

        if not any(j.state in ("pending", "running") for j in jobs):
            failed = [j.name for j in jobs if j.state in ("failed", "skipped")]
            log(f"ALL FINISHED, {len(failed)} failed/skipped: {failed}")
            return 1 if failed else 0
        time.sleep(20)


def progress(jobs):
    """Remaining jobs overall and per step, e.g. 'remaining 97/378 (running 20) - okt 40, merged 30, compare 27'."""
    left = [j for j in jobs if j.state in ("pending", "running")]
    steps = {}
    for j in left:
        step = j.name.rsplit(":", 1)[1].split("/")[0]
        steps[step] = steps.get(step, 0) + 1
    failed = sum(j.state in ("failed", "skipped") for j in jobs)
    return (f"remaining {len(left)}/{len(jobs)} (running {sum(j.state == 'running' for j in jobs)}"
            f"{f', failed/skipped {failed}' if failed else ''})"
            + (" - " + ", ".join(f"{k} {v}" for k, v in steps.items()) if steps else ""))


def sh_quote(s):
    return "'" + s.replace("'", "'\"'\"'") + "'"


if __name__ == "__main__":
    sys.exit(main())
