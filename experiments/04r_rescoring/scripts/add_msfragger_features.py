"""Add MSFragger .pin features that Oktoberfest's rescore.tab lacks, then rerun Percolator as Oktoberfest does.

PSMs are joined on (raw file, scan) - both inputs hold the top-1 MSFragger hit per spectrum. Added features are
prefixed with 'msf_'; pin columns that rescore.tab already covers (charge 1-6, log10_evalue, retention time) or
that are constant/identifiers are skipped. Output goes to <out dir>/results/percolator/ with Oktoberfest's file
names, so compare_gain_loss.py can be pointed at <out dir>.

usage: python add_msfragger_features.py <oktoberfest dir> <fragpipe search dir> <out dir> [threads]
"""
import glob
import os
import subprocess
import sys

SKIP = {"SpecId", "Label", "ScanNr", "ExpMass", "retentiontime", "rank", "log10_evalue",
        "charge_1", "charge_2", "charge_3", "charge_4", "charge_5", "charge_6", "Peptide", "Proteins"}


def read_tab(path):
    """Percolator tab format: the trailing Proteins field may span several tab-separated columns."""
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        n = header.index("Proteins")
        rows = []
        for line in f:
            parts = line.rstrip("\n").split("\t")
            rows.append(parts[:n] + ["\t".join(parts[n:])])
    return header, rows


def main(okt_dir, search_dir, out_dir, threads=2):
    header, rows = read_tab(os.path.join(okt_dir, "results", "percolator", "rescore.tab"))
    col = {c: i for i, c in enumerate(header)}

    pin_feats, features = None, {}
    for pin in sorted(glob.glob(os.path.join(search_dir, "*.pin"))):
        ph, prows = read_tab(pin)
        keep = [c for c in ph if c not in SKIP]
        if pin_feats is None:
            pin_feats = keep
        assert keep == pin_feats, f"pin columns differ in {pin}"
        pc = {c: i for i, c in enumerate(ph)}
        for r in prows:
            raw_file = r[pc["SpecId"]].split(".")[0]
            features[(raw_file, r[pc["ScanNr"]])] = [r[pc[c]] for c in keep]

    new_cols = [f"msf_{c}" for c in pin_feats]
    insert_at = col["Peptide"]
    out_rows, missing = [], 0
    for r in rows:
        f = features.get((r[col["filename"]], r[col["ScanNr"]]))
        if f is None:
            missing += 1
            continue
        out_rows.append(r[:insert_at] + f + r[insert_at:])
    print(f"{len(rows)} PSMs in rescore.tab, {len(out_rows)} matched to pin, {missing} without pin features (dropped)")
    print(f"added {len(new_cols)} features: {', '.join(new_cols)}")

    perc_dir = os.path.join(out_dir, "results", "percolator")
    os.makedirs(perc_dir, exist_ok=True)
    tab = os.path.join(perc_dir, "rescore.tab")
    with open(tab, "w") as f:
        f.write("\t".join(header[:insert_at] + new_cols + header[insert_at:]) + "\n")
        for r in out_rows:
            f.write("\t".join(r) + "\n")

    p = lambda name: os.path.join(perc_dir, name)
    cmd = (f"percolator --weights {p('rescore.percolator.weights.csv')} --num-threads {threads} "
           f"--subset-max-train 500000 --post-processing-tdc --testFDR 0.01 --trainFDR 0.01 "
           f"--results-psms {p('rescore.percolator.psms.txt')} --decoy-results-psms {p('rescore.percolator.decoy.psms.txt')} "
           f"--results-peptides {p('rescore.percolator.peptides.txt')} "
           f"--decoy-results-peptides {p('rescore.percolator.decoy.peptides.txt')} {tab} 2> {p('rescore.log')}")
    subprocess.run(cmd, shell=True, check=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], *(int(x) for x in sys.argv[4:]))
