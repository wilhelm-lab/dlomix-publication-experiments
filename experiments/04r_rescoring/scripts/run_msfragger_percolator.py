"""Merge the MSFragger .pin files of one search and run Percolator the way Oktoberfest runs it.

FragPipe appends the precursor charge to the pin peptide ('R.VY[79.9663]SGHQGR2.L'); it is stripped so that
Percolator's peptide level groups peptidoforms across charge states, as in Oktoberfest.
Output: <out dir>/results/percolator/msfragger.{tab,percolator.psms.txt,percolator.peptides.txt,...}

usage: python run_msfragger_percolator.py <fragpipe search dir> <out dir> [threads]
"""
import glob
import os
import re
import subprocess
import sys


def main(search_dir, out_dir, threads=2):
    perc_dir = os.path.join(out_dir, "results", "percolator")
    os.makedirs(perc_dir, exist_ok=True)
    tab = os.path.join(perc_dir, "msfragger.tab")
    header, n = None, 0
    with open(tab, "w") as out:
        for pin in sorted(glob.glob(os.path.join(search_dir, "*.pin"))):
            with open(pin) as f:
                h = f.readline()
                if header is None:
                    header = h
                    out.write(h)
                assert h == header, f"pin header differs in {pin}"
                pep_col = h.rstrip("\n").split("\t").index("Peptide")
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    parts[pep_col] = re.sub(r"\d+(\.[A-Z-])$", r"\1", parts[pep_col])
                    out.write("\t".join(parts) + "\n")
                    n += 1
    print(f"merged {n} PSMs from {search_dir}")

    p = lambda name: os.path.join(perc_dir, name)
    cmd = (f"percolator --weights {p('msfragger.percolator.weights.csv')} --num-threads {threads} "
           f"--subset-max-train 500000 --post-processing-tdc --testFDR 0.01 --trainFDR 0.01 "
           f"--results-psms {p('msfragger.percolator.psms.txt')} "
           f"--decoy-results-psms {p('msfragger.percolator.decoy.psms.txt')} "
           f"--results-peptides {p('msfragger.percolator.peptides.txt')} "
           f"--decoy-results-peptides {p('msfragger.percolator.decoy.peptides.txt')} {tab} 2> {p('msfragger.log')}")
    subprocess.run(cmd, shell=True, check=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *(int(x) for x in sys.argv[3:]))
