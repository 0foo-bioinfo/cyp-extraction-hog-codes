#!/usr/bin/env python3
"""Run the whole pipeline, front to back, with the settings in config.toml.

First checks that everything is there: zstd, the genome list, and every genome's
GFF and protein FASTA. Then runs:
  1. build_hog_table.py        HOG table and the annotation's CYP-named genes, per genome
  2. find_hog_cyps.py          seed HOGs, purity, the HOG genes (all genomes together)
  3. make_hog_cyp_gff.py       unfiltered GFF per genome (every seed-HOG gene)
  4. make_true_hog_gff.py      the final GFF per genome (pure HOGs only)
  5. make_hog_cyp_faa.py       the final .faa per genome
  6. validate/annotation_check.py   do the annotations within each HOG agree?

--only STEM ... limits steps 1 and 3 (the slow ones) to those genomes; steps 2, 4,
5 and 6 always use every genome, since purity is computed across all of them.

Usage:  python3 run_all.py [--only STEM ...] [--check]     (--check: checks only, runs nothing)
"""
import argparse
import os
import shutil
import subprocess
import sys

import config

STEPS = [("build_hog_table.py", True), ("find_hog_cyps.py", False), ("make_hog_cyp_gff.py", True),
         ("make_true_hog_gff.py", False), ("make_hog_cyp_faa.py", False),
         ("validate/annotation_check.py", False)]          # (script, takes --only)


def check(only):
    problems = []
    if not shutil.which(config.ZSTD):
        problems.append(f"tool not found: {config.ZSTD} (set [tools] zstd in config.toml)")
    if not os.path.isfile(config.GENOMES):
        return problems + [f"missing genome list: {config.GENOMES}"]
    stems = config.stems()
    if only and set(only) - set(stems):
        problems.append(f"not in the genome list: {sorted(set(only) - set(stems))}")
    for s in stems:
        for label, p in (("GFF", config.gff(s)), ("protein FASTA", config.proteins(s))):
            if not os.path.isfile(p):
                problems.append(f"{s}: missing {label} {p}")
    print(f"{len(stems)} genomes in the genome list")
    return problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--check", action="store_true", help="check the dependencies, run nothing")
    a = ap.parse_args()
    problems = check(a.only)
    if problems:
        print("Not ready:\n  " + "\n  ".join(problems[:50]) +
              (f"\n  ... and {len(problems) - 50} more" if len(problems) > 50 else ""))
        return 1
    print("all dependencies found")
    if a.check:
        return 0
    os.makedirs(config.INTERMEDIATES, exist_ok=True)
    for step, takes_only in STEPS:
        print(f"\n=== {step}", flush=True)
        cmd = [sys.executable, os.path.join(config.ROOT, step)] + (["--only", *a.only] if a.only and takes_only else [])
        if subprocess.run(cmd).returncode:
            print(f"{step} failed; stopping")
            return 1
    print("\ndone: the HOG cypome is in", config.cypome_dir("<STEM>"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
