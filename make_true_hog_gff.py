#!/usr/bin/env python3
"""Step 4: the final HOG cypome, step 3's GFFs with only the genes whose HOG is
pure (hog_status = 'pure'; the false_hog and mixed genes are left out).

  in   intermediate_artifacts/hog_genes/<STEM>.tsv, intermediate_artifacts/unfiltered_hog_gff/<STEM>.gff (this repo)
  out  <cypome_dir>/<STEM>.gff  (outputs.cypome_dir in config.toml)
       intermediate_artifacts/true_hog_genes/<STEM>.tsv, intermediate_artifacts/cypome-true-hog-summary.tsv (this repo)

Each gene's lines (gene + everything below it) are copied verbatim.
Usage:  python3 make_true_hog_gff.py
"""
import csv
import os

import config               # config.toml: where the inputs, outputs and tools are

RESULTS = config.INTERMEDIATES


def attrs(col9):
    d = {}
    for part in col9.rstrip("\n").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            d.setdefault(k, v)
    return d


def main():
    summary, tot = [], 0
    os.makedirs(f"{RESULTS}/true_hog_genes", exist_ok=True)
    for stem in [s for s in config.stems() if os.path.isfile(f"{RESULTS}/unfiltered_hog_gff/{s}.gff")]:
        src, out_dir = f"{RESULTS}/unfiltered_hog_gff", config.cypome_dir(stem)
        os.makedirs(out_dir, exist_ok=True)
        rows = list(csv.DictReader(open(f"{RESULTS}/hog_genes/{stem}.tsv"), delimiter="\t"))
        keep_rows = [r for r in rows if r["hog_status"] == "pure"]
        want = {r["gene_id"] for r in keep_rows}
        lines = open(f"{src}/{stem}.gff").readlines()
        kids = {}
        for line in lines:
            cols = line.split("\t")
            if len(cols) == 9:
                a = attrs(cols[8])
                for p in a.get("Parent", "").split(","):
                    kids.setdefault(p, set()).add(a.get("ID"))
        keep, todo = set(), list(want)
        while todo:
            x = todo.pop()
            if x and x not in keep:
                keep.add(x)
                todo.extend(kids.get(x, ()))
        out, genes = ["##gff-version 3\n"], 0
        for line in lines:
            cols = line.split("\t")
            if len(cols) != 9:
                continue
            a = attrs(cols[8])
            if a.get("ID") in keep or any(p in keep for p in a.get("Parent", "").split(",")):
                out.append(line)
                genes += cols[2] == "gene"
        open(f"{out_dir}/{stem}.gff", "w").writelines(out)
        with open(f"{RESULTS}/true_hog_genes/{stem}.tsv", "w") as f:
            w = csv.DictWriter(f, list(rows[0].keys()) if rows else ["stem", "gene_id"], delimiter="\t")
            w.writeheader()
            w.writerows(keep_rows)
        if genes != len(want):
            print(f"MISMATCH {stem}: {len(want)} wanted, {genes} gene lines")
        summary.append((stem, len(rows), len(want), genes))
        tot += genes
    with open(f"{RESULTS}/cypome-true-hog-summary.tsv", "w") as f:
        f.write("stem\thog_mrnas\tpure_genes\tgenes_gff\n")
        f.writelines("\t".join(map(str, s)) + "\n" for s in summary)
    print(f"{len(summary)} GFFs, {tot:,} pure-HOG genes -> {config.cypome_dir('<STEM>')}")


if __name__ == "__main__":
    main()
