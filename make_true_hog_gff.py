#!/usr/bin/env python3
"""Step 4: true-hog, the HOG GFFs with only the genes whose HOG is pure
(hog_status = 'pure'; the false_hog and mixed genes are left out).

  in   results/hog_genes/<STEM>.tsv (this repo), /fly-data/<STEM>/cypome-hog/<STEM>.gff
  out  /fly-data/<STEM>/cypome-hog/true-hog/<STEM>.gff
       results/true_hog_genes/<STEM>.tsv, results/cypome-true-hog-summary.tsv (this repo)

Each gene's lines (gene + everything below it) are copied verbatim.
Usage:  python3 make_true_hog_gff.py
"""
import csv
import os

FLY = "/fly-data"
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")   # all-genome tables, in this repo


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
    for stem in sorted(d for d in os.listdir(FLY) if os.path.isfile(f"{FLY}/{d}/cypome-hog/{d}.gff")):
        src, out_dir = f"{FLY}/{stem}/cypome-hog", f"{FLY}/{stem}/cypome-hog/true-hog"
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
    print(f"{len(summary)} GFFs, {tot:,} pure-HOG genes -> {FLY}/<STEM>/cypome-hog/true-hog")


if __name__ == "__main__":
    main()
