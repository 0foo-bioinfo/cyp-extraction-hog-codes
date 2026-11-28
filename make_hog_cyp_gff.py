#!/usr/bin/env python3
"""Step 3: one GFF per genome of every gene carrying a seed HOG, pure or not (an
intermediate: step 4 keeps the pure ones for /fly-data).

For each gene in step 2's gene list: its gene line (picked by line number) and
every feature below it, copied verbatim, in the source file's order.

  in   results/hog_genes/<STEM>.tsv (this repo), /fly-data/<STEM>/genome/<STEM>_final.gff
  out  results/unfiltered_hog_gff/<STEM>.gff, results/cypome-hog-summary.tsv (this repo)

Usage:  python3 make_hog_cyp_gff.py [--only STEM ...]
"""
import argparse
import os
import time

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
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    t0 = time.time()
    stems = sorted(f[:-len(".tsv")] for f in os.listdir(f"{RESULTS}/hog_genes"))
    if args.only:
        stems = [s for s in stems if s in args.only]
    problems, summary = [], []
    for stem in stems:
        out_dir = f"{RESULTS}/unfiltered_hog_gff"
        os.makedirs(out_dir, exist_ok=True)
        genes = [l.rstrip("\n").split("\t") for l in list(open(f"{RESULTS}/hog_genes/{stem}.tsv"))[1:]]
        for r in genes:
            if not r[2]:
                problems.append(f"{stem}: gene {r[1]} has no gene line")
        genes = [r for r in genes if r[2]]
        want = {int(r[2]): r[1] for r in genes}          # gene line_no -> gene_id
        path = f"{FLY}/{stem}/genome/{stem}_final.gff"
        # pass 1: the gene lines by number, and every feature ID's parents
        kids, roots, bad = {}, set(), set()
        with open(path) as f:
            for n, line in enumerate(f, 1):
                cols = line.split("\t")
                if len(cols) == 9:
                    a = attrs(cols[8])
                    if n in want:
                        if cols[2] == "gene" and a.get("ID") == want[n]:
                            roots.add(n)
                        else:
                            bad.add(n)
                            problems.append(f"{stem}: line {n} is not gene {want[n]}")
                    if a.get("ID"):
                        for p in a.get("Parent", "").split(","):
                            kids.setdefault(p, set()).add(a["ID"])
        for n in sorted(set(want) - roots - bad):
            problems.append(f"{stem}: gene {want[n]} line {n} not found")
        keep, todo = set(), [want[n] for n in roots]
        while todo:
            x = todo.pop()
            if x not in keep:
                keep.add(x)
                todo.extend(kids.get(x, ()))
        # pass 2: copy the lines (descendants by ID/Parent; gene lines only by number)
        out, n_gene = [], 0
        with open(path) as f:
            for n, line in enumerate(f, 1):
                cols = line.split("\t")
                if len(cols) != 9:
                    continue
                if n in roots:
                    n_gene += 1
                elif cols[2] == "gene":
                    continue
                else:
                    a = attrs(cols[8])
                    if not any(p in keep for p in a.get("Parent", "").split(",")) and a.get("ID") not in keep:
                        continue
                out.append(line)
        with open(f"{out_dir}/{stem}.gff", "w") as f:
            f.write("##gff-version 3\n")
            f.writelines(out)
        summary.append((stem, len(genes), n_gene, len(out)))
    summ = f"{RESULTS}/cypome-hog-summary{'.only' if args.only else ''}.tsv"
    with open(summ, "w") as f:
        f.write("stem\tmrnas_listed\tgenes_gff\tlines\n")
        f.writelines("\t".join(map(str, s)) + "\n" for s in summary)
    print(f"{len(summary)} GFFs, {sum(s[1] for s in summary):,} HOG mRNAs listed, {sum(s[2] for s in summary):,} gene lines, "
          f"{sum(s[3] for s in summary):,} lines -> {RESULTS}/unfiltered_hog_gff  ({time.time() - t0:.0f}s)")
    print("\n".join(problems) or "every gene found as its gene line")


if __name__ == "__main__":
    main()
