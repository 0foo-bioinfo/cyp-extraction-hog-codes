#!/usr/bin/env python3
"""One GFF per genome of the CYP genes found via HOG codes.

The gene list is the hog_cyp table in the cyp Postgres database (container
cyp-postgres on mother): every gene in a HOG whose melanogaster member is a P450,
with its HOG, hog_status (pure / false_hog) and whether the annotation also
named it a CYP. The DB gives only (stem, gene_id, gene line_no). The GFF work is
on the files: for each gene, its gene line (picked by line number) and every
feature below it, copied verbatim, in the source file's order.

  in   /fly-data/<STEM>/genome/<STEM>_final.gff
  out  /fly-data/<STEM>/cypome-hog/<STEM>.gff, genes.tsv
       /fly-data/shared/cypome-hog-summary.tsv

Usage:  python3 make_hog_cyp_gff.py [--only STEM ...]
"""
import argparse
import os
import subprocess
import time

ENV = "/opt/stacks/cyp-postgres/.env"
FLY = "/fly-data"
SHARED = f"{FLY}/shared"
HEADER = ["stem", "gene_id", "line_no", "hog", "hog_status", "annotated"]
SQL = "SELECT stem, gene_id, gene_line_no, hog, hog_status, annotated FROM hog_cyp ORDER BY stem, gene_line_no"


def query(sql):
    for line in open(ENV):
        if line.startswith("POSTGRES_PASSWORD="):
            os.environ["PGPASSWORD"] = line.rstrip("\n").split("=", 1)[1]   # never in argv
    cmd = ["docker", "exec", "-i", "-e", "PGPASSWORD", "cyp-postgres", "psql", "-U", "postgres",
           "-d", "cyp", "-X", "-At", "-F", "\t", "-v", "ON_ERROR_STOP=1", "-c", sql]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [l.split("\t") for l in out.splitlines()]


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
    rows = {}
    for r in query(SQL):
        rows.setdefault(r[0], []).append(r)
    stems = sorted(d for d in os.listdir(FLY) if os.path.isfile(f"{FLY}/{d}/genome/{d}_final.gff"))
    if args.only:
        stems = [s for s in stems if s in args.only]
    problems, summary = [], []
    for stem in stems:
        genes = rows.get(stem, [])
        out_dir = f"{FLY}/{stem}/cypome-hog"
        os.makedirs(out_dir, exist_ok=True)
        with open(f"{out_dir}/genes.tsv", "w") as f:
            f.write("\t".join(HEADER) + "\n")
            f.writelines("\t".join(r) + "\n" for r in genes)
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
    summ = f"{SHARED}/cypome-hog-summary{'.only' if args.only else ''}.tsv"
    with open(summ, "w") as f:
        f.write("stem\tgenes_db\tgenes_gff\tlines\n")
        f.writelines("\t".join(map(str, s)) + "\n" for s in summary)
    print(f"{len(summary)} GFFs, {sum(s[1] for s in summary):,} genes in DB, {sum(s[2] for s in summary):,} gene lines, "
          f"{sum(s[3] for s in summary):,} lines -> {FLY}/<STEM>/cypome-hog  ({time.time() - t0:.0f}s)")
    extra = set(rows) - set(stems)
    if extra and not args.only:
        problems.append(f"stems in DB but not in {FLY}: {sorted(extra)}")
    print("\n".join(problems) or "every gene found as its gene line")


if __name__ == "__main__":
    main()
