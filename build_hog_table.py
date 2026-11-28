#!/usr/bin/env python3
"""Step 1: the HOG table and the annotation's CYP genes, per genome, from the GFF alone.

The HOG codes are in the GFFs: a `hog=` attribute on mRNA lines (never on gene
lines, and not on every isoform). For every mRNA this writes its gene, its HOG
and a label from its product text:
  cyp      product contains "cytochrome P450" and not "reductase"
  unknown  no product, or only uncharacterized / hypothetical / LOC<number>
  other    anything else
It also lists the genes the annotation names a CYP (the seeds for step 2): a
gene whose gene line or any mRNA line has, in one of NAME_KEYS, a P450 name
(IS_CYP) and no non-P450 word (NOT_CYP). Gene names alone are not enough for
`cyp`: Cyp1, Cyp40 and cyp33 are cyclophilins, hence the rules below.

  in   /fly-data/<STEM>/genome/<STEM>_final.gff
  out  results/hog_table/<STEM>.tsv.zst            one row per mRNA (this repo)
       results/annotation_cyp_genes/<STEM>.tsv     one row per CYP-named gene

Usage:  python3 build_hog_table.py [--jobs 12] [--only STEM ...]
"""
import argparse
import os
import re
import subprocess
from multiprocessing import Pool
from urllib.parse import unquote

FLY = "/fly-data"
RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")

# product label (per mRNA)
P450 = re.compile(r"cytochrome[ _]p450", re.I)
REDUCTASE = re.compile(r"reductase", re.I)
VARIANT = re.compile(r",? *transcript variant \S+$", re.I)
UNINFORMATIVE = re.compile(r"^(putative )?(uncharacteri[sz]ed|hypothetical)|unknown function|^LOC\d+$", re.I)

# annotation CYP names (per gene)
NAME_KEYS = ("product", "description", "Name", "gene", "gene_name", "gene_synonym",
             "source_gene_common_name", "collapsed_gene_names")
IS_CYP = [re.compile(p, re.I) for p in (
    r"cytochrome P450",                                    # "cytochrome P450 6a2"
    r"^(phantom|disembodied|shadow|shade|spook|spookier|ecdysone 20-monooxygenase)\b",  # Halloween P450s
    r"(^|[\s,|])cyp[0-9]+[a-z]+[0-9]",                     # Cyp6g1, CYP4D2; not Cyp1 / Cyp40 (cyclophilins)
)]
NOT_CYP = [re.compile(p, re.I) for p in (
    r"reductase",          # NADPH-cytochrome P450 reductase
    r"peptidyl-prolyl",    # cyclophilins named CYP<n>
    r"cyclophilin",
    r"calcyphosin",
    r"cyprosin",
    r"\bcypher\b",
    r"moca-cyp",
)]


def cyp_name(value):
    v = unquote(value).replace("_", " ")
    return any(p.search(v) for p in IS_CYP) and not any(p.search(v) for p in NOT_CYP)


def label_of(product):
    if not product:
        return "unknown"
    p = VARIANT.sub("", product.replace("_", " ")).strip()
    if not p:
        return "unknown"
    if P450.search(p) and not REDUCTASE.search(p):
        return "cyp"
    if UNINFORMATIVE.search(p):
        return "unknown"
    return "other"


def pairs(col9):
    return [part.split("=", 1) for part in col9.rstrip("\n").split(";") if "=" in part]


def one(stem):
    gene_line, mrnas, hits = {}, [], {}     # hits: gene_id -> (is_gene_line, line_no, key, value)
    with open(f"{FLY}/{stem}/genome/{stem}_final.gff") as f:
        for n, line in enumerate(f, 1):
            cols = line.split("\t")
            if len(cols) != 9 or cols[2] not in ("gene", "mRNA"):
                continue
            kv = pairs(cols[8])
            a = {}
            for k, v in kv:
                a.setdefault(k, v)
            gene_id = a.get("ID") if cols[2] == "gene" else a.get("Parent")
            if cols[2] == "gene" and a.get("ID"):
                gene_line.setdefault(a["ID"], n)
            if cols[2] == "mRNA":
                product = unquote(a["product"]) if "product" in a else None
                mrnas.append((a.get("ID", ""), a.get("Parent", ""), n, a.get("hog", ""),
                              label_of(product), product or ""))
            hit = next(((k, v) for k, v in kv if k in NAME_KEYS and cyp_name(v)), None)
            if hit and gene_id:
                key = (cols[2] == "gene", -n)          # the gene line first, else the first mRNA line
                if gene_id not in hits or key > hits[gene_id][0]:
                    hits[gene_id] = (key, n, *hit)
    for d in ("hog_table", "annotation_cyp_genes"):
        os.makedirs(f"{RESULTS}/{d}", exist_ok=True)
    z = subprocess.Popen(["zstd", "-q", "-f", "-3", "-o", f"{RESULTS}/hog_table/{stem}.tsv.zst"],
                         stdin=subprocess.PIPE, text=True)
    z.stdin.write("mrna_id\tgene_id\tgene_line_no\tmrna_line_no\thog\tlabel\tproduct\n")
    for mid, gid, n, hog, label, product in mrnas:
        z.stdin.write(f"{mid}\t{gid}\t{gene_line.get(gid, '')}\t{n}\t{hog}\t{label}\t{product}\n")
    z.stdin.close()
    if z.wait():
        raise RuntimeError(f"{stem}: zstd failed")
    named = sorted((gene_line[g], g, h) for g, h in hits.items() if g in gene_line)  # needs a gene line
    with open(f"{RESULTS}/annotation_cyp_genes/{stem}.tsv", "w") as f:
        f.write("gene_id\tgene_line_no\thit_line_no\thit_key\thit_value\n")
        for gl, g, (_, n, k, v) in named:
            f.write(f"{g}\t{gl}\t{n}\t{k}\t{v}\n")
    return stem, len(mrnas), sum(1 for m in mrnas if m[3]), len(named)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    stems = sorted(d for d in os.listdir(FLY) if os.path.isfile(f"{FLY}/{d}/genome/{d}_final.gff"))
    if args.only:
        stems = [s for s in stems if s in args.only]
    with Pool(args.jobs) as pool:
        for i, (stem, n_mrna, n_hog, n_named) in enumerate(pool.imap_unordered(one, stems), 1):
            print(f"{i}/{len(stems)} {stem}: {n_mrna} mRNAs, {n_hog} with a HOG, {n_named} CYP-named genes",
                  flush=True)


if __name__ == "__main__":
    main()
