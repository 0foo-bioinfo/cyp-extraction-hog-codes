#!/usr/bin/env python3
"""Do the annotations agree within each HOG? Every gene of all 301 genomes,
grouped by HOG code; flags HOGs that are not true CYP HOGs and the gene
annotations that disagree with the rest of their HOG.

A gene's annotation (from step 1's files):
  cyp      named a CYP (annotation_cyp_genes.tsv) or a product says cytochrome P450
  other    a product names something else
  unknown  no informative product (uncharacterized, hypothetical, LOC..., none)
Per HOG that has at least one cyp gene, over the informative genes (cyp + other):
  cyp_share = cyp / (cyp + other)
  true_cyp_hog  >= 0.9
  mixed         0.5 - 0.9
  not_cyp_hog   < 0.5   (e.g. one gene called a CYP and the rest something else)
  unscored      no other gene with an informative product
Suspect annotations, the minority side of each HOG:
  true_cyp_hog  genes annotated other   -> the annotation probably missed a CYP
  not_cyp_hog   genes annotated cyp     -> the annotation probably mislabelled a gene as CYP
  mixed         both sides are listed

  in   intermediate_artifacts/hog_table/<STEM>.tsv.zst, intermediate_artifacts/annotation_cyp_genes/<STEM>.tsv (this repo)
  out  intermediate_artifacts/hog-annotation-check.tsv (this repo)    one row per HOG with a cyp gene
       intermediate_artifacts/hog-annotation-suspects.tsv            one row per suspect gene

Usage:  python3 validate/annotation_check.py
"""
import csv
import os
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import config               # config.toml at the repo root

RESULTS = config.INTERMEDIATES


def rows(path):
    """Rows of a tab-separated file, .tsv or .tsv.zst."""
    text = subprocess.run([config.ZSTD, "-dc", path], capture_output=True, text=True, check=True).stdout \
        if path.endswith(".zst") else open(path).read()
    return csv.DictReader(text.splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)


def main():
    stems = [s for s in config.stems() if os.path.isfile(f"{RESULTS}/hog_table/{s}.tsv.zst")]
    labels, products, hogs = defaultdict(set), defaultdict(list), defaultdict(set)
    named = set()
    for s in stems:
        for m in rows(f"{RESULTS}/hog_table/{s}.tsv.zst"):
            g = (s, m["gene_id"])
            labels[g].add(m["label"])
            if m["product"] and m["product"] not in products[g]:
                products[g].append(m["product"])
            if m["hog"]:
                hogs[g].add(m["hog"])
        named |= {(s, r["gene_id"]) for r in rows(f"{RESULTS}/annotation_cyp_genes/{s}.tsv")}

    def annotation(g):
        lab = labels[g]
        return "cyp" if g in named or "cyp" in lab else "other" if "other" in lab else "unknown"

    members = defaultdict(list)                        # hog -> [(gene, annotation)]
    for g, hs in hogs.items():
        a = annotation(g)
        for h in hs:
            members[h].append((g, a))

    verdicts, suspects = defaultdict(int), []
    with open(f"{RESULTS}/hog-annotation-check.tsv", "w") as f:
        f.write("hog\tn_genomes\tn_genes\tn_cyp\tn_other\tn_unknown\tcyp_share\tverdict\tsingle_cyp\n")
        for h in sorted(members):
            n = defaultdict(int)
            for _, a in members[h]:
                n[a] += 1
            if not n["cyp"]:
                continue                               # no gene called a CYP: not a CYP question
            info = n["cyp"] + n["other"]
            share = n["cyp"] / info
            v = ("unscored" if not n["other"] and n["cyp"] == 1 and info == 1 else
                 "true_cyp_hog" if share >= 0.9 else "mixed" if share >= 0.5 else "not_cyp_hog")
            single = "yes" if n["cyp"] == 1 and n["other"] >= 1 else ""
            verdicts[v] += 1
            genomes = len({g[0] for g, _ in members[h]})
            f.write(f"{h}\t{genomes}\t{len(members[h])}\t{n['cyp']}\t{n['other']}\t{n['unknown']}\t"
                    f"{share:.3f}\t{v}\t{single}\n")
            odd = {"true_cyp_hog": {"other"}, "not_cyp_hog": {"cyp"}, "mixed": {"cyp", "other"}}.get(v, set())
            for g, a in members[h]:
                if a in odd:
                    suspects.append((h, v, g[0], g[1], a, " | ".join(products[g])))
    with open(f"{RESULTS}/hog-annotation-suspects.tsv", "w") as f:
        f.write("hog\thog_verdict\tstem\tgene_id\tannotation\tproducts\n")
        for r in sorted(suspects):
            f.write("\t".join(r) + "\n")

    print(f"{len(stems)} genomes, {len(members):,} HOG codes, {sum(verdicts.values())} with a gene called a CYP:")
    for v in ("true_cyp_hog", "mixed", "not_cyp_hog", "unscored"):
        print(f"  {v:13s} {verdicts[v]}")
    kinds = defaultdict(int)
    for h, v, s, g, a, _ in suspects:
        kinds[v, a] += 1
    print(f"{len(suspects):,} suspect annotations (hog verdict, gene annotation):")
    for k, c in sorted(kinds.items()):
        print(f"  {k}: {c}")
    print(f"-> {RESULTS}/hog-annotation-check.tsv, hog-annotation-suspects.tsv")


if __name__ == "__main__":
    main()
