#!/usr/bin/env python3
"""Step 2: the CYP HOGs and their genes, across all genomes.

From step 1's files:
  seed HOGs   every HOG code on an mRNA of a gene the annotation names a CYP
  purity      per seed HOG, over the GENES carrying it (in any genome):
                n_cyp      genes the annotation names a CYP
                n_other    other genes whose product names something else (label other)
                n_unknown  other genes with no informative product -- left out of
                           purity, they are what the HOG would label
                purity = n_cyp / (n_cyp + n_other)
                hog_status: pure >= 0.9, mixed 0.5-0.9, false_hog < 0.5, unscored (no evidence)
  HOG genes   every mRNA, in any genome, carrying a seed HOG

  in   intermediate_artifacts/hog_table/<STEM>.tsv.zst, intermediate_artifacts/annotation_cyp_genes/<STEM>.tsv (this repo)
  out  intermediate_artifacts/hog_genes/<STEM>.tsv              one row per mRNA carrying a seed HOG
       intermediate_artifacts/hog-purity.tsv                    one row per seed HOG

Usage:  python3 find_hog_cyps.py
"""
import csv
import os
import subprocess
from collections import defaultdict

import config               # config.toml: where the inputs, outputs and tools are

RESULTS = config.INTERMEDIATES


def rows(path):
    """Rows of a tab-separated file, .tsv or .tsv.zst."""
    text = subprocess.run([config.ZSTD, "-dc", path], capture_output=True, text=True, check=True).stdout \
        if path.endswith(".zst") else open(path).read()
    return csv.DictReader(text.splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)


def main():
    stems = [s for s in config.stems() if os.path.isfile(f"{RESULTS}/hog_table/{s}.tsv.zst")]
    mrna, named = {}, set()
    for s in stems:
        mrna[s] = list(rows(f"{RESULTS}/hog_table/{s}.tsv.zst"))
        named |= {(s, r["gene_id"]) for r in rows(f"{RESULTS}/annotation_cyp_genes/{s}.tsv")}

    seed = {m["hog"] for s in stems for m in mrna[s] if m["hog"] and (s, m["gene_id"]) in named}

    # per gene: label over all its mRNAs, and the HOGs over all its mRNAs
    labels, hogs = defaultdict(set), defaultdict(set)
    for s in stems:
        for m in mrna[s]:
            labels[s, m["gene_id"]].add(m["label"])
            if m["hog"]:
                hogs[s, m["gene_id"]].add(m["hog"])
    count = defaultdict(lambda: {"genomes": set(), "genes": 0, "cyp": 0, "other": 0, "unknown": 0})
    for g, hs in hogs.items():
        lab = labels[g]
        gene_label = "cyp" if "cyp" in lab else "other" if "other" in lab else "unknown"
        kind = "cyp" if g in named else "other" if gene_label == "other" else "unknown"
        for h in hs & seed:
            c = count[h]
            c["genomes"].add(g[0])
            c["genes"] += 1
            c[kind] += 1
    status = {}
    with open(f"{RESULTS}/hog-purity.tsv", "w") as f:
        f.write("hog\tn_genomes\tn_genes\tn_cyp\tn_other\tn_unknown\tpurity\thog_status\n")
        for h in sorted(count):
            c = count[h]
            scored = c["cyp"] + c["other"]
            p = c["cyp"] / scored if scored else None
            status[h] = ("unscored" if p is None else "pure" if p >= 0.9 else "mixed" if p >= 0.5
                         else "false_hog")
            f.write(f"{h}\t{len(c['genomes'])}\t{c['genes']}\t{c['cyp']}\t{c['other']}\t{c['unknown']}\t"
                    f"{'' if p is None else round(p, 4)}\t{status[h]}\n")

    total = 0
    os.makedirs(f"{RESULTS}/hog_genes", exist_ok=True)
    for s in stems:
        keep = sorted((m for m in mrna[s] if m["hog"] in seed),
                      key=lambda m: (int(m["gene_line_no"] or 0), int(m["mrna_line_no"])))
        total += len(keep)
        with open(f"{RESULTS}/hog_genes/{s}.tsv", "w") as f:
            f.write("stem\tgene_id\tline_no\thog\thog_status\tannotated\tmrna_id\tmrna_line_no\n")
            for m in keep:
                f.write(f"{s}\t{m['gene_id']}\t{m['gene_line_no']}\t{m['hog']}\t{status[m['hog']]}\t"
                        f"{'t' if (s, m['gene_id']) in named else 'f'}\t{m['mrna_id']}\t{m['mrna_line_no']}\n")
    by = defaultdict(int)
    for h in seed:
        by[status[h]] += 1
    print(f"{len(stems)} genomes, {len(named):,} CYP-named genes, {len(seed):,} seed HOGs {dict(by)}, "
          f"{total:,} HOG mRNAs -> {RESULTS}/hog_genes/")


if __name__ == "__main__":
    main()
