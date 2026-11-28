# cyp-extraction-hog-codes

The CYP (cytochrome P450) genes of 301 drosophilid genomes, found via HOG codes
(hierarchical orthogroups). Moved out of `cyp-extraction` on 2026-11-28.
Self-contained: everything is built from the files in `/fly-data`, no database.

The HOG codes are in the genome annotations: `hog=N1.HOG0003831` on mRNA lines
(not gene lines, not every isoform). A HOG is a CYP candidate (a seed HOG) when the
annotation names one of its genes a CYP. Every gene carrying a seed HOG, in any
genome, is a HOG CYP; purity says how far the HOG can be trusted.

## Run, in order

| step | script | writes |
|---|---|---|
| 1 | `build_hog_table.py` | `results/hog_table/<STEM>.tsv.zst` (every mRNA: gene, HOG, product label), `results/annotation_cyp_genes/<STEM>.tsv` (genes the annotation names a CYP) |
| 2 | `find_hog_cyps.py` | `results/hog_genes/<STEM>.tsv` (every mRNA carrying a seed HOG, with `hog_status`), `results/hog-purity.tsv` |
| 3 | `make_hog_cyp_gff.py` | `results/unfiltered_hog_gff/<STEM>.gff` (every seed-HOG gene, pure or not: gene lines and everything below them, verbatim), `results/cypome-hog-summary.tsv` |
| 4 | `make_true_hog_gff.py` | `/fly-data/<STEM>/cypome-hog/<STEM>.gff`, the final HOG cypome (pure HOGs only), `results/true_hog_genes/<STEM>.tsv`, `results/cypome-true-hog-summary.tsv` |

Input: `/fly-data/<STEM>/genome/<STEM>_final.gff` (the annotation) only.
Step 1 takes about 4 min, step 2 about 2 min and step 3 about 45 min.

## Validate

| script | question | writes |
|---|---|---|
| `validate/annotation_check.py` | within each HOG, do the annotations agree? Flags HOGs that are not true CYP HOGs (e.g. one gene called a CYP, the rest something else) and the gene annotations that disagree with their HOG | `results/hog-annotation-check.tsv`, `hog-annotation-suspects.tsv` |

## Checks against the old database build (2026-11-28)

Steps 1–4 reproduce the database-built via-hog and via-true-hog files on the T7
exactly: 36,409 HOG mRNAs, all 301 GFFs byte-identical. DROSOPHILA_MELANOGASTER has no HOG codes in its annotation.

Only the final GFF (pure HOGs) goes to `/fly-data/<STEM>/cypome-hog/`; the unfiltered GFFs and every
table are in `results/`. `cypome-hog/` in this repo is a copy of the `/fly-data/<STEM>/cypome-hog/<STEM>.gff` files.
