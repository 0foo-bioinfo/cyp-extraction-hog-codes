# cyp-extraction-hog-codes

The CYP (cytochrome P450) genes of 301 drosophilid genomes, found via HOG codes:
every gene in a hierarchical orthogroup (HOG) whose *D. melanogaster* member is a P450.
Moved out of `cyp-extraction` on 2026-11-28.

## Run

```
python3 make_hog_cyp_gff.py              # all genomes
python3 make_hog_cyp_gff.py --only DROSOPHILA_SIMULANS
```

It reads the gene list (stem, gene_id, gene line number, HOG, hog_status, annotated)
from the `hog_cyp` table in the cyp Postgres database (container `cyp-postgres` on mother).
It then copies each gene's GFF line, and every feature below it, verbatim from
`/fly-data/<STEM>/genome/<STEM>_final.gff`.

## Output

| | |
|---|---|
| `/fly-data/<STEM>/cypome-hog/<STEM>.gff` | the CYP genes with their mRNAs, exons and CDS |
| `/fly-data/<STEM>/cypome-hog/genes.tsv` | one row per gene: `hog`, `hog_status` (`pure` or `false_hog`), `annotated` |
| `/fly-data/shared/cypome-hog-summary.tsv` | per genome: genes in the DB, genes found in the GFF, lines |

`cypome-hog/<STEM>/` and `cypome-hog/summary.tsv` in this repo are a copy of those files.

36,409 genes in total. DROSOPHILA_MELANOGASTER has 0, because the HOG table names its genes by symbol, not ID.
The pure-HOG subset is the rows of `genes.tsv` with `hog_status = pure`.
