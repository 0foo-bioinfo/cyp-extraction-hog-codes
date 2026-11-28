# cyp-extraction-hog-codes

Finds the cytochrome P450 (CYP) genes, the "cypome", of a set of annotated genomes
through the HOG codes (hierarchical orthogroups) in their annotations. Built from the
annotation GFFs alone; no database. It was built for 301 drosophilid genomes.

The HOG codes sit on mRNA lines of the GFF, e.g. `hog=N1.HOG0003831` (not on gene
lines, and not on every isoform; a gene's HOGs are those of all its mRNAs). A HOG is
a CYP candidate, a seed HOG, when the annotation names one of its genes a CYP. Every
gene carrying a seed HOG, in any genome, is a HOG CYP. Purity says how far each HOG
can be trusted, and only genes in pure HOGs make the final cypome.

## Requirements

- Python 3.11 or later (standard library only)
- zstd (the HOG tables are stored as `.tsv.zst`)
- Per genome: the annotation GFF with `hog=` on its mRNA lines, and (for step 5) a protein
  FASTA with one protein per mRNA, translated from the same GFF, header's first word = the mRNA ID

## Run it

1. List the genomes in `intermediate_artifacts/genomes.tsv` (column: stem).
2. Set the locations in `config.toml`: the GFFs (`inputs.gff`), the protein FASTAs
   (`inputs.proteins`) and where to write the cypome (`outputs.cypome_dir`).
3. Run:

```bash
python3 run_all.py --check                       # checks every dependency, runs nothing
python3 run_all.py                               # steps 1 to 5, then the validation
```

`run_all.py` checks zstd, the genome list and every genome's GFF and protein FASTA before
it starts, and stops at the first failed step. `--only STEM ...` limits the two slow steps
(1 and 3) to those genomes; the rest always use every genome, because purity is
computed across all of them.

## config.toml

| key | what | default |
|---|---|---|
| `inputs.genomes` | genome list | `intermediate_artifacts/genomes.tsv` |
| `inputs.gff` | each genome's annotation GFF; `{stem}` is replaced by the genome's stem | `/fly-data/{stem}/genome/{stem}_final.gff` |
| `inputs.proteins` | each genome's protein FASTA (step 5) | `/fly-data/{stem}/proteome/{stem}.faa` |
| `outputs.cypome_dir` | per genome, the final `<stem>.gff` and `<stem>.faa` | `/fly-data/{stem}/cypome-hog` |
| `outputs.intermediate_artifacts` | tables, unfiltered GFFs, summaries | `intermediate_artifacts` |
| `tools.zstd` | command or full path | on the PATH |
| `run.jobs` | genomes read at once in step 1 | 12 |

Relative paths are relative to the repo. The GFFs and protein FASTAs are the only
inputs not in this repo.

## Steps

`run_all.py` runs these in order; each can also be run on its own.

| step | script | writes |
|---|---|---|
| 1 | `build_hog_table.py` | `hog_table/<STEM>.tsv.zst` (every mRNA: gene, HOG, product label), `annotation_cyp_genes/<STEM>.tsv` (genes the annotation names a CYP) |
| 2 | `find_hog_cyps.py` | `hog_genes/<STEM>.tsv` (every mRNA carrying a seed HOG, with `hog_status`), `hog-purity.tsv` |
| 3 | `make_hog_cyp_gff.py` | `unfiltered_hog_gff/<STEM>.gff` (every seed-HOG gene, pure or not: gene lines and everything below them, verbatim), `cypome-hog-summary.tsv` |
| 4 | `make_true_hog_gff.py` | `<cypome_dir>/<STEM>.gff`, the final HOG cypome (pure HOGs only); `true_hog_genes/<STEM>.tsv`, `cypome-true-hog-summary.tsv` |
| 5 | `make_hog_cyp_faa.py` | `<cypome_dir>/<STEM>.faa` (the proteins of step 4's genes, every isoform, copied from the protein FASTA), `cypome-hog-faa-summary.tsv` |
| validate | `validate/annotation_check.py` | `hog-annotation-check.tsv`, `hog-annotation-suspects.tsv` |

All paths without `<cypome_dir>` are in `intermediate_artifacts/`.
Times for 301 genomes: step 1 about 4 min, step 2 about 2 min, step 3 about 45 min,
steps 4 and 5 under a minute each.

**How a gene is labelled** (step 1):
- Product label per mRNA: `cyp` if the product says "cytochrome P450" and not "reductase";
  `unknown` if empty, uncharacterized, hypothetical or `LOC<number>`; otherwise `other`.
- CYP-named gene: a gene or mRNA line with a P450 name in one of its name fields (product,
  description, Name, gene, gene_name, gene_synonym, ...): "cytochrome P450", a Halloween gene
  name (phantom, disembodied, shadow, shade, spook, spookier, ecdysone 20-monooxygenase), or
  `Cyp<n><letter><n>`. Words that mark non-P450s (reductase, cyclophilin / peptidyl-prolyl,
  calcyphosin, cyprosin, cypher, moca-cyp) veto the name: `Cyp1`, `Cyp40` and `cyp33` are cyclophilins.

**Purity** (step 2), per seed HOG over the genes carrying it in any genome:
`n_cyp / (n_cyp + n_other)`, where genes with only `unknown` products are left out.
`pure` >= 0.9, `mixed` 0.5–0.9, `false_hog` < 0.5, `unscored` with no evidence.

**Validation**: within each HOG, do the annotations agree? It flags HOGs that are not true
CYP HOGs (e.g. one gene called a CYP, the rest something else) and the gene annotations
that disagree with the rest of their HOG.

## Results for the 301 drosophilid genomes (2026-11-28)

- 18,386 CYP-named genes; 126 seed HOGs: 94 pure, 32 false_hog.
- 36,409 HOG mRNAs; the final cypome has 26,397 genes in pure HOGs.
- 29,670 proteins for the final cypome's 29,729 mRNAs; 59 mRNAs have no CDS.
- Validation: of 126 HOGs with a gene called a CYP, 88 are true CYP HOGs, 32 not, 6 unscored;
  130 gene annotations disagree with their HOG.
- D. melanogaster's annotation has no HOG codes, so its HOG cypome is empty.

## Where things live

| | |
|---|---|
| `config.toml` | locations of the inputs, outputs and tools |
| `run_all.py` | checks the dependencies, then runs steps 1 to 5 and the validation |
| `build_hog_table.py` ... `make_hog_cyp_faa.py`, `validate/` | the steps (`config.py` reads `config.toml` for them) |
| `<cypome_dir>` | the final HOG cypome per genome: `<stem>.gff`, `<stem>.faa` |
| `intermediate_artifacts/` | the genome list, and every table, unfiltered GFF and summary the run wrote |
