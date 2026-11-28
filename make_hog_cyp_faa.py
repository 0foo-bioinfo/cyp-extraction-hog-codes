#!/usr/bin/env python3
"""Step 5: the proteins of the final HOG cypome, one per mRNA (every isoform).

Every mRNA in step 4's GFF, looked up by ID in the genome's protein FASTA
(inputs.proteins in config.toml: one protein per mRNA, translated from the same
annotation GFF, header's first word = the mRNA ID; no translation here). An mRNA
missing from the FASTA (no CDS) is counted, not written.

  in   <cypome_dir>/<STEM>.gff, the protein FASTA
  out  <cypome_dir>/<STEM>.faa      header as in the protein FASTA, e.g.
                                                   >mRNA-ID gene=... stem=... line_no=...
       intermediate_artifacts/cypome-hog-faa-summary.tsv (this repo)

Usage:  python3 make_hog_cyp_faa.py
"""
import os

import config               # config.toml: where the inputs, outputs and tools are

RESULTS = config.INTERMEDIATES


def main():
    summary = []
    for stem in config.stems():
        d = config.cypome_dir(stem)
        if not os.path.isfile(f"{d}/{stem}.gff"):
            continue
        want = set()
        for line in open(f"{d}/{stem}.gff"):
            cols = line.split("\t")
            if len(cols) == 9 and cols[2] == "mRNA":
                want.add(next(p[3:] for p in cols[8].rstrip("\n").split(";") if p.startswith("ID=")))
        found, keep = set(), False
        with open(config.proteins(stem)) as f, open(f"{d}/{stem}.faa", "w") as out:
            for line in f:
                if line.startswith(">"):
                    mid = line[1:].split()[0]
                    keep = mid in want
                    if keep:
                        found.add(mid)
                if keep:
                    out.write(line)
        summary.append((stem, len(want), len(found), len(want - found)))
    with open(f"{RESULTS}/cypome-hog-faa-summary.tsv", "w") as f:
        f.write("stem\tmrnas_gff\tproteins\tno_protein\n")
        f.writelines("\t".join(map(str, s)) + "\n" for s in summary)
    print(f"{len(summary)} genomes, {sum(s[2] for s in summary):,} proteins of {sum(s[1] for s in summary):,} mRNAs, "
          f"{sum(s[3] for s in summary)} mRNAs without a protein -> {config.cypome_dir('<STEM>')}/<STEM>.faa")


if __name__ == "__main__":
    main()
