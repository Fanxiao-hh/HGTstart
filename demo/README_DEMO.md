# HGTstart 4-Mode Quick Verification Demo (`mini_thin_db`)

> **Important Notice — Demo vs. Production Database**
>
> This demo bundle includes a lightweight micro-sampled reference database (`mini_thin_db`, ~315 KB) specifically designed so reviewers and users can verify the **complete HGTstart pipeline across all four modes (`singleseq`, `multiseqs`, `singlegenome`, `multigenomes`)** in under 1 minute on a laptop or Code Ocean capsule.
>
> **For formal production HGT analyses on real genomes, please download and use our full `thin` reference database** (`69.9M` phylum-clustered proteins across 124 balanced phylum buckets) from:
> - **https://www.hgtstart.cn/download/** (`02_Reference_Database_thin/`)

## Included Demo Assets
- `data/Ath_demo.faa`: 4 *Arabidopsis thaliana* (TaxID `3702`) proteins — 1 canonical high-confidence bacterial-origin HGT (`Ath_HGT_01`), 2 native flanking genes (`Ath_flank_up1`, `Ath_flank_dn1`), and 1 native core negative control (`Ath_CORE_01`).
- `data/Ath_demo.fna` & `data/Ath_demo.gff3`: Corresponding genomic scaffold and GFF3 annotation for flanking-gene and intron/GC context verification.
- `mini_thin_db/`: Self-contained micro-sampled reference database (pre-indexed for MMseqs2/DIAMOND, OMAmer/HOGs, taxonomy, and dating).

## Quick Start (Online or Offline)
```bash
# 1. Link bioinformatics tools & compile native nestedin13c (works offline once Conda env is active)
bash scripts/install_deps.sh

# 2. Run and assert all 4 modes (singleseq, multiseqs, singlegenome, multigenomes)
bash demo/run_demo.sh
```

Expected result across all four modes: `Ath_HGT_01` is called as a high-confidence `asReceptor` HGT from `Bacteria.Bacillota` (`AI > 50`, `hU > 100`, `CHE = 100`, `CHS = 100`), with **0 false positives** on the native flanking and core control genes.
