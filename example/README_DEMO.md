# Verify HGTstart in four input modes

Run these commands from the release root after activating the environment described in the [installation guide](../README.md). The example data are for software verification. For a full analysis, use a separately versioned [reference database](https://www.hgtstart.cn/ftp/02_Reference_Database_thin/).

## Included Demo Assets
- `data/Ath_demo.faa`: 4 *Arabidopsis thaliana* (TaxID `3702`) proteins — 1 canonical high-confidence bacterial-origin HGT (`Ath_HGT_01`), 2 native flanking genes (`Ath_flank_up1`, `Ath_flank_dn1`), and 1 native core negative control (`Ath_CORE_01`).
- `data/Ath_demo.fna` & `data/Ath_demo.gff3`: Corresponding genomic scaffold and GFF3 annotation for flanking-gene and intron/GC context verification.
- `mini_thin_db/`: Small test database. The full OMAmer database and BUSCO lineages are omitted.

## Quick Start (Online or Offline)
```bash
# 1. Link bioinformatics tools & compile native nestedin13c (works offline once Conda env is active)
bash scripts/install_deps.sh

# 2. Run and assert all 4 modes (singleseq, multiseqs, singlegenome, multigenomes)
bash example/run_example.sh
```

The four modes produce five HTML reports with five SVG plots each. In the two-genome example, the second genome contributes the additional call `Ath2_HGT_01`. In each mode, `Ath_HGT_01` is called as a high-confidence `asReceptor` HGT from `Bacteria.Bacillota` (`AI > 50`, `hU > 100`, `CHE = 100`, `CHS = 100`), with **0 false positives** on the native flanking and core control genes.
