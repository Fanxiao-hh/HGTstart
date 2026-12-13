# HGTstart

**Phylogeny-Coupled, Contamination-Aware Horizontal Gene Transfer Detection Across the Tree of Life**

[![Version](https://img.shields.io/badge/version-v1.0.0-blue.svg)](#)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25031157.svg)](https://doi.org/10.5281/zenodo.25031157)
[![Data DOI](https://img.shields.io/badge/Data%20DOI-10.5281%2Fzenodo.YYYYYYY-orange.svg)](#citation--data-availability)
[![Web Portal](https://img.shields.io/badge/Web%20%26%20Reviewer%20Sandbox-hgtstart.cn-teal.svg)](https://hgtstart.cn)

HGTstart is an end-to-end, reproducible command-line pipeline and web resource for genome-scale horizontal gene transfer (HGT) detection, direction inference, evolutionary dating, and multi-omics characterization. HGTstart integrates hierarchical orthologous group (HOG) and gene-family clustering, two-round taxonomy-balanced homology sampling, maximum-likelihood gene-tree reconstruction, phylogeny-coupled directional metrics (`AI`, `hU`, `hBL`, `CHE`, `CHS`, `CHBL`), native MAD/outgroup-rooted direction inference, physical flanking-locus decontamination, post-hoc AU topology testing, and `treePL` molecular-clock dating in a single unified interface.

> **Reviewer Sandbox (No Registration Required):** Test HGTstart interactively in your browser at **[https://hgtstart.cn](https://hgtstart.cn)** using the **Reviewer Sandbox** tab (pre-loaded demo datasets + live parameter inspection).

---

## Architecture & Four Execution Modes

HGTstart operates as a unified 3-stage pipeline (`-step 0` → `-step 1` → `-step 2`, or `-step all`) behind one entry point (`hgtstart -mode <mode>`):

```text
  Input Proteomes (-fl), Taxids (-id), Genomes (-gnm), GFF/GTF (-gff3/-gtf/-gff)
                                      │
          ┌───────────────────────────┴───────────────────────────┐
          ▼                                                       ▼
  [-step 0: Prepare & Annotate]                          [-step 1: Family Pools & Trees]
  • Input normalization & >=40 aa QC                      • Representative selection (HOG + BMG/MMseqs2)
  • OMAmer HOG assignment + BUSCO CORE                    • Pfam/vOG domain scan & shared pool (scandb)
  • Cross-species family grouping (-clust)                • Taxonomy-balanced homolog picking (-tt/-py/-cs/-sf)
  • Optional Swiss-Prot/contig flank screen               • Alignment (FAMSA/MAFFT/MUSCLE) & ML tree (FastTree/IQ-TREE)
                                      │                           │
                                      └─────────────┬─────────────┘
                                                    ▼
                                      [-step 2: Infer, Filter, Date & Report]
                                      • Native C inference (nestedin13c): MAD/outgroup rooting,
                                        3-set (skip/outgroup/ingroup) AI/hU/hBL/CHE/CHS/CHBL, direction
                                      • Calibrated presets (-preset M1..M4) & Dual-Scope Cohort-LCA M3
                                      • Multi-layer flanking & scaffold decontamination (-flank-n, -txr)
                                      • WGD/paralog event deduplication (taxid + donor + HOG)
                                      • Optional --au-test (IQ-TREE AU) & -timeHGT (treePL dating)
                                      • Downstream codonUsage, compare, intron & HGT_report.html
```

### Choosing the Right Execution Mode

| Mode | Scope | `-target` | Cross-Species Clustering | Primary Use Case |
|---|---|---|---|---|
| `singleseq` | 1 protein (`-fl` + optional `-target`) | Single ID (default: 1st record) | `none` | Rapid single-gene validation, candidate tree inspection, or targeted follow-up |
| `multiseqs` | Selected gene list across 1 or $N$ species | Comma-separated IDs or ID file | `hog+revolutionhtl` (default) | Focused gene-family or pathway screens (e.g., 10–1,000 target loci across species) |
| `singlegenome` | Complete proteome of 1 species | Not allowed (tests all genes) | `hog+revolutionhtl` (default) | Whole-genome HGT cataloguing and HGT-vs-CORE structural comparison for one organism |
| `multigenomes` | Complete proteomes of $N$ species | Not allowed (tests all genes) | `hog+revolutionhtl` (default) | Clade-wide or Tree-of-Life comparative genomics (shared cross-species HOGs, per-species `<stem>_dir` deliverables) |

---

## System Requirements & Dependencies

- **Operating Systems:** Linux (`x86_64`) and macOS (`arm64` / `x86_64`).
- **Hardware:**
  - *Reviewer Demo / `singleseq` / `multiseqs`:* Standard 2–8 core desktop or laptop, 8–16 GB RAM.
  - *Whole-genome (`singlegenome`) / Multi-genome (`multigenomes`):* Multi-core workstation or HPC cluster (SLURM/LSF sharding supported via `--case N`, `--step0-part`, and `--step2-part`); 16–64 GB RAM depending on database tier.
- **Core Stack (`environment.yml`):**
  - Python (`>=3.10`, tested `3.10–3.12`) with `numpy`, `scipy`, `pandas`, `matplotlib`, `biopython`, `ete3`, `pytables`
  - Native C direction/nesting engine: `nestedin13c` (`blocks/nestedin13c_src/`, compiled automatically by `scripts/install_deps.sh`)
  - Bioinformatics tools: `mmseqs2`, `diamond`, `blast+`, `hmmer`, `mafft`, `muscle`, `famsa`, `trimal`, `FastTree`, `iqtree`, `omamer`, `busco`, `revolutionhtl`, `treePL`, `codonw`, `KaKs_Calculator`

---

## Installation (Git Clone + Conda / Mamba)

```bash
# 1. Clone the repository
git clone https://github.com/Fanxiao-hh/HGTstart.git
cd HGTstart

# 2. Create and activate the Conda/Mamba environment
mamba env create -f environment.yml   # or: conda env create -f environment.yml
conda activate hgtstart

# 3. Compile native nestedin13c and register environment tools
bash scripts/install_deps.sh

# 4. Verify runtime readiness
./hgtstart --version
./hgtstart --check-runtime
```

Expected output reports `HGTstart v1.0.0` and `"status": "ready"` in `--check-runtime`.

> **Typical installation time:** ~5–10 minutes for Conda/Mamba environment creation from `environment.yml`, and `< 5 seconds` for `scripts/install_deps.sh`. Precompiled standalone release tarballs (with bundled `vendor/`) can also be verified directly via `./hgtstart --check-runtime`.

---

## Quick Test with Built-in `example/` (< 1 minute)

HGTstart ships with a self-contained `example/` dataset (`example/data/Ath_demo.{faa,fna,gff3}` + miniature database `example/mini_thin_db/`, `< 2 MB`) so you can verify your installation end-to-end before downloading full reference databases:

```bash
# Option A: One-command automated example test (Step 0 -> Step 1 -> Step 2 + assertions)
bash example/run_example.sh

# Option B: Run the example directly with ./hgtstart
./hgtstart -mode singlegenome \
  -db example/mini_thin_db \
  -fl example/data/Ath_demo.faa -id 3702 \
  -gnm example/data/Ath_demo.fna -gff3 example/data/Ath_demo.gff3 \
  -sst mmseqs -tbt FastTree -cut 70 -flank-n 1 \
  -preset M3 -minHBL 1 -minCH 80 -th 2 -workdir example/example_out
```

Expected verified output (in ~30–60 seconds on 2 cores):
```text
[PASS] Verified HGT call: Ath_HGT_01 | Role=asReceptor | Donor=Bacteria.Bacillota.Lactobacillales | AI(CHE)=105.62(100.0) | hU(CHS)=294.0(100.0) | hBL(CHBL)=73.2(100.0) | Negative controls FP=0
```

Outputs are written to `example/example_out/results/` (`HGT_final_info.txt`, `HGTids.txt`, interactive `HGT_report.html`, and `reportdir/` vector plots). *(The identical verification script is also available at `bash demo/run_demo.sh`.)*

> **Need full parameter details, database tier guides, or HPC sharding instructions?** Please refer to the **[User Manual (Markdown)](docs/USER_MANUAL.md)** or **[User Manual Monograph (PDF)](docs/HGTstart_User_Manual_v1.0.0_Monograph.pdf)**.

---

## Reference Database Setup (`thin` / `middle` / `fat`)

For full genome-scale analyses, HGTstart decouples the software from the reference database (`-db /path/to/db`). Pre-built databases integrate curated NCBI RefSeq and GTDB R232 taxonomy/clusters in three redundancy-reduced tiers:

| Tier | Clustering Level & Identity | Retained Proteins | Recommended Use Case |
|---|---|---|---|
| **`thin`** | Phylum-level (`124` taxonomic buckets), `70%` identity (`mmseqs linclust`) | `69.59M` (`69,588,659`) | Fast screening, CI/Reviewer Demo, resource-limited workstations |
| **`middle`** | Class-level grouping, `80%` identity (`mmseqs linclust`) | `94.14M` (`94,135,707`) | Balanced sensitivity & runtime for clade-level genome scans |
| **`fat`** | Genus-level grouping, `90%` identity (`mmseqs linclust`) | `136.38M` (`136,382,592`) | Maximum taxonomic resolution for fine-grained donor assignment & confirmation |

Download and verify any tier with SHA-256 checking using `scripts/download_db.sh`:

```bash
bash scripts/download_db.sh --tier thin --dest /path/to/databases/
```

Supported mirrors (`--mirror auto|hgtstart|zenodo|sciencedb`):
- HGTstart Portal: `https://hgtstart.cn/databases/`
- Zenodo Archive: `https://zenodo.org/records/YYYYYYY` *(DOI placeholder — update upon release)*
- ScienceDB: `https://www.scidb.cn/` *(DOI placeholder — update upon release)*

Every valid `-db` directory contains:
```text
<db>/
├── subdb/            # Taxon-bucketed protein archives (sub_*.pep / .offset or dual layout)
├── exclude/subdb/    # 124-bucket excluded sequence reservoirs (subdb_list.txt)
├── idx/              # Global Pfam/HOG indexes (pfidx.gz, hogidx.gz, pfam_ga.tsv)
└── routinedatabase/  # NCBI taxdump (auto-patched), oma/omamerdb.h5, pfam/Pfam.hmm,
                      # uniprot/ (Swiss-Prot), TimeLine.txt, gtdb_phylum_map.tsv
```

---

## Calibrated Stringency Presets (`-preset M1|M2|M3|M4`)

All 4 callers (`singleseq`, `multiseqs`, `singlegenome`, `multigenomes`) and standalone `blocks/inferHGT` support first-class calibrated presets via `-preset M1|M2|M3|M4` (any explicitly supplied `-minAI`, `-minHU`, `-minHBL`, `-minCH`, or `-dual-scope` flag overrides the preset default):

| Preset | Default Thresholds | Dual-Scope (`-dual-scope`) | Recommended Domain / Use Case |
|---|---|---|---|
| **`M1`** (`M1_hbl1_clean`) | `minAI=0`, `minHU=0`, `minHBL=1`, `minCH=0` | `auto` | **Patristic branch-length discovery**: optimal for **Fungi** (`0/18,796` CORE FP, `+42.3%` recall over `M4`) and ancient Paleozoic/Neoproterozoic transfers (`> 500 Mya`) where `AI` has decayed |
| **`M2`** (`M2_hu20_ch50`) | `minAI=0`, `minHU=20`, `minHBL=0`, `minCH=50` | `auto` | **Consensus bitscore gated**: sensitive discovery for **Holozoa** (`Metazoa` + unicellular holozoans) and **CRASH / protists** with large multi-domain proteins (`E = 0` saturation-immune; `-align auto` switches from `MUSCLE` to `MAFFT`/`FAMSA` above `3,000 aa`) |
| **`M3`** (`M3_ai10_hu25`) | `minAI=10`, `minHU=25`, `minHBL=0`, `minCH=0` | `auto` (Cohort-LCA enabled on multi-species cohorts) | **Recommended cross-kingdom Pareto default**: **Archaeplastida**, **Holozoa**, **CRASH**, and **Prokaryotes** (`Archaea` & `Bacteria`); automatically adds a Cohort-LCA Scope-2 pass on multi-species cohorts (`N >= 2` within one major kingdom/domain) to recover ancient pan-clade HGTs while strictly excluding Step-0 `CORE` genes |
| **`M4`** (`M4_wave_strict`) | `minAI=45`, `minHU=70`, `minHBL=1`, `minCH=80` | `off` | **Ultra-conservative recent-transfer gate**: highest-precision candidate prioritization for recent Cenozoic/Mesozoic transfers, wet-lab validation, or draft assemblies lacking synteny |

---

## Full Usage Examples (All 4 Execution Modes)

```bash
# 1. Single-protein rapid screening
./hgtstart -mode singleseq -db /path/to/hgtstart_db_thin \
  -fl proteome.faa -id 3702 -target MY_GENE_01 \
  -gnm genome.fna -gff3 genes.gff3 -preset M3 -cut 70 -flank-n 1 -th 4 -workdir out_singleseq

# 2. Targeted multi-gene / multi-species screen
./hgtstart -mode multiseqs -db /path/to/hgtstart_db_thin \
  -fl spA.faa,spB.faa -id 3702,3055 -target targets.txt \
  -gnm spA.fna,spB.fna -gff3 spA.gff3,spB.gff3 -preset M3 -cut 70 -flank-n 1 -th 4 -workdir out_multiseqs

# 3. Complete single-genome HGT scan with calibrated M3 preset, AU test, and dating
#    (tip: add `-prefilter on` to bypass pure Step-0 CORE queries & prune non-candidate vertical trees upfront)
./hgtstart -mode singlegenome -db /path/to/hgtstart_db_thin \
  -fl proteome.faa -id 3702 -gnm genome.fna -gff3 genes.gff3 \
  -preset M3 -cut 70 -flank-n 1 -timeHGT --au-test -th 8 -workdir out_singlegenome

# 4. Multi-genome comparative scan (Dual-Scope Cohort-LCA M3 enabled automatically under -preset M3)
./hgtstart -mode multigenomes -db /path/to/hgtstart_db_thin \
  -fl spA.faa,spB.faa -id 3702,3055 -gnm spA.fna,spB.fna -gff3 spA.gff3,spB.gff3 \
  -preset M3 -cut 70 -flank-n 1 -th 8 -workdir out_multigenomes
```

---

## Practical Field Tips & Recommended Workflows

1. **Two-Stage Fast-Screen → High-Precision `IQ-TREE` Refinement (Recommended for Large Eukaryotic Genomes):**
   When scanning a large proteome (`20,000–50,000+` proteins), building full `IQ-TREE` UFBoot phylogenies for every vertical background gene is unnecessary. Instead, run a **rapid whole-genome `FastTree` prefilter pass** first, then refine only the candidate HGT gene list with **`-mode multiseqs` + `-tbt iqtree`** (plus optional `--au-test` and `-timeHGT`):
   ```bash
   # Stage 1: Fast whole-genome prefiltered screen with FastTree (minutes on 16–32 cores)
   ./hgtstart -mode singlegenome -db /path/to/hgtstart_db_thin \
     -fl proteome.faa -id 3702 -gnm genome.fna -gff3 genes.gff3 \
     -prefilter on -tbt FastTree -preset M1 -cut 50 -flank-n 1 \
     -th 16 -workdir sp_stage1_fasttree

   # Stage 2: High-precision IQ-TREE ML + AU test + treePL dating on candidate HGT IDs only
   ./hgtstart -mode multiseqs -db /path/to/hgtstart_db_thin \
     -fl proteome.faa -id 3702 -target sp_stage1_fasttree/results/HGTids.txt \
     -gnm genome.fna -gff3 genes.gff3 \
     -tbt iqtree -preset M3 -cut 70 -flank-n 1 --au-test -timeHGT \
     -th 16 -workdir sp_stage2_iqtree
   ```
   *(Tip: Using a permissive gate such as `-preset M1` in Stage 1 ensures zero borderline candidates are dropped before `IQ-TREE` topology and support evaluation in Stage 2.)*

2. **Multi-Node HPC Cluster Sharding (`--case N` + `--case-id 1..N`):**
   Scale `singlegenome`, `multiseqs`, or `multigenomes` across hundreds or thousands of cluster cores via three deterministic SLURM/LSF array checkpoints:
   ```bash
   # Checkpoint 0: Prepare OMAmer HOGs, BUSCO CORE, and partition families into 128 cases
   ./hgtstart -mode singlegenome ... -step 0 --case 128 -th 32 -workdir sp_hpc

   # Checkpoint 1: Submit 128 parallel array tasks (e.g. SLURM --array=1-128, 8 cores each = 1,024 cores)
   ./hgtstart -mode singlegenome ... -step 1 --case 128 --case-id ${SLURM_ARRAY_TASK_ID} -th 4 -pj 2 -sss -workdir sp_hpc

   # Checkpoint 2: Global direction inference, flanking decontamination, dating, and cleanup
   ./hgtstart -mode singlegenome ... -step 2 --case 128 -th 32 --finalize -workdir sp_hpc
   ```
   Add `-sss` (reclaim intermediate alignment scratch after each family completes) and `--node-scratch` (stage ephemeral pools in node-local `/tmp` or `$TMPDIR`) on shared Lustre/GPFS filesystems.

3. **Instant Threshold & Preset Sweeps Without Rebuilding Gene Trees:**
   Once Step 1 trees are built, re-evaluating alternative presets (`-preset M1|M2|M3|M4`) or flanking requirements (`-flank-n 1|2|3`) requires **no homology search or tree reconstruction**—re-run `-step 2 -force` (or `blocks/inferHGT --annotate-only`) to generate updated callsets in seconds.

4. **Demo vs. Production Databases & Web Portal Scope:**
   - The bundled `demo/` (`example/`) micro-database (`mini_thin_db`, `< 2 MB`) verifies all four execution modes (`singleseq`, `multiseqs`, `singlegenome`, `multigenomes`) online or offline in `< 1 minute`. **For real biological discoveries, always use the full `thin` (`69.59M`), `middle` (`94.14M`), or `fat` (`136.38M`) reference database** from `https://www.hgtstart.cn/download/`.
   - The web portal (**[https://www.hgtstart.cn](https://www.hgtstart.cn)**) provides interactive **Search**, **Browse**, and **Predict (`singleseq` mode only)** services with one-click demo testing; use the command-line `hgtstart` package for `multiseqs`, `singlegenome`, and `multigenomes` workloads.

### Running the Test Suite

```bash
python3 -m unittest discover -s tests -p "test_*.py"
```

---

## Documentation & Quick Reference

- Full parameter syntax: `./hgtstart --help`
- Detailed algorithmic & operational documentation: see **[User Manual](docs/USER_MANUAL.md)** (covers `thin/middle/fat` decontamination, 3-set `skip/outgroup/ingroup` metrics, `M1–M4` presets, HOG/BMG ortholog-paralog resolution & WGD deduplication, `HGTdirection` + outgroup rooting, `timeHGT` dating, `-txr` flanking context, and full column dictionaries).

---

## Citation & Data Availability

- **Manuscript:** *HGTstart: phylogeny-coupled, contamination-aware detection of horizontal gene transfer across the tree of life* (submitted to *Nature Methods*, 2026).
- **Source Code Repository:** `https://github.com/Fanxiao-hh/HGTstart`
- **Source Code Archive (Zenodo):** [https://doi.org/10.5281/zenodo.25031157](https://doi.org/10.5281/zenodo.25031157) (`v1.0.0`)
- **Reference Databases & Benchmark Datasets (Zenodo):** `https://doi.org/10.5281/zenodo.YYYYYYY` *(placeholder — mint upon submission)*
- **Web Portal & Reviewer Sandbox:** [https://hgtstart.cn](https://hgtstart.cn)

## License

HGTstart is released under the **GNU General Public License v3.0 (GPL-3.0)** — see [LICENSE](LICENSE) in the repository root. Third-party tools installed via `environment.yml` retain their respective upstream open-source licenses.
