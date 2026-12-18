# HGTstart

**Phylogeny-Coupled, Contamination-Aware Horizontal Gene Transfer Detection Across the Tree of Life**

[![Version](https://img.shields.io/badge/version-v1.0.3-blue.svg)](#)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![Software DOI (all versions)](https://zenodo.org/badge/DOI/10.5281/zenodo.25031156.svg)](https://doi.org/10.5281/zenodo.25031156)
[![Web Portal](https://img.shields.io/badge/Web%20%26%20Reviewer%20Sandbox-hgtstart.cn-teal.svg)](https://hgtstart.cn)

HGTstart is an end-to-end, reproducible command-line pipeline and web resource for genome-scale horizontal gene transfer (HGT) detection, direction inference, evolutionary dating, and multi-omics characterization. HGTstart integrates hierarchical orthologous group (HOG) and gene-family clustering, two-round taxonomy-balanced homology sampling, maximum-likelihood gene-tree reconstruction, phylogeny-coupled directional metrics (`AI`, `hU`, `hBL`, `CHE`, `CHS`, `CHBL`), native MAD/outgroup-rooted direction inference, physical flanking-locus decontamination, post-hoc AU topology testing, and `treePL` molecular-clock dating in a single unified interface.

Try the [web example](https://www.hgtstart.cn/predict/) or run the four local examples below.

---

## Query tips in v1.0.3

Interactive gene trees match the full query label. If several tips have the same label, the viewer marks the first match in the displayed Newick file and retains every copy. If there is no exact match, the viewer displays a notice and leaves all tips unmarked as queries. Switching roots repeats this check. These display choices do not change the analysis or the saved tree.

## Resource management

Plan resources before launching an array, inspect progress locally, and optionally reuse idle worker slots. Existing command lines retain their explicit thread and job settings. Use a new work directory for a new version. Keep the same executable and manifest throughout an active run, including resumes. The checkpoint directory remains named `.hgtstart6` for compatibility. The scheduling options do not change the scientific thresholds. Performance depends on the input and filesystem.

## Worker planning and progress

Run `./hgtstart --plan-resources --cpus 16 --jobs 16 --tree iqtree` to compare layouts before starting a run. Optional `--memory-gib 32 --job-gib 5` bounds concurrency using available RAM and a measured peak per job. Allow additional memory for shared data. Use CPUs per array task. The advisor respects visible CPU limits. It proposes layouts without changing explicit parameters, reserving memory or submitting tasks. The default layout uses up to four threads per parallel job for IQ-TREE and two otherwise, adjusted to the worker budget. These are starting points, not fitted optima.

Step 0 writes `case_commands/step1.resources.tsv` alongside `step1.predictions.tsv`. Suggestions use median per-case sequence counts as a proxy for available parallelism. Set `--case-cpus` to the planned worker size. The history model uses `--case-history` with matched profiles. Without matching samples, relative costs remain available. Static cooperation uses `--balance-workers`. Launch the generated worker commands, including helper slots. Count completion by primary case receipts.

Use `./hgtstart --status --workdir PATH` or append `--json`. Progress is event driven. The unit count is an upper bound until the primary sees other workers' results. Progress on individual units is rate limited to one update per 30 seconds except for stage boundaries. A gap longer than five minutes is flagged for inspection. A case over 1.5 times its projection is marked separately. Neither flag proves failure.

## Optional controls for new runs

- `--tail-helpers 2` in Step 0 allows up to two extra helpers per eligible case. Default 0, maximum 8. An explicit Step 1 primary worker may lend its existing slot once after completing its case. The target must be an active, single-family MMseqs case with orthology units, matching thread/job layout, a fresh offer and an active primary lock. Each additional worker requires approximately 12 remaining units beyond the original team budget. At least 24 pending units are required. Assistance is disabled when the storage cap is below the worker count or a known Slurm end time is less than 600 seconds away. This is an admission check, not a walltime guarantee. Helpers may repeat preparation and scan work. Use on a shared filesystem with working flock support. No SSH, submission, resizing or termination of existing jobs is performed.
- `--lean-scratch` builds a byte-range index for MMseqs unit scan tables and materializes a table on claim. Temporary pool caches are discarded at shorter boundaries. Rebuilding caches may cost CPU. Committed units, prepared inputs, partial trees, restart receipts and evidence archives remain in place. The standard cache policy remains available by omitting the flag on a new run.
- Use `tools/case_history.py` for history export. Assisted cases are excluded. Scheduler wall time for workers lending their slots is excluded as well. Resume within the same build using the original manifest.

## Optional local resource advisor

The optional CPU advisor only runs on an explicit --plan-resources request. Example:

    ./hgtstart --plan-resources --cpus 16 --tree iqtree --advisor /path/to/thin_database --goal "Avoid high memory use"

The model file belongs at models/Qwen3-0.6B/Qwen3-0.6B-Q8_0.gguf under the thin root. An absolute path to the verified GGUF also works. Install llama-cli under vendor/{mac,linux}/llama. Tested with llama.cpp b6500 and the official Qwen3 Q8_0 model, SHA-256 9465e63a22add5354d9bb4b99e90117043c7124007664907259bd16d043bb031. No network calls or GPU layers are requested. Omit --advisor to avoid model access entirely. Missing weights, a checksum mismatch, an unsupported response or a runtime error leave the regular planner available. The intent classifier selects from prevalidated layouts and may suggest lean scratch. It has no authority to submit jobs, modify data or change scientific parameters. Avoid entering private data in --goal because command lines may be logged.

The [Qwen3-0.6B Q8_0 weights](https://huggingface.co/Qwen/Qwen3-0.6B-GGUF/blob/23749fefcc72300e3a2ad315e1317431b06b590a/Qwen3-0.6B-Q8_0.gguf) and [llama.cpp runtime](https://github.com/ggml-org/llama.cpp/releases/tag/b6500) are separate downloads. Use an appropriate binary for your operating system and keep its shared libraries alongside it. No GPU is required for the planner. Check its suggestions against the resource limits of your own job.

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

- **Operating Systems & Architectures:**
  - **Linux x86_64** requires a C11 compiler and make. Install optional tools separately for analyses that use them.
  - **macOS** uses the Intel `osx-64` environment. On Apple Silicon, install Rosetta 2 and the Apple Command Line Tools. The lockfile was tested on Apple Silicon using Rosetta 2. It is not a native `osx-arm64` environment.
- **Hardware:**
  - *Reviewer Demo / `singleseq` / `multiseqs`:* Standard 2–8 core desktop or laptop, 8–16 GB RAM.
  - *Whole-genome (`singlegenome`) / Multi-genome (`multigenomes`):* Multi-core workstation or HPC cluster (SLURM/LSF sharding supported via `--case N`, `--step0-part`, and `--step2-part`); 16–64 GB RAM depending on database tier.
- **Core Stack (`environment.yml` / `environment.mac-core.yml` / `environments/osx-64.explicit.txt`):**
  - Python (`3.11`, compatible with `3.10–3.12`) with `numpy`, `scipy`, `pandas`, `matplotlib-base`, `biopython`, `ete3=3.1.3`, `pytables`
  - Native C direction/nesting engine: `nestedin13c` (`blocks/nestedin13c_src/`, compiled automatically by `scripts/install_deps.sh`)
  - Required core bioinformatics tools (15 executables, with functional checks for MUSCLE, trimAl, CodonW and KaKs_Calculator): `mmseqs2`, `diamond`, `blast` (`blastp`, `blastn`, `makeblastdb`), `hmmer` (`hmmscan`, `hmmsearch`), `mafft`, `muscle=3.8.1551` *(locked to MUSCLE 3 `-in/-out` CLI; MUSCLE 5.x `-align` is rejected by `--check-runtime`)*, `trimal=1.5.1`, `fasttree`, `iqtree`, `omamer`, `codonw=1.4.4`, `kakscalculator2=2.0.1` (`KaKs_Calculator`)
- **Optional Linux Extensions (`environment.optional-linux.yml`, `linux-64` only):**
  - `treepl>=1.0` (required only when `-timeHGT` molecular-clock dating is enabled), `famsa>=2.2` (optional ultra-long `>3,000 aa` aligner; `-align auto` automatically falls back to `mafft` when `famsa` is absent), `busco>=5.5`, `revolutionhtl>=2.0`. *(Separated from `environment.yml` because `treepl` and `revolutionhtl` are unavailable in Bioconda's `osx-64` index.)*

---

## Installation (Git Clone + Conda / Micromamba)

Clone this release once, then choose the instructions for your platform. If you have already extracted the release archive, open its root directory instead.

```bash
git clone --branch v1.0.3 --depth 1 https://github.com/Fanxiao-hh/HGTstart.git
cd HGTstart
```

### A. Linux (`x86_64`)

```bash
# Create and activate the core environment
mamba env create -f environment.yml   # or: conda env create -f environment.yml
conda activate hgtstart

# Optional (Linux x86_64 only): add treePL (-timeHGT), FAMSA, BUSCO, RevolutionH-tl
# mamba env update -n hgtstart -f environment.optional-linux.yml

# Compile native nestedin13c, register shims, and run functional smoke checks
bash scripts/install_deps.sh

# Verify runtime readiness (exits 0 only when status == "ready")
./hgtstart --version
./hgtstart --check-runtime
```

### B. macOS (Intel `x86_64` or Apple Silicon `arm64` + Rosetta 2)

```bash
# Prerequisite on Apple Silicon: Rosetta 2 + Xcode Command Line Tools
# Install Rosetta 2 if macOS prompts for it.
# xcode-select --install

# Option 1 (Recommended — deterministic 217-package osx-64 lockfile, no solver delay):
micromamba create --platform osx-64 -n hgtstart -f environments/osx-64.explicit.txt -y
micromamba activate hgtstart
# (Or with Conda: CONDA_SUBDIR=osx-64 conda create -n hgtstart --file environments/osx-64.explicit.txt -y)

# Option 2 (Spec-based osx-64 solve):
# micromamba create --platform osx-64 -n hgtstart -f environment.mac-core.yml -y

# Compile native nestedin13c, register vendor/mac/ shims, and verify functional smoke checks
bash scripts/install_deps.sh
./hgtstart --version
./hgtstart --check-runtime
```

Expected output reports `HGTstart v1.0.3` and `"status": "ready"` (`"missing_required": []`) in `--check-runtime`. If any required tool is missing or fails its functional CLI check (e.g., `MUSCLE 5.x` lacking `-in`), `--check-runtime` returns `"status": "partial"` and `scripts/install_deps.sh` terminates with non-zero exit status (`1`).

The first launch on macOS may take several minutes. The bundled examples require no additional database downloads.

---

## Verify the four example modes

HGTstart ships with a self-contained `example/` (`demo/`) dataset (`example/data/Ath_demo.{faa,fna,gff3}` + miniature database `example/mini_thin_db/`, `< 2 MB`) that verifies all four execution modes (`singleseq`, `multiseqs`, `singlegenome`, `multigenomes`) and full interactive SVG report generation end-to-end:

```bash
# Verify all four modes and the generated reports
bash example/run_example.sh     # or bash demo/run_demo.sh
```

Expected verified output across all 4 modes:
```text
[PASS] singleseq    | calls=['Ath_HGT_01'] (asReceptor) | Donor=Bacteria.Bacillota.Lactobacillales | AI(CHE)=105.62(100.0) | hU(CHS)=294.0(100.0) | reports=1 | svgs=5 | FP=0
[PASS] multiseqs    | calls=['Ath_HGT_01'] (asReceptor) | Donor=Bacteria.Bacillota.Lactobacillales | AI(CHE)=105.62(100.0) | hU(CHS)=294.0(100.0) | reports=1 | svgs=5 | FP=0
[PASS] singlegenome | calls=['Ath_HGT_01'] (asReceptor) | Donor=Bacteria.Bacillota.Lactobacillales | AI(CHE)=105.62(100.0) | hU(CHS)=294.0(100.0) | reports=1 | svgs=5 | FP=0
[PASS] multigenomes | calls=['Ath2_HGT_01', 'Ath_HGT_01'] (asReceptor) | Donor=Bacteria.Bacillota.Lactobacillales | AI(CHE)=105.62(100.0) | hU(CHS)=294.0(100.0) | reports=2 | svgs=10 | FP=0
[ALL 4 MODES PASSED] singleseq, multiseqs, singlegenome, multigenomes verified! (HTML reports=5, report SVGs=25)
```

The example writes to `example/demo_out/`. Repeated runs create a new directory with a unique suffix. To choose another destination, set `HGTSTART_DEMO_OUT` to a new path. Each run prints the output location.

> **Need full parameter details, database tier guides, or HPC sharding instructions?** Please refer to the **[User Manual (Markdown)](docs/USER_MANUAL.md)** or **[Archived v1.0.0 manual (PDF)](docs/HGTstart_User_Manual_v1.0.0_Monograph.pdf)**.

---

## Reference Database Setup (`thin` / `middle` / `fat`)

For full genome-scale analyses, HGTstart decouples the software from the reference database (`-db /path/to/db`). Pre-built databases integrate curated NCBI RefSeq and GTDB R232 taxonomy/clusters in three redundancy-reduced tiers:

| Tier | Clustering Level & Identity | Retained Proteins | Recommended Use Case |
|---|---|---|---|
| **`thin`** | Phylum-level, 70% identity | See the README for the selected snapshot | Initial screening |
| **`middle`** | Class-level grouping, `80%` identity (`mmseqs linclust`) | `94.14M` (`94,135,707`) | Balanced sensitivity & runtime for clade-level genome scans |
| **`fat`** | Genus-level grouping, `90%` identity (`mmseqs linclust`) | `136.38M` (`136,382,592`) | Maximum taxonomic resolution for fine-grained donor assignment & confirmation |

The [public thin database directory](https://www.hgtstart.cn/ftp/02_Reference_Database_thin/) contains a README and the database files. Point `-db` to the local directory containing `subdb/`, `idx/` and `routinedatabase/`. Record the database snapshot separately from the software version. Check the [download page](https://www.hgtstart.cn/download/) for available distributions.

For an archive supplied with an HTTPS address and SHA-256 digest, use the following command. The destination must be new. The helper requires both values and does not select a mirror automatically.

```bash
bash scripts/download_db.sh --tier thin --dest ./reference \
  --url "$ARCHIVE_URL" --sha256 "$ARCHIVE_SHA256"
```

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
   - The examples test the software using a small fixture. They do not measure performance on a complete reference database. The fixture lacks the full OMAmer database and BUSCO lineages.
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

Cite the software version you ran. The [v1.0.3 release](https://github.com/Fanxiao-hh/HGTstart/releases/tag/v1.0.3) identifies the tagged source. The [Zenodo software record](https://doi.org/10.5281/zenodo.25031156) links all archived versions. Use the DOI of the exact archived version you ran. The [v1.0.1 maintenance release](https://doi.org/10.5281/zenodo.25170501) remains available for earlier installations. The [initial v1.0.0 archive](https://doi.org/10.5281/zenodo.25031157) contains an earlier source snapshot.

The [reference database](https://www.hgtstart.cn/ftp/02_Reference_Database_thin/) is distributed separately. Include the database version or download date when reporting results.

## License

HGTstart is released under the **GNU General Public License v3.0 (GPL-3.0)** — see [LICENSE](LICENSE) in the repository root. Third-party tools installed via `environment.yml` retain their respective upstream open-source licenses.
