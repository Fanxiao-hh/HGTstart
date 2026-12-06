# HGTstart User Manual v4.0

**Horizontal Gene Transfer Detection, Direction Inference, Dating, and Multi-Omics Characterization Pipeline**  
**Codebase Version:** `v1.0.0` (HGTstart6 Architecture)  
**Author:** Xiao Fan (`fanxiao@ysfri.ac.cn`)  
**Web Portal & Reviewer Sandbox:** [https://hgtstart.cn](https://hgtstart.cn)

---

## Table of Contents

1. [Architecture Overview & Three-Stage Execution Model](#1-architecture-overview--three-stage-execution-model)
2. [Tiered Reference Databases (`thin` / `middle` / `fat`) & Multi-Layer Decontamination](#2-tiered-reference-databases-thin--middle--fat--multi-layer-decontamination)
3. [The Four Execution Modes & HPC Resource Tuning](#3-the-four-execution-modes--hpc-resource-tuning)
4. [Phylogeny-Coupled 3-Set Directional Metrics & Native Empty-Ingroup Baseline](#4-phylogeny-coupled-3-set-directional-metrics--native-empty-ingroup-baseline)
5. [Stringency Presets (`M1–M4`) & Domain-Specific Calibration](#5-stringency-presets-m1m4--domain-specific-calibration)
6. [Built-In Ortholog / Paralog Resolution: Distinguishing WGD & Gene-Family Expansion from HGT](#6-built-in-ortholog--paralog-resolution-distinguishing-wgd--gene-family-expansion-from-hgt)
7. [`HGTdirection`, Rooting Strategies, and Post-Hoc Topology Testing (`--au-test`)](#7-hgtdirection-rooting-strategies-and-post-hoc-topology-testing---au-test)
8. [`timeHGT`: Conditional Molecular-Clock Evolutionary Dating](#8-timehgt-conditional-molecular-clock-evolutionary-dating)
9. [Flanking Genomic Context (`-txr`, `-flank-n`), Functional Annotation, and Downstream Modules](#9-flanking-genomic-context--txr--flank-n-functional-annotation-and-downstream-modules)
10. [Complete Output File & Column-by-Column Dictionary](#10-complete-output-file--column-by-column-dictionary)
11. [Troubleshooting & FAQ](#11-troubleshooting--faq)

---

## 1. Architecture Overview & Three-Stage Execution Model

HGTstart v6.0 (`hgtstart6`) unifies single-gene, multi-gene, whole-genome, and multi-species Tree-of-Life HGT discovery into a deterministic, checkpointed **three-stage workflow** controlled via `--step` (`0`, `1`, `2`, or `all`):

| Stage | Flag | Core Operations | Sharding Support |
|---|---|---|---|
| **Step 0** (Prepare & Annotate) | `--step 0` | Input normalization (`fixformat.py`), ≥40 aa protein QC (`protein_quality.py`), global `Query_sequences_id.txt` registration, OMAmer HOG annotation, BUSCO single-copy core gene detection (`COREids.txt`), optional Swiss-Prot flanking pre-screen, and cross-species family partitioning into `--case N` worker scripts (`case_commands/step1.commands.sh`, `step2.commands.sh`). | `--step0-part plan\|inputs\|K\|merge` (per-assembly parallel in multi modes) |
| **Step 1** (Family Pools & Gene Trees) | `--step 1` | Three-tier representative selection (HOG → BMG ortholog/paralog unit → MMseqs2 90%/95% cluster); batch `hmmscan` against `Pfam.hmm` (+ `viruses.hmm` fallback for unannotated families); round-1 MAIN/EX/vOG pool extraction; round-2 unified `scandb` homology search; taxonomy-balanced sampling (`-tt/-py/-cs/-sf`); MSA (`FAMSA`/`MAFFT`/`MUSCLE`) + trimming; ML tree reconstruction (`FastTree`/`IQ-TREE`). | `--case N --case-id K` (family-aligned shards; `--node-scratch` & `--max-active-cases` supported) |
| **Step 2** (Infer, Filter, Date & Deliver) | `--step 2` | Merge per-case evidence; native C inference (`nestedin13c`: rooting, 3-set metrics, directional nesting); post-hoc `--au-test` (optional); multi-layer flanking & scaffold decontamination (`-flank-n`, `-txr`); WGD/paralog event deduplication (`HGT_events.txt`); `-timeHGT` (`treePL`) dating; downstream `codonUsage`, `compare`, `intron`; interactive `HGT_report.html` and clean per-species `<stem>_dir` collation. | `--step2-part prepare\|1..N\|flank:1..M\|annotate\|species:1..M\|finalize\|merge` |
| **All-in-One** | `--step all` | Executes Step 0 → Step 1 → Step 2 sequentially on a single workstation (default). | Not for `--case` sharding |

All user invocations enter strictly through the top-level `hgtstart` binary, which isolates the bundled runtime (`vendor/`), validates/patches the local NCBI taxonomy dump for Archaeplastida and Chromalveolate supergroup resolution (`patch_taxdump.py`), and dispatches to the requested `-mode`.

---

## 2. Tiered Reference Databases (`thin` / `middle` / `fat`) & Multi-Layer Decontamination

### 2.1 Reference Database Tiers (`RefSeq` + `GTDB R232`)

HGTstart's reference database (`-db`) integrates curated eukaryotic and prokaryotic proteomes anchored to **NCBI Taxonomy** (with Archaeplastida/Chromalveolate patches) and **GTDB R232** prokaryotic species clusters (`gtdb_phylum_map.tsv`, optional `--gtdb-tip-taxa`). Databases are pre-built by `hgtstartdb` in three redundancy-reduced tiers via `mmseqs linclust`:

| Tier | Clustering Scope | Sequence Identity Cutoff | Structure & Use Case |
|---|---|---|---|
| **`thin`** | Phylum-level buckets (`subdb/`) | `70%` | Compact footprint; high-throughput Tree-of-Life scans, benchmarking, and desktop/demo runs. Achieves ~85.0% query proteome coverage across 82 phylum bins (25.7M proteins tested). |
| **`middle`** | Class-level grouping inside phylum buckets | `80%` | Intermediate resolution balancing runtime and within-phylum diversity. |
| **`fat`** | Genus-level grouping inside buckets | `90%` | Maximum taxonomic granularity for fine-grained donor resolution and confirmation of critical candidates. |

**Directory Layout of `-db`:**
```text
<db>/
├── seq/                  # Taxon-bucketed protein/CDS sequence archives
├── exclude/
│   ├── excluded.faa      # Excluded/orphan sequence reservoir
│   └── subdb/            # Phylum-bucketed EX search databases (replaces legacy single excluded.dmnd)
├── idx/                  # Pre-built Pfam and HOG sequence indexes (pfidx.gz, hogidx.gz)
└── routinedatabase/
    ├── taxdump/          # NCBI nodes.dmp, names.dmp, merged.dmp (auto-patched on launch)
    ├── oma/omamerdb.h5   # OMAmer hierarchical orthologous group database
    ├── pfam/Pfam.hmm     # Pfam-A HMM library (+ viruses.hmm for vOG fallback)
    ├── swissprot/        # Curated Swiss-Prot DIAMOND/mapping DB for functional & flank annotation
    ├── TimeLine.txt      # Taxonomic crown calibration table for timeHGT
    └── gtdb_phylum_map.tsv # GTDB R232 prokaryotic phylum/cluster mapping
```

### 2.2 Multi-Layer Decontamination Architecture

Genome assemblies—especially non-model eukaryotes and metagenome-derived MAGs—frequently harbor bacterial, fungal, or viral contaminants that mimic HGT if evaluated solely by sequence similarity. HGTstart enforces decontamination across **four independent layers**:

1. **Reference Database Curation (`hgtstartdb`):** Redundancy-collapsed `RefSeq + GTDB R232` buckets isolate low-quality/chimeric reference records and separate phylum-level `exclude/subdb` reservoirs from core `seq/` pools.
2. **Self-Clade Leak Guard (`inferHGT`):** Before consensus selection, any candidate whose best external hit (`MSMH_OUT`) resolves to the query's own clade (`_has_self_clade_msmh_out`) is immediately rejected and audited.
3. **Whole-Scaffold Chimera Rejection (`scaffold_foreign_best_hits` & `scaffold_hgt_gt_half`):** In genome modes (`singlegenome`, `multigenomes`, `multiseqs` with GFF/genome), any scaffold/contig where $\ge 50\%$ of physical protein-coding loci have foreign best hits (`scaffold_foreign_best_hits`) or $> 50\%$ of loci are HGT candidates (`scaffold_hgt_gt_half`) is flagged as probable exogenous contamination, rejecting all candidates on that contig.
4. **Physical Flanking-Gene Confirmation & Gap Breaking (`-flank-n`, `-txr`, `>=10 N`):** Every surviving HGT locus or contiguous HGT block must be physically flanked on **both** upstream and downstream sides by at least `-flank-n` independent protein-coding loci (counting distinct CDS/`protein_id` loci, never isoforms or non-coding RNAs) whose consensus top hits belong to the host lineage at taxonomic rank `-txr`. Assembly gaps of $\ge 10$ consecutive `N`/`n` bases cut physical contiguity (`contig_flanks.py` / `--prefilter-flanks`), preventing false linkage across scaffolded contigs.

---

## 3. The Four Execution Modes & HPC Resource Tuning

### 3.1 Mode Selection Guide

1. **`singleseq`** — Single target protein (`-fl` + optional `-target`; if omitted, uses the first FASTA entry). Defaults `-clust none`. Ideal for rapid follow-up (`< 2` minutes) on a specific gene of interest. Adding `-gnm` + `-gff3/-gtf/-gff` activates flanking-gene context checking for that locus.
2. **`multiseqs`** — Targeted gene set (`-target ID1,ID2` or file) across 1 or multiple species (comma-separated `-fl`, `-id`, `-gnm`, `-gff3/-gtf/-gff`, or list files). Clusters targets across species (`hog+revolutionhtl` default) so shared homologs share one search pool and tree-building budget.
3. **`singlegenome`** — Entire proteome of 1 species (`-target` forbidden). Runs BUSCO `CORE` profiling, builds HOG/BMG families, infers HGT genome-wide, and runs `codonUsage`, `compare`, `intron`, and `HGT_report.html`.
4. **`multigenomes`** — Entire proteomes of $N$ species (`-target` forbidden). Performs **joint cross-species clustering** over one shared `Query_sequences_id.txt` and unified HOG/BMG tree inference, then automatically distributes results into independent, self-contained `<species_stem>_dir/` deliverable folders.

### 3.2 Homolog Sampling & Search Tuning

- **Search Engine (`-sst`):** `mmseqs` (default for new runs; sensitivity `5.7` for flanking), `diamond`, `blastp`, or `auto` (DIAMOND if `.dmnd` exists, else BLASTP).
- **Taxonomy-Balanced Tree Sampling (`-tt`, `-py`, `-cs`, `-sf`):** Prevents over-represented model phyla/species from saturating gene trees:
  - `-tt <int>`: Total homolog cap per tree. Default `None` auto-computes $\max(250, 2 \times \text{num\_phylum\_buckets})$. Setting `-tt 0` selects zero external homologs.
  - `-py <int>`: Max homologs per phylum (default `100`).
  - `-cs <int>`: Max homologs per class (default `50`).
  - `-sf <int>`: Max homologs per species (default `10`). Species are sampled round-robin across buckets; the query sequence(s) are added on top of `-tt`.
- **Alignment & Tree Inference (`-align`, `-tbt`):** `-align auto` (selects FAMSA/MAFFT/MUSCLE by sequence count), `-tbt FastTree` (default, fast ML) or `iqtree` (higher accuracy; recommended for confirmation).

### 3.3 HPC Scaling & Storage Management

- **CPU Budgeting (`-th`, `-pj`):** Each case worker allocates up to `-th × -pj` cores (`-pj` = parallel HOG workers inside a case; `-th` = threads per worker). On 8-core nodes, `-th 1 -pj 8` maximizes throughput; `-th -1` auto-detects node cores in `singlegenome`/`multiseqs`/`multigenomes`.
- **Sharding (`--case N`, `--case-id K`):**
  1. Generate command scripts: `hgtstart ... --step 0 --case 500` writes `case_commands/step1.commands.sh` and `step2.commands.sh`.
  2. For large multi-species cohorts, split Step 0 per assembly via `--step0-part plan` → run `step0.inputs.sh`, parallel `step0.assemblies.sh`, and `step0.merge.sh`.
  3. Cap concurrent temporary disk usage via `--max-active-cases K` and offload ephemeral pools to local NVMe via `--node-scratch` (`HGTSTART_NODE_SCRATCH`, `SLURM_TMPDIR`, `LSB_JOB_TMPDIR`, `TMPDIR`).
  4. Distribute Step 2 via `--step2-part prepare|1..N|flank:1..M|annotate|species:1..M|finalize|merge`.
  5. Monitor progress anytime with `hgtstart --check-step 1 --workdir <dir>` and resume safely with `-resume`.
- **Storage Reclamation (`-sss`, `--finalize`):** `-sss` deletes processed alignment/search intermediates after completion while retaining all 9 clean deliverables; `--finalize` additionally removes `_run/` and `.round1_ex_batches` caches after collation.

---

## 4. Phylogeny-Coupled 3-Set Directional Metrics & Native Empty-Ingroup Baseline

Unlike naive BLAST-only Alien Index pipelines that ignore tree topology, `HGTstart` (`blocks/nestedin13c_src/hgt.c`) partitions the homologs **actually present on each candidate gene tree** into three mutually exclusive, phylogeny-coupled sets relative to the focal node:

1. **`skip` (Receptor Clade):** The query protein plus all tree leaves belonging to the candidate receptor clade (`acceptor` / `recipient` lineage). Sorted by minimum E-value in `MSMH_IN` / `skip` reporting.
2. **`outgroup` (Donor Clade):** All tree leaves belonging to the nested donor/partner clade (`outgroup` at the evaluated `NodeLevel`). The best-scoring sequence in this set is reported as `MSMH_OUT`.
3. **`ingroup` (Background Vertical Relatives):** All remaining tree leaves sharing the taxonomic rank of the receptor's ancestor (`ancestor_of_receptor`), **excluding** all `skip` leaves and the query itself (`hgtinfo_find_ingroup()`).

### Exact Metric Definitions

Let $E_{\text{in}}, S_{\text{in}}, B_{\text{in}}$ be the minimum E-value, maximum bit-score, and minimum patristic branch-length distance from the query within `ingroup`, and $E_{\text{out}}, S_{\text{out}}, B_{\text{out}}$ be the corresponding extrema within `outgroup`:

1. **Alien Index (`AI`):**
   $$\text{AI} = \log_{10}\!\left(E_{\text{in}} + 10^{-200}\right) - \log_{10}\!\left(E_{\text{out}} + 10^{-200}\right)$$
   *(Rounded to 2 decimal places. Positive $\text{AI}$ indicates stronger sequence similarity to the donor clade than to vertical ingroup relatives.)*

2. **HGT Score Support Index (`hU`):**
   $$\text{hU} = S_{\text{out}} - S_{\text{in}}$$
   *(Bit-score margin between best donor-clade hit and best vertical-ingroup hit. Length-independent and immune to database-size E-value scaling.)*

3. **Branch-Length Support Index (`hBL`):**
   $$\text{hBL} = 100 \times \frac{B_{\text{in}} - B_{\text{out}}}{B_{\text{in}} + B_{\text{out}} + 10^{-6}}$$
   *(Normalized patristic distance advantage on the ML tree; ranges in $(-100, +100]$. Positive values mean the query is evolutionarily closer in substitutions/site to the outgroup donor than to vertical ingroup homologs.)*

4. **Consensus Hit Support (`CHE`, `CHS`, `CHBL`):**
   For each metric, `calc_ch` computes the **percentage ($0\text{–}100\%$)** of observed `outgroup` homologs that strictly outperform the single best `ingroup` value:
   - $\text{CHE} = 100 \times \frac{|\{v \in \text{outgroup} : E_v < E_{\text{in}}\}|}{|\text{outgroup}|}$
   - $\text{CHS} = 100 \times \frac{|\{v \in \text{outgroup} : S_v > S_{\text{in}}\}|}{|\text{outgroup}|}$
   - $\text{CHBL} = 100 \times \frac{|\{v \in \text{outgroup} : B_v < B_{\text{in}}\}|}{|\text{outgroup}|}$ *(diagnostic metric; `-minCH` enforces $\min(\text{CHE}, \text{CHS}) \ge \text{cutoff}$).*

### Native Empty-Ingroup Baseline (`v1.0.0` Default)

Many genuine HGTs—especially lineage-specific or recent prokaryote-to-eukaryote transfers—have **zero vertical homologs** in related recipient lineages (`h->ingroup.len == 0` after excluding `skip`). Previously, missing ingroup homologs produced `NA` metrics and dropped true orphan HGTs.

Starting in `v1.0.0`, `nestedin13c` natively applies the mathematically consistent no-hit ingroup baseline whenever `ingroup` is empty (provided `outgroup` has finite observations):
- **$E_{\text{in}} = 1.0$** $\implies \text{AI} = \log_{10}(1.0 + 10^{-200}) - \log_{10}(E_{\text{out}} + 10^{-200}) \approx -\log_{10}(E_{\text{out}})$
- **$S_{\text{in}} = 0.0$** $\implies \text{hU} = S_{\text{out}}$
- **$\text{hBL} = 100.0$**, **$\text{CHBL} = 100.0$**, and $\text{CHE}/\text{CHS}$ evaluated against $E_{\text{in}}=1.0$ and $S_{\text{in}}=0.0$.

This native baseline preserves true orphan HGTs without post-hoc rescue hacks, while `-minAI/-minHU/-minHBL/-minCH` and flanking decontamination (`HGT_context_filter`) still rigorously enforce biological specificity.

---

## 5. Stringency Presets (`M1–M4`) & Domain-Specific Calibration

Because HGT evolutionary age, sequence divergence, and genome architecture differ dramatically across kingdoms, HGTstart supports four standardized metric stringency tiers (**`M1–M4`**) paired with topology support (`-cut`), receptor count (`-mrn`), and flanking depth (`-flank-n`):

| Preset Tier | CLI Threshold Flags | Target Signal Profile | Benchmark & Domain Guidance |
|---|---|---|---|
| **M1** (`M1_hbl1_clean`) | `-minHBL 1 -minAI 0 -minHU 0 -minCH 0` | Topology + patristic branch proximity ($\text{hBL} \ge 1$) | **Recommended default for broad discovery & ancient eukaryotic HGT.** In Fungi (18,796 BUSCO controls) achieved `FP_CORE = 0 / 18,796` (`100%` specificity) with +42% sensitivity over M4 (`989` vs `695` HGTs). |
| **M2** (`M2_hu20_ch50`) | `-minHU 20 -minCH 50 -minAI 0 -minHBL 0` | Moderate bit-score margin ($\ge 20$ bits) & $\ge 50\%$ outgroup consensus | Balances ancient/divergent transfers with high consensus across donor leaves; ideal for Metazoa and Protists. |
| **M3** (`M3_ai10_hu25`) | `-minAI 10 -minHU 25 -minHBL 0 -minCH 0` | Strong sequence divergence asymmetry ($E_{\text{out}} \le 10^{-10} E_{\text{in}}$ and $\Delta\text{bits} \ge 25$) | High-confidence cross-kingdom calls; suppresses borderline deep paralogs. |
| **M4** (`M4_wave_strict`) | Strict multi-metric composite (`-minAI 45 -minHU 70 -minHBL 1 -minCH 80` or equivalent strict gate) | Recent or strongly conserved transfers passing all 4 indices simultaneously | Maximum conservatism; note that ancient HGTs (e.g., plant/fern genes or tandem insect toxin arrays) can fail `-minAI`/`-minCH` under M4 despite zero false positives under M1–M3. |

**Domain Calibration Notes (Empirical Benchmark Recommendations):**
- **Fungi:** `-cut 70 -mrn 2 -flank-n 1 -minHBL 1` (`M1_hbl1_clean`) achieves `0` BUSCO false positives across >18k controls.
- **Archaeplastida / Large Plant Genomes (e.g., 4.8 Gb ferns, *Arabidopsis*):** `-cut 30..50 -flank-n 1..2` (with `-mrn 1 --direction-outgroup-assist` for single-species/divergent plant loci); note `-flank-n 3` in fragmented/repeat-rich plant genomes can over-exclude valid loci near contig boundaries.
- **Metazoa:** `-cut 50..70 -flank-n 1..2` under `M1` or `M2` retains bona fide tandem HGT arrays (e.g., *Drosophila ananassae* `cdtB` toxin cluster) while keeping `FP_CORE = 0`.

---

## 6. Built-In Ortholog / Paralog Resolution: Distinguishing WGD & Gene-Family Expansion from HGT

A major pitfall in eukaryotic HGT estimation—especially in plants and animals with frequent whole-genome duplications (WGDs) and tandem expansions—is counting post-transfer gene duplications as independent HGT events, or conflating paralogs across subfamilies during tree sampling. HGTstart solves this natively across **four integrated layers**:

1. **Layer 1 — OMAmer HOG Partitioning (`Step 0`):** Every query protein is assigned to its exact Hierarchical Orthologous Group (`omamerdb.h5`), establishing deep evolutionary family boundaries before any cross-species pooling.
2. **Layer 2 — HOG-Bounded Orthology/Paralogy Typing (`REvolutionH-tl 2.0.1`, `Step 1`):** Within each HOG containing $\ge 2$ species (`taxid`), HGTstart runs within-HOG all-vs-all DIAMOND searches (effective DB size fixed to the batch's total amino acids, `E <= 1e-5`, `>=25%` identity, `>=50%` bidirectional coverage) and builds a Best-Match Graph (BMG) event tree using `REvolutionH-tl 2.0.1` (`target-length` normalization, `0.95` best-hit window). Internal nodes are labeled **`S` (speciation)** or **`D` (duplication)**. Subtrees connected solely by `S` nodes form **candidate orthologous units**, cleanly separating post-WGD paralogs into distinct units without splitting true orthologs. Results are published in `results/query_orthology/members.tsv` and `gene_trees.tsv.gz`.
3. **Layer 3 — High-Identity Representative Projection (`Step 1`):** Within each orthologous unit, MMseqs2 identifies near-identical copies ($\ge 90\%$ identity, $\ge 95\%$ bidirectional coverage, unique within the `0.95` species window) and selects up to 2 representatives per tree, projecting tree positions only when all selected representatives form an exclusive monophyletic split.
4. **Step 2 Event Deduplication (`dedup_hgt_events`):** After gene-level inference and decontamination, `HGTstart` collapses post-HGT paralogs (from WGD, segmental, or tandem duplications) into **unique HGT acquisition events** using the composite key:
   $$\text{EventKey} = (\text{Species Taxid},\ \text{DonorNode},\ \text{HOG})$$
   Unresolved-direction candidates (`Role = unresolved`) are never merged via `NA` donor labels and remain distinct entries (`unresolved:<Shortname>`). Unique event representatives are written to `HGT_events.txt`, while `ParalogRep` and `OGFamily` in `HGT_final_info.txt` preserve full paralog-to-event traceability.

---

## 7. `HGTdirection`, Rooting Strategies, and Post-Hoc Topology Testing (`--au-test`)

### 7.1 Conditional Rooted Nesting (`native-rooted-nesting-v1`)

Candidate discovery operates on unrooted edge splits (`nestedin13c`), ensuring display rooting never fabricates or erases a nested split. Direction assignment (`asReceptor` vs. `asDonor`), however, strictly requires evaluating rooted polarity across valid roots:

- **Default MAD Rooting (`--root-method mad --root-window 0.05`):** Implements Minimal Ancestor Deviation (Tria et al. 2017) directly in C. Every root edge/offset achieving $\text{AD} \le \text{best\_AD} \times (1 + \text{window}) + 10^{-12}$ is evaluated. The `0.05` (5%) window is a **rooting sensitivity band**, not a statistical confidence interval.
- **Outgroup-Assisted Rooting (`--root-method outgroup --root-outgroup labels.txt`):** Forces rooting on a user-specified monophyletic outgroup leaf list. If any listed leaf is missing or non-monophyletic in a gene tree, `RootStatus` is explicitly marked `outgroup_unavailable` rather than falling back silently.
- **Unrestricted Sensitivity (`--root-method none`):** Evaluates every distinct edge rooting in the tree.
- **Outgroup-Assisted Tie Breaking (`--direction-outgroup-assist`):** Optional mode allowing unanimous monophyletic external outgroup clades to resolve `0:0` MAD rooting ties when directional nesting is otherwise unambiguous.

**Direction Decision Rules:**
- Weakly supported internal edges (`< -cut`, defaulting conservatively to `70%` for direction even when `-cut 0` is used for candidate screening) and zero-length edges are contracted before direction scoring.
- `asReceptor`: Pure query lineage nested inside $\ge 2$ distinct taxonomic donor components.
- `asDonor`: Pure partner/donor lineage nested inside $\ge 2$ distinct query-lineage components.
- **Strict Unanimity:** A final `Role` (`asReceptor` or `asDonor`) is assigned **only** if every informative evaluated root agrees and no conflicting directions exist across `NodeLevel` candidates (`CandidateDirectionConflict`); otherwise `Role = unresolved` and `DirectionPreference` reports the majority tendency.
- `DirectionScore = max(ReceptorVotes, DonorVotes) / RootScenarios` ($0\text{–}1$, measuring root-scenario stability; `DirectionPvalue = NA` as no parametric null is assumed).

### 7.2 Post-Hoc Topology Hypothesis Testing (`--au-test`)

When `--au-test` is enabled, `HGTstart` runs an automated **Approximately Unbiased (AU) topology test** in `IQ-TREE` (`-z trees.nwk -zb 10000 -au -n 0`, model `LG`, `-fast`, fixed seed `12345`) for every row in `HGT_final_info.txt`:
- Constructs the **vertical-inheritance null constraint $H_0$** forcing `((query + all recipient-clade homologs), (all outgroup sequences))` to be monophyletic.
- Reconstructs both the unconstrained ML tree and the $H_0$-constrained tree, then tests whether $H_0$ is significantly rejected ($p_{\text{AU}} < 0.05$).
- Appends `AU_Test_Status`, `AU_Delta_lnL`, `AU_p_Value`, and `AU_Reject_Vertical_H0` to `HGT_final_info.txt` and writes full diagnostics (including `lnL_ML`, `lnL_H0`, sequence counts, and explicit `SKIPPED_*` reasons if $<4$ sequences or no ingroup constraint exists) to `HGT_au_test_summary.tsv`.

---

## 8. `timeHGT`: Conditional Molecular-Clock Evolutionary Dating

When `-timeHGT` is passed, `blocks/timeHGT` estimates conditional evolutionary transfer windows using **`treePL`**:

1. **Eligible Events:** Only directionally resolved events (`Role` $\in$ `asDonor`, `asReceptor`) with a valid native `RootedTree` and retained alignment are dated (`unresolved` or unrooted events are logged to `HGT_time_skipped.tsv`).
2. **Taxonomic Crown Calibrations:** Exact LCA ages from `<db>/routinedatabase/TimeLine.txt` calibrate compatible sampled crown clades on the native rooted gene tree (never parent/child averages).
3. **Coexistence Ceiling Enforcement:** Independently derives donor-lineage (`DNtime`) and recipient-lineage (`RNtime`) existence bounds (supporting optional `--timetree-dir` JSON caches). If `younger > transfer_ceiling`, the tree is flagged for rate distortion; otherwise `older` is bounded by the donor/recipient lineage coexistence ceiling.
4. **Branch Interval Output:** Reports `[YoungerBound(Mya), OlderBound(Mya)]` spanning the dated recipient crown node (`child`) and its immediate stem ancestor (`parent`)—explicitly labeled `recipient_stem_conditional_not_confidence_interval` in `HGT_time_info.txt` and formatted as `younger-older` in `HGT_final_info.txt` (`timeHGT` column).

---

## 9. Flanking Genomic Context (`-txr`, `-flank-n`), Functional Annotation, and Downstream Modules

### 9.1 Flanking Genomic Context Filtering (`-txr 1/2/3` & `-flank-n`)

- **Physical Locus Counting:** `HGT_context_filter` groups contiguous HGT candidates into blocks and scans outward upstream and downstream for `-flank-n` distinct protein-coding loci (ignoring alternative isoforms and RNA-only annotations; stopping at scaffold ends or $\ge 10\text{ N}$ assembly gaps). Circular chromosomes/plasmids wrap around ring boundaries without double-counting neighbors.
- **Two-Stage Flank Verification (`Swiss-Prot` + `thin`):** Flanking proteins are first screened in batch against Swiss-Prot (requiring $\ge 3/5$ non-host subjects supporting the host rank); unresolved flanks are searched against the `thin` round-2 reference using MMseqs2 (`-s 5.7`), requiring strictly more host-rank votes than foreign votes among the top 5 classifiable non-host subjects (`round2-best-bits-outward-v2`). Zero-hit flanking genes do not count toward `-flank-n` and trigger outward extension to the next classifiable coding locus.
- **Taxonomic Resolution (`-txr`):** Sets the taxonomic rank at which a flanking gene's consensus best hit must match the host genome:
  - `-txr 1`: **Phylum** (strictest; useful for intra-kingdom or closely related transfers)
  - `-txr 2`: **Kingdom**
  - `-txr 3`: **Superkingdom** (default; e.g., Eukaryota vs. Bacteria/Archaea/Viruses)
- **Flanking Visualization (`HGT_filtered__flanking_info` & `.svg`):** Encodes each locus as: `1` = Foreign-affiliated flanking gene, `2` = Native/Vertical flanking gene, `3` = Scaffold/contig boundary, `4` = Focal HGT candidate, `5` = Co-localized HGT / shared locus, `6` = Unclassified/no-hit locus.

### 9.2 Functional Annotation & Downstream Modules (`compare`, `codonUsage`, `intron`)

- **Domain & Functional Annotation:** Query proteins and HGT candidates are annotated via `Pfam.hmm` (`hmmscan`), `vOG` viral profiles, and curated **Swiss-Prot** mappings (`EGGNOGTerm`, `PANTHERTerm`, `SuperFamilyTerm`, `InterproscanTerm`, `GOTerm`, `KEGGTerm`, `PfamTerm`, `KO`), plus `OGFamily` (native OMAmer HOG or audited global `EX` family).
- **`codonUsage` (`blocks/codonUsage`):** Computes codon adaptation index (CAI), GC, GC3s, ENC, and aromaticity via `codonw`, comparing HGT genes (split into `prohgt` vs. `eukhgt` when `HGT_final_info.txt` is supplied), host `CORE` genes, and `MSMH_OUT` donor genes (`MMSH_codon_features.tsv`).
- **`compare` (`blocks/compare`):** Compares gene structure (CDS length, exon count, intron density, GC, `Pfam` domain architecture) between HGT, `CORE`, and `MSMH_OUT` donor homologs.
- **`intron` (`blocks/intron`):** Extracts intron sequences from normalized GFF3/FASTA, tests intron gain/homolog-site similarity via BLASTN, compares splice-site motifs between `eukhgt`/`prohgt` and `CORE`, and generates vector splice-motif logos (`*.splice_motif.svg`).

---

## 10. Complete Output File & Column-by-Column Dictionary

### 10.1 Per-Species Deliverable Directory (`<stem>_dir/` or `singlegenome` workdir)

Every completed species directory is normalized by `clean_deliverables.py` to contain **9 clean user-facing deliverables**:

| Deliverable | Description |
|---|---|
| `HGT_final_info.txt` | Master TSV table of retained, decontaminated HGT candidates (32 core columns + optional `--au-test` / `DonorNodeGTDB` columns). |
| `HGTids.txt` | Prefix-free list of retained HGT protein IDs (one per line). |
| `COREids.txt` | Prefix-free list of BUSCO single-copy vertical control protein IDs (deduplicated against HGT). |
| `HGT_report.html` | Self-contained interactive HTML report (summary dashboard, inline vector trees, flanking synteny, clickable Swiss-Prot/KEGG/GO links, PNG/SVG/PDF export). |
| `reportdir/` | Uncompressed vector figures (`.svg`/`.pdf`), plotting source `.points.tsv` tables, and `direction_evidence/*.json`. |
| `compare/` | Downstream multi-omics comparison outputs (`codonusage/`, `intron/`, `functional_enrichment/`, `protein_loci.tsv`). |
| `alignmentdir.tar.gz` | Retained prefix-free multiple sequence alignments (`.fas`). |
| `blastdir.tar.gz` | Retained round-2 homology search outputs (`_2refseq_merged` / `.blast.out`). |
| `treedir.tar.gz` | Retained ML Newick gene trees (`.treefile`). |

*(In the shared multi-species `workdir`, audit files such as `HGT_events.txt`, `HGT_context_filter.tsv`, `HGT_direction_info.tsv`, `HGT_au_test_summary.tsv`, `HGT_time_info.txt`, `HGT_time_skipped.tsv`, `query_orthology/members.tsv`, and `query_orthology/gene_trees.tsv.gz` are also preserved unless `--finalize` is requested.)*

### 10.2 `HGT_final_info.txt` Column Dictionary

| # | Column Name | Type | Description |
|---:|---|---|---|
| 1 | `#GeneName` | string | Full taxonomy-prefixed query protein identifier (`Clade--Phylum--Species.ProtID@@Taxid`). |
| 2 | `Shortname` | string | Prefix-free original protein ID from input `-fl` FASTA. |
| 3 | `Role` | enum | Directional call: `asReceptor`, `asDonor`, or `unresolved` (if roots disagree or `CandidateDirectionConflict`). |
| 4 | `DonorNode` | string | Inferred donor taxonomic lineage/node (`Clade.Taxon` or `NA` if unresolved). |
| 5 | `DNtime` | string | Donor lineage crown–stem taxonomic age bounds (`Mya`, e.g., `3936-4290`, or `NA`). |
| 6 | `ReceptorNode` | string | Inferred receptor taxonomic lineage/node. |
| 7 | `RNtime` | string | Receptor lineage crown–stem taxonomic age bounds (`Mya`, or `NA`). |
| 8 | `timeHGT` | string | Conditional `treePL` recipient-stem branch interval (`younger-older` Mya; `NA` unless `-timeHGT`). |
| 9 | `MSMH_OUT` | string | Most Similar Homolog (lowest E-value) in the `outgroup` (donor) clade. |
| 10 | `MSMH_IN` | string | Comma-separated `skip` (receptor-clade) homologs sorted by E-value. |
| 11 | `AI(CHE)` | string | Alien Index and Consensus Hit E-value percentage formatted as `<AI>(<CHE>)`. |
| 12 | `hU(CHS)` | string | HGT Score Support Index and Consensus Hit Bitscore percentage formatted as `<hU>(<CHS>)`. |
| 13 | `hBL(CHBL)` | string | Branch Length Support Index and Consensus Hit Branch-Length percentage formatted as `<hBL>(<CHBL>)`. |
| 14 | `NodeLevel` | int | Nested topological depth level on the tree (smallest accepted `NodeLevel` selected). |
| 15 | `OGFamily` | string | Orthologous group ID: native OMAmer `HOG:...` first, otherwise audited `EXF` family or `NA`. |
| 16 | `EGGNOGTerm` | string | eggNOG orthologous group annotation via Swiss-Prot mapping. |
| 17 | `PANTHERTerm` | string | PANTHER family/subfamily annotation. |
| 18 | `SuperFamilyTerm` | string | SUPERFAMILY structural domain annotation. |
| 19 | `InterproscanTerm` | string | InterPro domain/family cross-references. |
| 20 | `GOTerm` | string | Gene Ontology (`C:`, `F:`, `P:`) terms. |
| 21 | `KEGGTerm` | string | KEGG gene/pathway cross-references. |
| 22 | `PfamTerm` | string | Pfam domain accessions and descriptions. |
| 23 | `KO` | string | KEGG Orthology (`Kxxxxx`) identifier. |
| 24 | `ParalogRep` | string | Paralog/clustering representative ID from Step 0/1 grouping (`NA` if singleton). |
| 25 | `DirectionReason` | string | Diagnostic code for direction outcome (e.g., `consistent_rooted_nesting`, `conflicting_candidate_directions`, `outgroup_unavailable`). |
| 26 | `QueryNode` | string | Resolved NCBI taxid label of the query clade (`taxid_<N>`). |
| 27 | `PartnerNode` | string | Resolved NCBI taxid label of the partner/donor clade (`taxid_<N>`). |
| 28 | `DonorTaxid` | int/str | Numeric NCBI taxid of the inferred donor node. |
| 29 | `ReceptorTaxid` | int/str | Numeric NCBI taxid of the inferred receptor node. |
| 30 | `ReferenceTree` | path | Relative path/archive member to the Newick gene tree (`treedir.tar.gz::treedir/<id>.treefile`). |
| 31 | `DirectionEvidence` | path | Relative path to per-event JSON audit of evaluated roots, votes, and MAD scores. |
| 32 | `DonorRepresentative` | string | Representative donor tip label used for lineage/coexistence checks. |
| *opt* | `DonorNodeGTDB` | string | *(Added when `gtdb_phylum_map.tsv` is present)* GTDB R232 phylum annotation for prokaryotic donors. |
| *opt* | `AU_Test_Status`, `AU_Delta_lnL`, `AU_p_Value`, `AU_Reject_Vertical_H0` | mixed | *(Added when `--au-test` is enabled)* IQ-TREE AU test status (`OK`/`SKIPPED_*`), $\Delta\ln L$, $p_{\text{AU}}$, and `yes`/`no` rejection flag ($p_{\text{AU}} < 0.05$). |

*(Note: Unslimmed intermediate tables inside global `workdir` may also carry extended native audit columns: `DirectionScore`, `DirectionPvalue`, `RootScenarios`, `InformativeRoots`, `ReceptorVotes`, `DonorVotes`, `RootStatus`, `RootMAD`, `RootWindow`, `DirectionPreference`, `CandidateDirectionConflict`, `RootedTree`, `RootAlternatives`, `DirectionCutoff`, `CoreKey`, `QueryMembersJSON`, `PartnerMembersJSON`.)*

### 10.3 `HGT_time_info.txt` Column Dictionary

| # | Column Name | Description |
|---:|---|---|
| 1 | `GeneName` | Full query sequence ID matching `HGT_final_info.txt`. |
| 2 | `Shortname` | Prefix-free protein ID. |
| 3 | `Role` | `asReceptor` or `asDonor`. |
| 4 | `HGTtime(Mya)` | Formatted conditional branch interval `<Younger>-<Older>` (Mya). |
| 5 | `YoungerBound(Mya)` | Dated age of the recipient crown node (child of transfer stem). |
| 6 | `OlderBound(Mya)` | Dated age of the recipient stem parent node (capped at donor/recipient coexistence ceiling if applicable). |
| 7 | `DatingStatus` | `dated_conditional` (all failures are recorded separately in `HGT_time_skipped.tsv`). |
| 8 | `RootStatus` | Native rooting status (`mad`, `outgroup`, etc.). |
| 9 | `RootScenarios` | Number of root scenarios evaluated within `--root-window`. |
| 10 | `CalibrationCount` | Number of compatible `TimeLine.txt` crown calibrations applied to the tree. |
| 11 | `CalibrationTaxids` | Comma-separated NCBI taxids of applied calibrations. |
| 12 | `AlignmentSites` | Alignment column length used for `treePL` rate smoothing. |
| 13 | `AlignmentFile` | Source alignment path/archive reference. |
| 14 | `TimelineSource` | Resolved path to `TimeLine.txt`. |
| 15 | `Smoothing` | `treePL` smoothing parameter (`-smooth`, default `100.0`). |
| 16 | `IntervalMeaning` | Always `recipient_stem_conditional_not_confidence_interval`. |
| 17 | `EvidencePath` | Relative path to per-event JSON dating audit under `timeHGT/`. |

---

## 11. Troubleshooting & FAQ

- **Q1: `hgtstart --check-runtime` fails or complains about Python version.**  
  **A:** Always invoke `./hgtstart` directly rather than `python3 callers/...`. The `hgtstart` wrapper unsets host `PYTHONPATH`/`PYTHONHOME` and executes the exact bundled CPython interpreter inside `vendor/`.
- **Q2: Why does `HGT_final_info.txt` have rows with `Role=unresolved`?**  
  **A:** `HGTstart` separates **nested clade discovery** (unrooted topology + metrics) from **directional rooting**. When MAD roots within `--root-window 0.05` produce mixed `asReceptor`/`asDonor` votes, or support along separating edges is `< 70%`, `Role` is conservatively marked `unresolved` rather than guessing polarity. Inspect `DirectionEvidence` JSON or try `--direction-outgroup-assist` / `--root-method outgroup`.
- **Q3: A known HGT was excluded in `HGT_context_filter.tsv` with `insufficient_upstream_genes` or `insufficient_downstream_genes`.**  
  **A:** Fragmented genomes or large intergenic gaps (`>= 10 N`s) can break flanking windows at `-flank-n 3`. Reduce to `-flank-n 1` or `-flank-n 2` (validated to maintain `FP_CORE = 0` in fragmented plants and tandem insect arrays) or verify that your GFF3 `protein_id` / `Parent` attributes match `-fl` FASTA headers.
- **Q4: How do I re-run Step 2 with stricter/looser `M1–M4` cutoffs without rebuilding trees?**  
  **A:** Never overwrite a completed `.merged.step3` directory with mismatched policies (HGTstart blocks policy mismatches via `.merged.step3.policy.json` to protect provenance). Copy or point a new `--workdir` to frozen pools, or run `--au-test` post-hoc (which is runtime-only and safe on completed Step 2 directories).
- **Q5: Why is `timeHGT` `NA` for some `asReceptor` rows?**  
  **A:** Check `HGT_time_skipped.tsv`. Common causes are `< 2` compatible `TimeLine.txt` crown calibrations on the tree, missing retained alignment (`-sss`/`--finalize` cleanup before dating), or rate distortion exceeding the donor–recipient lineage coexistence ceiling.
