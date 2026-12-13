# HGTstart Reference Monograph & Comprehensive User Manual (v1.0.0)

**Horizontal Gene Transfer Detection, Outgroup-Assisted Polarity Inference, Multi-Layer Cobiont Decontamination, Bounded Molecular-Clock Dating, and Multi-Omics Domestication Across the Tree of Life**  
**Codebase Version:** `v1.0.0`  
**Author:** Xiao Fan (`fanxiao@ysfri.ac.cn`)  
**Official Portal & Interactive Sandbox:** [https://hgtstart.cn](https://hgtstart.cn)

---

# Part I: Evolutionary Biology, Mechanisms, and Macroevolutionary Significance of Horizontal Gene Transfer

---

## Chapter 1: Conceptual Foundations and Molecular Mechanisms of Horizontal Gene Transfer Across the Tree of Life

Horizontal gene transfer (HGT)—also termed lateral gene transfer (LGT)—is the heritable movement of genetic material between organisms across pathways other than vertical parent-to-offspring descent. Once dismissed as a rare laboratory curiosity confined to transmissible bacterial drug-resistance plasmids, non-vertical gene flow is now recognized as a foundational architecture of genome evolution across Archaea, Bacteria, Viruses, and Eukaryota. Whereas vertical descent with modification acts by incrementally mutating, duplicating, and rearranging pre-existing ancestral sequences within an isolated reproductive lineage, HGT transplants pre-assembled, selection-tested biochemical modules across vast phylogenetic chasms in a single evolutionary step. Understanding how exogenous DNA traverses cellular and germline barriers—and how true cross-clade horizontal acquisitions are formally separated from vertical gene loss, endosymbiotic organellar gene migration, ongoing intracellular DNA leakage, viral endogenization, and shallow hybridization—is the biological prerequisite for every algorithmic design decision in `HGTstart`.

---

### 1.1 Reticulate Evolution vs. the Strict Darwinian Tree: Historical Paradigm Shifts from Pneumococcal Transformation to the Pangenomic Era

In *On the Origin of Species* (1859), Charles Darwin included only a single illustration: a bifurcating genealogical diagram depicting lineage splitting and extinction through geological time. For more than a century, evolutionary theory and molecular systematics operated almost exclusively within this strict arborescent paradigm. Under the classical Neo-Darwinian Modern Synthesis, reproductive isolation permanently seals the genetic fate of diverging clades; homologous characters shared between two taxa are either symplesiomorphies/synapomorphies inherited vertically from their most recent common ancestor (MRCA) or homoplasies produced by convergent point mutation. That assumption implies a fundamental theorem of molecular phylogenetics: aside from stochastic deep coalescence in rapidly radiating populations, every orthologous locus within a genome should trace an identical underlying species tree $S$.

The empirical dismantling of strict vertical exclusivity unfolded across four distinct historical eras, each triggered by an unexpected experimental or genomic anomaly that could not be reconciled with purely bifurcating inheritance (Table 1.1).

#### Era I: Experimental Discovery of Intercellular Genetic Exchange (1928–1959)

The first crack in vertical exclusivity predated the discovery of DNA's double-helical structure by a quarter-century. In 1928, Frederick Griffith observed that co-injecting mice with live, non-virulent, unencapsulated ("Rough," R-form, Type II) *Streptococcus pneumoniae* alongside heat-killed, virulent, encapsulated ("Smooth," S-form, Type III) cells yielded lethal infections from which living, stable Type III S-form pneumococci were recovered. Heat-inactivated cells had donated a heritable "transforming principle" across strain boundaries that permanently endowed recipient cells with a novel polysaccharide capsule biosynthetic locus. Sixteen years later, Oswald Avery, Colin MacLeod, and Maclyn McCarty (1944) subjected cell-free extracts of Type III pneumococci to exhaustive fractional purification and enzymatic digestion—demonstrating that proteases and ribonucleases left transforming activity intact whereas deoxyribonuclease abolished it completely. Thus, the very experiment that identified DNA as the universal chemical carrier of heredity was simultaneously the first biochemical demonstration of **natural transformation**, one of the primary engines of prokaryotic HGT.

Within less than a decade, two additional macromolecular conduits of bacterial gene exchange were uncovered. In 1946, Joshua Lederberg and Edward Tatum mixed auxotrophic mutants of *Escherichia coli* strain K-12 carrying complementary nutritional deficiencies ($A^- B^- C^+ \times A^+ B^+ C^-$) and recovered prototrophic $A^+ B^+ C^+$ recombinants at frequencies ($\sim 10^{-6}$) orders of magnitude above spontaneous reversion, provided direct cell-to-cell contact was permitted—establishing **bacterial conjugation**. In 1951, Victor Freeman made a startling clinical observation in *Corynebacterium diphtheriae*: exposure of non-toxigenic strains to a temperate bacteriophage ($\beta$-phage) converted surviving lysogens into fully virulent diphtheria-toxin producers. Rather than acting merely as lytic predators, bacteriophages carried autonomous adaptive cargo genes ("morons," such as the diphtheria `tox` operon) across host lineages via **lysogenic conversion**. One year later, Norton Zinder and Joshua Lederberg (1952) proved via U-tube glass-filter separation experiments in *Salmonella typhimurium* that phage particles (`P22`) physically packaged and ferried generalized fragments of host chromosomal DNA between cells without cell contact—defining **generalized transduction**.

Despite these landmark molecular discoveries, transformation, conjugation, and transduction were initially viewed by evolutionary biologists as intraspecific recombination mechanisms—the prokaryotic functional analogue of eukaryotic meiotic sex—rather than macroevolutionary forces bridging distinct genera or phyla. That boundary collapsed abruptly in postwar Japan during epidemic outbreaks of bacillary dysentery. Between 1955 and 1959, clinical microbiologists led by Tomoichiro Akiba (1959) and Kunitaro Ochiai et al. (1959), soon synthesized internationally by Tsutomu Watanabe (1963), documented patients simultaneously harboring commensal *Escherichia coli* and pathogenic *Shigella flexneri* that suddenly displayed identical quadruple resistance to sulfonamides, streptomycin, chloramphenicol, and tetracycline. Crucially, multi-drug resistance was transferred *en bloc* between *E. coli*, *Shigella*, *Salmonella*, and *Klebsiella* in vitro and inside the mammalian gut via self-transmissible episomal **R-factors** (conjugative resistance plasmids carrying composite transposons and integrons). Evolution in response to anthropogenic antibiotic selection was not waiting for four sequential *de novo* chromosomal point mutations within *Shigella*; instead, pathogenic enterobacteria were tapping a pre-existing, cross-genus ecological resistome.

#### Era II: Ribosomal Phylogenetics, the Progenote, and Cross-Kingdom Hypotheses (1977–1998)

When Carl Woese and George Fox (1977) introduced small-subunit ribosomal RNA (`16S`/`18S` rRNA) comparative cataloging—splitting life into the three primary domains Bacteria, Archaea, and Eukarya—molecular phylogenetics initially appeared to vindicate a single universal Tree of Life. Ribosomal RNAs were chosen specifically because they are universally distributed, functionally constrained, and deeply integrated into multi-subunit ribonucleoprotein complexes refractory to lateral replacement. Yet even before whole genomes were sequenced, anomalies began surfacing among metabolic enzymes. Michael Syvanen (1985) explicitly formulated the **cross-species gene transfer hypothesis**, arguing that incongruencies in cytochrome, hemoglobin, and glycolytic enzyme trees reflected rare inter-kingdom horizontal transfers capable of synchronizing biochemical innovations across macroevolutionary clades. Simultaneously, Lynn Margulis's revitalized serial endosymbiosis theory—validated phylogenetically when mitochondrial and plastid rRNAs nested unequivocally within $\alpha$-Proteobacteria (`Alphaproteobacteria`) and Cyanobacteria (`Cyanobacteriota`), respectively—demonstrated that eukaryotic cells were themselves chimeric mergers accompanied by massive organelle-to-nucleus **Endosymbiotic Gene Transfer (`EGT`)** (Martin & Herrmann 1998).

#### Era III: Comparative Genomics, the "Web of Life," and the Complexity Hypothesis (1998–2010)

The sequencing of the first complete bacterial, archaeal, and unicellular eukaryotic genomes in the late 1990s triggered a profound conceptual crisis. Rather than confirming the `16S` rRNA topology across all loci, single-gene phylogenies across early complete genomes (*Haemophilus influenzae*, *Methanocaldococcus jannaschii*, *Escherichia coli* K-12 vs. O157:H7, *Aquifex aeolicus*, and *Thermotoga maritima*) yielded pervasive topological conflict. In *E. coli*, Lawrence and Ochman (1998) estimated that at least `17.6%` of the K-12 chromosome (`755` of `4,288` ORFs) had entered via ≥234 lateral transfer events since divergence from *Salmonella enterica* ~100 million years ago (Ma). In the hyperthermophilic bacterium *Thermotoga maritima*, Nelson et al. (1999) discovered that roughly `24%` of open reading frames shared highest sequence similarity and phylogenetic nesting with hyperthermophilic Archaea rather than Bacteria.

In response, Carl Woese (1998, 2002) proposed the **communal progenote and Darwinian Threshold** framework. In Woese's formulation, earliest cellular entities possessed loose, modular, error-prone translational and metabolic systems undergoing rampant, global horizontal genetic exchange ("genetic annealing"), such that organismal genealogies did not exist as discrete lineages; only as cellular subsystems became tightly co-adapted did clades cross the "Darwinian Threshold" where vertical inheritance became dominant. Pushing the critique even further, W. Ford Doolittle's seminal *Science* essay *"Phylogenetic Classification and the Universal Tree"* (1999) argued that continuous HGT throughout prokaryotic and protistan history transforms the Tree of Life into an inextricably reticulated **Web or Net of Life**, warning that no single bifurcating tree adequately describes the history of all genes in a genome.

To explain why a coherent taxonomic backbone nevertheless persists in concatenated core-gene trees despite rampant accessory HGT, Jain, Rivera, and Lake (1999) formulated the **Complexity Hypothesis** (later refined quantitatively into connectivity and expression-cost models by Cohen et al. 2011 and Sorek et al. 2007). Genes fall along a continuum of network connectivity:
1. **Informational core genes** (transcription, translation, tRNA charging, core DNA replication) encode subunits of large, coevolved macromolecular assemblies (such as the 50+ protein ribosome or RNA polymerase holoenzyme) with dozens of stereospecific protein–protein and protein–RNA interfaces. Replacing a single native ribosomal subunit with a divergent xenolog produces dominant-negative stoichiometric assembly failure, yielding a steep selective barrier against HGT.
2. **Operational / metabolic accessory genes** (catabolic enzymes, membrane transporters, secondary metabolite synthases, cell-wall modifiers, toxin/detoxification enzymes) typically function as homodimers or standalone catalytic steps interfacing purely with small-molecule substrates (`ATP`, `NAD(P)H`, sugars, ions) that are chemically identical across all domains of life. Consequently, operational genes plug smoothly into foreign metabolic networks and exhibit orders-of-magnitude higher horizontal transferability.

#### Era IV: The Open Pangenomic Era and Quantitative Eukaryotic Phylogenomics (2005–2026)

High-throughput population genomics further revealed that even a single named prokaryotic or microbial eukaryotic species cannot be represented by one reference genome. Tettelin et al. (2005) introduced the **pangenome** concept in *Streptococcus agalactiae*, partitioning the collective gene repertoire of $N$ sequenced assemblies of a clade into:
- The **core genome** ($G_{\text{core}}$): orthologous gene families conserved vertically across virtually all strains/species ($\ge 95\text{–}99\%$ presence), encoding essential housekeeping and informational machinery;
- The **shell (dispensable) genome** ($G_{\text{shell}}$): moderately frequent families shared across ecological ecotypes or sub-lineages; and
- The **cloud (strain/lineage-specific) genome** ($G_{\text{cloud}}$): rare singletons and lineage-restricted islands perpetually imported via HGT and purged by deletion.

Mathematically, adding the $N$-th sequenced genome to an **open pangenome** expands the total cumulative gene family count $G(N)$ according to a power-law **Heaps' Law** scaling relation:

$$G(N) = \kappa N^{\gamma}, \qquad \Delta G(N) = \kappa' N^{-\alpha} \quad (\alpha = 1 - \gamma)$$

where an exponent $\gamma > 0$ (equivalently $\alpha < 1$, commonly $\gamma \in [0.15, 0.55]$ across free-living soil/marine bacteria, archaea, and several fungal/algal clades) proves that horizontal gene influx renders the clade's genetic repertoire effectively unbounded, whereas strictly clonal intracellular endosymbionts (*Buchnera*, *Rickettsia*) display closed pangenomes ($\gamma \to 0, \alpha > 1$) because ecological isolation severs their HGT supply lines.

Over the past fifteen years, chromosome-scale eukaryotic pangenomics—coupled with rigorous cobiont decontamination—has overturned the lingering dogma that HGT is evolutionary noise outside prokaryotes. While sensationalist early claims based on uncurated BLAST hits in draft assemblies (such as the retracted 223 human bacterial HGTs of 2001 or the `17.5%` foreign-gene claim in tardigrades of 2015) rightly forced the field to confront database artefacts, differential gene loss, and microbial cobiont contigs, synteny-verified phylogenomic surveys across hundreds of chromosome-level assemblies have established beyond doubt that **episodic, functionally transformative HGT occurs across every major eukaryotic supergroup**—arming green plants for terrestrialization (`9,881` exogenous acquisitions across `123` Archaeplastida genomes), fueling herbivory and detoxification in arthropods and nematodes, powering osmotrophy and effector virulence in fungi, and enabling complex cell-wall multicellularity in stramenopile kelps (Chapter 3).

| Historical Milestone | Key Investigators & Model System | Primary Discovery | Paradigm Impact on Evolutionary Theory & `HGTstart` Design |
|---|---|---|---|
| **1928** | F. Griffith (*Streptococcus pneumoniae* Types II/III) | Non-virulent R-cells transformed permanently into encapsulated S-cells by heat-killed donors | First empirical proof of non-vertical heritable trait acquisition across distinct bacterial lineages |
| **1944** | O. Avery, C. MacLeod & M. McCarty (*S. pneumoniae*) | DNase-sensitive purified DNA identified as the active "transforming principle" | Demonstrated that naked extracellular DNA (`eDNA`) directly mediates heritable horizontal transformation |
| **1946–1952** | J. Lederberg, E. Tatum, V. Freeman & N. Zinder (*E. coli*, *C. diphtheriae*, *Salmonella*) | Discovery of cell-contact conjugation (1946), phage $\beta$ `tox` conversion (1951), and transduction (1952) | Established the classical triad of prokaryotic macromolecular gene-transfer conduits and viral moron cargo |
| **1959–1963** | T. Akiba, K. Ochiai & T. Watanabe (*E. coli* $\leftrightarrow$ *Shigella* R-factors) | Epidemic multi-drug resistance transferred *en bloc* across enterobacterial genera on episomes | Proved cross-genus HGT drives rapid real-time adaptive evolution under strong environmental selection |
| **1977–1985** | C. Woese & G. Fox (`16S` rRNA); M. Syvanen (cross-species transfer) | Three-domain universal rRNA tree vs. discordant metabolic enzyme topologies | Highlighted tension between conserved informational backbones and mobile biochemical modules |
| **1998–1999** | J. Lawrence & H. Ochman; W. F. Doolittle; C. Woese; R. Jain et al. | `17.6%` foreign DNA in *E. coli*; `24%` archaeal ORFs in *Thermotoga*; Web of Life & Complexity Hypothesis | Replaced strict arborescence with a core-tree + reticulate-network synthesis (`CORE` vs. `HGT` dichotomy) |
| **2001–2016** | S. Salzberg et al. (human genome); G. Koutsovoulos et al. (tardigrade cobionts) | Refuted naive BLAST HGT claims caused by differential vertical gene loss and microbial co-assembly | Mandated explicit ML phylogenies, balanced taxon sampling, and chromosomal host-flank synteny verification |
| **2005–2026** | H. Tettelin et al. (pangenomes); modern Tree-of-Life chromosome pangenomics (`HGTstart`) | Open Heaps'-law pangenomes, WGD/HOG paralog deduplication, MAD/OA polarity, and bounded `[T_min, T_max]` clocks | Unified whole-clade orthogroup consolidation, 4-layer decontamination, directional rooting, and geological dating |

*Table 1.1. Chronological evolution of horizontal gene transfer from early pneumococcal transformation experiments to synteny-anchored, polarity-resolved pangenomics.*

> [!NOTE]
> **Why Species Trees Still Exist in a Reticulate World (The Core-Backbone Principle):** Accepting pervasive HGT does *not* invalidate organismal phylogenetics—in fact, accurate HGT detection mathematically depends on a robust vertical reference frame! Across `1,565` prokaryotic and eukaryotic genomes benchmarked in `HGTstart`, conserved single-copy informational `CORE` genes (`80,269` unmasked BUSCO/universal loci) exhibit ultra-compact inter-species phylogenetic divergence (e.g., `CORE` Neighbor-Net phylogenetic diversity $\text{PD} = 0.00610$ across `123` Archaeplastida species vs. $\text{PD} = 0.25830$ for prokaryotic-derived `HGT-Pr` families—a **42-fold** dispersion contrast) and yield **`0 / 80,269` false-positive HGT calls (`100.000%` vertical specificity)**. Thus, genomes evolve as **composite dual systems**: a cohesive vertical informational spine (`CORE`) onto which high-variance ecological innovations (`HGT`) are episodically grafted.

---

### 1.2 Formal Evolutionary Taxonomy of Non-Vertical Gene Flow: Mathematical and Phylogenetic Boundary Criteria

In practical comparative genomics, "phylogenetic incongruence" ($T_g \neq S$, where $T_g$ is a reconstructed locus tree and $S$ is the organismal species tree) is an umbrella observation generated by seven biologically distinct processes. Conflating them leads either to massive false-positive HGT inflation (mistaking unintegrated organelle DNA fragments, cobiont contigs, or deep coalescent polymorphism for cross-kingdom HGT) or to systematic false-negative erasure (mislabeling outward transfers where the focal clade is the *donor* as incoming acquisitions). To prevent ambiguity throughout this monograph and in downstream `HGTstart` outputs (`HGT_final_info.txt`), we establish formal graph-theoretic and genomic boundary criteria for every category of non-vertical gene flow (Figure M1 and Table 1.2).

![Figure M1. Formal Evolutionary Taxonomy and Cellular Entry Mechanisms of Non-Vertical Gene Flow](figures/Fig_M01_HGT_Conceptual_Taxonomy_and_Mechanisms.png)

*Figure M1. Formal evolutionary taxonomy and cellular entry mechanisms of non-vertical gene flow across the Tree of Life. **(A)** Diagnostic phylogenetic topologies and genomic boundary criteria separating strict vertical inheritance ($H_0$ `CORE` null, `A1`) from exogenous HGT (`asReceptorHGT` vs. `asDonor`, `A2`), primary and secondary/tertiary endosymbiotic gene transfer (`1°` mitochondrial/cyanobacterial and `2°/3°` CRASH plastid `EGT`, `A3`), ongoing non-functional intracellular organellar DNA transfer (`IGT`: `NUMTs`/`NUPTs`, `A4`), endogenous viral elements (`EVEs` and giant virus `NCLDV` shuttles, `A5`), and shallow hybrid introgression, incomplete lineage sorting (`ILS`), and transient kleptoplasty (`A6`). **(B)** Six macromolecular HGT entry conduits in Bacteria and Archaea balanced against intracellular restriction, CRISPR-Cas, CBASS/Wadjet, and mismatch-repair barriers. **(C)** Eukaryotic germline access routes bypassing Weismann's soma barrier ("weak-link" stages, phagotrophic ratchet, parasitic haustoria/symbioses, giant viruses, and hitchhiking transposons) culminating in nuclear pore import and `NHEJ` / `Polθ-MMEJ` double-strand break patching inside native host syntenic blocks.*

#### 1.2.1 Graph-Theoretic Formulation and the Phylogeny-Coupled Three-Set Partition

Let $S = (V_S, E_S, \tau_S)$ be a time-calibrated, rooted bifurcating species tree over extant taxa $\mathcal{X}$, where each internal node $u \in V_S$ carries divergence time $\tau_S(u) \ge 0$ before present, and every tree edge $(u \to v) \in E_S$ satisfies strict temporal monotonicity $\tau_S(u) > \tau_S(v)$. A **phylogenetic network** $\mathcal{N} = (V_{\mathcal{N}}, E_{\text{tree}} \cup E_{\text{ret}})$ extends $S$ by introducing directed **reticulation (transfer) edges** $e_{\text{ret}} = (d \dashrightarrow r) \in E_{\text{ret}}$ connecting a donor lineage branch at geological time $t_{\text{tr}}$ to a contemporaneous receptor lineage branch at the identical wall-clock instant $t_{\text{tr}}$:

$$t_{\text{tr}} \in \Big[\max\!\big(\tau_{\text{crown}}(D),\,\tau_{\text{crown}}(R)\big),\; \min\!\big(\tau_{\text{stem}}(D),\,\tau_{\text{stem}}(R)\big)\Big]$$

This **contemporaneity (time-consistency) constraint** expresses a foundational physical law (formalized computationally in `HGTstart`'s `blocks/timeHGT --infer-geological-bounds` module): genetic transfer requires the donor stem lineage $D$ and the receptor stem lineage $R$ to overlap in geological space-time (or be bridged by an intermediate extinct/"ghost" vector lineage branching from $D$ prior to $t_{\text{tr}}$).

When evaluating any focal query protein $q$ belonging to host taxon $x_q \in \mathcal{X}$ on an inferred maximum-likelihood gene tree $T_g = (V_g, E_g)$ relative to a candidate receptor clade $\mathcal{C}_R \subset \mathcal{X}$ (with ancestral superclade $\mathcal{A}_R \supset \mathcal{C}_R$, e.g., Viridiplantae/Archaeplastida, Metazoa, or Fungi), `HGTstart` partitions the observed leaf set $\mathcal{L}(T_g)$ into three mutually exclusive, phylogeny-coupled subsets (`blocks/nestedin13c_src/hgt.c`):

$$\mathcal{L}(T_g) = \underbrace{\mathcal{L}_{\text{skip}}}_{\text{Candidate Receptor Clade } (\ni q)} \;\sqcup\; \underbrace{\mathcal{L}_{\text{ingroup}}}_{\text{Background Vertical Relatives } (\mathcal{A}_R \setminus \mathcal{C}_R)} \;\sqcup\; \underbrace{\mathcal{L}_{\text{outgroup}}}_{\text{External Donor / Partner Clade } (\mathcal{X} \setminus \mathcal{A}_R)}$$

Let $E_{\text{in}}, S_{\text{in}}, B_{\text{in}}$ denote the minimum alignment E-value, maximum bitscore, and minimum patristic tree distance from $q$ across all vertical relatives $v \in \mathcal{L}_{\text{ingroup}}$ (applying the native empty-ingroup orphan baseline $E_{\text{in}} = 1.0, S_{\text{in}} = 0.0$ when $\mathcal{L}_{\text{ingroup}} = \emptyset$), and let $E_{\text{out}}, S_{\text{out}}, B_{\text{out}}$ denote the corresponding extrema across external leaves $w \in \mathcal{L}_{\text{outgroup}}$. Non-vertical proximity requires positive quantitative support across Alien Index ($\text{AI} = \log_{10}(E_{\text{in}} + 10^{-200}) - \log_{10}(E_{\text{out}} + 10^{-200}) > 0$), bitscore margin ($\text{hU} = S_{\text{out}} - S_{\text{in}} > 0$), and normalized patristic branch-length advantage ($\text{hBL} = 100 \cdot \frac{B_{\text{in}} - B_{\text{out}}}{B_{\text{in}} + B_{\text{out}} + 10^{-6}} > 0$). However, **pairwise or patristic proximity alone is directionally symmetric**—it proves that $\mathcal{C}_R$ and an external clade $\mathcal{C}_D \subseteq \mathcal{L}_{\text{outgroup}}$ sit anomalously close on $T_g$, *not* which clade was the donor and which was the recipient!

#### 1.2.2 Strict Exogenous HGT: Inward Acquisition (`asReceptorHGT`) vs. Outward Donation (`asDonor`)

Resolving transfer polarity requires rooting $T_g$ (via Minimal Ancestor Deviation `MAD` across its sensitivity window `--root-window 0.05` and outgroup-assisted `OA` basal spine separation `--direction-outgroup-assist`) and evaluating topological nesting across contracted, well-supported internal splits:
- **Inward Exogenous Acquisition (`Role = asReceptor`, subclass `asReceptorHGT`)**: A monophyletic receptor component $\mathcal{L}_{\text{skip}} \subseteq \mathcal{C}_R$ is topologically **nested inside $\ge 2$ distinct, successively branching subclades** of a non-endosymbiotic external donor lineage $\mathcal{C}_D$ across *all* informative rooted scenarios ($\big((D_{\text{basal}}, (D_{\text{sister}}, \mathcal{L}_{\text{skip}}))\big)$), and every nuclear locus in $\mathcal{L}_{\text{skip}}$ resides on a verified host chromosome flanked upstream and downstream by native $\mathcal{A}_R$ genes (`-flank-n`).
- **Outward Donation (`Role = asDonor`, Reverse Transfer)**: Conversely, an external partner lineage $\mathcal{C}_P$ (such as a phytophagous insect or vascular-wilt fungus) is nested inside $\ge 2$ successively branching subclades of the focal query lineage $\mathcal{A}_R$ ($\big((R_{\text{basal}}, (R_{\text{sister}}, \mathcal{C}_P))\big)$). Naive `AI`/`hU` pipelines inspect a plant query $q \in R_{\text{sister}}$, see a high-identity insect hit in $\mathcal{C}_P$ ($S_{\text{out}} > S_{\text{in}}$ relative to distant basal plant paralogs), and falsely call $q$ an incoming insect-to-plant HGT! Explicit rooted nesting classifies $q$ accurately as `asDonor` (`0 / 24` reverse-polarity errors across `BtPMaT1`, `BtFAD2-9`, `VdAve1`, `TLP`, `GH17`, and `PME`).

#### 1.2.3 Primary, Secondary, and Tertiary Endosymbiotic Gene Transfer (`EGT` / `asReceptorEGT`)

**Endosymbiotic Gene Transfer (`EGT`)** is a specialized, high-volume historical subset of horizontal gene acquisition driven by the permanent intracellular enslavement and genomic reduction of a metabolic endosymbiont into a membrane-bound organelle:
1. **Mitochondrial Primary EGT (~1.8–2.0 Ga)**: Following the integration of a free-living $\alpha$-proteobacterium into the archaeal (Asgard-related) proto-eukaryotic host (`LECA`), the endosymbiont's ~3,000–4,000-gene chromosome lost >95–99% of its coding capacity; hundreds of operational genes (TCA cycle, $\beta$-oxidation, iron-sulfur cluster assembly, mitochondrial ribosomal subunits) migrated permanently to the host nucleus, while their protein products were routed back across the outer/inner mitochondrial membranes via N-terminal amphipathic presequences (`mTP`, `TOM/TIM` translocons) or retargeted to the eukaryotic cytosol and peroxisomes.
2. **Plastid Primary EGT (~1.2–1.6 Ga in Pan-Archaeplastida)**: The common ancestor of **Archaeplastida** (Glaucophyta, Rhodophyta, and Viridiplantae) engulfed and domesticated a $\beta$-cyanobacterium (related to basal *Gloeomargarita*-like lineages). Whereas free-living cyanobacteria encode `3,000–7,000` proteins, extant plastid genomes (`cpDNA` / plastomes) retain only `~60–210` protein-coding genes. Approximately `1,000–1,500` ancestral cyanobacterial gene families migrated to the Archaeplastida nuclear genome (`asReceptorEGT`), acquiring N-terminal hydroxylated **chloroplast transit peptides (`cTP`)** for post-translational re-import across the two-membrane `TOC/TIC` envelope.
3. **Secondary and Tertiary Plastid EGT (`2°/3° EGT` across `CRASH` & Euglenids/Chlorarachniophytes)**: Photosynthetic organelles subsequently spread laterally *across* eukaryotic supergroups when heterotrophic protists engulfed entire eukaryotic red or green microalgae, retaining the alga's plastid inside **three or four bounding membranes** (and occasionally retaining a vestigial enslaved algal nucleus—a **nucleomorph**—in cryptophytes and chlorarachniophytes!):
   - *Green-algal secondary endosymbioses* gave rise to plastids in Euglenozoa (Discoba) and Chlorarachniophyta (Rhizaria).
   - *Red-algal secondary/tertiary endosymbioses* gave rise to complex plastids across the **`CRASH` assemblage** (**C**ryptophytes, **R**hizarians [*Paulinella* carries an independent primary $\alpha$-cyanobacterial chromatophore!], **A**lveolates [dinoflagellates and apicomplexans including *Plasmodium*'s non-photosynthetic apicoplast], **S**tramenopiles [diatoms, brown kelps, golden algae], and **H**aptophytes). Nuclear EGT proteins returning to four-membrane secondary plastids require a **bipartite N-terminal targeting leader (`SP + cTP`)**: an ER-type hydrophobic signal peptide (`SP`) to cross the outermost phagosomal/peri-plastid ER membrane, followed immediately by a canonical stromal transit peptide (`cTP`) and conserved `ASAFAP`-like cleavage motif (`SELMA`/ERAD-derived translocon).

> [!IMPORTANT]
> **Operational Boundary Between `asReceptorEGT` and Exogenous `asReceptorHGT`:** Two severe pitfalls haunt plant and algal phylogenomics. First, under Larkum et al.'s (2007) **"Shopping-Bag" model** and continuous mixotrophic phagotrophy, photosynthetic eukaryotes acquired exogenous bacterial genes *both before, during, and hundreds of millions of years after* primary plastid establishment; labeling every bacterial-like gene in a plant as "plastid EGT" obscures genuine post-endosymbiotic bacterial HGTs (such as embryophyte soil-bacterial acquisitions at ~450–500 Ma). Second, when a red/green algal nuclear gene was transferred via `2° EGT` into diatoms or haptophytes (`CRASH`), a gene tree containing plants and diatoms alongside cyanobacteria/bacteria will cluster `CRASH` inside or sister to Archaeplastida! Naive database searches that treat `CRASH` strictly as an unrelated non-plant "foreign outgroup" can misclassify ancestral primary plastid EGTs shared with `CRASH` secondary plastids as recent incoming HGTs. In `HGTstart` (and our `123`-genome Archaeplastida census separating `2,496` `asReceptorEGT` records from `7,385` `asReceptorHGT` records), `EGT` is rigorously demarcated by: (i) cyanobacterial ($\text{plastid}$) or $\alpha$-proteobacterial ($\text{mitochondrial}$) donor ancestry whose transfer window coincides with the stem/crown origin of the organelle-bearing supergroup (or red/green-algal `CRASH` co-clustering diagnostic of secondary plastid gene sharing), versus (ii) **strict exogenous `HGT` (`asReceptorHGT`)** originating from non-endosymbiotic donor phyla (e.g., Ascomycota fungi, Actinomycetota, Bacteroidota, Viruses) or occurring at derived, post-organellar internal branches (e.g., Streptophyta, Embryophyta, Tracheophyta, Angiospermae) long after primary endosymbiosis closed.

#### 1.2.4 Ongoing Intracellular Gene Transfer (`IGT`: `NUMTs` and `NUPTs`) vs. Ancient Functional `EGT`

Whereas functional `EGT` denotes domesticated, intron-bearing, nuclear-expressed genes whose ancestral copies have almost always been lost from the organelle genome, **Intracellular Gene Transfer (`IGT`)** refers to the *continuous, real-time mutational rain* of raw organellar DNA shards escaping lysed mitochondria and plastids and pasting into nuclear double-strand breaks (`NUMTs`: nuclear mitochondrial DNAs; `NUPTs`: nuclear plastid DNAs). As quantified experimentally via selectable plastid transgenes by Huang, Ayliffe, and Timmis (2003) in *Nicotiana tabacum*, raw plastid-to-nucleus DNA escape occurs at frequencies as high as `1 in 16,000` male pollen grains (`~6 × 10^{-5}` per gametophyte generation)! However, `NUMTs` and `NUPTs` are overwhelmingly **evolutionary dead-end insertions** rather than functional HGTs, and must be excluded by strict diagnostic criteria:
- **Sequence Identity & Phylogenetic Placement**: Recent `NUMTs`/`NUPTs` exhibit `95–100%` nucleotide identity directly to the *same host species'* extant `mtDNA` or `cpDNA` (branching as an zero-length sister to the host's own organelle sequence, never deep within free-living Cyanobacteria or $\alpha$-Proteobacteria).
- **Genetic Code, RNA Editing & Transcriptional Incompatibility**: Plant organellar genes lack eukaryotic Pol II core promoters, contain Group I/II self-splicing introns or require C-to-U pentatricopeptide-repeat (`PPR`) organellar RNA editing, and (in animal/fungal mitochondria) utilize non-standard genetic codes (`UGA` = Trp). Captured raw `NUMT`/`NUPT` fragments rapidly accumulate frameshifts and premature stop codons, remaining transcriptionally silent (`TPM < 1`) until erased by background deletion.

#### 1.2.5 Endogenous Viral Elements (`EVEs`), Kleptoplasty, Hybrid Introgression, and `ILS`

Three remaining phenomena complete the non-vertical taxonomy:
1. **Endogenous Viral Elements (`EVEs`)**: Chromosomal integration of double-stranded DNA, single-stranded DNA (`Geminiviridae`/`Circoviridae`), pararetroviral (`Caulimoviridae` endogenous plant pararetroviruses), retroviral (`Retroviridae`), or giant nucleocytoplasmic large DNA virus (`Nucleocytoviricota` / `NCLDV`) sequences into the host germline. When an integrated viral open reading frame (`vOG`, screened natively in `HGTstart` Step 1 via `viruses.hmm` fallback) survives purifying selection, acquires host transcription, and confers a novel cellular phenotype (such as retroviral `Syncytin` envelope proteins driving mammalian placental syncytiotrophoblast morphogenesis, or viral glycosyltransferases and capsid/integrase domestications in algae and plants), it constitutes a bona fide **virus-to-cell HGT**. Conversely, unintegrated episomal virions or acute lytic viral reads co-sequenced with host tissue lack native host chromosomal flanking genes and are rejected by Step-2 synteny gating.
2. **Kleptoplasty (Organellar Theft Without Germline HGT)**: Several phagotrophic dinoflagellates (*Dinophysis*), ciliates (*Mesodinium rubrum*), benthic foraminiferans, and sacoglossan sea slugs (*Elysia chlorotica*, *Elysia timida*) ingest algal prey and sequester functional, photosynthetically active plastids ("kleptoplasts") inside somatic digestive cells for weeks to months. Early hypotheses proposed that kleptoplast longevity required massive horizontal transfer of algal nuclear plastid-maintenance genes into the sea slug germline. Whole-genome sequencing of *Elysia chlorotica* and *E. timida* decisively falsified that claim: zero verified algal photosynthesis EGTs reside on sacoglossan chromosomes; instead, stolen *Vaucheria* plastids persist solely through intrinsic plastid protein stability and host oxidative-stress shielding. Kleptoplasty is therefore a **transient physiological somatic chimerism**, not heritable genomic HGT.
3. **Hybrid Introgression and Incomplete Lineage Sorting (`ILS`)**: Within the shallow reproductive compatibility zone of congeneric or interfamilial species ($d_S \ll 0.2$, divergence typically `<5–15 Ma`), interspecific hybridization followed by repeated backcrossing (**adaptive introgression** / homoploid hybrid speciation) transfers homologous allelic blocks via meiotic homologous recombination—preserving exact collinear chromosomal synteny (`A–B–C–D`) between donor and recipient. Even without *any* gene flow, **Incomplete Lineage Sorting (`ILS`)** under the Multispecies Coalescent (`MSC`) produces discordant gene trees whenever the internode duration $\Delta t$ (in generations) between two successive speciation splits is short relative to effective population size $N_e$:

$$P\!\left(T_g \text{ congruent with } S\right) = 1 - \frac{2}{3} e^{-\Delta t / (2 N_e)}, \qquad P\!\left(T_g = T_{\text{discord},1}\right) = P\!\left(T_g = T_{\text{discord},2}\right) = \frac{1}{3} e^{-\Delta t / (2 N_e)}$$

Because `ILS` produces **strictly symmetric** counts of the two discordant minor topologies (tested via Patterson's `ABBA–BABA` $D$-statistic, $D = \frac{n_{\text{ABBA}} - n_{\text{BABA}}}{n_{\text{ABBA}} + n_{\text{BABA}}} \approx 0$) and operates purely across orthologous syntenic alleles at shallow nodes ($\Delta t \sim O(N_e)$), it cannot generate asymmetric nesting of an angiosperm locus inside free-living Actinobacteria or Ascomycota across a `>1,000 Ma` domain boundary ($e^{-\Delta t / (2 N_e)} \approx e^{-10^6} = 0$) where the inserted locus breaks local donor synteny!

| Non-Vertical / Discordant Process | Donor–Receptor Taxonomic Span | Physical & Molecular Mechanism | Chromosomal Synteny & Gene Structure | Rooted Gene-Tree Signature ($T_g$ vs. $S$) | Transcriptomic & Evolutionary Fate | Operational Treatment in `HGTstart v1.0.0` |
|---|---|---|---|---|---|---|
| **1. Strict Exogenous HGT (`asReceptorHGT` / `asDonor`)** | Cross-order, cross-phylum, or cross-domain (`10–2,000+ Ma` divergence) | Transformation, conjugation/T-DNA, giant viruses, phagotrophy, haustoria + nuclear `NHEJ`/`MMEJ` | Inserted at broken donor synteny inside verified native host flanks (`±flank-n`, gap-free); progressive `U2` intron gain | Asymmetric nesting of pure `skip` inside $\ge 2$ `outgroup` donor subclades (`asReceptor`) or inverse (`asDonor`); $p_{\text{AU}} < 0.05$ | Stress-gated high-`CV` expression maturing nonlinearly toward core hubs; $\omega = d_N/d_S \ll 1$ | **Primary retained discovery target** (`Role = asReceptor` or `asDonor`, bounded `[T_min, T_max]`) |
| **2. Primary Endosymbiotic Transfer (`1° EGT`, `asReceptorEGT`)** | $\alpha$-Proteobacteria $\to$ `LECA` (mito); Cyanobacteria $\to$ Archaeplastida root (plastid) | Permanent endosymbiont genome reduction & bulk nuclear DSB relocation over early organellogenesis | Integrated globally across host chromosomes; fully intronized (`6–10` exons); N-terminal `mTP` or `cTP` leader | Deep monophyletic eukaryotic supergroup sister to or nested within Cyanobacteriota or Alphaproteobacteria | Constitutive high-abundance expression (`log2[TPM+1] > 4–6`); core bioenergetic integration | Identified & explicitly partitioned (`asReceptorEGT` vs. `asReceptorHGT` via donor clade & basal node age) |
| **3. Secondary / Tertiary `EGT` (`2°/3° EGT` in `CRASH`)** | Red or green microalga $\to$ Cryptophyte, Rhizarian, Alveolate, Stramenopile, Haptophyte, Euglenid | Eukaryote-in-eukaryote engulfment (3–4 plastid membranes; vestigial nucleomorphs) + nuclear migration | Nuclear-integrated in `CRASH` host; bipartite `SP + cTP` (`ASAFAP`) ER-to-plastid N-terminal leader | `CRASH` clade clusters tightly inside Rhodophyta or Chlorophyta (frequently sister to primary `1° EGT` clade) | High photosynthetic / plastid-metabolic expression coupled to complex plastid | Patched supergroup taxonomy (`Chromalveolata`/`CRASH`) prevents misreading `2° EGT` as inward plant HGT |
| **4. Ongoing Intracellular Transfer (`IGT`: `NUMTs` / `NUPTs`)** | Self-species extant `mtDNA` or `cpDNA` $\to$ host nuclear genome (`0–5 Ma`) | Continuous organellar lysis in gametophytes/germline + `c-NHEJ` nuclear DSB capture | Raw multi-gene organellar shards embedded in nuclear DNA; `0` spliceosomal introns; frequent frameshifts/stops | Zero-length terminal sister (`95–100%` nt identity) to the *same host species'* own mitochondrial or plastid sequence | Transcriptionally silent (`TPM < 1`, lacking Pol II core promoter/RNA editing); rapid pseudogenization | Excluded via self-clade `MSMH_OUT` leak guard, ≥40 aa intact ORF QC, and deep outgroup nesting rule |
| **5. Endogenous Viral Elements (`EVEs`)** | `Nucleocytoviricota` (`NCLDV`), `Caulimoviridae`, `Retroviridae`, ds/ssDNA viruses $\to$ host nucleus | Integrase/reverse-transcriptase insertion or `NHEJ` capture during germline/unicellular viral infection | Single viral ORFs or fragmented proviral blocks flanked by native host genes (`±flank-n`) | Query nests inside viral orthogroups (`vOG` / `Viruses`) across balanced multi-kingdom trees | Most decay neutrally; domesticated subset co-opted for immunity, membrane fusion, or glycosylation | Captured via Step-1 `viruses.hmm` fallback *only* when chromosomal host-flank synteny (`±flank-n`) passes |
| **6. Kleptoplasty (Somatic Plastid Sequestration)** | Algal prey (`Vaucheria`, cryptophytes) $\to$ somatic digestive cells of sea slugs / ciliates / dinoflagellates | Phagocytic uptake + selective delay of phagolysosomal digestion without germline DNA integration | **Absent** from host germline nuclear chromosomes (`0` verified host-flanked contigs) | Any raw algal sequence in bulk tissue RNA-seq matches prey `cpDNA`/mRNA with `0` host syntenic flanks | Transient somatic photosynthesis lasting days to months; zero transgenerational inheritance | Completely rejected by genome-mode scaffold & host-flank (`-flank-n`) synteny gatekeepers |
| **7. Hybrid Introgression (Adaptive Reticulation)** | Congeneric or closely related species within porous reproductive barrier (`<5–15 Ma`) | Interspecific fertilization + meiotic homologous crossover during repeated backcrossing | **Preserves collinear allelic synteny** (`A–B–C–D`) and native exon–intron architecture across donor & recipient | Shallow topological swap within genus/family; asymmetric `ABBA–BABA` ($D \neq 0$) over megabase haplotype blocks | Immediately functional native promoter & splicing; adaptive selective sweeps | Filtered out of cross-kingdom HGT scans via taxonomic rank boundary (`-txr` / `ancestor_of_receptor`) |
| **8. Incomplete Lineage Sorting (`ILS` / Deep Coalescence)** | Closely spaced speciation triads ($\Delta t \lesssim 2 N_e$ generations) | Retention and random sorting of ancestral allelic polymorphism without *any* horizontal DNA transfer | Strict orthologous chromosomal synteny (`1:1` positional orthologs) across all three sister lineages | Shallow triplet discordance with **strictly symmetric** minor tree frequencies ($n_{\text{ABBA}} \approx n_{\text{BABA}}, D \approx 0$) | Standard vertical housekeeping or tissue expression | Eliminated by taxonomic rank separation (`-txr`), high `AI`/`hU`/`hBL` gates, and `IQ-TREE` RELL AU tests |

*Table 1.2. Diagnostic 8-category × 7-criterion evolutionary and computational boundary matrix distinguishing vertical deep coalescence and shallow reticulation from endosymbiotic, intracellular, viral, and strict exogenous horizontal gene transfer.*

---

### 1.3 Prokaryotic HGT Machinery: Macromolecular Conduits, Mobile Genetic Elements, and Intracellular Defense Barriers

Prokaryotes lack a nuclear envelope, reproduce clonally by binary fission without a segregated multicellular soma, and inhabit high-density polymicrobial biofilms ($10^8\text{–}10^{11}\text{ cells cm}^{-3}$ in soils, marine particles, rhizospheres, and animal guts). Over 3.8 billion years, Bacteria and Archaea have evolved an extraordinary repertoire of macromolecular nanomachines that actively import, package, or inject DNA across lipid membranes, countered by multi-layered innate and adaptive nucleic-acid immune systems (Figure M1, Panel B).

#### 1.3.1 Natural Transformation and Competence Regulons

**Natural transformation**—documented experimentally in `>85` bacterial and archaeal species across Pseudomonadota, Bacillota, Actinomycetota, Cyanobacteriota, Deinococcota, and Euryarchaeota/Thermoproteota—is unique among HGT pathways because **the entire uptake and recombination apparatus is encoded on the recipient host chromosome** rather than on a selfish mobile element. Because expressing surface pili and inner-membrane pores imposes energetic and envelope stress costs, competence is tightly gated by physiological quorum-sensing and stress regulons:
- In *Bacillus subtilis*, nutrient exhaustion activates a stochastic bistable positive-feedback switch centered on master transcription factor **`ComK`**, arresting cell division in `~10–20%` of cells ("K-state" persisters) so incoming DNA can repair damaged templates or introduce adaptive alleles while sibling cells continue dividing.
- In *Streptococcus pneumoniae*, extracellular accumulation of Competence-Stimulating Peptide (`CSP`, encoded by `comC`) triggers the `ComDE` two-component histidine kinase cascade and alternative sigma factor `SigX` (`ComX`), synchronizing population-wide competence pulses—often paired with **fratricide** (bacteriocin/lysin release that lyses non-competent neighbors to harvest homologous and heterologous environmental `eDNA`).
- In *Vibrio cholerae*, insoluble crustacean **chitin** surfaces simultaneously induce `TfoX` and quorum regulator `HapR`, co-activating both the Type IV competence pilus and a **Type VI Secretion System (`T6SS`)** molecular spear that punctures adjacent bacteria to capture freshly released genomic DNA!

At the macromolecular level, transformation proceeds across five conserved mechanical steps (save in *Helicobacter pylori*, which co-opted a `ComB` Type IV secretion-like uptake system):
1. **Capture & Periplasmic Retraction**: Dynamic extension and ATPase-driven (`PilT`) retraction of Type IV competence pili (or pseudopili in Gram-positives) pull double-stranded extracellular `eDNA` across the outer membrane secretin pore (`PilQ`) or thick peptidoglycan meshwork (`>100 pN` stall force).
2. **Receptor Binding & Single-Strand Nucleolytic Processing**: The periplasmic/membrane-anchored DNA receptor **`ComEA`** binds incoming dsDNA, while a dedicated membrane endonuclease (**`EndA`** in *S. pneumoniae*, **`NucA`** in *B. subtilis*) degrades the non-translocated strand into nucleotides, threading a single $3' \to 5'$ **`ssDNA`** strand through the conserved polytopic inner-membrane channel **`ComEC`**, powered cytoplasmically by the `DEAD`-box-like translocase **`ComFA`**.
3. **Cytoplasmic Protection (`SSB` & `DprA`)**: Because naked cytoplasmic `ssDNA` is rapidly destroyed by host exonucleases—and because single-stranded entry notably bypasses most dsDNA-cleaving Type II restriction endonucleases!—incoming `ssDNA` is immediately coated by single-stranded DNA-binding protein (`SSB`) and Competence-specific DNA Processing Protein A (**`DprA`**), which displaces `SSB` and loads the recombinase **`RecA`**.
4. **Homologous vs. Homology-Facilitated Illegitimate Integration**: `RecA` polymerizes along the incoming `ssDNA` to scan the host nucleoid for sequence identity. Pure homologous allelic replacement drops **log-linearly** with donor–recipient sequence divergence $d$ due to mismatch-sensing rejection by `MutS`/`MutL` and Minimal Efficient Processing Segment (`MEPS`, `~20–30 bp` exact identity) requirements:

$$\log_{10} R(d) \approx \log_{10} R_0 - \beta \, d \qquad (\beta \approx 15\text{–}25 \text{ per unit nucleotide divergence})$$

Crucially, however, completely novel xenogeneic operons bypass this barrier via **homology-facilitated illegitimate recombination (`HFIR`)**: a single conserved flanking anchor (such as a shared tRNA gene, rRNA operon, or insertion sequence `IS` element) nucleates `RecA` strand invasion on one end while microhomology/replication-template switching captures several kilobases of non-homologous cargo adjacent to it!

#### 1.3.2 Bacteriophage Transduction (Generalized, Specialized, and Lateral) and Prophage Morons

With an estimated $10^{31}$ virions in Earth's biosphere driving $\sim 10^{23}$ infections per second, caudoviral bacteriophages (`Caudoviricetes`) and archaeal viruses constitute a planet-scale nucleic-acid shuttle network operating through four distinct mechanisms:
1. **Generalized Transduction**: During lytic packaging of `pac`-type headful phages (e.g., *Salmonella* `P22`, *E. coli* `P1`, *Bacillus* `SPP1`), the phage terminase complex (`TerS`/`TerL`) occasionally recognizes pseudo-`pac` sites on fragmented host chromosomes or plasmids, stuffing a capsid full of pure host genomic DNA (`~40–100 kb`). Upon lysis, this **transducing particle** injects intact host DNA directly into the cytoplasm of a new cell without carrying any viral lytic genes.
2. **Specialized Transduction**: Temperate phages integrating site-specifically into host chromosomes (such as coliphage $\lambda$ inserting between `gal` and `bio` via `Int` at `attB`/`attP`) occasionally undergo imprecise aberrant excision upon `SOS` induction, generating chimeric phage genomes carrying adjacent host loci (`gal` or `bio`) packaged at high titer.
3. **Lateral Transduction**: Discovered by Chen et al. (2018) in *Staphylococcus aureus* temperate `pac` prophages, delayed excision allows bidirectional *in situ* viral theta replication (`ori`) and `TerS`-initiated headful packaging **while the prophage is still covalently integrated inside the bacterial chromosome**. Processive headful packaging marches unimpeded for several capsid lengths (`>200–300 kb`) downstream into native host chromosomal genes at frequencies **`1,000-fold` higher** than classical generalized transduction, turning large chromosomal sectors into hyper-mobile genetic avenues!
4. **Lysogenic Conversion and Prophage "Morons"**: Integrated prophages frequently carry **"moron" cassettes** ("more DNA," Hendrix et al. 2000)—autonomous transcription units flanked by their own promoter and $\rho$-independent terminator that are dispensable for the phage lytic cycle yet confer immediate ecological fitness on the lysogen (including Shiga toxins `Stx1/2`, cholera toxin `CTXφ`, diphtheria `tox`, `SopE` Type III effectors, `O`-antigen LPS-modifying enzymes that block superinfection, and marine cyanophage photosystem II `psbA`/`psbD` auxiliary metabolic genes).

#### 1.3.3 Conjugation: Self-Transmissible Plasmids and Integrative Conjugative Elements (`ICEs`)

Whereas transformation and phage transduction are normally limited to DNA payloads of `10–150 kb` and narrow host-receptor tropisms, **conjugation** mediates protected, contact-dependent transfer of `10 kb` to **`>1.5 Mb`** (megaplasmids and chromids) across vast phylogenetic distances—including from Proteobacteria directly into Gram-positive bacteria, yeasts, filamentous fungi, and plant nuclei (*Agrobacterium* `VirB/D4` T-DNA delivery!). Conjugative machinery resides on two interconvertible element classes: autonomous **conjugative plasmids** (`F`, `RP4`/`RK2`, `Ti`, `pXO1`) and chromosomally integrated **Integrative and Conjugative Elements (`ICEs`**, e.g., *Vibrio* `SXT/R391`, *Enterococcus*/*Bacillus* `Tn916`, *Mesorhizobium* `ICEMlSymR7A`, which outnumber conjugative plasmids across sequenced bacterial chromosomes!).

For an `ICE`, activation (typically via `SOS` DNA-damage cleavage of a `cI`-like repressor or cell-density quorum sensing) triggers tyrosine or serine site-specific recombinase (`Int`) + excisionase (`Xis`) excision of a circular dsDNA intermediate via `attL × attR → attP + attB`. Transfer then proceeds identically for plasmids and excised `ICEs`:
1. The **relaxosome** assembles at the origin of transfer (`oriT`), where the catalytic **relaxase** (`TraI` / `VirD2` `HUH` endonuclease domain) cleaves a specific single-strand `nic` site and remains covalently attached via a $5'$-phosphotyrosine linkage to the displaced T-strand (`ssDNA`).
2. A hexameric ATPase **Type IV Coupling Protein (`T4CP`**, `TraD` / `VirD4`) docks the relaxase–`ssDNA` nucleoprotein complex onto the cytoplasmic base of a cell-envelope-spanning **Type IV Secretion System (`T4SS`**, `12–25+` subunits including `VirB1–VirB11` or `Tra` homologs and conjugative pilus).
3. As **rolling-circle replication (`RCR`)** regenerates the donor dsDNA copy, the `relaxase–ssDNA` complex is pumped through the `T4SS` mating channel into the recipient cytoplasm, where the relaxase recircularizes `oriT`, complementary strand synthesis regenerates `dsDNA` (briefly inducing a transient recipient `SOS` pulse that activates integron `IntI` cassette shuffling!), and `ICE` integrase inserts the element into a conserved recipient chromosomal `attB` hotspot (commonly the $3'$ end of a conserved tRNA gene, ensuring host-range ubiquity across phyla). Even non-conjugative plasmids and **Mobilizable Genomic Islands (`MGIs`)** carrying only a minimal `oriT` hitched onto co-resident `T4SS` pores in *trans*.

#### 1.3.4 Gene Transfer Agents (`GTAs`), Outer-Membrane Vesicles (`OMVs`), and Nanotubes

Three non-canonical prokaryotic pathways bridge gaps where transformation, phages, and conjugation are absent:
- **Gene Transfer Agents (`GTAs`)**: First discovered in the purple non-sulfur $\alpha$-proteobacterium *Rhodobacter capsulatus* (`RcGTA`, Marrs 1974) and subsequently characterized across Alphaproteobacteria (*Bartonella* `BaGTA`), Spirochaetota (*Brachyspira*), Desulfobacterota, and Euryarchaeota (*Methanococcus voltae* `VTA`), `GTAs` are **domesticated, host-controlled phage-tail/capsid particles** whose structural gene cluster (~15 kb) is permanently wired into host global regulatory networks (`CtrA` cell-cycle phosphorylation, `GafA` direct activator, `LexA`/stringent response). Crucially, `RcGTA` capsids have a head capacity of only **`~4.0–4.5 kb`** (`~14 kb` in `BaGTA`)—physically *too small* to package their own `15 kb` encoding operon! Instead, a small subpopulation (`1–3%`) of stationary-phase cells altruistically lyses to release millions of particles stuffed with **completely random `4.5 kb` fragments of the entire host genome**, functioning purely as a dedicated population-level DNA-sharing nanomachine without viral selfishness.
- **Extracellular / Outer-Membrane Vesicles (`OMVs` and Archaeal `EVs` / " Vesiduction")**: Both Gram-negative bacteria (`OMVs`, `20–250 nm` proteolipid blebs), Gram-positive bacteria (`MVs`), and hyperthermophilic Archaea (*Thermococcus*, *Sulfolobus* `ESCRT`-budded `EVs`, termed **vesiduction** by Soler et al. 2015) encapsulate chromosomal fragments, intact plasmids, and viral genomes inside lipid bilayers. Because vesicle membranes shield nucleic acids from boiling temperatures, extreme acidity, and extracellular DNases (`DNase I`), vesiduction preserves high-molecular-weight DNA across harsh marine hydrothermal vents and host mucosal surfaces, delivering cargo by direct membrane fusion independent of pilus or phage receptors.
- **Intercellular Cytoplasmic Nanotubes & Chronic Filamentous Extrusion**: Direct membranous tubular bridges (`30–130 nm` diameter, Dubey & Ben-Yehuda 2011) connecting neighboring cells within dense multispecies biofilms allow direct cytoplasmic exchange of non-conjugative plasmids and proteins across *Bacillus*, *Staphylococcus*, and *Escherichia* species.

#### 1.3.5 Prokaryotic Innate/Adaptive Immunity and Xenogeneic Silencing

If prokaryotic HGT conduits operated unchecked, chromosomes would succumb rapidly to lytic phage destruction and metabolic collapse from parasitic transposons. Prokaryotic HGT rates therefore reflect a dynamic evolutionary tug-of-war against four intracellular barriers:
1. **Restriction–Modification (`R–M`, Types I–IV)**: Sequence-specific methyltransferases stamp native chromosomal motifs (`m6A`, `m4C`, `m5C`) as "self," while cognate restriction endonucleases cleave unmethylated incoming `dsDNA` (or, in Type IV `McrBC`, cleave foreign hydroxymethylated/methylated DNA). Notably, `R–M` cleavage generates recombinogenic DNA ends (`Chi` sites activated via `RecBCD`) that can *paradoxically stimulate* short-patch mosaic recombination while blocking whole-plasmid survival!
2. **Adaptive `CRISPR–Cas` Immunity (Classes 1 & 2, Types I–VI)**: Cas1–Cas2 integrases capture short (`28–40 bp`) protospacer fragments from invading phages and conjugative plasmids into chromosomal `CRISPR` arrays; transcribed `crRNAs` guide effector nucleases (`Cascade–Cas3`, `Cas9`, `Cas12`, `Cas13`) to cleave matching foreign nucleic acids upon re-entry—empirically explaining why clinically multidrug-resistant *Enterococcus faecalis* and *Klebsiella pneumoniae* lineages frequently lose functional `CRISPR–Cas` loci under intense antibiotic selection for plasmid acquisition.
3. **Cyclic-Oligonucleotide & SMC Anti-Plasmid Defenses (`CBASS`, `Thoeris`, `Wadjet`, `Lamassu`)**: Pangenomic "defense islands" encode >100 recently discovered innate systems; notably, **`Wadjet`** (`JetABCD`, Deep et al. 2022) utilizes an SMC condensin ring that specifically senses the closed-circular topology of small foreign plasmids (`<50–100 kb`) and extrudes DNA until `JetD` cleaves the plasmid, selectively sparing the megabase host chromosome.
4. **Xenogeneic Silencing (`H-NS`, `Lsr2`, `MvaT`, `Rok`)**: Foreign horizontally acquired islands typically exhibit lower `G+C` content (`AT-rich`) than the host core genome. Nucleoid-associated xenogeneic silencers (such as **`H-NS`** in Enterobacteria, Navarre et al. 2006; **`Lsr2`** in Mycobacteria; **`Rok`** in *Bacillus*) polymerize selectively along narrow-minor-groove `AT-rich` DNA tracts, silencing spurious toxic transcription from newly arrived foreign promoters (`σ70` traps) *until* host regulatory transcription factors evolve counter-silencing binding sites to deploy the new operon exclusively under adaptive stress!

---

### 1.4 Eukaryotic HGT Barriers and Entry Gateways: Overcoming Weismann's Barrier via Germline Weak Links and Nuclear DSB Capture

Compared to a free-living bacterium, a complex eukaryote presents a formidable multi-tier fortress against exogenous DNA fixation (Figure M1, Panel C):
1. **Cell-Surface & Endomembrane Compartmentalization**: Rigid cell walls (cellulose/pectin/lignin in plants, chitin/$\beta$-glucan in fungi, alginates in brown algae) or mucosal epithelia block naked macromolecular entry, while endocytosed cargo is routed rapidly to acidic, DNase-II-rich phagolysosomes (`pH 4.5–5.0`).
2. **The Double-Membrane Nuclear Envelope**: Even if foreign DNA escapes into the cytosol (where `cGAS–STING` or cytosolic pattern-recognition sensors in animals monitor stray `dsDNA`), it must traverse **Nuclear Pore Complexes (`NPCs`)** (`~9–40 nm` gated channel) or await mitotic open nuclear-envelope breakdown (`NEBD`) to contact host chromosomes.
3. **Chromatin Architecture & Eukaryotic Transcriptional Gating**: Foreign DNA integrated into compact heterochromatin (`H3K9me2/3`, `5mC` symmetric/CHH DNA methylation via `RdDM` RNA-directed DNA methylation in plants) is silenced transcriptionally, and raw prokaryotic operons lack eukaryotic `RNA Polymerase II` core promoters, `5' m7G` capping signals, spliceosomal introns, Kozak translation initiation contexts, and `3' poly(A)` cleavage signals.
4. **August Weismann's Soma–Germline Barrier (1892)**: In bilaterian metazoans with **preformation** (early embryonic specification and physical sequestration of primordial germ cells `PGCs`, as in vertebrates, dipterans, and nematodes), a gene integrated into a somatic gut, leaf, gill, or skin cell perishes unconditionally upon death of the individual. Only integrations entering a totipotent zygote, germline stem cell, meiocyte, or gamete can enter the transgenerational population pool.

Why, then, do chromosome-scale phylogenomic censuses uncover thousands of synteny-verified, deeply domesticated exogenous HGTs across plants, fungi, stramenopiles, protists, rotifers, nematodes, and arthropods—and comparatively few (though non-zero, e.g., fish antifreeze proteins and transposon/viral acquisitions) in jawed vertebrates? The answer lies in the convergence of **life-cycle germline permeability** with **five ecological intimacy conduits** and **universal nuclear double-strand break (`DSB`) repair**.

#### 1.4.1 The Unicellular, Early-Embryonic, and Sporic "Weak-Link" Hypothesis

Formulated systematically by Jinling Huang (2013), the **"Weak-Link" model** recognizes that nearly *all* eukaryotic lineages—even macroscopic vascular plants, kelps, fungi, and broadcast-spawning marine invertebrates—pass obligatorily through exposed unicellular or undifferentiated totipotent bottlenecks where Weismann's barrier vanishes entirely:
- **Unicellular & Colonial Eukaryotes (Protists, Microalgae, Yeasts)**: Every cell *is* the germline; a single nuclear integration in *Chlamydomonas*, *Cyanidioschyzon*, *Galdieria*, *Saccharomyces*, or a diatom propagates immediately to all clonal and sexual descendants.
- **Late / Epigenetic Germline Specification (`Epigenesis`) in Land Plants, Fungi, Macroalgae, and Basal Metazoans**: Unlike mammals, **land plants do not sequester a dedicated embryonic germline**! Instead, pluripotent stem cells in the **Shoot Apical Meristem (`SAM`, specifically the sub-epidermal `L2` layer)** divide vegetatively for years or centuries—exposed continuously to endophytic bacteria, fungi, viruses, and vascular sap—before differentiating *de novo* into floral sporogenous tissue (`microspore` and `megaspore` mother cells). Furthermore, non-vascular bryophytes (*Physcomitrium*, *Marchantia*), lycophytes, and ferns spend half their life cycle as **free-living, naked haploid gametophytes** growing directly on microbe-saturated soil films, while seed plants extend naked, rapidly endocytosing **pollen tubes** across stigma exudates colonized by epiphytic microbes (and in artificial biotechnology, *Agrobacterium* floral-dip transformation of *Arabidopsis* succeeds precisely by targeting accessible female ovule gametophytes prior to fertilization!). Similarly, fungi propagate from any hyphal tip or spore, and sponges, cnidarians (*Hydra*), acoels, and planarians regenerate germ cells directly from adult multipotent somatic stem cells (`archaeocytes`, `i-cells`, `neoblasts`).
- **External Fertilization, Spores, and Early Cleavage Embryos**: Even in preformationist aquatic animals (teleost fishes, echinoderms, mollusks), externally spawned gametes and early blastomeres come into direct contact with dense marine microbial/viral assemblages—a vulnerability dramatically illustrated by Herring-to-Smelt lateral transfer of the **type II antifreeze protein (`AFP`)** locus via sperm-mediated/fertilization DNA adherence during overlapping mass spawning events (Graham & Davies 2021)!

#### 1.4.2 The Five Ecological & Vectorial Entry Conduits into Eukaryotic Cells

1. **W. Ford Doolittle's (1998) Phagotrophic "You Are What You Eat" Gene-Transfer Ratchet**: Across phagotrophic and mixotrophic protists (amoebozoans, excavates, alveolates, stramenopiles, chlorarachniophytes, basal prasinophyte/streptophyte relatives), cells engulf thousands of bacterial and microeukaryotic prey daily into phagosomes. Although >99.9999% of prey DNA is digested completely, occasional phagolysosomal membrane rupture releases partially digested donor DNA fragments adjacent to the single cell's nucleus. Because prey intake recurs relentlessly over millions of generations, Doolittle proved mathematically that an irreversible **directional ratchet** steadily accumulates adaptive prey enzymes inside the predator's nuclear genome—explaining why phagotrophic mixotrophs and free-living amoebae (*Acanthamoeba*, *Dictyostelium*) harbor substantially higher recent bacterial HGT influxes than walled osmotrophs.
2. **Parasitic Haustoria and Piercing-Sucking / Galling Vascular Bridges**: When cell walls bar phagocytosis, direct cytoplasmic or vascular plumbing creates an alternative superhighway. Parasitic angiosperms such as witchweed (*Striga hermonthica*, *Orobanchaceae*), dodder (*Cuscuta australis* / *C. campestris*, *Convolvulaceae*), and endoparasitic *Rafflesiaceae*/*Sapria* penetrate host xylem and phloem via specialized invasive organs called **haustoria**, forming inter-specific plasmodesmatal bridges across which mRNAs, small RNAs, transposons, and megabases of genomic DNA traffic bidirectionally (Mower et al. 2004; Yang et al. 2019; Cai et al. 2021—with *Sapria himalayana* acquiring >1.2% of its expressed nuclear genes from Tetrastigma liana hosts, complete with host introns!). Analogously, phloem-feeding whiteflies (*Bemisia tabaci*), gall midges, and vascular-wilt fungi (*Verticillium*) maintain prolonged, intimate macromolecular exchange with living plant cells.
3. **Rhizosphere, Endophyte, Arbuscular Mycorrhizal (`AMF`), and Natural *Agrobacterium* (`cT-DNA`) Intimacy**: Land plant evolution unfolded inside dense microbial symbioses: ~450-Myr-old **arbuscular mycorrhizal fungi (`Glomeromycotina`)** invaginate cortical plasma membranes into finely branched arbuscules separated only by a peri-arbuscular matrix (`PAM`), nitrogen-fixing rhizobia and actinorhizal *Frankia* colonize intracellular symbiosomes, and bacterial/fungal endophytes inhabit meristematic intercellular spaces (`apoplast`). Most remarkably, soil *Agrobacterium*/*Rhizobium* species possess natural inter-kingdom `T4SS` machinery (`VirB1–11`/`VirD4`) coupled to `VirD2` and `VirE2` proteins carrying **eukaryotic Nuclear Localization Signals (`NLS`)** that actively escort T-strand `ssDNA` through plant `Importin-α` and nuclear pores! Comparative genomics has uncovered naturally integrated **cellular T-DNAs (`cT-DNAs`)** fixed across `>7%` of dicotyledonous plant genera—including cultivated sweet potato (*Ipomoea batatas*, Kyndt et al. 2015), *Nicotiana*, *Linaria*, *Camellia* tea, and *Parasponia*! Furthermore, obligately intracellular germline endosymbionts—most notably **`Wolbachia pipientis`** residing directly inside insect and filarial nematode oocytes—deposit large chromosomal segments (`kb` to nearly complete `>1 Mb` *Wolbachia* genomes in *Drosophila ananassae*, *Callosobruchus chinensis*, and *Brugia malayi*, Hotopp et al. 2007) directly into host germline nuclei.
4. **Giant Viruses (`Nucleocytoviricota`) and Endogenized Polydnavirus Shuttles**: Nucleocytoplasmic large DNA viruses (`NCLDVs`—*Mimiviridae*, *Phycodnaviridae*, *Pandoraviridae*, *Marseilleviridae*) infect algae, amoebae, and basal metazoans, establishing massive cytoplasmic or nuclear **viral factories** (`0.3–2.5 Mb` genomes encoding `300–2,500` proteins) where viral, host, and co-infecting bacterial endosymbiont DNA replicate side-by-side. Giant viruses routinely capture host and bacterial metabolic genes (histones, rhodopsins, fermentation enzymes, sphingolipid synthases, glycosyltransferases) and subsequently endogenize massive **Giant Endogenous Viral Elements (`GEVEs`, up to `>1.5 Mb` in green algae such as *Chlamydomonas*, *Monodopsis*, and *Klebsormidium*, Moniruzzaman et al. 2020)** into host chromosomes—acting as high-capacity cross-kingdom genetic ferries. In terrestrial arthropods, parasitoid wasps (*Braconidae*, *Ichneumonidae*) domesticated ancient nudiviruses/large DNA viruses into **polydnaviruses** that inject circular dsDNA circles directly into lepidopteran caterpillar hosts—occasionally integrating permanently into lepidopteran germlines when parasitized larvae survive!
5. **Transposable Element (`TE`) Hitchhiking and Anhydrobiotic Chromatin Shattering**: Selfish eukaryotic mobile elements—particularly `Maverick`/`Polinton` self-synthesizing DNA transposons (encoding retroviral-like integrases and viral capsid proteins), rolling-circle `Helitrons`, `BovB` non-LTR retrotransposons (shuttled between reptiles and ruminants via blood-feeding ticks!), and `LTR` retrotransposons (whose reverse transcriptase occasionally template-switches onto foreign cytosolic mRNAs, producing intronless **processed cDNA pseudogenes/retrogene HGTs**)—routinely cross species barriers and carry captured flanking host/microbial ORFs as passenger cargo. An extreme physical gateway occurs in **anhydrobiotic organisms** such as bdelloid rotifers (*Adineta vaga*, Gladyshev et al. 2008): repeated cycles of complete desiccation shatter germline chromosomes into hundreds of double-strand breaks while disrupting cell membranes; upon rehydration, hyper-efficient DNA repair stitches environmental bacterial, fungal, and plant DNA fragments directly into repaired bdelloid telomeric/subtelomeric regions (`~8–10%` of expressed genes).

#### 1.4.3 Nuclear Double-Strand Break (`DSB`) Patching via `c-NHEJ` and `Polθ-MMEJ`

Regardless of which ecological gateway delivers exogenous nucleic acid to the eukaryotic nucleus, eukaryotes lack universal bacterial `ComEC`/`RecA` natural transformation regulons, and foreign cross-kingdom DNA shares virtually **zero long-tract sequence homology** with host chromosomes. How, then, is non-homologous foreign DNA covalently ligated into a eukaryotic chromosome? Landmark yeast and plant DSB-capture experiments (Ricchetti, Fairhead & Dujon 1999; Salomon & Puchta 1998; Lloyd & Timmis 2011) proved that eukaryotic chromosomes act as passive **"molecular flypaper"** during the repair of spontaneous **Double-Strand Breaks (`DSBs`)** caused by replication-fork collapse, reactive oxygen species (`ROS`), UV radiation, or transposon excision:
- **Canonical Non-Homologous End Joining (`c-NHEJ`)**: The ring-shaped **`Ku70/Ku80`** heterodimer binds exposed host chromosomal DSB ends as well as linear exogenous `dsDNA` fragments (or reverse-transcribed `cDNA`), recruiting `DNA-PKcs`/`Artemis` end-processing nucleases and the **`XRCC4–XLF–DNA Ligase IV`** complex to covalently seal blunt or `1–4 bp` cohesive overhangs, sandwiching the foreign fragment directly between the two broken ends of the native host chromosome.
- **Microhomology-Mediated End Joining (`MMEJ` / `Polθ`-mediated `alt-EJ`)**: When `5' \to 3'` resection (`MRN–CtIP`) exposes short single-stranded $3'$ tails, **DNA Polymerase $\theta$ (`Polθ`)** aligns chance **`2–8 bp` microhomologies** between the host break end and the invading foreign DNA, frequently synthesizing short templated **"filler DNA" (`T-DNA`-like `5–50 bp` micro-duplications)** at the integration junctions—leaving an indelible molecular scar flanking newly integrated `NUPTs`, `NUMTs`, `cT-DNAs`, and exogenous `HGTs`.

> [!TIP]
> **Direct Algorithmic Consequence for `HGTstart` Step-2 Decontamination:** Because `c-NHEJ` and `Polθ-MMEJ` paste foreign DNA into *interior breaks of pre-existing host chromosomes*, every genuine nuclear HGT locus becomes **physically locked inside a contiguous colinear block of vertically inherited host genes** (`[Host Flank −2] — [Host Flank −1] — [Integrated HGT] — [Host Flank +1] — [Host Flank +2]`). By contrast, an unintegrated microbial cobiont cell co-sequenced in tissue extract assembles as a standalone contig whose *entire* gene neighborhood matches bacteria or fungi (`scaffold_foreign_best_hits ≥ 50%`) or sits tethered across an artificial `≥10-N` scaffolding gap. Requiring verified host-rank (`-txr`) flanking genes on both sides (`-flank-n 1..3`) with `≥10-N` gap-breaking translates the molecular biology of nuclear DSB capture directly into a **100% cobiont-proof computational gatekeeper** (`0 / 305` bacterial decoys across `38` regimes; `848 / 848` cobiont proteins and `451 / 451` contaminant fungal scaffolds rejected).


---

## Chapter 2: Post-Transfer Sequence Amelioration, Intronization, and Transcriptomic Domestication

Chromosomal integration across a double-strand break is merely the opening instant—not the completion—of horizontal gene transfer. A freshly ligated prokaryotic open reading frame sitting inside a eukaryotic nucleus (or an archaeal enzyme dropped into a Gram-negative γ-proteobacterium) is a molecular stranger: its base composition and synonymous codon preferences reflect the mutational bias and tRNA isoacceptor pool of a distant donor phylum; it lacks host `RNA Polymerase II` core promoter architecture, $5'$ Kozak translation initiation signals, spliceosomal introns, $3'$ cleavage/polyadenylation motifs, and organellar targeting presequences; and unbridled expression of its polypeptide risks misfolding, ATP exhaustion, or metabolic interference. Consequently, the overwhelming majority of newly integrated foreign DNA fragments decay rapidly into non-coding debris. Those rare acquisitions that survive pass through a multi-stage evolutionary metamorphosis—spanning **initial selective sieving**, **synonymous nucleotide amelioration**, **structural eukaryotization**, and **nonlinear transcriptomic canalization** over hundreds of millions of years (Figure M2). Understanding the exact mathematical laws of this domestication lifecycle is essential both for interpreting `HGTstart`'s downstream characterization modules (`blocks/codonUsage`, `blocks/intron`, and `blocks/compare`) and for understanding why naive composition-based HGT detectors fail catastrophically on ancient transfers (Part II, Chapter 4).

![Figure M2. Post-Transfer Sequence Amelioration, Intronization, and Transcriptomic Domestication (0–1,500 Ma)](figures/Fig_M02_Post_Transfer_Domestication_Lifecycle.png)

*Figure M2. Quantitative lifecycle of post-transfer sequence amelioration, structural eukaryotization, and transcriptomic domestication across `0–1,500 Ma`. **(A)** Six-stage progression from raw single-exon DSB capture (`Stage I`) through host `TSSUP`/`TSSDOWN` promoter and UTR co-option (`Stage II`), spliceosomal `U2` `GT–AG` intronization (`Stage III`), exon-shuffled N-terminal `cTP`/`mTP` organellar retargeting (`Stage IV`), synonymous `GC3s` and codon usage convergence (`Stage V`), and constitutive network integration (`Stage VI`). **(B)** Empirical convergence across `123` Archaeplastida genomes (`43,420` `CORE` vs. `9,881` `HGT` loci): median `GC3s` decays monotonically from `0.612` (`Donor Homologs`) to `0.491` (`Recent HGT ≤300 Ma`) and `0.391` (`Ancient HGT >300 Ma`), reaching statistical indistinguishability from `Host CORE` (`0.398`, Mann–Whitney $P = 0.100$, ns), while spliceosomal intron prevalence rises from `0%` in prokaryotic donors to `40%` (Glaucophyta+Rhodophyta), `84%` (Chlorophyta), and `80%` (Streptophyta). **(C)** Universal expression–evolutionary rate (`E–R`) anticorrelation across continuous pairwise Yang–Nielsen $K_s \in [0, 4]$ (`n = 30,228` observations across `8/8` negative-slope donor clades, pooled $\text{slope} = -0.72, R^2 = 0.260, P < 10^{-99}$) paired with GO-matched dynamic regulatory gating (`2.83×` higher condition `CV` and `1.93×` higher specificity in `HGT` vs. `CORE` across `1,440` shared GO terms in `73` species / `4,872` RNA-seq runs). **(D)** AIC/BIC-optimal nonlinear exponential transcriptomic maturation curve ($y = 2.89 + 0.034 \exp[(t - 1000)/98.8]$, $\Delta\text{AIC} = -46.6$ vs. linear, $n = 6,535$ bounded geological midpoints), alongside post-WGD single-copy dosage retention (`79.6%` single-copy) and cellular `NAD⁺/NADP⁺` material–energy redox homeostasis uncovered by *Arabidopsis* `37–117 Ma` knockout proteomics.*

---

### 2.1 The Selective Sieve Following Integration: Neutral Drift, Cytotoxic Hazards, Length Filtering, and Dosage Balance

Every physical horizontal integration begins inside a single haploid or diploid chromosome of a single individual—representing an initial population allele frequency of $p_0 = \frac{1}{N}$ (haploid) or $p_0 = \frac{1}{2N}$ (diploid, with effective population size $N_e$). Under Motoo Kimura's diffusion approximation, if the newly inserted locus confers an additive per-generation selective advantage (or cost) $s$ in a diploid population of effective size $N_e$, its ultimate fixation probability $u(s)$ is:

$$u(s) = \frac{1 - e^{-2s}}{1 - e^{-4 N_e s}} \;\approx\; \begin{cases} \dfrac{1}{2 N} & \text{if } |4 N_e s| \ll 1 \text{ (effectively neutral)} \\[8pt] 2s \, \dfrac{N_e}{N} & \text{if } s > 0 \text{ and } 4 N_e s \gg 1 \text{ (adaptive capture)} \\[8pt] \dfrac{2|s|(N_e/N)}{e^{4 N_e |s|} - 1} \to 0 & \text{if } s < 0 \text{ and } 4 N_e |s| \gg 1 \text{ (purged toxicity)} \end{cases}$$

This equation exposes an immediate asymmetry between prokaryotes and multicellular eukaryotes, and explains the stringent biological filters that shape surviving HGT repertoires:

#### 2.1.1 Neutral Pseudogenization Decay vs. Immediate Cytotoxicity

If a newly inserted foreign open reading frame lacks a functional host promoter (`TPM = 0`), its coding sequence is invisible to purifying selection ($s \approx 0$). While drifting stochastically over an expected fixation time of $\bar{t}_{\text{fix}} \approx 4 N_e$ generations, the silent ORF is bombarded by spontaneous point substitutions (at rate $\mu_{\text{sub}}$ per bp per generation, where roughly $4.5\%$ of random codon changes create `TAA`/`TAG`/`TGA` nonsense stops) and small frame-disrupting insertions/deletions (at rate $\mu_{\text{indel}}$, typically `0.05–0.15` $\mu_{\text{sub}}$ with strong deletion bias in both bacteria and eukaryotes). For an ORF of nucleotide length $3 L_{\text{aa}}$, the expected **intact-coding half-life** under pure neutral drift is:

$$\tau_{1/2}^{\text{ORF}} = \frac{\ln 2}{3 L_{\text{aa}} \left(0.015\,\mu_{\text{sub}} + \frac{2}{3}\mu_{\text{indel}}\right)}$$

For a typical `350 aa` (`1,050 bp`) enzyme at $\mu_{\text{sub}} \approx 5 \times 10^{-9}$ per site per generation and $\mu_{\text{indel}} \approx 5 \times 10^{-10}$, $\tau_{1/2}^{\text{ORF}} \approx 1.3 \times 10^6$ generations (`~1–5 Myr` in short-lived herbs or algae)—meaning any unexpressed foreign insertion that does not capture a functional promoter and enter purifying selection within its first few million years is irreversibly shredded into unrecognizable intergenic pseudogene fragments (just as observed for >99% of `NUMTs` and `NUPTs`).

Conversely, *premature* high-level constitutive transcription of an unadapted foreign gene frequently triggers severe negative selection ($4 N_e s \ll -10$), as demonstrated experimentally by Sorek et al. (2007) when cloning `246,045` genes from `79` prokaryotic genomes into *Escherichia coli* to map horizontal **barriers to transferability**:
1. **Translational Sequestration & Ribosome Stalling**: Foreign mRNAs rich in rare host codons stall elongating ribosomes, depleting free initiation complexes and triggering `tmRNA`/ribosome-quality-control (`RQC`) stress while burning `~4 high-energy phosphate bonds (ATP/GTP)` per polymerized amino acid.
2. **Proteotoxic Misfolding & Membrane Disruption**: Polypeptides evolved for a hyperthermophilic, halophilic, or chaperone-assisted donor cytoplasm frequently misfold in the host cytosol, exposing hydrophobic patches that nucleate cytotoxic aggregates, trigger the Unfolded Protein Response (`UPR`), or perforate inner/organellar lipid bilayers (accounting for widespread unclonability of foreign multi-pass transmembrane proteins).
3. **Metabolic Intermediate Toxicity & Cofactor Depletion**: Splicing a single foreign enzyme into an unprepared metabolic network can drain essential central precursors (e.g., `PRPP`, `glutamate`, `acetyl-CoA`), accumulate dead-end reactive aldehydes/peroxides, or short-circuit cellular `NAD⁺/NADP⁺` redox ratios.

#### 2.1.2 The Length-Dependent Fixation Filter

Both neutral DSB capture mechanics and early translational energetics impose a powerful **length-dependent sieve** favoring compact, modular open reading frames during initial cross-kingdom transfer:
- **Physical Survival During Fragmentation & DSB Ligation**: Extracellular, phagolysosomal, or cytoplasmic endonucleases shear donor DNA according to a Poisson break process with intensity $\lambda_{\text{break}}$ per base pair. The probability that a contiguous donor coding sequence of length $L_{\text{cds}}$ survives shearing intact without internal truncation decays exponentially as $P_{\text{intact}}(L_{\text{cds}}) = e^{-\lambda_{\text{break}} L_{\text{cds}}}$. Prokaryotic genes—which lack bulky kilobase introns (`mean exon count = 1.0`)—present a dramatically smaller physical target size ($L_{\text{gene}} = L_{\text{cds}} \approx 0.8\text{–}1.2\text{ kb}$) than multi-exon eukaryotic genes ($L_{\text{gene}} \approx 4\text{–}15\text{ kb}$), directly explaining why prokaryotic donors dominate cross-kingdom HGT inventories (`3,016 / 3,927 = 76.8%` of strict Archaeplastida receptors).
- **Mutational & Energetic Compactness**: Even after integration, shorter single-domain polypeptides incur proportionally lower ATP synthesis costs, fold autonomously without multi-chaperone scaffolds, and suffer a smaller per-generation nonsense-mutation hazard ($3 L_{\text{aa}} \mu$). Across our `123`-genome pan-Archaeplastida dataset (`Figure S11A`), `Recent HGTs (≤300 Ma)` ($n = 3,693$) encode significantly shorter polypeptides than vertically conserved `Host CORE` proteins ($n = 43,420$, two-sided Mann–Whitney $P = 3.11 \times 10^{-38}$), whereas `Ancient HGTs (>300 Ma)` ($n = 6,188$) progressively elongate toward host proteome norms ($P = 2.33 \times 10^{-4}$ vs. `Recent HGT`) via N-terminal transit-peptide capture, UTR exonization, and domain fusion!

#### 2.1.3 Stoichiometric Dosage Balance and Post-WGD Single-Copy Fractionation

Once an adaptive HGT fixes in a eukaryotic lineage—especially in land plants, teleosts, or yeasts undergoing recurrent **Whole-Genome Duplications (`WGDs`, polyploidy)** such as the seed-plant $\zeta$, angiosperm $\varepsilon$, monocot $\tau$, core-eudicot $\gamma$ hexaploidy, and Brassicales $\alpha/\beta$ events—how does its copy number evolve? Under the **Gene Balance Hypothesis** (Birchler & Veitia 2012), multi-subunit macromolecular complexes and coupled transcription-factor cascades suffer stoichiometric imbalance if only one subunit is deleted after a WGD, forcing long-term retention of multi-copy WGD ohnologs. By contrast, standalone metabolic enzymes (the primary functional guild of HGTs) operate near Michaelis–Menten flux saturation where doubling gene dosage offers diminishing catalytic returns while doubling transcriptional cost—or worse, perturbs flux homeostasis.

Empirically, across `123` Archaeplastida genomes (`Figure 1B–C`), **HGT families undergo even stronger post-WGD fractionation back to single-copy status than conserved `CORE` families**: `79.6%` of species-by-HOG HGT groups exist as strict single-copy loci (`17.0%` at `2–3` copies; only `3.4%` at `≥4` copies), compared with `70.6%` single-copy in `Host CORE` (`23.5%` at `2–3` copies; `5.9%` at `≥4` copies). Simultaneously, because ancient transfers acquired at deep ancestral nodes (e.g., Viridiplantae or Streptophyta) were passively duplicated across dozens of descendant species and lineage-specific WGDs, accounting for WGD and within-HOG paralogy reduces raw aggregate HGT protein counts by **`70.58%`**—demonstrating why `HGTstart`'s built-in four-layer `OMAmer` + `REvolutionH-tl` + `EventKey = (Taxid, DonorNode, HOG)` paralog deduplication (`HGT_events.txt`) is indispensable to avoid mistaking one ancient transfer followed by polyploidy for dozens of independent HGT events!

---

### 2.2 Compositional Amelioration and Codon Usage Mathematics: Exact Formulations and Asymmetrical Donor Trajectories

Immediately after integration, a xenolog retains the nucleotide base composition (`G+C%`), dinucleotide signature, and synonymous codon usage bias of its donor lineage. Over subsequent evolutionary time, however, replication and repair polymerases, cytosine deamination dynamics, GC-biased gene conversion (`gBGC`), and translational tRNA selection belong *exclusively* to the **recipient host**. Lawrence and Ochman (1997) termed this directional erosion of donor sequence identity **amelioration**, formulating its kinetics as a first-order reversible Markov relaxation process.

#### 2.2.1 Differential-Equation Kinetics of Positional Nucleotide Amelioration

Let $u_i$ denote the host-specific effective directional substitution rate from $\text{A/T} \to \text{G/C}$ at codon position $i \in \{1, 2, 3\}$ (per site per million years), and let $v_i$ denote the reverse rate from $\text{G/C} \to \text{A/T}$. At mutational-selective equilibrium inside the host genome, native genes converge to the stationary positional GC fraction:

$$\text{GC}_i^{\text{host}} = \frac{u_i}{u_i + v_i}$$

When a foreign gene arrives at transfer time $t = 0$ (where $t$ here measures elapsed residence time *inside* the host, from $0$ up to $t_{\text{tr}}\text{ Myr}$) carrying initial donor composition $\text{GC}_i(0) = \text{GC}_i^{\text{donor}}$, its positional GC content evolves according to the linear ordinary differential equation:

$$\frac{d\,\text{GC}_i(t)}{dt} = u_i\Big(1 - \text{GC}_i(t)\Big) - v_i\,\text{GC}_i(t) = -(u_i + v_i)\Big(\text{GC}_i(t) - \text{GC}_i^{\text{host}}\Big)$$

Integrating from $0$ to $t$ yields the exact **exponential amelioration law**:

$$\text{GC}_i(t) = \text{GC}_i^{\text{host}} + \left(\text{GC}_i^{\text{donor}} - \text{GC}_i^{\text{host}}\right) \exp\!\left(-\frac{t}{\tau_i}\right), \qquad \tau_i = \frac{1}{u_i + v_i}$$

Crucially, because substitutions at second codon positions ($i = 2$) are 100% nonsynonymous and first positions ($i = 1$) are ~96% nonsynonymous, strong purifying selection on protein structure depresses $(u_1 + v_1)$ and $(u_2 + v_2)$ by roughly an order of magnitude relative to **four-fold and two-fold degenerate third codon positions ($i = 3$)**! Using Muto and Osawa's (1987) empirical positional substitution ratio $(r_1 : r_2 : r_3 \approx 0.22 : 0.10 : 1.00)$ and typical synonymous substitution rates of $2\text{–}8 \times 10^{-9}\text{ substitutions site}^{-1}\text{ yr}^{-1}$, the third-position synonymous relaxation time constant is $\tau_3 \approx 60\text{–}180\text{ Myr}$. Within `2–3` time constants (`~150–400 Myr`), $\exp(-t/\tau_3) < 0.05\text{–}0.10$: **synonymous third-codon composition (`GC3s`) of an ancient HGT converges completely onto the host genome background!**

#### 2.2.2 Exact Mathematical Definitions of the Ten `HGTstart` Compositional and Codon Indices

To quantify post-transfer sequence domestication reproducibly across any sequenced genome, `HGTstart` bundles two automated multi-dimensional profiling engines in Step 2: **`blocks/codonUsage`** (wrapping `CodonW` across `Host CORE`, `HGT-Pr`, `HGT-Eu`, and exact outgroup donor representatives `MSMH_OUT`) and **`blocks/compare`** (computing 18 sequence, structural, domain, and selective metrics). Let a spliced, in-frame protein-coding DNA sequence (`CDS`, excluding the terminal stop codon `TAA`/`TAG`/`TGA`) consist of $L_{\text{aa}}$ sense codons $c_1, c_2, \dots, c_{L_{\text{aa}}}$. Partition the 61 sense codons of the standard genetic code across the 20 canonical amino acids into:
- **Non-degenerate single-codon amino acids** ($\mathcal{A}_1 = \{\text{Met } [\text{ATG}], \text{Trp } [\text{TGG}]\}$, degeneracy $k = 1$), where third-position changes alter the amino acid; and
- **Synonymous degenerate amino acid families** ($\mathcal{A}_{\text{deg}}$, comprising nine 2-fold families [$k=2$: Phe, Tyr, Cys, His, Gln, Asn, Lys, Asp, Glu], one 3-fold family [$k=3$: Ile], five 4-fold families [$k=4$: Val, Pro, Thr, Ala, Gly], and three 6-fold families [$k=6$: Leu, Ser, Arg]), containing $59$ codons total.

Let $X_{ij}$ denote the observed count of the $j$-th synonymous codon ($j = 1, \dots, k_i$) encoding amino acid $i$, with amino acid count $n_i = \sum_{j=1}^{k_i} X_{ij}$. The exact mathematical formulations of the ten diagnostic metrics are:

1. **Translatable Polypeptide Length ($L_{\text{aa}}$) and Synonymous Codon Count ($L_{\text{sym}}$):**

$$L_{\text{aa}} = \sum_{i=1}^{20} n_i, \qquad L_{\text{sym}} = \sum_{i \in \mathcal{A}_{\text{deg}}} n_i = L_{\text{aa}} - n_{\text{Met}} - n_{\text{Trp}}$$

2. **Total Coding G+C Fraction ($\text{GC}$) and Synonymous Third-Position G+C Fraction ($\text{GC3s}$):**
   Let $b_{l,m} \in \{\text{A, C, G, T}\}$ denote nucleotide base $m \in \{1, 2, 3\}$ of sense codon $l$:

$$\text{GC} = \frac{1}{3 L_{\text{aa}}} \sum_{l=1}^{L_{\text{aa}}} \sum_{m=1}^{3} \mathbb{I}\!\left[b_{l,m} \in \{\text{G, C}\}\right], \qquad \text{GC3s} = \frac{1}{L_{\text{sym}}} \sum_{\substack{l=1 \\ c_l \notin \{\text{ATG, TGG}\}}}^{L_{\text{aa}}} \mathbb{I}\!\left[b_{l,3} \in \{\text{G, C}\}\right]$$

   *(Excluding `ATG` and `TGG` prevents methionine/tryptophan amino-acid abundance from biasing pure synonymous G+C pressure; `blocks/compare` additionally tracks CpG and TpA dinucleotide odds ratios $\rho_{XY}^* = f_{XY}/(f_X f_Y)$ and strand GC-skew $(G - C)/(G + C)$.)*

3. **Relative Synonymous Codon Usage ($\text{RSCU}_{ij}$) and Host Cosine/Correlation Consistency:**
   Sharp, Tuohy, and Mosurski (1986) normalized observed codon frequency against uniform usage within each amino acid family:

$$\text{RSCU}_{ij} = \frac{X_{ij}}{\dfrac{1}{k_i} \sum_{r=1}^{k_i} X_{ir}} = \frac{k_i \, X_{ij}}{n_i} \in [0, k_i]$$

   where $\text{RSCU}_{ij} = 1.0$ signifies zero bias, $\text{RSCU}_{ij} > 1.0$ denotes over-represented preferred codons, and the 59-dimensional vector $\mathbf{r}(g) = (\text{RSCU}_{ij})$ enables direct cosine similarity $\cos\theta(g, \text{CORE}) = \frac{\mathbf{r}(g)\cdot\bar{\mathbf{r}}_{\text{CORE}}}{\|\mathbf{r}(g)\|\,\|\bar{\mathbf{r}}_{\text{CORE}}\|}$ against the host core genome in `blocks/compare`.

4. **Effective Number of Codons ($N_c$, Wright 1990):**
   Analogous to effective population size or Simpson diversity, Wright's $N_c \in [20.0, 61.0]$ measures the degree of departure from equal synonymous codon usage *independently* of reference gene sets or gene length ($N_c = 20$ when exactly one codon is used exclusively per amino acid; $N_c = 61$ when all synonymous codons are used uniformly). For each degenerate amino acid $i$ with count $n_i > 1$ and relative codon proportions $p_{ij} = X_{ij}/n_i$, the sample-size-corrected codon homozygosity $\hat{F}_i$ is:

$$\hat{F}_i = \frac{n_i \sum_{j=1}^{k_i} p_{ij}^2 - 1}{n_i - 1}$$

   Averaging $\hat{F}_i$ across observed amino acids within each degeneracy class $k \in \{2, 3, 4, 6\}$ ($\bar{F}_k = \frac{\sum_{i: k_i=k} \hat{F}_i}{|\{i: k_i=k, n_i>1\}|}$, substituting Wright's theoretical fallbacks $\bar{F}_3 = (\bar{F}_2 + \bar{F}_4)/2$ when Ile is absent or $n_{\text{Ile}} \le 1$), $N_c$ is the harmonic sum across the 20 amino acids:

$$N_c = 2 + \frac{9}{\bar{F}_2} + \frac{1}{\bar{F}_3} + \frac{5}{\bar{F}_4} + \frac{3}{\bar{F}_6}$$

   Plotting $N_c$ against $\text{GC3s}$ against Wright's neutral mutational expectation curve:

$$N_c^{\text{null}}(\text{GC3s}) = 2 + s + \frac{29}{s^2 + (1 - s)^2} \qquad (s = \text{GC3s})$$

   cleanly separates mutational GC-bias drift (points lying *on* the bell-shaped curve) from active translational selection (points pulled significantly *below* the neutral curve).

5. **Codon Adaptation Index ($\text{CAI}$, Sharp & Li 1987):**
   Given a high-expression host reference gene set $\mathcal{R}_{\text{ref}}$ (or host `CORE` / `CodonW` correspondence-analysis high-bias reference), define the **relative adaptiveness** $w_{ij} \in (0, 1]$ of codon $(i, j)$ as the ratio of its frequency in $\mathcal{R}_{\text{ref}}$ to that of the maximally preferred codon for the same amino acid:

$$w_{ij} = \frac{\text{RSCU}_{ij}^{\text{ref}}}{\max_{1 \le r \le k_i} \text{RSCU}_{ir}^{\text{ref}}} \qquad (\text{with zero counts floored at } 0.5 \text{ prior to normalization})$$

   $\text{CAI}$ is the geometric mean of $w_l$ across all $L_{\text{sym}}$ degenerate sense codons in the gene:

$$\text{CAI} = \left(\prod_{l=1}^{L_{\text{sym}}} w_l\right)^{\!1 / L_{\text{sym}}} = \exp\!\left(\frac{1}{L_{\text{sym}}} \sum_{l=1}^{L_{\text{sym}}} \ln w_l\right) \in (0, 1]$$

6. **Frequency of Optimal Codons ($F_{\text{op}}$, Ikemura 1981):**
   Let $\mathcal{O}_{\text{host}}$ denote the subset of host translationally optimal codons (matching the most abundant cognate host tRNA isoacceptors or top axis-1 correspondence-analysis pole):

$$F_{\text{op}} = \frac{1}{L_{\text{sym}}} \sum_{l=1}^{L_{\text{sym}}} \mathbb{I}\!\left[c_l \in \mathcal{O}_{\text{host}}\right] \in [0, 1]$$

7. **Codon Bias Index ($\text{CBI}$, Bennetzen & Hall 1982):**
   Adjusting optimal codon counts $N_{\text{opt}}$ for the random uniform expectation $N_{\text{exp}} = \sum_{i \in \mathcal{A}_{\text{opt}}} \frac{n_i \, m_i^{\text{opt}}}{k_i}$ over amino acids possessing optimal codons ($N_{\text{tot}} = \sum_{i \in \mathcal{A}_{\text{opt}}} n_i$):

$$\text{CBI} = \frac{N_{\text{opt}} - N_{\text{exp}}}{N_{\text{tot}} - N_{\text{exp}}} \in [-1, 1]$$

   where $\text{CBI} = 0$ indicates random synonymous usage, $\text{CBI} = 1.0$ indicates `100%` optimal codon usage, and $\text{CBI} < 0$ reveals **counter-optimal ("anti-adapted") foreign codon usage** typical of freshly arrived prokaryotic HGTs!

8. **Grand Average of Hydropathicity ($\text{GRAVY}$, Kyte & Doolittle 1982):**
   Using Kyte and Doolittle's experimental transfer free-energy hydropathy scale $h(a) \in [-4.5 \text{ (Arg)}, +4.5 \text{ (Ile)}]$ across all $L_{\text{aa}}$ residues:

$$\text{GRAVY} = \frac{1}{L_{\text{aa}}} \sum_{l=1}^{L_{\text{aa}}} h(a_l)$$

   ($\text{GRAVY} > 0$ marks hydrophobic/transmembrane proteins; soluble globular enzymes typically fall in $[-0.6, 0.0]$.)

9. **Aromaticity Index ($\text{Aromo}$, Lobry & Gautier 1994):**
   The molar fraction of metabolically expensive, bulky aromatic residues (Phenylalanine, Tyrosine, Tryptophan, requiring `50–78` high-energy ATP equivalents per residue to synthesize *de novo*):

$$\text{Aromo} = \frac{n_{\text{Phe}} + n_{\text{Tyr}} + n_{\text{Trp}}}{L_{\text{aa}}} \in [0, 1]$$

10. **Standardized Multivariate Compositional Distance to Host `CORE` ($D_{\text{CORE}}$):**
    Let $\mathbf{z}(g) \in \mathbb{R}^p$ denote the $Z$-standardized feature vector $z_k(g) = \frac{x_k(g) - \mu_k^{\text{CORE}}}{\sigma_k^{\text{CORE}}}$ across codon/compositional dimensions within the focal host species. The species-normalized Euclidean distance to the native `CORE` centroid is:

$$D_{\text{CORE}}(g) = \left\|\mathbf{z}(g)\right\|_2 = \sqrt{\sum_{k=1}^{p} \left(\frac{x_k(g) - \mu_k^{\text{CORE}}}{\sigma_k^{\text{CORE}}}\right)^2}$$

#### 2.2.3 Asymmetrical Evolutionary Trajectories of `HGT-Pr` vs. `HGT-Eu` Acquisitions

Applying these ten equations across `123` Archaeplastida genomes (`43,420` `Host CORE` proteins, `6,188` `Ancient HGT >300 Ma`, `3,693` `Recent HGT ≤300 Ma`, and `7,537` matched external `Donor Homologs`; Table 2.1 and Figure M2, Panel B) uncovers two fundamental laws of compositional domestication:

First, **nucleotide composition (`GC3s`, $N_c$, $D_{\text{CORE}}$) and polypeptide biochemistry (`GRAVY`, `Aromo`) decouple cleanly over evolutionary time**. Dominant bacterial donor phyla contributing to green plants—especially `Pseudomonadota` ($\alpha/\beta/\gamma$-proteobacteria, `910` strict homologs) and `Actinomycetota`—possess high-GC chromosomes ($\text{median Donor } \text{GC3s} = 0.612$), starkly elevated above the AT-moderated third-position equilibrium of most green algae and embryophytes ($\text{median Host CORE } \text{GC3s} = 0.398$, $P < 10^{-99}$). `Recent HGTs (≤300 Ma)` sit exactly mid-relaxation ($\text{median } \text{GC3s} = 0.491$, differing from both `Donor` and `CORE` at $P < 10^{-99}$), whereas `Ancient HGTs (>300 Ma)` have completed exponential relaxation ($\text{median } \text{GC3s} = 0.391$), becoming **statistically indistinguishable from native `Host CORE` genes across the full 123-genome dataset** ($P = 0.1003$, ns; Figure M2B)! Simultaneously, multivariate compositional distance $D_{\text{CORE}}$ collapses monotonically from `Donor Homologs` $\to$ `Recent HGT` ($P < 10^{-99}$) $\to$ `Ancient HGT` ($P = 1.78 \times 10^{-9}$) $\to$ `Host CORE`. By contrast, **`GRAVY` hydropathicity of `Recent HGTs` remains indistinguishable from `Donor Homologs` ($P = 0.5239$, ns)** and **`Aromo` remains invariant between `Recent` and `Ancient HGTs` ($P = 0.9055$, ns)**: while third-codon wobble bases rewrite completely to match the host mutome and tRNA pool, purifying selection rigidly locks the 3D hydrophobic/aromatic enzymatic fold inherited from the donor!

Second, **prokaryotic-derived (`HGT-Pr`) and eukaryotic-derived (`HGT-Eu`, e.g., fungal Ascomycota or stramenopile/SAR) transfers follow asymmetrical domestication vectors**:
- **`HGT-Pr` (`1,132` Archaeplastida orthogroups)** begins maximally displaced from the eukaryotic host across *every* axis simultaneously: zero introns (`1.0` exon), bacterial Shine–Dalgarno `5' AGGAGG` leaders instead of Kozak contexts, extreme $\Delta\text{GC3s}$ excursions (either ultra-GC-rich `Actinomycetota`/`Pseudomonadota` $>0.70$ or ultra-AT-rich `Bacillota`/`Cyanobacteriota` $<0.30$), and bacterial `CpG` richness (unmethylated in bacteria vs. `5mC`-methylated and hyper-deaminated to `TpG`/`CpA` in land plant nuclear genomes). `HGT-Pr` loci therefore experience dramatic directional shifts in `GC3s`, `CpG` depletion, and *de novo* intron gain.
- **`HGT-Eu` (`785` Archaeplastida orthogroups)** arrives pre-equipped with eukaryotic globular domain lengths, moderately overlapping `GC3s` distributions, `CpG` suppression, and (unless transferred via reverse-transcribed `cDNA` intermediates) pre-existing `U2` spliceosomal `GT–AG` introns (`54–69%` intron prevalence in eukaryotic donors). Consequently, `HGT-Eu` enters Stage III–V domestication with a formidable structural head start—yet exhibits comparable species-specific accessory phylogenetic dispersion ($\text{PD} = 0.2083$ vs. $\text{PD} = 0.2583$ in `HGT-Pr`, both >30× wider than `CORE` $\text{PD} = 0.0061$).

| Sequence / Structural / Selective Metric | Governing Equation / Tool | External `Donor Homologs` | `Recent HGT` ($\le 300\text{ Ma}$) | `Ancient HGT` ($> 300\text{ Ma}$) | `Host CORE` Benchmark | Key Evolutionary & Algorithmic Takeaway |
|---|---|---|---|---|---|---|
| **Synonymous 3rd-Codon GC (`GC3s`)** | $\frac{1}{L_{\text{sym}}}\sum \mathbb{I}[b_{l,3}\in\{\text{G,C}\}]$ (`CodonW`) | Median **`0.612`** ($n=4,096$) | Median **`0.491`** ($n=2,611$, $P < 10^{-99}$ vs. Donor & CORE) | Median **`0.391`** ($n=4,892$) | Median **`0.398`** ($n=43,420$; **$P = 0.1003$, ns** vs. Ancient!) | **Complete amelioration >300 Ma** proves Gen-1 parametric `GC` methods miss ancient HGTs completely |
| **Effective Number of Codons ($N_c$)** | $2 + \frac{9}{\bar{F}_2} + \frac{1}{\bar{F}_3} + \frac{5}{\bar{F}_4} + \frac{3}{\bar{F}_6}$ (`CodonW`) | Strongly biased donor pole ($P < 10^{-99}$) | Intermediate relaxation ($P < 10^{-99}$ vs. Donor) | Converging toward host ($P = 1.11\times 10^{-5}$ vs. Recent) | Host tRNA-adapted baseline ($P = 1.05\times 10^{-8}$) | Tracks progressive shift from donor codon bias to host translational tRNA equilibrium |
| **Polypeptide Length ($L_{\text{aa}}$, aa)** | Sense codon count (`protein_quality` / `compare`) | Compact prokaryotic norm ($n=7,537$) | Compact sieve (**$P = 3.11\times 10^{-38}$** shorter than CORE) | Elongating ($P = 2.33\times 10^{-4}$ vs. Recent) | Multi-domain host norm ($n=43,420$) | Shorter ORFs survive DSB shearing & initial ATP/misfolding sieve, then add transit peptides/domains |
| **Hydropathicity (`GRAVY`) & Aromaticity (`Aromo`)** | Kyte–Doolittle $\bar{h}$ & `(F+Y+W)/L_aa` (`CodonW`) | Donor fold baseline | `GRAVY` vs. Donor: **$P = 0.5239$ (ns)** | `Aromo` vs. Recent: **$P = 0.9055$ (ns)** | Host proteome background ($P < 10^{-61}$) | **Biochemical fold conservation**: nucleotide sequence rewrites while 3D hydrophobic core stays locked |
| **Multivariate Distance to `CORE` ($D_{\text{CORE}}$)** | $\sqrt{\sum_k ((x_k - \mu_k^{\text{CORE}})/\sigma_k^{\text{CORE}})^2}$ | Maximal ($P < 10^{-99}$) | Intermediate decay ($P < 10^{-99}$) | Near-host ($P = 7.34\times 10^{-39}$ vs. CORE) | Centroid reference ($0.0$ mean offset) | Continuous quantitative clock of sequence naturalization within each species |
| **5' Upstream (`TSSUP`) & 3' (`TSSDOWN`) GC** | Flanking promoter/terminator GC (`intron`/`compare`) | Bacterial operon context | Matches `CORE` immediately | **CORE vs. HGT: $P = 0.2629$ (`TSSUP`), $P = 0.7471$ (`TSSDOWN`, ns)** | Native host Pol II chromatin ($n=77$ paired sp.) | **Proves *de novo* host chromatin promoter & 3'-UTR capture**, never prokaryotic promoter retention |
| **Spliceosomal Intron GC & Exon Count** | Spliced GFF3 hierarchy (`blocks/intron`) | `Prok Donor`: **`0%`** introns, **`1.00`** exon | Rapid `U2` `GT–AG` gain | **`40–84%`** intron-bearing; **`6.72`** (`HGT-Pr`) / **`6.71`** (`HGT-Eu`) exons | **`44–96%`** intron-bearing; **`9.39`** mean exons (**Intron GC $P = 0.1448$, ns**) | Newly gained introns inherit native host GC immediately and boost mRNA export via `EJC`/`IME` |

*Table 2.1. Empirical multi-dimensional sequence, regulatory, and structural domestication benchmarks across `123` decontaminated Archaeplastida genomes (`HGTstart` `blocks/codonUsage`, `blocks/intron`, and `blocks/compare` reference baselines).*

---

### 2.3 Structural Eukaryotization: Cis-Regulatory Co-Option, Spliceosomal Intron Gain Kinetics, and Subcellular Organellar Retargeting

Even perfect synonymous codon adaptation cannot express a protein unless the nuclear locus acquires three uniquely eukaryotic architectural modules: (1) a **`RNA Polymerase II` *cis*-regulatory cassette** (`TSSUP` promoter + $5'$ UTR + $3'$ UTR/polyadenylation `TSSDOWN`), (2) **spliceosomal `U2`-type exon–intron architecture**, and—whenever the ancestral pathway resides inside plastids or mitochondria—(3) an **N-terminal subcellular targeting presequence** (Figure M2, Panel A, Stages II–IV).

#### 2.3.1 *De Novo* 5' Core Promoter, Enhancer, and 3' UTR Co-Option (`TSSUP` / `TSSDOWN`)

Prokaryotic transcription initiates when holoenzyme $\sigma^{70}$ (`RpoD`) recognizes `-35` (`TTGACA`) and `-10` Pribnow (`TATAAT`) hexamers positioned upstream of a polycistronic operon, followed `6–8 nt` upstream of `AUG` by a purine-rich `5'-AGGAGG-3'` Shine–Dalgarno ribosome-binding site (`RBS`) that base-pairs directly with `16S` rRNA, and terminates at an inverted-repeat hairpin. None of those signals activates eukaryotic `RNA Polymerase II` or `40S` cap-scanning ribosomes! How does a promoterless bacterial ORF captured at a nuclear DSB become transcriptionally active? Comparative chromatin and species-paired sequence analyses reveal four rapid co-option routes:
1. **Intronic / UTR Exon-Trap Capture Inside or Adjacent to Pre-Existing Host Transcription Units**: Because `c-NHEJ` breaks occur preferentially in open, transcriptionally active euchromatin (`DNase-I` hypersensitive regions and R-loops), a foreign ORF landing inside the $5'$ UTR or intron of an active host gene—or immediately downstream of a duplicated host core promoter—instantly hijacks a mature Pol II `TATA` box / Initiator (`Inr`) / plant `Y-patch` pyrimidine motif, `5' m7G` cap, and tissue/stress enhancer!
2. **Co-Option of Transposable Element `LTR` and Enhancer Promoters**: Eukaryotic `LTR` retrotransposons (`Copia`, `Gypsy`) and DNA transposons carry potent stress-inducible Pol II promoters and enhancers (responsive to heat, salinity, wounding, and pathogen `MAMPs`); insertion of a solo-`LTR` upstream of a silent foreign ORF instantly converts it into an abiotic/biotic stress-inducible transcript.
3. **Cryptic Promoter & Polyadenylation Emergence From AT-Rich Intergenic Chromatin**: Eukaryotic Pol II initiation and `CPSF`-mediated $3'$ cleavage/polyadenylation (`5'-AAUAAA-3'` plus U/GU-rich downstream element) have remarkably short information footprints (`6–12 bp`), allowing 1–2 point mutations in AT-rich host flanking DNA to nucleate basal transcription and $3'$ poly(A)-tail addition, while a single purine mutation at `-3` (`A/GnnAUGG`) establishes an optimal **Kozak translation initiation context**.

Our species-paired comparison across `77` GFF3-annotated Archaeplastida genomes (`Figure S11G`, Table 2.1) provides smoking-gun quantitative proof of this mechanism: while `CDS` ($P = 8.42 \times 10^{-8}$) and `EXON` ($P = 3.48 \times 10^{-7}$) GC ratios of HGT loci still retain statistically detectable donor memory relative to paired `Host CORE` genes, the **`5'` upstream promoter region (`TSSUP`, $P = 0.2629$, ns) and `3'` downstream region (`TSSDOWN`, $P = 0.7471$, ns) of HGT loci are 100% compositionally identical to native `Host CORE` flanks**! Foreign coding regions do not bring functional promoters from bacteria; they plug directly into native host *cis*-regulatory chromatin.

#### 2.3.2 Spliceosomal Intron Gain Kinetics and Intron-Mediated Enhancement (`IME`)

Perhaps the most astonishing structural transformation of prokaryotic-derived HGTs (`HGT-Pr`) in eukaryotes is massive **spliceosomal intronization**. Free-living bacterial and archaeal donors possess **`0.0%` spliceosomal introns** (`1.00` continuous coding exon). Yet across `123` Archaeplastida genomes (`Figure 1C`), `HGT-Pr` genes have acquired canonical `U2`-spliceosomal `5'-GT...AG-3'` introns in **`40%`** of loci in intron-sparse red/glaucophyte algae (`Host CORE = 44%`), **`84%`** of loci in Chlorophyta (`Host CORE = 96%`), and **`80%`** of loci in Streptophyta land plants and charophytes (`Host CORE = 95%`)! Mean coding exon counts climb from `1.00` in prokaryotic donors to **`6.72` exons per gene in `HGT-Pr`** (`6.71` in `HGT-Eu`), approaching the `9.39` mean exon count of deeply ancestral `Host CORE` loci (`blocks/intron` BLAST and structural audit).

Four molecular mechanisms—corroborated by the observation that newly inserted HGT introns match **native host intron GC content** (`CORE vs. HGT INTRON GC`: $P = 0.1448$, ns across `98` paired species, `Figure S11G`)—drive post-transfer intron gain:
1. **Introner / DNA-Transposon Insertion**: Miniature non-autonomous transposable elements ("Introners," prominent in prasinophyte green algae like *Micromonas* as well as stramenopiles and fungi) insert into coding sequences while carrying terminal `5'-GT` donor and `AG-3'` acceptor splice motifs plus an internal branchpoint adenosine (`CURAY`), allowing the host spliceosome to excise the element cleanly from pre-mRNA without disrupting the open reading frame!
2. **Tandem Coding Duplication Activating Cryptic `MAG|GTRAGT` Proto-Splice Sites**: Short segmental tandem duplications (`50–300 bp`) inside an exon that happen to duplicate an `AGGT` (`MAG|GT`) tetranucleotide create an exact pair of `5'-GT` and `3'-AG` splice junctions; spliceosomal excision of the duplicated internal span restores the exact original polypeptide reading frame while permanently establishing a new intron (Hellsten et al. 2011).
3. **NHEJ-Mediated Exogenous Filler Capture ("Intronization of DSB Inserts")**: Double-strand break repair inside a single-exon HGT occasionally captures `80–500 bp` of AT-rich host nuclear filler DNA (`blocks/intron` self-BLAST against intergenic features), which in AT-rich plant/algal nuclei naturally supplies the U-rich polypyrimidine tract (`UA-rich` recognition in plants!) needed for `U2AF` spliceosome recruitment.
4. **5'/3' Exon Shuffling & UTR Intron Recruitment**: Fusion with upstream host exons simultaneously adds $5'$-proximal introns and N-terminal targeting peptides.

Why does natural selection strongly *favor* intron gain in initially intronless HGTs rather than purging intron insertions as mutational hazards? In eukaryotes, intronless nuclear transcripts are exported inefficiently and frequently targeted by small-RNA (`siRNA`/piRNA) transposable-element surveillance! By contrast, splicing of a $5'$-proximal intron deposits the multi-protein **Exon Junction Complex (`EJC`: `eIF4A3–MAGOH–Y14–MLN51`)** `20–24 nt` upstream of each spliced exon–exon junction. The `EJC` physically recruits `ALYREF–NXF1` nuclear export receptors, stimulates `RNA Pol II` elongation re-initiation (**Intron-Mediated Enhancement, `IME`**, elevating steady-state mRNA and protein yield **`3- to 20-fold`** in *Arabidopsis* and *Chlamydomonas*!), and enables **Nonsense-Mediated Decay (`NMD`)** quality control. Intronization is therefore not merely passive mutational bloat—it is an active functional license into high-efficiency eukaryotic gene expression.

#### 2.3.3 N-Terminal Transit-Peptide Capture and Metabolic Pathway Mosaicism (The Riboflavin `map00740` & Polyamine Blueprint)

Many bacterial enzymes imported via `EGT` or exogenous `HGT` catalyze steps in pathways localized inside **plastids** (e.g., fatty acid, isoprenoid, tetrapyrrole, shikimate, polyamine, and vitamin synthesis) or **mitochondria** (TCA, heme, cofactor salvage). Without a targeting signal, a nuclear-translated polypeptide remains stranded in the cytosol. As demonstrated experimentally via exon-trap screens by Long et al. (1996) and Kaiser et al. (2007), N-terminal organellar targeting peptides possess **degenerate physicochemical sequence requirements** rather than rigid consensus motifs:
- **Mitochondrial Presequences (`mTP`, `15–55 aa`)** require only a positively charged, basic (`Arg`/`Lys`-rich, acidic-depleted) amphipathic $\alpha$-helix recognized electrostatically by `TOM20/TOM22` and pulled across `TIM23` by the inner-membrane potential $\Delta\Psi$, followed by Mitochondrial Processing Peptidase (`MPP`) cleavage. Roughly `2–5%` of random eukaryotic genomic exon fragments already encode functional `mTP` activity!
- **Chloroplast Transit Peptides (`cTP`, `30–80 aa`)** are unstructured, uncharged/moderately basic leaders enriched in hydroxylated residues (`Ser`/`Thr`, phosphorylated dynamically in the cytosol and bound by `Hsp70`/`14-3-3` guidance complexes) that thread through the `TOC75/TOC159` and `TIC` outer/inner plastid envelope translocons before Stromal Processing Peptidase (`SPP`) cleavage.

Capture of a single upstream $5'$ coding exon (separated by a Phase-0 intron!) instantly grafts an `mTP`, `cTP`, or dual-ambiguous plastid/mitochondrial leader onto a horizontally acquired catalytic domain—or *omits* the leader to relocalize a formerly plastid step into the cytosol! Over hundreds of millions of years, repeated independent HGT replacements and retargetings assemble striking **subcellular metabolic mosaics**, vividly illustrated in `123` Archaeplastida genomes by the **Riboflavin (Vitamin $\mathrm{B_2}$, `FMN`/`FAD`) Biosynthesis Pathway (`KEGG map00740`)**:
- Starting from plastidial `GTP` and ribulose-5-phosphate, the committed seven-step *de novo* synthesis of riboflavin—**`GTPCH2`** (`GTP cyclohydrolase II`, `[EC 3.5.4.25]`), **`PyrD`** (`diaminohydroxyphosphoribosylaminopyrimidine deaminase`, `[EC 3.5.4.26]`), **`PyrR`** (`reductase`, `[EC 1.1.1.193]`), **`PyrP`** (`phosphatase`, `[EC 3.1.3.104]`), **`DHBPS`** (`3,4-dihydroxy-2-butanone 4-phosphate synthase`, `[EC 4.1.99.12]`), **`DMRLS`** (`lumazine synthase`, `[EC 2.5.1.78]`), and **`RSA`** (`riboflavin synthase`, `[EC 2.5.1.9]`)—followed by multi-compartmental phosphorylation/adenylylation and salvage turnover via **`RK`** (`riboflavin kinase`, `[EC 2.7.1.26]`), **`FMNAT`** (`FAD synthetase`, `[EC 2.7.7.2]`), **`PHO`** (`acid phosphatase`, `[EC 3.1.3.2]`), **`FMNse`** (`FMN hydrolase`, `[EC 3.1.3.102]`), and **`FAD-PPase`** (`FAD diphosphatase`, `[EC 3.6.1.18]`) across plastid, mitochondrion, and cytosol, is **not** a monolithic cyanobacterial `1° EGT` block!
- Instead, phylogenomic node mapping across the `12` major Archaeplastida evolutionary milestones reveals a patchwork mosaic: whereas core plastidial steps retain early Archaeplastida/Viridiplantae cyanobacterial/bacterial ancestry, individual catalytic nodes—especially **`PHO`**, **`DMRLS`**, **`PyrR`**, **`RK`**, **`FMNse`**, **`FAD-PPase`**, and **`PyrD`**—experienced recurrent, node-specific horizontal acquisitions and replacements from **non-cyanobacterial Bacteria, Chromalveolata, and Fungi**, each retargeted across the plastid stroma, mitochondrial matrix, or cytosol to fine-tune cellular flavin (`FMN`/`FAD`) redox cofactor pools! Exactly the same mosaic principle governs the polyamine hub, where a bacterial-derived cytosolic/plastid-interfacing **agmatine iminohydrolase (`AIH`, `AT5G08170` / `CrAIH1`)** splices directly downstream of plastidial arginine decarboxylase (`ADC`) to control putrescine and spermidine homeostasis (Chapter 3, Section 3.2.2).

---

### 2.4 Transcriptomic and Selective Domestication Dynamics: Purifying Selection, Flanking TE/Viral Context, and Nonlinear Maturation Over 1.5 Billion Years

How does a structurally eukaryotized HGT integrate into the living physiology and selective architecture of its host over geological time? Integrating **`4,872` quality-filtered RNA-seq transcriptomes across `73` Archaeplastida species**, **`24,869` pairwise homologous coding alignments**, **`104–106` repeat- and virus-mapped genome assemblies**, and **`6,535` chronologically bounded expressed HGT loci (`0–1,500 Ma`)** establishes four quantitative principles of functional domestication (Figure M2, Panels C–D).

#### 2.4.1 Quantitative Transcriptomic Specialization: Mean Abundance, Variability (`CV`), and Stress Gating (`Specificity`)

For any expressed gene $g$ profiled across $M$ independent transcriptomic runs ($\text{TPM}_{g,1}, \dots, \text{TPM}_{g,M}$, defining active transcription strictly as $\text{TPM} \ge 1.0$ to exclude background transcriptional noise and silent pseudogenes), we define three orthogonal regulatory coordinates:

$$\text{Expression Level: } E_g = \log_2\!\big(\mu_g + 1\big) \quad \left(\mu_g = \frac{1}{M}\sum_{m=1}^{M} \text{TPM}_{g,m}\right)$$

$$\text{Cross-Condition Variability: } \text{CV}_g = \frac{\sigma_g}{\mu_g} = \frac{\sqrt{\frac{1}{M-1}\sum_{m=1}^{M}\left(\text{TPM}_{g,m} - \mu_g\right)^2}}{\mu_g}$$

$$\text{Condition / Tissue Specificity: } S_g = \frac{1}{M} \sum_{m=1}^{M} \mathbb{I}\!\left[\text{TPM}_{g,m} < 1.0\right] \in [0, 1]$$

To prevent functional category confounding (comparing metabolic HGTs unfairly against ribosomal `CORE` proteins), we paired HGT genes directly against vertical `Host CORE` genes **sharing the exact same Gene Ontology (`GO`) term** within each species across `1,440` shared GO terms in `73` species (`Figure S10C` / Figure M2C):
- **Lower Baseline Constitutive Expression ($E_g$)**: `CORE` exceeds `HGT` in **`14,002` vs. `7,155` GO×species cells (`66.2%` vs. `33.8%`)**, conserving cellular ATP and translational bandwidth under benign growth conditions.
- **Dramatically Elevated Dynamic Responsiveness ($\text{CV}_g$)**: `HGT` exceeds `CORE` in **`15,618` vs. `5,522` cells (`73.9%` vs. `26.1%` — a `2.83-fold` enrichment)**!
- **Elevated Environmental and Tissue Gating ($S_g$)**: `HGT` exceeds `CORE` in **`6,794` vs. `3,512` cells (`65.9%` vs. `34.1%` — a `1.93-fold` enrichment)**.

Biologically, newly and moderately aged eukaryotic HGTs act as **inducible ecological specialists ("conditional weaponry")**—kept transcriptionally quiet under basal vegetative growth and deployed sharply in specific organs (roots, epidermis, vascular bundles, spores) or acute environmental crises (salinity, drought, heavy metals, UV-B, or pathogen attack).

#### 2.4.2 Codon-Based Purifying Selection ($\omega = K_a / K_s$) and Universal Expression–Rate (`E–R`) Coupling

To test whether expressed HGTs evolve neutrally as drifting passengers ($\omega = d_N / d_S \approx 1$) or under genuine functional constraint ($\omega \ll 1$), both `HGTstart`'s `blocks/compare` module and our pangenomic benchmark implement **Yang and Nielsen's (2000) realistic codon substitution model (`YN00` in `KaKs_Calculator`)**. Unlike naive unweighted counting formulas (e.g., Nei–Gojobori 1986) that assume equal nucleotide frequencies and no transition/transversion bias—producing severe bias when comparing GC-divergent HGT homologs!—`YN00` models substitutions between sense codons $u \neq v$ via continuous-time Markov instantaneous rate matrix $Q = (q_{uv})$ accounting explicitly for transition/transversion rate ratio $\kappa$ and unequal equilibrium codon frequencies $\pi_v$ (`F3×4` positional base frequencies):

$$q_{uv} = \begin{cases} 0 & \text{if } u \text{ and } v \text{ differ at } > 1 \text{ codon position} \\ \pi_v & \text{synonymous transversion} \\ \kappa \pi_v & \text{synonymous transition} \\ \omega \pi_v & \text{nonsynonymous transversion} \\ \omega \kappa \pi_v & \text{nonsynonymous transition} \end{cases}$$

From the expected proportions of synonymous ($S_d$) and nonsynonymous ($N_d$) sites weighted by $\kappa$ and $\pi_v$, and multiple-hit-corrected substitutions per synonymous site ($K_s \equiv d_S$) and per nonsynonymous site ($K_a \equiv d_N$), the selective constraint ratio is $\omega = K_a / K_s$.

Across `24,869` homologous HGT pairs (`n = 30,228` expression-matched observations spanning the complete continuous synonymous divergence domain $K_s \in [0.000, 4.000]$ across `73` transcriptome-profiled Archaeplastida species; Figure M2C), two critical results emerge:
1. Retained, actively transcribed HGTs are overwhelmingly governed by **strong purifying selection ($\text{median } \omega = K_a / K_s \approx 0.12\text{–}0.28 \ll 1$)**, definitively ruling out pseudogenic drift.
2. Across the entire `[0, 4]` $K_s$ continuum—including `4,330` closely diverged pairs in $K_s \in (0, 1.0)$ and `25,898` deep cross-species pairs in $K_s \in [1.0, 4.0]$—horizontally acquired genes obey the universal molecular-evolutionary **Expression–Rate (`E–R`) Anticorrelation Law**: higher mRNA expression imposes intense translational-robustness selection against misfolding-inducing mutations and synonymous codon drift, driving down evolutionary divergence rates (**pooled `All HGTs`: $\text{slope} = -0.72, R^2 = 0.260, P < 10^{-99}$**). Remarkably, this negative slope holds consistently across **all `8 / 8` distinct donor kingdoms/supergroups** (`Bacteria`: $n = 27,049, \text{slope} = -0.73, R^2 = 0.267, P < 10^{-99}$; `Chromalveolata`: $\text{slope} = -0.12, P = 2.51\times 10^{-4}$; `Fungi`: $\text{slope} = -0.38, P = 1.53\times 10^{-14}$; `Opisthokonta`: $\text{slope} = -0.30$; `Viruses`: $\text{slope} = -1.32, R^2 = 0.741$; `Amoebozoa`: $\text{slope} = -0.19$; `Archaea`: $\text{slope} = -0.23$; `Other Eukaryota`: $\text{slope} = -0.22$).

> [!WARNING]
> **Methodological Pitfall — The Multi-Copy Paralog Overwrite Simpson's Paradox in Pairwise `Ka/Ks` Studies:** When computing pairwise $K_a / K_s$ across pangenomes containing both multi-copy tandem duplicates and single-copy ancient orthologs, overwriting a per-gene dictionary (`kaks_map[gene_id] = last_row`) systematically retains low-$K_s$ (`Ks < 1`) intraspecific rows for weakly expressed tandem duplicates (or silent `TPM < 1` pseudogene copies!) while retaining high-$K_s$ (`Ks ≥ 1`) interspecific rows for highly expressed single-copy orthologs—creating an artificial step-cliff at $K_s = 1.0$ that inverts or distorts the regression slope (a classic **Simpson's Paradox**). Retaining the full all-pairs orthologous/expressed-paralogous distribution across $K_s \in [0, 4]$ while filtering unexpressed silent pseudogenes ($\text{TPM} < 1.0$) completely eliminates the $K_s = 1.0$ artifact and recovers the true continuous negative `E–R` trajectory across every donor phylum.

#### 2.4.3 Flanking 100-kb Transposable Element (`LTR/Gypsy`) and Viral Neighborhood Dynamics

Because transposable elements (`TEs`) and viruses can act both as entry shuttles (Section 1.4.2) and as drivers of Ectopic Recombination / Segmental Gene Amplification, we profiled `55–90` `RepeatModeler`/`RepeatMasker` TE superfamilies within `±100 kb` flanking windows across `104` Archaeplastida genomes (`Figure S13A–D, F–H`) and `±100 kb` endogenous viral sequence density across `106` genomes (`Figure S13E`), regressing gene-family copy number against local repeat/viral density for `HGT` versus `CORE`:
- **Subtle `LTR/Gypsy` Enrichment Around HGTs**: Across species×TE regressions, `HGT` loci display slightly higher median amplification slopes for `LTR/Gypsy` retrotransposons ($\text{median slope} = 1.70 \times 10^{-4}$) than `CORE` loci ($1.57 \times 10^{-4}$) and exceed `CORE` $R^2$ in `67.68%` of species×TE cells—reflecting preferential `NHEJ` landing of recent HGTs in dynamic, TE-permissive subtelomeric or accessory euchromatic compartments rather than deeply insulated core housekeeping synteny blocks.
- **Refutation of Runaway TE or Viral Co-Amplification**: Crucially, however, **`93.44%` of HGT species×TE regressions (`96.42%` in `CORE`) exhibit $R^2 < 0.01$** ($\text{median } R^2_{\text{HGT}} = 4.91 \times 10^{-4}$ vs. $R^2_{\text{CORE}} = 1.38 \times 10^{-4}$), and `±100 kb` viral hit regressions across `106` genomes likewise explain `<0.2%` of copy-number variance ($\text{median } R^2_{\text{HGT}} = 1.57 \times 10^{-3}$ vs. $R^2_{\text{CORE}} = 1.93 \times 10^{-3}$, Wilcoxon $P = 0.172$, ns; `23/106` species significant in HGT vs. `31/106` in `CORE` at $P < 0.001$). Thus, **post-integration copy-number architecture of eukaryotic HGTs is governed overwhelmingly by host natural selection and WGD fractionation**, not passive transposon or viral hitchhiking amplification.

#### 2.4.4 Nonlinear Macroevolutionary Expression Maturation (`0–1,500 Ma`) and `NAD⁺/NADP⁺` Redox Integration

Finally, placing all **`n = 6,535` expressed HGT genes** onto `HGTstart`'s **bounded geological donor–recipient coexistence timeline** ($[T_{\min}, T_{\max}]$ via `blocks/timeHGT --infer-geological-bounds`, spanning midpoints `3.1–1,416.5 Ma` across `73` species with `100%` explicit non-zero uncertainty intervals, median span `173.0 Ma`; Figure M2D) reveals how transcriptomic abundance matures over **1.4 billion years**:
- Rather than climbing at a constant linear rate from arrival ($R^2_{\text{linear}} = 0.0057$, $\text{AIC} = 9743.35$), systematic model selection across linear, logarithmic ($\log_{10}[t+10]$), quadratic, cubic, 3-d.f. natural spline, and monotone exponential models identifies **monotone nonlinear exponential maturation** as the unambiguous AIC- and BIC-optimal law ($\Delta\text{AIC} = -46.59$, $\Delta\text{BIC} = -39.81$, nonlinearity $F = 48.75, P = 3.19 \times 10^{-12}$; overall $F = 43.28, P = 2.12 \times 10^{-19}$, Spearman $\rho = 0.118, P = 1.36 \times 10^{-21}$):

$$\widehat{E}(t) = \log_2\!\big(\overline{\text{TPM}}(t) + 1\big) = 2.8918 + 0.0341 \, \exp\!\left(\frac{t - 1000.0}{98.79}\right) \qquad (t \text{ in Ma before present})$$

This nonlinear trajectory reflects a **three-phase macroevolutionary canalization process**:
1. **Phase 1 — The Ecological Specialist Plateau (`0–600 Ma`, $\widehat{E} \approx 2.89$)**: Throughout the first several hundred million years—even long after `GC3s` amelioration and spliceosomal intronization have finished!—retained HGTs remain tightly regulated as inducible stress, signaling, and cell-wall-remodeling specialists (`high CV`, moderate mean TPM). Crucially, *moderate mean expression does not mean low functional essentiality*! Experimental T-DNA knockouts across `12` *Arabidopsis thaliana* HGT loci spanning **`37–117 Ma`** (`20` mutant lines across `AIH`, `HK1/ERS2`, `HK2/ETR2`, `HK3/AHK5`, `APRT1`, `APRT2`, `GS1`, `GS2`, `CHR9`, `GLOX`, `GH9B11`, `AXE1`) proved that **`70%` of single-locus HGT disruptions significantly alter plant height, root architecture, and biomass ($P < 0.05$)**, regardless of whether the gene arrived `37–68 Ma` or `117 Ma`!
2. **Phase 2 — Regulatory Canalization (`600–1,050 Ma`)**: Acquisitions surviving major clade-defining transitions (Viridiplantae/Streptophyta origins) expand breadth across tissue networks, losing tissue-silencing gates ($S_g \downarrow$) and gradually increasing baseline transcription.
3. **Phase 3 — Core Bioenergetic Hub Integration (`>1,050–1,416 Ma`, $\widehat{E} \to 4.5\text{–}5.5+$)**: The oldest pan-Archaeplastida horizontal and endosymbiotic acquisitions become constitutively expressed structural pillars of primary carbon fixation, plastid/mitochondrial cofactor synthesis, and central redox flux.

Quantitative DIA-NN proteomics and transcriptomics across the *Arabidopsis* knockout cohort (`Figure 5D–I`) uncovered the physiological mechanism tying HGTs of *all* ages into central fitness: **cellular `NAD⁺/NADP⁺` material–energy redox homeostasis**. Disrupting `37–68 Ma` HGTs (`CHR9`, `GLOX`, `GH9B11`, `AXE1`) coordinately suppresses starch/sucrose storage synthesis and mobilization (`AGPase`, `GBSS`); disrupting `96–110 Ma` HGTs (`GS1`, `HK1`, `HK2`) downregulates Calvin-cycle `RubisCO`, C4-shuttle `PEPC`/`AspAT`, and glycolytic `HK`/`PFK-1`/`PK`; and disrupting `117 Ma` HGTs (`APRT1/2`, `GS2`) depresses mitochondrial TCA rate-limiting steps (citrate synthase, isocitrate dehydrogenase, $\alpha$-ketoglutarate dehydrogenase)—while *all* cohorts trigger compensatory upregulation of chloroplast `PSII/PSI–Cyt b6f–ATP synthase` and mitochondrial `Complex I/IV` respiratory electron transport chains! Thus, domesticated HGTs act as **metabolic-redox coupling valves** balancing `NADPH`-consuming carbon anabolism against `NAD⁺`/ATP energy transduction across fluctuating terrestrial environments.


---

## Chapter 3: Macroevolutionary Innovations Driven by HGT Across Kingdoms

If vertical descent with modification is the craftsman that polishes adaptive traits within an established ecological niche, horizontal gene transfer is the macroevolutionary bridge that opens **entirely new adaptive zones**. Major transitions in Earth's biosphere—hyperthermophilic colonization of abyssal hydrothermal vents, archaeal methanogenesis from terrestrial organic matter, oxygenic photosynthesis and aerobic respiration across the Great Oxidation Event (`GOE`), terrestrialization of green plants (`~500–450 Ma`), evolution of obligate insect/nematode phytophagy, fungal vascular-wilt virulence, and independent marine multicellularity in giant brown kelps—did not wait for every lineage to reinvent complex multi-step biochemical pathways *ab initio*. Instead, across `1,565` decontaminated genomes spanning all primary domains of life analyzed with `HGTstart` (Part VI, Chapter 18), HGT repeatedly transplanted fully evolved enzymatic toolkits, sensory receptors, structural biopolymers, and detoxification modules across domain and kingdom boundaries. This chapter synthesizes the landmark macroevolutionary innovations driven by HGT across Bacteria and Archaea (Section 3.1), Pan-Archaeplastida and land plants (Section 3.2), and Metazoa, Fungi, and Chromalveolata/SAR (Section 3.3).

---

### 3.1 Prokaryotes and Archaea: Metabolic Guild Expansion, Extremophily, Biosphere Oxygenation, and Clinical Resistomes

Across `495` bacterial, `328` cyanobacterial, and `44` `GTDB R232`-curated archaeal assemblies benchmarked in `HGTstart` (alongside thousands of comparative pangenomes in the literature), prokaryotic evolution operates as a planet-wide **distributed metabolic marketplace**. Because metabolic pathways in Bacteria and Archaea are frequently physically clustered into co-transcribed **operons** (`3–15` contiguous genes controlled by a single promoter), a single conjugative `ICE`, generalized/lateral transducing capsid, or transformation `HFIR` event can deliver a **complete multi-step catabolic or bioenergetic module** in one quantum jump (Lawrence & Roth's 1996 **"Selfish Operon" model**).

#### 3.1.1 Inter-Domain Gene Flow and Extremophilic Niche Conquest (*Thermotoga*, *Aquifex*, and Haloarchaea)

One of the earliest and most dramatic demonstrations that HGT crosses the deepest phylogenetic divide on Earth—the Bacteria–Archaea domain boundary—emerged from **hyperthermophilic** ecosystems (`80–105 °C`). Both *Thermotoga maritima* (phylum `Thermotogota`) and *Aquifex aeolicus* (`Aquificota`) sit near deep bacterial branches on `16S` rRNA and conserved ribosomal-protein trees, yet thrive in boiling marine geothermal sediments shared intimately with hyperthermophilic Euryarchaeota (*Pyrococcus*, *Thermococcus*) and Crenarchaeota/Thermoproteota. Phylogenomic decomposition revealed that **`~24%` of *T. maritima* open reading frames** (`451 / 1,877` genes, clustered inside `81` archaeal-like chromosomal islands of `4–20 kb`) nest phylogenetically inside hyperthermophilic Archaea! Crucially, these inter-domain acquisitions are non-randomly concentrated in **thermal survival and nutrient scavenging**:
- **DNA Positive Supercoiling (`Reverse Gyrase`)**: The hallmark enzyme of life above `80 °C`—a chimeric ATP-dependent Type IA topoisomerase fused to a `SF2` helicase domain that introduces positive DNA supercoils to prevent thermal strand denaturation—originated in hyperthermophilic Archaea and jumped laterally into hyperthermophilic Bacteria (*Thermotoga*, *Aquifex*, *Dictyoglomus*).
- **Oligopeptide/Sugar `ABC` Transporters, `CRISPR–Cas` Cassettes, and Compatible-Solute Synthases**: Synthesis of di-*myo*-inositol phosphate (`DIP`) and mannosylglycerate thermoprotectants, along with high-affinity hydrothermal-vent solute-binding `ABC` operons, spread reciprocally between bacterial and archaeal vent co-inhabitants.

Even more transformative inter-domain transfers flowed in the **opposite direction—from Bacteria into Archaea** (`1,336` high-confidence archaeal HGT calls across `44` `GTDB R232` archaeal representatives in `HGTstart`, with `90.1%` resolved onto bounded geological coexistence intervals):
1. **Acetoclastic Methanogenesis in *Methanosarcina* and the End-Permian Carbon Cycle**: Most ancestral hydrogenotrophic methanogens reduce $\mathrm{CO_2}$ strictly with $\mathrm{H_2}$, encoding compact `~1.7 Mb` genomes. By contrast, *Methanosarcina acetivorans* and *M. mazei* boast massive **`4.1–5.75 Mb`** archaeal genomes capable of utilizing nine distinct substrates—most critically splitting **acetate** directly into methane and $\mathrm{CO_2}$ (responsible for roughly two-thirds of biogenic methane flux in modern freshwater wetlands and sediments!). Fournier and Gogarten (2008) demonstrated that *Methanosarcina* acquired the twin key enzymes activating acetate to acetyl-CoA—**phosphotransacetylase (`pta`) and acetate kinase (`ackA`)**—via a single horizontal transfer from **cellulolytic anaerobic Clostridia (`Bacillota`)** sharing decaying organic mats! Molecular-clock dating placed this Clostridia-to-*Methanosarcina* transfer near the Late Permian/Triassic boundary (`~250 Ma`), linking a single inter-domain HGT event to a global biogeochemical reorganization of Earth's methane carbon cycle (Rothman et al. 2014).
2. **Origin of Aerobic, Heterotrophic, Halophilic Archaea (`Halobacteria`) from Anaerobic Methanogens**: Extreme halophilic archaea (*Halobacterium*, *Haloferax*) inhabit saturated solar salterns (`3–5 M NaCl`) as **aerobic chemoheterotrophs**, utterly unlike their strictly anaerobic methanogenic euryarchaeal sisters. Comparative phylogenomics (Nelson-Sathi et al. 2012, 2015) uncovered massive **bacterial gene influxes (`>1,000` bacterial gene families)** at the stem of Haloarchaea—and independently at the stems of `Thaumarchaeota` (ammonia-oxidizing archaea) and `Thermoplasmatales`—importing aerobic respiratory cytochrome oxidases (`coxABCD`), menaquinone synthesis, TCA/glycolytic catabolic shunts, potassium (`Trk`/`Kdp`) uptake pumps for "salt-in" osmoadaptation, and bacterial sensory photoreceptors (**bacteriorhodopsin / halorhodopsin** retinylidene proton/chloride pumps). Literally overnight on geological timescales, bacterial HGT converted anaerobic obligate lithotrophs into oxygen-respiring, light-harvesting extremophiles.

#### 3.1.2 Wiring Planetary Bioenergetics: Photosynthesis and the Great Oxidation Event

Before **Cyanobacteria (`Cyanobacteriota`)** evolved oxygenic water-splitting photosynthesis (`~2.4–2.7 Ga`), **anoxygenic photosynthesis** existed across six scattered bacterial phyla: purple bacteria (`Pseudomonadota`, Type II pheophytin-quinone reaction center `RC-II`), filamentous anoxygenic phototrophs (`Chloroflexota`, `RC-II`), green sulfur bacteria (`Chlorobiota`, Type I iron-sulfur `RC-I`), heliobacteria (`Bacillota`, `RC-I`), *Chloracidobacterium* (`Acidobacteriota`, `RC-I`), and *Gemmatimonas phototrophica* (`Gemmatimonadota`, `RC-II`). Rather than implying that the Last Bacterial Common Ancestor possessed both reaction centers and lost them in 95% of non-phototrophic phyla, whole-cluster phylogenies prove that entire **`40–50 kb` photosynthesis super-operons** (bacteriochlorophyll `bch` synthesis + carotenoid `crt` synthesis + `puf`/`puh` reaction center subunits, as vividly caught *in flagrante* inside *Gemmatimonas*!) moved laterally across bacterial phyla via megaplasmids and `ICEs`—while Cyanobacteria uniquely united a Type I (`PSI`) and a Type II (`PSII` coupled to the $\mathrm{Mn_4CaO_5}$ oxygen-evolving complex) reaction center inside a single cell.

Even today, horizontal shuttling of photosynthetic machinery persists in the open ocean: lytic and temperate **marine cyanophages** infecting *Prochlorococcus* and *Synechococcus* (the picocyanobacteria responsible for ~25% of oceanic primary production; `86` high-confidence `M3` transfers resolved across `328` cyanobacterial genomes in `HGTstart`) carry viral copies of core Photosystem II reaction-center proteins **`psbA` (`D1`) and `psbD` (`D2`)**, plastocyanin (`petE`), ferredoxin (`petF`), high-light inducible proteins (`hlip`), and phosphate-starvation periplasmic binding protein **`pstS`**. During viral infection, phage-encoded `D1` replaces photo-damaged host `D1` inside thylakoid membranes to maintain ATP/NADPH generation for virion assembly, while homologous recombination between phage and host `psbA` alleles continuously reshuffles photosynthetic genotypes across global ocean gyres (Lindell et al. 2004; Sullivan et al. 2006). Following the `GOE`, horizontal dissemination of **heme-copper terminal oxygen reductases (`A-`, `B-`, and `C-family` cytochrome $c$/$cbb_3$ oxidases)**, superoxide dismutases (`Fe/Mn-SOD`, `Cu/Zn-SOD`), and catalases enabled anaerobic phyla across both Bacteria and Archaea to survive—and ultimately respire—molecular oxygen.

#### 3.1.3 Anthropogenic HGT in Real Time: Clinical Antimicrobial Resistance (`AMR`) Mobilomes

Nowhere is the velocity of prokaryotic HGT more sobering than in the post-1940 clinical **Antimicrobial Resistance (`AMR`) crisis**. Most clinical resistance determinants did *not* evolve *de novo* inside human hospitals; for hundreds of millions of years, soil Actinomycetota (*Streptomyces*, *Amycolatopsis*) and environmental Proteobacteria synthesized $\beta$-lactams, aminoglycosides, glycopeptides, and polymyxins during rhizosphere chemical warfare and evolved self-protective resistance enzymes (**the environmental proto-resistome**, D'Costa et al. 2006). Industrial deployment of millions of metric tons of antibiotics created an unprecedented planetary selective sieve that captured environmental resistance genes onto **nested "Russian-doll" mobile genetic hierarchies** (Partridge et al. 2018):
1. **Gene Cassettes + Site-Specific Integrons (`IntI1` / `attI` / `attC`)**: Promiscuous tyrosine-recombinase **Class 1 Integrons** capture promoterless open reading frames (`bla`, `aac`, `dfrA`, `aadA`) at `attI`, driving instant high-level expression from a single strong integron promoter $P_c$ (`SOS`-inducible under fluoroquinolone/$\beta$-lactam DNA/cell-wall stress!).
2. **Insertion Sequences & Composite Transposons (`IS26`, `ISEcp1`, `ISApl1`, `Tn4401`)**: Flanking `IS` elements excise clinical integrons from environmental chromosomes—for example, `ISEcp1` mobilized **`blaCTX-M`** extended-spectrum $\beta$-lactamases directly from harmless rhizosphere *Kluyvera* chromosomes onto clinical plasmids; `Tn4401` mobilized **`blaKPC`** carbapenemases; `ISApl1` mobilized colistin-resistance phosphoethanolamine transferase **`mcr-1`** across livestock and hospital Enterobacterales; `Tn1546` transferred **`vanA`** glycopeptide resistance from Enterococci into methicillin-resistant *Staphylococcus aureus* (`VRSA`); and composite transposons disseminated New Delhi metallo-$\beta$-lactamase **`blaNDM-1`** from *Acinetobacter* chimeras worldwide within `<5` years.
3. **Broad-Host-Range Epidemic Conjugative Plasmids (`IncF`, `IncA/C`, `IncX4`, `IncHI2`, `IncN`)**: Once docked onto self-transmissible plasmids encoding addiction toxin–antitoxin (`TA`) stability modules, multi-drug resistance islands sweep across *Klebsiella pneumoniae*, *Escherichia coli*, *Pseudomonas aeruginosa*, and *Acinetobacter baumannii* inside hospital intensive-care biofilms and wastewater treatment plants.

---

### 3.2 Pan-Archaeplastida and Land Plant Terrestrialization: From Primary Plastid Symbiosis to Subaerial Terrestrial Conquest

For decades after the acceptance of primary cyanobacterial plastid endosymbiosis (`1° EGT`, ~1.2–1.6 Ga), a pervasive textbook orthodoxy held that once the ancestors of green plants erected rigid cellulosic/pectic cell walls and abandoned phagotrophy, exogenous horizontal gene transfer into **Archaeplastida** (`Plantae` *sensu lato*: **Glaucophyta**, **Rhodophyta**, and **Viridiplantae** [`Chlorophyta` + `Streptophyta`]) effectively ceased. Under that view, the conquest of land by streptophyte algae (`~500–450 Ma`)—one of the most consequential ecological transformations in Earth history, oxygenating the Phanerozoic atmosphere, weathering continental silicates, building terrestrial soils, and creating the trophic foundation for all terrestrial animal and fungal life—was achieved purely by duplicating and rewiring native vertical genes.

Comprehensive, cobiont-decontaminated phylogenomics across **`123` chromosome- and high-contiguity Archaeplastida genomes** (`1` Glaucophyta [*Cyanophora paradoxa*], `13` Rhodophyta, `37` Chlorophyta, and `72` Streptophyta spanning charophyte algae [*Klebsormidium nitens*, *Chara braunii*, *Closterium*], bryophytes [*Physcomitrium patens*], lycophytes [*Selaginella moellendorffii*], basal angiosperms [*Amborella trichopoda*], monocots, and core eudicots; `4,180,479` total proteins, **`0 / 43,420` BUSCO `CORE` false positives**) decisively overturns that orthodoxy. Alongside **`2,496` primary/plastid-associated `asReceptorEGT` genes**, Archaeplastida genomes harbor **`7,385` decontaminated, synteny-verified exogenous `asReceptorHGT` proteins** (`9,881` total exogenous acquisitions consolidated across **`2,055` orthologous gene families**)! Far from ceasing after plastid origin, exogenous HGT operated in **episodic adaptive waves across 1.2+ billion years**, donating functions from free-living **Bacteria** (`Pseudomonadota`, `Cyanobacteriota`, `Actinomycetota`, `Bacteroidota`, `Bacillota` — accounting for `76.8%` of strict receptor records), **Fungi** (`Ascomycota`, `Glomeromycotina` mycorrhizal symbionts), **Chromalveolata/SAR** (stramenopiles, oomycetes, haptophytes), and **Viruses**.

#### 3.2.1 Extremophilic Algal Radiation Before Terrestrialization (*Galdieria sulphuraria* and Prasinophytes)

Even within aquatic and subaerial red and green microalgae, HGT unlocked extreme habitats inaccessible to ancestral phototrophs. Most dramatically, unicellular thermoacidophilic red algae of the class `Cyanidiophyceae` (*Galdieria sulphuraria*, *Galdieria partita*, *Cyanidioschyzon merolae*, *Cyanidium caldarium*) thrive inside volcanic hot sulfur springs at **`pH 0.5–3.0` and `50–56 °C`**, embedded in heavy-metal-saturated (`As`, `Hg`, `Cd`) endolithic crusts—and *G. sulphuraria* uniquely metabolizes `>50` exogenous carbon sources heterotrophically in complete darkness. Schönknecht et al. (2013) and our pan-Archaeplastida screen demonstrate that *Galdieria* achieved this polyextremophilic lifestyle via **`≥75` distinct horizontal gene acquisitions from extremophilic Archaea and Bacteria**, subsequently amplified into ~5% of its nuclear proteome: archaeal **soluble ATPases** correlating with extreme heat tolerance, bacterial **arsenate reductases and mercuric reductases / ` ArsB` efflux pumps**, high-affinity **proton-coupled sugar/amino-acid symporters**, and osmotic glycerol/polyol transporters! Similarly, marine picoprasinophytes (*Ostreococcus*, *Micromonas*, *Bathycoccus*) integrated giant viral (`Phycodnaviridae`) glycosyltransferases and bacterial metalloproteins adapting them to oligotrophic pelagic iron limitation.

#### 3.2.2 Five Molecular Pillars of Land Plant Terrestrialization and Angiosperm Diversification

When ancestral **streptophyte algae** (specifically terrestrial/subaerial grades related to *Klebsormidium*, *Chara*, and `Zygnematophyceae`, Cheng et al. 2019; Ma et al. 2022) transitioned from buffered aquatic habitats onto bare mineral rock surfaces during the Cambrian–Ordovician (`~510–450 Ma`), they confronted five simultaneous lethal stresses: rapid **desiccation**, unattenuated solar **UV-B radiation**, extreme **diurnal thermal swings**, fluctuating **atmospheric $\mathrm{CO_2}/\mathrm{O_2}$ ratios**, and mechanical **gravity + soil pathogen/mycorrhizal interactions**. Integrating our `123`-genome bounded timeline (`Figure 3` & `Figure 4`), `10,000`-replicate `IQ-TREE RELL AU` topology tests across `35` focal loci (`35 / 35` rejecting vertical monophyly $H_0$ at $p_{\text{AU}} \le 0.0234$, with `32 / 35` at $p_{\text{AU}} < 0.001$; Table 3.1), and multi-omics T-DNA knockout phenotyping in *Chlamydomonas reinhardtii* and *Arabidopsis thaliana* highlights five HGT-powered functional pillars:

##### Pillar 1 — Cell-Wall Biogenesis, Vascular Remodeling, and Membrane Restructuring (`GS1`, `GS2`, `PAL`, `YUC`, Glycerophospholipases)

Surviving subaerial turgor shifts, mechanical wind/gravity loads, and microbial penetration required dynamic remodeling of primary and secondary plant cell walls and plasma membranes:
- **Membrane Glycerophospholipase Burst at the Embryophyta Origin**: Gene Ontology enrichment at the ancestral **Embryophyta** stem node reveals an extraordinary horizontal expansion of **glycerophospholipase activity** (`73 / 187` tested nodal records, Benjamini–Hochberg $q = 1.2 \times 10^{-87}$), equipping earliest land plants with rapid phospholipid membrane remodeling under freezing, drought, and oxylipin wound signaling.
- **$\beta$-Glucan / Callose Synthases (`GS1 / GSL11` and `GS2 / GSL05`)**: Callose ($\beta$-1,3-glucan) is indispensable for plant cytokinesis cell-plate assembly, plasmodesmatal permeability gating, pollen-tube walls, sieve-plate pores in vascular phloem, and rapid **papillae barriers** against fungal/oomycete haustorial penetration. Multi-kingdom ML phylogenetics and RELL AU topology testing demonstrate that key Pentapetalae/angiosperm $\beta$-glucan synthase paralogs—including **`GS1 / GSL11` (`AT3G59100`, ~96 Ma)** and **`GS2 / GSL05` (`AT4G03550`, derived from `Chromalveolata`/stramenopile donors ~117 Ma; $\text{AI} = 13.44, \text{hU} = 73.9, \text{hBL} = 97.34, p_{\text{AU}} = 4.95 \times 10^{-81}$ and $1.22 \times 10^{-36}$)**—entered plants via inter-kingdom HGT! Experimental *Arabidopsis* `gs1` knockouts suffer severe leaf chlorosis, reduced leaf count, and stunted stems, while `gs2` knockouts exhibit dwarfism, premature senescence, and impaired mitochondrial TCA respiratory flux (`Figure 5` & `Figure S21–S22`). Together with younger `37–68 Ma` bacterial/fungal cell-wall modifiers—glycoside hydrolase **`GH9B11`** (`endoglucanase`) and acetylxylan esterase **`AXE1`** (whose knockouts coordinately depress starch/sucrose carbon allocation)—exogenous enzymes repeatedly re-engineered plant cell-wall plasticity.
- **Phenylpropanoid Lignin/UV-Screen Precursors (`PAL`) and Auxin Morphogenesis (`TAA`/`YUC`)**: Reinforcing earlier landmark discoveries in *Klebsormidium*, *Physcomitrium*, and Zygnematophyceae (Emiliani et al. 2009; Yue et al. 2012; Cheng et al. 2019), soil-bacterial/fungal horizontal capture of **phenylalanine ammonia-lyase (`PAL`)** unlocked the entire phenylpropanoid pathway (producing **flavonoid UV-B sunscreens**, sporopollenin spore coats, and **vascular lignin**!), while bacterial flavin monooxygenases (**`YUCCA`**) paired with tryptophan aminotransferase (**`TAA`**) established the canonical **indole-3-acetic acid (`IAA` auxin)** biosynthetic pathway governing polar tropism, rhizoid/root initiation, and vascular cambium differentiation, and soil-bacterial **`GRAS` transcription factors** (`DELLA`, `NSP1/2`, `SHR`/`SCR`) laid the regulatory foundation for radial root patterning and **arbuscular mycorrhizal (`AMF`)** symbiosis!

##### Pillar 2 — Polyamine Homeostasis and the Reproductive-to-Vegetative Growth Switch (`AIH`)

Polyamines (**putrescine**, **spermidine**, and **spermine**) are polycationic aliphatic regulators essential for stabilizing nucleic acids and thylakoid membranes, scavenging reactive oxygen species (`ROS`), and governing cell-cycle progression versus organogenesis. Unlike animals and fungi (which synthesize putrescine exclusively from ornithine via `ODC`), green plants (`Viridiplantae`) synthesize putrescine from arginine via arginine decarboxylase (`ADC` $\to$ agmatine), hydrolyzed via **agmatine iminohydrolase (`AIH`, `[EC 3.5.3.12]`)** and `CPA` into putrescine + urea.

Multi-kingdom phylogenomics proves that Viridiplantae **`AIH`** (*Chlamydomonas reinhardtii* `CrAIH1` [`XP_001689799.1`] and *Arabidopsis thaliana* `AT5G08170`) was acquired horizontally from **Bacteria** ($\text{AI} = 56.85, \text{hU} = 94.0, \text{hBL} = 98.36$; vertical monophyly rejected at $p_{\text{AU}} = 1.55 \times 10^{-78}$ in *C. reinhardtii* and $p_{\text{AU}} = 0.0113$ in *A. thaliana*; `Figure 4A` & Table 3.1). Functional mutagenesis across both unicellular green algae and vascular plants revealed a conserved macroevolutionary role:
- **In unicellular *C. reinhardtii***, `aih` disruption significantly depresses chlorophyll pigment content and PAM photosynthetic efficiency, prolongs cell-cycle division time, triggers cell-wall rupture subsets, and increases cell diameter (`Total FWS` flow cytometry, `Figure S14–S15`)—demonstrating that bacterial `AIH` acquisition enabled green algae to modulate the fundamental life-history trade-off between **rapid reproductive cell proliferation and prolonged vegetative cell enlargement**.
- **In multicellular *A. thaliana***, exon-specific T-DNA disruptions (`aih1`/`AIH8544` in exon 4 disrupting all isoforms; `aih2`/`AIH8941` and homozygous embryo-lethal/non-germinating `MT-AIH3` in exon 1) alter primary root elongation and root bifurcation at 7 days, delay floral transition while expanding vegetative rosette leaf size/number at 30 days, and delay seed setting while enlarging vegetative stems at 60 days (`Figure 4B`). Joint 30-day metabolomics and transcriptomics revealed that while `aih` mutation sharply depletes **putrescine** ($P < 0.01$), it triggers a paradoxical **compensatory over-accumulation of spermidine** via an alternative cyanobacterial-derived carboxyspermidine-like metabolic shunt (`Figure 4E–F`), reprogramming cytokinin, steroid, and starch/sucrose signaling cascades. Under **7-regime abiotic stress assays** (`Figure 4G–N`), `aih1` exhibits remarkable organ-specific plasticity—maintaining **`4.36-fold` longer primary roots than wild type under acute `3% NaCl` salinity (`32.50 ± 5.96 mm` vs. `7.46 ± 2.46 mm` in WT, Tukey $P < 0.001$)** while `aih2` exhibits heightened lateral-root sensitivity under salt and heavy-metal stress!

##### Pillar 3 — Two-Component Environmental & Ethylene Histidine Kinase Signaling (`HK1–HK3`) and Nucleotide Salvage (`APRT1–APRT2`)

Prokaryotes sense external osmolarity, redox state, and chemical ligands primarily through **Two-Component Systems (`TCS`)** comprising a membrane sensor **Histidine Kinase (`HK`)** that autophosphorylates a conserved His residue and transfers the phosphoryl group to an Asp residue on a response regulator. Beyond primary plastid cyanobacterial inheritance, angiosperms/rosids expanded and diversified specialized receptor histidine kinases via bacterial HGT (`~110 Ma`, $\text{AI} = 35.66, \text{hU} = 150.0, \text{hBL} = 97.31, p_{\text{AU}} = 4.14 \times 10^{-48}$ to $2.40 \times 10^{-4}$; Table 3.1):
- **`HK1 / ERS2` (`AT1G04310`, Ethylene Response Sensor 2)** and **`HK2 / ETR2` (`AT3G23150`, Ethylene Receptor 2)**: Subfamily-II ethylene receptors governing gaseous phytohormone perception, senescence, shade avoidance, and salt/submergence root plasticity (`hk1` knockouts display curled stems and dark-green delayed-senescence leaves; `hk2`/`etr2` knockouts display stunted vegetative growth under control conditions yet maintain **`3.83-fold` longer primary roots under `3% NaCl` salinity [`28.56 ± 3.23 mm` vs. `7.46 mm` WT, $P < 0.001$]** while depressing Calvin/C4 carbon-assimilation enzymes!).
- **`HK3 / AHK5` (`AT5G10720`, Cytosolic/Membrane $\mathrm{H_2O_2}$-Responsive Histidine Kinase 5)**: Integrates endogenous reactive oxygen species (`ROS`), ethylene, and nitric oxide (`NO`) signals to control stomatal closure against foliar bacterial pathogens and abiotic stress; *Arabidopsis* `ahk5` knockouts exhibit dwarfed stems and pronounced root/rosette hypersensitivity across salinity, heavy-metal, and drought-recovery regimes (`Figure S18` & `Figure S24`).
- **Purine Salvage Phosphoribosyltransferases (`APRT1 / APT4` [`AT4G12440`] & `APRT2 / APT2` [`AT1G80050`])**: Acquired from bacterial donors near the Pentapetalae base (`~117 Ma`, $\text{AI} = 44.15, \text{hU} = 145.0, \text{hBL} = 98.84, p_{\text{AU}} = 2.59 \times 10^{-5}$ and $0.0234$), `APRT` recycles free adenine + `PRPP` directly into `AMP` (a vital reaction both for energetic nucleotide salvage and for clearing **cytokinin nucleobases**!). Subfunctionalization partitioned the duplicated xenologs: `aprt1` mutants suffer severe stem curling, dwarfism, and mitochondrial TCA cycle suppression, whereas `aprt2` displays specialized conditional redundancy (`Figure S19–S20`).

##### Pillar 4 — Carbon-Concentrating Mechanisms & Fluctuating Atmospheric $\mathrm{CO_2}$ (`βCA1–βCA4`)

Over the `1.2-Byr` evolutionary span of Archaeplastida (`Figure 3`), atmospheric $\mathrm{CO_2}$ plummeted by more than an order of magnitude from Neoproterozoic/Cambrian highs (`>3,000–5,000 ppm`) to Carboniferous and Cenozoic lows (`180–400 ppm`) while $\mathrm{O_2}$ rose toward `21–30%`, starving `RubisCO` of $\mathrm{CO_2}$ and triggering wasteful photorespiration. Across `123` Archaeplastida genomes, our screen recovered **`579` horizontally transferred carbonic-anhydrase-associated (`CA`, `[EC 4.2.1.1]`, catalyzing rapid reversible $\mathrm{CO_2 + H_2O \rightleftharpoons HCO_3^- + H^+}$ interconversion) protein records** spanning $\alpha$-, $\beta$-, and $\gamma$-CA folds! Rigorous **Archaea-outgroup-rooted multi-kingdom maximum-likelihood phylogenies** (`1,000`-replicate `UFBoot %` + `10,000`-replicate `IQ-TREE RELL AU` tests across `4,938` multi-kingdom homologs; `Figure S9`, resolving historical RefSeq plant-contaminated *Corynebacterium* assembly artifacts!) confirm that core *Arabidopsis* **$\beta$-carbonic anhydrases (`βCA1`–`βCA4`)**—targeted differentially across chloroplast stroma (`βCA1`, essential for seedling establishment at ambient $\mathrm{CO_2}$ and stomatal $\mathrm{CO_2}$ sensing!), cytosol (`βCA2`, `βCA3`), and plasma membrane (`βCA4`)—derive from ancient prokaryotic horizontal acquisition, supplying the rapid $\mathrm{HCO_3^-/CO_2}$ equilibration engine for stomatal guard-cell regulation and C3/C4 mesophyll diffusion.

##### Pillar 5 — Cryptogam Innovations: Desiccation, Photoreception (`Neochrome`), and Heavy-Metal Detoxification

In early-diverging bryophytes (*Physcomitrium*, *Marchantia*) and vascular seed-free plants (*Selaginella*, leptosporangiate ferns *Ceratopteris* / *Adiantum*), additional HGT waves solved specialized niche bottlenecks: bacterial/fungal **transaldolases (`TAL`)**, **DNA photolyases** repairing UV-induced cyclobutane pyrimidine dimers, fungal **ABA phytohormone receptor precursors (`PYL`-like START domains)**, bacterial **arsenite `ACR3` efflux transporters** enabling *Pteris vittata* fern arsenic hyperaccumulation, bacterial **`TpsA`/insecticidal toxin proteins** protecting fern fronds against herbivores (Li et al. 2018, 2022), and the celebrated **fern `Neochrome`**—a chimeric red/far-red phytochrome + blue-light phototropin photoreceptor transferred horizontally from **hornwort bryophytes (`Anthocerotophyta`) into ferns (`Polypodiales`) ~179 Ma** (Li et al. 2014), enabling ferns to diversify beneath the dim, shaded angiosperm rainforest canopy!

| Focal *A. thaliana* / *C. reinhardtii* HGT Locus | Gene Symbol & Pathway Module | Donor Clade & Bounded Acquisition Epoch | `HGTstart` Scores (`AI` / `hU` / `hBL`) | `IQ-TREE` RELL AU Reject $H_0$ ($p_{\text{AU}}$) | Validated Knockout / Multi-Omics / Abiotic Stress Phenotype |
|---|---|---|---|---|---|
| **`AT5G08170` / `XP_001689799`** | **`AIH` / `CrAIH1`** (Agmatine iminohydrolase; Polyamine hub) | Bacteria $\to$ Viridiplantae stem (`>1,000 Ma`) | `56.85` / `94.0` / `98.36` | `$1.55 \times 10^{-78}$` (*Cr*); `$0.0113$` (*At*) | Prolongs algal cell cycle & enlarges cells; controls *Arabidopsis* root branching, floral timing, spermidine shunt, & `4.36×` longer roots under `3% NaCl` |
| **`AT1G04310`** | **`HK1 / ERS2`** (Subfamily-II ethylene sensor HK) | Bacteria $\to$ Rosids / Pentapetalae (`~110 Ma`) | `35.66` / `150.0` / `97.31` | `$4.14 \times 10^{-48}$` to `$2.40 \times 10^{-4}$` | Curled stems, delayed leaf senescence; knockout downregulates Calvin/C4 (`RubisCO`, `PEPC`) and glycolytic carbon flux |
| **`AT3G23150`** | **`HK2 / ETR2`** (Ethylene receptor histidine kinase 2) | Bacteria $\to$ Rosids / Pentapetalae (`~110 Ma`) | `35.66` / `150.0` / `97.31` | `$< 10^{-4}$` (`REJECT H0`) | Reduced basal shoot growth; `3.83×` primary root maintenance under `3% NaCl` salinity (`28.56` vs. `7.46 mm` WT, $P < 0.001$) & drought trade-offs |
| **`AT5G10720`** | **`HK3 / AHK5`** ($\mathrm{H_2O_2}$/ROS two-component sensor HK) | Bacteria $\to$ Rosids / Pentapetalae (`~110 Ma`) | `35.66` / `150.0` / `97.31` | `$< 10^{-4}$` (`REJECT H0`) | Dwarfed stems; severe lateral-root & rosette hypersensitivity under salinity, heavy metals, and post-drought recovery |
| **`AT4G12440` & `AT1G80050`** | **`APRT1 / APT4` & `APRT2 / APT2`** (Adenine phosphoribosyltransferase) | Bacteria $\to$ Pentapetalae (`~117 Ma`) | `44.15` / `145.0` / `98.84` | `$2.59 \times 10^{-5}$` & `$0.0234$` | Purine/AMP & cytokinin salvage; `aprt1` causes stem curling, dwarfism, and suppression of mitochondrial TCA rate-limiting enzymes |
| **`AT3G59100` & `AT4G03550`** | **`GS1 / GSL11` & `GS2 / GSL05`** ($\beta$-1,3-glucan / callose synthases) | Chromalveolata / Microbial $\to$ Pentapetalae (`~96–117 Ma`) | `13.44` / `73.9` / `97.34` | `$4.95 \times 10^{-81}$` & `$1.22 \times 10^{-36}$` | Cell-plate, sieve-pore & defense callose; `gs1` chlorosis/stunting, `gs2` early senescence/dwarfism & TCA respiratory suppression |
| **`AT3G01500`..`AT1G70410`** | **`βCA1`–`βCA4`** ($\beta$-Carbonic anhydrases; `579` pan-plant records) | Prokaryotes $\to$ Early Archaeplastida / Viridiplantae | Multi-clade nested | `$< 0.001$` across focal `CA` panel (`35/35`) | Chloroplast, cytosolic & plasma-membrane $\mathrm{CO_2/HCO_3^-}$ equilibration, stomatal $\mathrm{CO_2}$ sensing, and C3/C4 carbon concentration |
| **`CHR9`, `GLOX`, `GH9B11`, `AXE1`** | Recent Brassicaceae/Rosid HGT cohort (`4` loci) | Diverse Bacterial, Fungal & Viral donors (`37–68 Ma`) | Verified syntenic nuclear loci | `$< 0.01$` (`35/35` focal panel) | `70%` alter plant height/biomass; knockouts coordinately suppress starch/sucrose `AGPase`/`GBSS` storage & trigger `PSI/PSII` redox shift |

*Table 3.1. Experimentally and phylogenetically validated HGT-derived functional modules in Viridiplantae (`10,000`-replicate `IQ-TREE RELL AU` topology tests, T-DNA knockout morphometrics, DIA-NN proteomics, and 7-regime abiotic stress phenotyping).*

---

### 3.3 Metazoa, Fungi, and Chromalveolata/SAR: Herbivory Arms Races, Osmotrophic Virulence, and Marine Multicellularity

Expanding `HGTstart` under uniform decontamination and polarity standards across **`347` Metazoan genomes** (`202` invertebrates + `145` vertebrates; `5,489` decontaminated HGTs, `0 / 12,778` BUSCO `CORE` false positives), **`104` Fungal genomes** (`1,850` decontaminated HGTs, `0 / 18,796` `CORE` false positives), and **`124` `PhaeoExplorer` brown-algal and stramenopile (`SAR`) assemblies** (`1,068` retained HGTs across `91` carrier genomes) demonstrates that horizontal gene acquisition repeatedly catalyzed trophic revolutions across non-plant eukaryotes as well (Table 3.2).

#### 3.3.1 Metazoa: Breaking the Plant Cell Wall and Chemical Defense Fortress

Land plants defend their calorie-rich tissues behind two formidable barriers: indigestible **lignocellulosic/pectic cell walls** (cellulose, hemicellulose xylans/xyloglucans, and homogalacturonan pectins) and lethal **secondary metabolite toxins** (phenolic glycosides, glucosinolates, cyanogenic glucosides, alkaloids, terpenoids). Ancestral metazoan genomes completely lack endogenous cellulases (`GH5`, `GH45`), pectinases (`GH28` polygalacturonases, `PL1`/`PL3` pectate lyases), and xylanases! How did phytophagous insects and plant-parasitic nematodes become Earth's dominant macroscopic herbivores?

1. **Convergent Acquisition of Microbial Plant Cell Wall-Degrading Enzymes (`PCWDEs`) in Beetles and Nematodes**:
   - Across **Phytophaga beetles** (`Coleoptera`: Cerambycidae longhorn beetles, Chrysomelidae leaf beetles, Curculionidae weevils) and wood-boring Buprestidae such as the **emerald ash borer (*Agrilus planipennis***, `13,371` nuclear genes, `30` curated whole-proteome HGT gold-standard loci recovered by `HGTstart` at **`100.0%` balanced recall and `F1 = 93.8%`**, `99.97%` whole-proteome specificity!), multiple independent bacterial and Ascomycota fungal transfers endowed beetle midguts with multi-intron, high-expression nuclear **`GH28` polygalacturonases, `GH45`/`GH5` endo-$\beta$-1,4-glucanases, `GH10`/`GH11` xylanases, and $\beta$-fructofuranosidases (`invertases`)** (McKenna et al. 2019; Pauchet & Heckel 2013).
   - Almost identically, obligate **plant-parasitic nematodes**—root-knot nematodes (*Meloidogyne incognita*), cyst nematodes (*Globodera*, *Heterodera*), and pinewood wilt nematodes (*Bursaphelenchus xylophilus*)—repeatedly captured rhizosphere bacterial (`Proteobacteria`, `Actinobacteria`, `Bacteroidetes`) and fungal **`GH5` cellulases, `PL3` pectate lyases, expansin-like proteins, chorismate mutases, and polygalacturonases** (Danchin et al. 2010), secreted directly through their esophageal stylet to dissolve host middle lamellae during root invasion!
2. **Direct Plant-to-Insect Gene Piracy in the Phloem-Feeding Whitefly (*Bemisia tabaci*)**:
   The cosmopolitan agricultural super-pest *Bemisia tabaci* (`Hemiptera`, harboring `>140` horizontally acquired bacterial, fungal, and plant genes; `78.2%` automated single-pass whole-proteome recall in `HGTstart`) achieved a stunning evolutionary coup: **stealing host plant defense-modifying and biosynthetic genes directly from the plants it feeds upon!**
   - **`BtPMaT1` (Phenolic Glucoside Malonyltransferase 1, Xia et al. 2021 *Cell*)**: Plants accumulate toxic flavonoid and phenolic glycosides to poison herbivores, using endogenous `BAHD`-family malonyltransferases for vacuolar storage/turnover. Approximately `35–86 Ma`, an ancestral *B. tabaci* captured a functional **plant `PMaT` locus** into its germline chromosome (complete with spliceosomal introns and host flanking synteny!). Expressed at high levels in whitefly gut tissues, `BtPMaT1` malonylates ingested plant phenolic glucosides into harmless, excreted conjugates—whereas transgenic tomato plants expressing dsRNA (`HIGS` RNAi) against `BtPMaT1` suffer **100% whitefly mortality** without harming non-target pollinators!
   - **`BtFAD2-9` ($\Delta 12$ Fatty-Acid Desaturase, Gong et al. 2024)**: Animals universally lack $\Delta 12$ desaturases and must obtain essential polyunsaturated linoleic acid (`18:2n-6`) from their diet—a severe bottleneck on nutrient-poor phloem sap. *B. tabaci* captured a **plant $\Delta 12$ `FAD2` gene** and expanded it into a `13`-gene nuclear family (`BtFAD2-9`), enabling autonomous *de novo* synthesis of polyunsaturated prostaglandin precursors that supercharge whitefly fecundity across `>600` host plant species! *(Crucially, as demonstrated in Section 1.2.2, `HGTstart`'s outgroup-assisted `MAD` polarity engine resolves `BtPMaT1` and `BtFAD2-9` with `0 / 24` reverse-direction inversions when scanning plant donor genomes!)*
   - Analogous arthropod leaps include fungal **carotenoid cyclase-phytoene synthase / desaturase (`CrtYB`/`CrtI`)** transfers into **pea aphids (*Acyrthosiphon pisum*)** and **spider mites (*Tetranychus urticae*)** (Moran & Jarvik 2010, governing red/green body-color polymorphism controlling ladybird vs. parasitoid wasp predation!), bacterial **$\beta$-cyanoalanine synthase (`CAS`)** enabling spider mites and lepidopterans to detoxify plant hydrogen cyanide (`HCN`), bacteriophage/bacterial **cytolethal distending toxin B (`cdtB`)** tandemly integrated into *Drosophila ananassae* and aphids to kill invading parasitoid wasp embryos (Verster et al. 2019), and massive (`~8–10%` transcriptome) foreign metabolic repertoires—including functional bacterial **non-ribosomal peptide synthases and polyketide synthases (`NRPS`/`PKS`)**—defending asexual **bdelloid rotifers (*Adineta vaga*)** against fungal pathogens (Nowell et al. 2018, 2024).

#### 3.3.2 Fungi: Osmotrophic Saprotrophy, Anaerobic Cellulosomes, Secondary Metabolite Clusters, and Cross-Kingdom Effectors (`VdAve1`, `ToxA`)

Across **`104` fungal assemblies** (`1,850` decontaminated `HGTstart` calls; `0 / 18,796` `CORE` false positives across all `18` `M1–M4 × flank-n` parameter regimes, where branch-length-coupled `M1_hbl1_clean` recovers `+42.3%` more ancient transfers than strict sequence-only `M4`), horizontal transfer shaped both the macroevolutionary origin of fungal nutrition and rapid agricultural pathogen emergence:
1. **The Phagotrophy-to-Osmotrophy Nutritional Transition**: Basal opisthokont relatives of fungi are wall-less phagotrophs, whereas true Fungi encase themselves in chitin/$\beta$-glucan walls, secrete extracellular depolymerizing enzymes, and absorb dissolved monomers across high-turgor plasma membranes (**osmotrophy**). Richards et al. (2011) showed that fungi repeatedly imported **prokaryotic secreted glycoside hydrolases, cutinases, peptidases, arsenate/heavy-metal detoxifiers, and high-affinity MFS sugar/oligopeptide symporters** from soil Actinomycetota and Bacillota sharing terrestrial litter niches.
2. **Anaerobic Rumen Fungi (*Neocallimastigomycota*) and Fermentation Re-Engineering (*Saccharomyces* `URA1`)**:
   - Obligate anaerobic gut fungi (*Piromyces*, *Neocallimastix*, *Orpinomyces*) inhabiting herbivore rumens lost oxidative mitochondria (converting them into hydrogenosomes) and conquered recalcitrant forage lignocellulose by capturing **dozens of bacterial `CAZyme` cellulases, hemicellulases, and dockerin domains** from co-resident fibrolytic rumen Clostridia and *Fibrobacter*, assembling extracellular fungal **cellulosomes** (Haitjema et al. 2017)!
   - In budding yeasts (*Saccharomyces cerevisiae* lineage), oxygen-independent fermentative growth (the **Crabtree/anaerobic fermentation lifestyle**) was blocked by one metabolic bottleneck: standard eukaryotic mitochondrial dihydroorotate dehydrogenase (`DHODH`, *de novo* pyrimidine nucleotide synthesis) depends obligatorily on the mitochondrial ubiquinone/oxygen respiratory chain! *Saccharomyces* bypassed oxygen dependence completely by horizontally acquiring a cytosolic, fumarate-utilizing **Class 1A `DHODH` (`URA1`) from lactic acid bacteria (*Lactobacillales*)** (Gojković et al. 2004), while wine strains (*S. cerevisiae* EC1118) continued acquiring subtelomeric `65–170 kb` islands (`FOT1/2` oligopeptide transporters) from non-*Saccharomyces* cellar yeasts (*Torulaspora*, *Zygosaccharomyces*, Novo et al. 2009)!
3. **Whole Secondary-Metabolite Gene Cluster (`SMGC`) Jumps and Cross-Kingdom Virulence Effectors**:
   - Fungi uniquely organize `10–25` polyketide/terpene/NRPS toxin biosynthesis, self-resistance, and efflux genes into physical `30–80 kb` **Secondary Metabolite Gene Clusters (`SMGCs`)**. Entire intact `SMGCs`—including the `23`-gene, `54 kb` toxic **sterigmatocystin/aflatoxin cluster** transferred between *Aspergillus* (`Eurotiomycetes`) and *Podospora anserina* (`Sordariomycetes`, Slot & Rokas 2011) and bikaverin/fumonisin clusters—have jumped intact across fungal classes!
   - Even more remarkably, vascular-wilt pathogen ***Verticillium dahliae*** captured its signature virulence effector **`VdAve1`** (Avirulence on `Ve1` tomato, de Jonge et al. 2012; Snelders et al. 2020) **horizontally from host land plants** (where homologous plant natriuretic peptides / expansin-like proteins regulate cell-wall water homeostasis)! Secreted by *V. dahliae* both in xylem vessels and in soil, `VdAve1` acts as a targeted **antimicrobial protein that selectively inhibits antagonistic rhizosphere Actinobacteria and Sphingomonads**, clearing the host root microbiome so *Verticillium* can invade the vascular cylinder! And in modern cereal agriculture, inter-fungal horizontal transfer of the `11 kb` necrotrophic host-selective toxin **`ToxA`** cassette (carried on a Starships/transposon element) from *Parastagonospora nodorum* into *Pyrenophora tritici-repentis* around **1941** instantaneously created global wheat tan-spot epidemics across millions of hectares (Friesen et al. 2006).

#### 3.3.3 Chromalveolata / SAR and Brown Algae (`PhaeoExplorer`): Alginate Cell Walls, Halometabolism, and Polar Ice-Binding Proteins

The **`SAR` / Chromalveolata supergroup** (Stramenopiles, Alveolates, Rhizaria, plus Cryptophytes and Haptophytes) illustrates how **exogenous bacterial/viral HGT layered onto secondary red-algal plastid `2° EGT`** spawned entirely novel complex multicellular body plans in the ocean. Across **`124` `PhaeoExplorer` brown-algal and stramenopile assemblies** (Denoeud et al. 2024; `1,068` decontaminated HGT loci across `91` carrier genomes with `460` bounded transfer intervals in `HGTstart`), **brown algae (`Phaeophyceae`**, e.g., *Ectocarpus*, giant kelps *Macrocystis* and *Saccharina japonica* reaching `>40–60 m` length with specialized holdfasts, stipes, blades, and trumpet-hyphae sieve elements!) evolved complex multicellularity ~1,500 Myr independently of both land plants and animals via horizontal acquisitions from **marine Actinomycetota and Flavobacteriia**:
- **Alginate Cell-Wall Biosynthesis (`GMD` and Mannuronan C-5-Epimerases)**: Unlike land plants, brown algal extracellular matrices are built around gel-forming **alginates** ($\beta$-D-mannuronate / $\alpha$-L-guluronate copolymers) cross-linked with $\mathrm{Ca^{2+}}$ and phlorotannins to withstand crashing intertidal wave forces. Phylogenomics proves that brown algae acquired the terminal committed alginate biosynthetic steps—**GDP-mannose 6-dehydrogenase (`GMD`) and mannuronan C-5-epimerases (`MC5E`, expanded massively into `>100` paralogs in kelps to tune frond stiffness vs. flexibility!)**—together with **mannitol-1-phosphate dehydrogenase (`M1PDH`)** carbon-storage enzymes directly from **Actinobacteria** (Michel et al. 2010), while sulfated fucoidan modifiers entered from ancestral eukaryotic/bacterial exchanges.
- **Marine Halometabolism and Coastal Atmospheric Chemistry (`vBPO` / `vIPO`)**: Laminarian kelps accumulate iodide to `30,000×` seawater concentration—the most concentrated biological iodine reservoir known—as an inorganic apoplastic antioxidant scavenging $\mathrm{O_3}$ and $\mathrm{H_2O_2}$ during low-tide emersion, releasing volatile iodine oxides that nucleate coastal cloud condensation nuclei! Both **vanadium-dependent bromoperoxidases (`vBPO`) and iodoperoxidases (`vIPO`)** were captured horizontally from marine bacteria and duplicated into specialized defense arsenals.
- **Diatom Urea Cycles and Polar Microalgal Ice-Binding Proteins (`IBPs`)**: In unicellular stramenopile **diatoms** (*Phaeodactylum tricornutum*, *Thalassiosira pseudonana*, responsible for ~20% of global primary productivity; Bowler et al. 2008), `5–7%` of nuclear genes stem from non-endosymbiotic bacterial HGT, splicing a functional metazoan-like mitochondrial/cytosolic **ornithine–urea cycle** onto red/green-algal plastid pathways to enable rapid nitrogen recycling after marine upwelling pulses. And across **polar sea-ice diatoms (*Fragilariopsis cylindrus*), prymnesiophytes (*Phaeocystis*), dinoflagellates, and chlorophytes** living inside `-2 to -15 °C` brine channels, convergent horizontal transfers of **`DUF3494` Ice-Binding / Antifreeze Proteins (`IBPs`)** from psychrophilic sea-ice bacteria (`Flavobacteriia`/`Gammaproteobacteria`, Raymond & Kim 2012) prevent lethal extracellular ice recrystallization—allowing eukaryotic phototrophs across four distinct supergroups to colonize Earth's cryosphere via a single shared prokaryotic protein fold!

| Kingdom / Supergroup (`HGTstart` Benchmark Scale) | Decontaminated HGT Yield & `CORE` Specificity | Dominant Donor Lineages | Signature Horizontally Acquired Gene Families | Macroevolutionary & Ecological Breakthrough |
|---|---|---|---|---|
| **Bacteria & Archaea** (`495` Bacteria, `328` Cyano, `44` Archaea; `5,275` `CORE` loci) | `1,336` Archaeal (`90.1%` bounded-dated) + `86` Cyano `M3` calls; **`0 / 5,275` `CORE` FP** | Inter-domain Archaea $\leftrightarrow$ Bacteria; Clostridia, Proteobacteria, Cyanophages | `Reverse gyrase`, `pta–ackA`, `coxABCD`, bacteriorhodopsins, `RC-I`/`RC-II` operons, `psbA/D`, `blaNDM-1`/`mcr-1` | Hyperthermophily (`>80 °C`), acetoclastic methanogenesis (`~250 Ma`), haloarchaeal aerobiosis, oceanic photosynthesis, clinical `AMR` |
| **Pan-Archaeplastida** (`123` clean genomes, `4.18M` proteins; `43,420` `CORE` loci) | `9,881` exogenous (`2,496` `EGT` + `7,385` `HGT`, `2,055` OGs); **`0 / 43,420` `CORE` FP** | `Pseudomonadota`, `Cyanobacteriota`, `Ascomycota`, `Chromalveolata`, `Actinomycetota`, `Viruses` | `AIH`, `GS1/GS2`, `HK1–HK3`, `APRT1/2`, `βCA1–βCA4` (`579` CAs), `PAL`, `YUC`, `GRAS`, `TAL`, `ACR3`, `Neochrome` | *Galdieria* hot-spring extremophily; subaerial terrestrialization (`~500–450 Ma`), lignin/UV shields, auxin/ethylene/ROS signaling, `NAD⁺/NADP⁺` balance |
| **Metazoa** (`347` genomes: `202` invert. + `145` vert.; `12,778` `CORE` loci) | `5,489` HGTs (*A. planipennis* whole-proteome **`F1 = 93.8%`**); **`0 / 12,778` `CORE` FP** | Bacteria, Ascomycota Fungi, Host Land Plants (*Viridiplantae*), Phages, *Wolbachia* | `BtPMaT1`, `BtFAD2-9`, `GH5`/`GH28`/`GH45`/`PL3` `PCWDEs`, `CrtYB/CrtI`, `CAS`, `cdtB`, bdelloid `NRPS`/`PKS`, fish `AFP` | Obligate insect & nematode phytophagy, plant toxin neutralization, endogenous `PUFA` & carotenoid synthesis, antiparasitoid defense |
| **Fungi** (`104`-genome census + `26`-proteome sweep; `18,796` `CORE` loci) | `1,850` HGTs (`M1` `+42.3%` recall over `M4`, `F1 = 92.3%`); **`0 / 18,796` `CORE` FP** | Soil `Actinomycetota`, `Bacillota` (`Lactobacillales`/Clostridia), Host Plants, Sister Fungi | Secreted `CAZymes` & rumen dockerins, `URA1` anaerobic `DHODH`, `FOT1/2`, `54-kb` sterigmatocystin `SMGC`, `VdAve1`, `ToxA` | Phagotrophy-to-osmotrophy transition, anaerobic rumen lignocellulose digestion, yeast anaerobic fermentation, vascular wilt & wheat epidemics |
| **Chromalveolata / `SAR`** (`124` `PhaeoExplorer` stramenopile assemblies) | `1,068` HGTs across `91` assemblies (`460` bounded intervals; total **`0 / 80,269` `CORE` FP**) | Marine `Actinomycetota`, `Flavobacteriia`, `Pseudomonadota`, Giant Viruses (`NCLDV`) | Alginate `GMD` & `MC5E` epimerases, mannitol `M1PDH`, `vBPO`/`vIPO` haloperoxidases, urea-cycle enzymes, `DUF3494` `IBPs` | Independent kelp multicellularity & wave-resistant cell walls, coastal iodine oxidative defense, diatom N-recycling, polar sea-ice colonization |

*Table 3.2. Cross-kingdom synthesis of macroevolutionary innovations driven by synteny-verified horizontal gene transfer across `1,565` benchmarked Tree-of-Life genomes.*

> [!IMPORTANT]
> **Synthesis — Why Methodological Precision Determines Biological Truth (Bridge to Part II):** Across all three chapters of Part I, a single unifying theme connects molecular mechanism to macroevolutionary discovery: **genuine horizontal gene transfers leave crisp, multi-dimensional genomic, phylogenetic, directional, and chronological footprints—yet every one of those footprints can be mimicked or obscured by naive computational shortcuts**. Because post-transfer nucleotide amelioration erases `GC3s` contrast within `~150–300 Myr` (Chapter 2.2), purely parametric composition scanners miss virtually all pre-Cretaceous eukaryotic innovations (such as embryophyte terrestrialization or *Methanosarcina* `pta–ackA`). Because plants and microbes donate genes *outward* to insects and fungi (`BtPMaT1`, `BtFAD2-9`, `VdAve1`) and share secondary plastid genes with `CRASH` algae (Chapters 1.2 & 3.3), unrooted BLAST `AI`/`hU` surrogates invert transfer directionality. And because unanchored cobiont contigs lack the `NHEJ`-flanked host chromosomal synteny of true nuclear integrations (Chapter 1.4), synteny-blind pipelines mistake sequencing contaminants for biological revolutions. In **Part II (Chapters 4–6)**, we trace the four-generation mathematical history of HGT detection algorithms (`1990s–2026`), dissect the seven deadly HGT artifacts in full formal detail, and demonstrate how `HGTstart` unifies synteny, polarity, orthology, and bounded chronology to resolve them.

---

# Part II: Methodological Progress, Mathematical Formulations, and Fundamental Limitations in HGT Detection

---

## Chapter 4: Four Generations of Computational HGT Detection (1990s–2026)

Horizontal gene transfer (HGT) violates the foundational axiom of classical molecular phylogenetics: that all loci sampled from a single organismal chromosome share a single bifurcating vertical genealogy up to incomplete lineage sorting (ILS) and gene duplication. Because horizontal acquisitions leave distinct signatures across multiple evolutionary timescales—ranging from transient nucleotide composition anomalies immediately after chromosomal integration to deep topological incongruence persisting for over a billion years—computational methods for detecting HGT have evolved through **four distinct paradigmatic generations** between the dawn of whole-genome sequencing in the mid-1990s and modern pangenomic comparative genomics in 2026 (Figure M3).

Understanding the exact mathematical formulations, statistical assumptions, asymptotic complexities, and structural failure modes of Generations 1 through 3 is not merely an exercise in bioinformatics history. Rather, nearly every high-profile HGT controversy of the past twenty-five years—from the refuted claim of 223 bacterial transfers in the draft human genome to the 17.5% HGT inflation in uncleaned tardigrade assemblies and widespread donor–recipient polarity inversions across plant–herbivore and plant–pathogen systems—traces directly to applying a surrogate objective function outside its domain of mathematical validity. This chapter derives the governing equations of each methodological generation from first principles, proves their asymptotic failure boundaries, and establishes why **Generation 4** frameworks exemplified by `HGTstart v1.0.0` must unify sequence homology, conserved vertical negative controls, physical chromosomal synteny, outgroup-polarized tree topology, likelihood hypothesis testing, orthology deduplication, and bounded geological dating within a single coupled inference engine.

![Figure M3. Four Paradigmatic Generations of Computational Horizontal Gene Transfer (HGT) Detection (1990s–2026).](figures/Fig_M03_Four_Generations_of_HGT_Methodology.png)

*Figure M3. Four paradigmatic generations of computational HGT detection (1990s–2026). **(A) Generation 1 (1990s–2008):** Sequence-intrinsic parametric and compositional skew methods (`G+C`/`GC3s` windows, Karlin dinucleotide relative abundance $\delta^*$, $k$-mer Hidden Markov and Interpolated Variable-Order Motif models such as `SIGI-HMM`, `Alien_Hunter`, and `IslandPath-DIMOB`) scan single chromosomes in $O(L)$ time without external reference databases, but lose sensitivity exponentially within $50\text{–}100\text{ Myr}$ due to mutational amelioration while suffering severe false positives on ribosomal operons, tRNAs, and eukaryotic GC isochores. **(B) Generation 2 (2008–2018):** Pairwise sequence alignment and taxonomic bitscore surrogate methods (`Alien Index`, `Alienness`, `hU`, `DarkHorse`, `HGTector2` 2D kernel density clustering) detect ancient cross-clade sequence similarity in $O(|Q|\cdot|DB|)$ time, but remain fundamentally blind to transfer directionality because pairwise similarity is symmetric ($\text{AI} > 0$ even when the focal species is the donor), drop lineage-specific orphans when background ingroup hits are absent, and amplify database or cobiont contamination. **(C) Generation 3 (2012–2023):** Explicit gene-tree scanning and Duplication-Transfer-Loss (`DTL`) species-tree reconciliation (`Notung`, `RANGER-DTL 2.0`, `ALE`, `GeneRax`, `AvP`, `HGTphyloDetect`, `MetaCHIP`) model evolutionary branching directly, but require closed, known species trees across all donor and recipient clades, exhibit strong regime instability across $(\delta, \tau, \lambda)$ event-cost priors and midpoint-rooting long-branch attraction (LBA), omit physical flanking decontamination, and scale poorly across large eukaryotic pangenomes. **(D) Generation 4 (2024–2026, `HGTstart v1.0.0`):** A unified six-gate architecture coupling unmasked Step-0 `CORE` vertical specificity auditing (`0 / 80,269` FP), native empty-ingroup orphan rescue, bilateral physical flanking and `>=10-N` chimera rejection, `s4b` local-spine outgroup-assisted (`OA`) plus MAD rooting unanimity, constrained `IQ-TREE RELL AU` topology testing, WGD/paralog event consolidation, and bounded `timeHGT` geological coexistence intervals.*

---

### 4.1 Generation 1 — Parametric & Sequence-Intrinsic Surrogate Methods

When the first complete bacterial and archaeal chromosomes (*Haemophilus influenzae*, *Escherichia coli* K-12, *Methanocaldococcus jannaschii*, *Synechocystis* sp. PCC 6803) were sequenced between 1995 and 1998, public sequence databases contained too few taxa to construct taxonomically dense gene trees for most open reading frames (ORFs). Early computational HGT detectors—historically termed **parametric** or **surrogate sequence-intrinsic** methods (Lawrence & Ochman, 1997, 1998; Karlin, 1998, 2001)—circumvented sparse database coverage by exploiting an empirical property of prokaryotic genome evolution: each cellular lineage maintains a characteristic genome-wide mutational and selective equilibrium reflected in its base composition, dinucleotide relative abundances, oligonucleotide $k$-mer spectrum, and synonymous codon usage. Under this paradigm, a DNA segment recently imported from a taxonomically distant donor retains the donor's sequence signature and therefore manifests as a localized statistical outlier against the host chromosome's background distribution.

#### 4.1.1 Base Composition Windows (`G+C` and `GC3s`) and Codon-Usage Correspondence Analysis

Let a host genome assembly $G$ of total nucleotide length $L$ have global guanine-plus-cytosine frequency $p_G \in (0, 1)$, and consider a sliding genomic window or protein-coding locus $W$ of length $n$ nucleotides (or $n_c$ sense codons). Let $X_W$ denote the count of `G` and `C` nucleotides in $W$, yielding empirical window composition $\hat{p}_W = X_W / n$. Because first and second codon positions (`GC1`, `GC2`) are tightly constrained by amino-acid nonsynonymous selection, parametric methods evaluate either total window `G+C` or third-position synonymous fourfold/twofold degenerate `G+C` content (`GC3s`):

$$\text{GC3s}(W) = \frac{\sum_{a \in \mathcal{A}_{\text{syn}}} \sum_{c \in \mathcal{C}_3^{\text{GC}}(a)} x_W(c)}{\sum_{a \in \mathcal{A}_{\text{syn}}} \sum_{c \in \mathcal{C}_{\text{syn}}(a)} x_W(c)}$$

where $\mathcal{A}_{\text{syn}}$ is the set of degenerate amino acids (excluding Met and Trp), $\mathcal{C}_{\text{syn}}(a)$ is the synonymous codon family encoding amino acid $a$, $\mathcal{C}_3^{\text{GC}}(a) \subset \mathcal{C}_{\text{syn}}(a)$ is the subset terminating in `G` or `C` at the third codon position, and $x_W(c)$ is the count of codon $c$ in gene $W$. Under an idealized independent-site null hypothesis fail-safed with overdispersion variance $\sigma_{\text{host}}^2$ estimated empirically across endogenous chromosomal windows of matched length, compositional outlier tests compute the standardized $Z$-statistic:

$$Z_{\text{GC}}(W) = \frac{\hat{p}_W - p_G}{\sqrt{\frac{p_G(1 - p_G)}{n} + \sigma_{\text{host}}^2}}$$

flagging candidate alien islands where $|Z_{\text{GC}}(W)| > z_{\alpha/2}$ across contiguous genes.

To capture full 59-dimensional synonymous codon preferences rather than scalar `GC3s`, Médigue et al. (1991) and Lawrence & Ochman (1998) applied **Correspondence Analysis (COA)**—a weighted $\chi^2$-metric singular value decomposition—to the gene-by-codon Relative Synonymous Codon Usage matrix $\mathbf{R} = [RSCU_{g,c}] \in \mathbb{R}^{M \times 59}$:

$$RSCU_{g,c} = \frac{x_g(c)}{\frac{1}{|\mathcal{C}_{\text{syn}}(a_c)|} \sum_{c' \in \mathcal{C}_{\text{syn}}(a_c)} x_g(c')}$$

Letting $\mathbf{P} = \mathbf{X} / x_{\bullet\bullet}$ denote the normalized codon contingency table across $M$ genes with row masses $\mathbf{r} = \mathbf{P}\mathbf{1}$ and column masses $\mathbf{c} = \mathbf{P}^\top\mathbf{1}$, COA decomposes the standardized residual matrix:

$$\mathbf{S} = \mathbf{D}_r^{-1/2}\left(\mathbf{P} - \mathbf{r}\mathbf{c}^\top\right)\mathbf{D}_c^{-1/2} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^\top$$

where $\mathbf{D}_r = \operatorname{diag}(\mathbf{r})$ and $\mathbf{D}_c = \operatorname{diag}(\mathbf{c})$. Projecting each gene onto the top principal axes $\mathbf{F} = \mathbf{D}_r^{-1/2}\mathbf{U}\boldsymbol{\Sigma}$ historically separated *Escherichia coli* genes into three apparent clusters (Médigue et al., 1991): moderate-expression core genes, high-expression translationally optimized ribosomal/chaperone genes, and AT-rich putative horizontally acquired mobile genes ("Lawrence–Ochman alien class").

#### 4.1.2 Karlin's Dinucleotide Relative Abundance ($\rho_{XY}^*$) and Oligonucleotide Markov Models

Scalar `G+C` metrics fail whenever donor and recipient genomes share similar bulk `G+C` percentages (for example, transfers between `~65% GC` *Pseudomonas* and `~67% GC` *Burkholderia*, or between `~50% GC` bacteria and `~48% GC` eukaryotic coding sequences). Samuel Karlin and colleagues (Karlin & Burge, 1995; Karlin, 1998, 2001) demonstrated that every cellular genome possesses a stable **genome signature** defined by its strand-symmetrized dinucleotide odds ratios, shaped by species-specific DNA replication/repair polymerases, methyltransferases, and base-stacking structural thermodynamics. Concatenating a genomic sequence $S$ with its inverted reverse complement $\bar{S}$ so that symmetrized monomer frequencies satisfy $f_A^* = f_T^*$ and $f_C^* = f_G^*$, Karlin's dinucleotide relative abundance profile is the 16-component vector:

$$\rho_{XY}^*(S) = \frac{f_{XY}^*(S)}{f_X^*(S)\,f_Y^*(S)}, \qquad X, Y \in \{A, C, G, T\}$$

The genomic signature dissimilarity ($\delta^*$-distance) between a sliding window $W$ (typically $5\text{–}50\text{ kb}$) and the whole-genome background $G$ is the $L_1$ mean absolute deviation across all 16 dinucleotides:

$$\delta^*(W, G) = \frac{1}{16} \sum_{X \in \{A,C,G,T\}} \sum_{Y \in \{A,C,G,T\}} \left|\rho_{XY}^*(W) - \rho_{XY}^*(G)\right|$$

Subsequent Generation 1 tools generalized dinucleotide odds ratios to higher-order $k$-mer ($k = 3\text{–}8$) Markov chains and Hidden Markov Models (HMMs) capable of detecting exact genomic-island (`GI`) insertion boundaries:

1. **Fixed-Order Oligonucleotide Kullback–Leibler Divergence and Naive Bayes Classifiers:** Modeling a window $W$ and host genome $G$ via $(k-1)$-order Markov transition probabilities $P(b_i \mid b_{i-k+1}\dots b_{i-1})$ or empirical $k$-mer distributions $p_W(u)$ over $u \in \{A,C,G,T\}^k$, local atypicality is scored via Kullback–Leibler divergence:
   $$D_{\text{KL}}^{(k)}(W \parallel G) = \sum_{u \in \Sigma^k} p_W(u) \ln \frac{p_W(u) + \varepsilon}{p_G(u) + \varepsilon}$$
   or Mahalanobis quadratic forms $(\mathbf{f}_W - \boldsymbol{\mu}_G)^\top \boldsymbol{\Sigma}_G^{-1} (\mathbf{f}_W - \boldsymbol{\mu}_G)$, where $\boldsymbol{\Sigma}_G$ is the empirical host $k$-mer covariance matrix across windows.
2. **`SIGI-HMM` (Waack et al., 2006):** Models a chromosome as a hidden state path $\boldsymbol{\pi} = (\pi_1, \dots, \pi_M)$ over contiguous genes, switching between an endogenous `NATIVE` state and one or more taxonomic `ALIEN` codon-usage emission states conditioned on each amino acid. Emitted gene likelihoods factor over codon positions given synonymous codon tables, and Viterbi decoding recovers island boundaries in $O(M \cdot K^2)$ time for $K$ hidden states.
3. **`Alien_Hunter` — Interpolated Variable-Order Motifs (`IVOM`; Vernikos & Parkhill, 2006):** Fixed high-order $k$-mer models ($k = 7$ or $8$, $4^8 = 65,536$ parameters) suffer severe variance inside short $2\text{–}5\text{ kb}$ windows because most octamers have zero counts, whereas low-order models ($k = 2$ or $3$) miss motif-level specificity. `Alien_Hunter` constructs a linear convex combination across all motif orders $m = 1, \dots, k$ ($k = 8$):
   $$P_{\text{IVOM}}(u_1\dots u_k \mid W) = \sum_{m=1}^{k} \omega_m(u_{k-m+1}\dots u_k) \, \hat{p}_W^{(m)}(u_{k-m+1}\dots u_k)$$
   where weights $\omega_m$ increase proportionally with observed $m$-mer count and statistical degrees of freedom ($\sum_{m=1}^k \omega_m = 1$), followed by a two-state change-point HMM to refine island coordinates at base-pair resolution.
4. **`IslandPath-DIMOB` (Hsiao et al., 2003; Bertelli & Brinkman, 2018) and `ShadowCaster` (Sánchez-Soto et al., 2020):** Recognizing that raw dinucleotide/tetranucleotide skew alone yields excessive false positives, `IslandPath-DIMOB` intersects localized dinucleotide bias ($\delta^*$ outlier across $\ge 8$ consecutive ORFs) with the mandatory presence of at least one mobility-associated Pfam profile (integrase, transposase, recombinase, or phage structural protein) and adjacent tRNA/tmRNA integration `att` sites. `ShadowCaster` pairs support vector machines (SVMs) trained on $k$-mer frequencies ($k=4$) and codon usage with a rough BLAST taxonomic shadow filter for prokaryotic genomes.

#### 4.1.3 Asymptotic Complexity and Mathematical Proof of Post-Transfer Amelioration

From a purely computational perspective, Generation 1 methods exhibit optimal linear time complexity. Encoding nucleotides in 2-bit integers (`A=00, C=01, G=10, T=11`), a rolling bitmask hash updates $k$-mer counts across a sliding window of width $w$ along a genome of length $L$ in $O(1)$ amortized operations per base, yielding total runtime $O(L + \frac{L}{\Delta} \cdot 4^k)$ for step size $\Delta$ (or strictly $O(L)$ when maintaining incremental running sums of $D_{\text{KL}}$ or $\delta^*$) and $O(4^k)$ auxiliary RAM ($\le 256\text{ KB}$ for $k=8$).

Why, then, did Generation 1 fail as a general-purpose HGT discovery paradigm—especially across ancient transfers and all eukaryotic genomes? Two rigorous mathematical proofs expose its insurmountable theoretical limits.

> [!IMPORTANT]
> **Theorem 4.1 (Exponential Decay of Compositional Contrast Under Mutational Amelioration).** *Following horizontal integration of a foreign coding locus into a recipient chromosome with equilibrium nucleotide substitution rates $u$ ($\text{AT} \to \text{GC}$) and $v$ ($\text{GC} \to \text{AT}$) at codon position $i \in \{1, 2, 3\}$, the compositional contrast $\Delta p_i(t) = p_i^{\text{HGT}}(t) - p_i^{\text{host}}$ decays exponentially toward zero with characteristic relaxation time $\tau_i = s_i / (u + v)$, becoming statistically indistinguishable from host background variance $\sigma_{\text{host}, i}^2$ for all evolutionary ages $t > t_{\text{crit}}$. Under empirically measured synonymous substitution rates, $t_{\text{crit}} \approx 50\text{–}100\text{ Myr}$, rendering Generation 1 mathematically blind to $>90\%$ of macroevolutionary HGT history.*

**Proof.** Following Lawrence & Ochman (1997) and Sueoka's directional mutation-pressure theory (Sueoka, 1988), let $p_i(t) \in [0, 1]$ denote the `G+C` fraction at codon position $i$ of an acquired foreign gene at time $t$ million years (`Myr`) post-integration. Once replicated by the recipient's DNA polymerase and mismatch-repair machinery, each `A`/`T` site at codon position $i$ converts to `G`/`C` at effective fixation rate $u_i = u / s_i$, and each `G`/`C` site converts to `A`/`T` at effective fixation rate $v_i = v / s_i$, where $s_i \ge 1$ is the selective constraint factor against nonsynonymous amino-acid replacement ($s_3 \approx 1.0\text{–}1.4$ at degenerate third positions; $s_1 \approx 3.5\text{–}5.0$; $s_2 \approx 7.0\text{–}10.0$). The continuous-time master differential equation governing $p_i(t)$ is:

$$\frac{dp_i(t)}{dt} = u_i\,[1 - p_i(t)] - v_i\,p_i(t) = -(u_i + v_i)\,p_i(t) + u_i$$

Setting $dp_i/dt = 0$ yields the recipient genome's stationary mutational equilibrium $p_i^{\text{eq}} = \frac{u_i}{u_i + v_i} = \frac{u}{u + v} = p_i^{\text{host}}$. Subtracting $p_i^{\text{host}}$ and defining the contrast $\Delta p_i(t) = p_i(t) - p_i^{\text{host}}$ gives the homogeneous linear ODE:

$$\frac{d\,\Delta p_i(t)}{dt} = -\lambda_i\,\Delta p_i(t), \qquad \text{where } \lambda_i = u_i + v_i = \frac{u + v}{s_i}$$

Integrating from $t = 0$ (initial transfer contrast $\Delta p_i(0) = p_i^{\text{donor}} - p_i^{\text{host}}$) to transfer age $t$ gives:

$$\Delta p_i(t) = \Delta p_i(0)\,\exp\!\left(-\lambda_i t\right)$$

For statistical detectability at Type-I error rate $\alpha$ (threshold $z_{\alpha/2}$) in a gene of $n_c$ codons against total window-to-window host standard deviation $\sigma_{\text{tot}, i} = \sqrt{p_i^{\text{host}}(1 - p_i^{\text{host}})/n_c + \sigma_{\text{host}, i}^2}$, a detector requires $|\Delta p_i(t)| > z_{\alpha/2}\,\sigma_{\text{tot}, i}$. Solving for the critical horizon $t_{\text{crit}}$ yields:

$$t_{\text{crit}} = \frac{s_i}{u + v}\,\ln\!\left(\frac{|\Delta p_i(0)|}{z_{\alpha/2}\,\sigma_{\text{tot}, i}}\right)$$

Substituting realistic synonymous evolutionary rates ($u + v \approx 0.015\text{–}0.030\text{ substitutions/site/Myr}$ in bacteria and herbaceous plants/insects; $s_3 \approx 1.1$), even an extreme initial contrast of $|\Delta p_3(0)| = 0.30$ (e.g., a `70% GC3` actinobacterial gene transferred into a `40% GC3` host) against a conservative single-gene noise floor $z_{0.005}\,\sigma_{\text{tot}, 3} \approx 2.58 \times 0.045 = 0.116$ yields $t_{\text{crit}} = \frac{1.1}{0.020}\ln(0.30 / 0.116) \approx 52.3\text{ Myr}$ (and $\le 95\text{ Myr}$ even under slower substitution clocks). Whenever donor and host start within $|\Delta p_3(0)| \le 0.11$, $t_{\text{crit}} = 0\text{ Myr}$—the transfer is undetectable even on the day of integration. $\blacksquare$

#### 4.1.4 Catastrophic False-Positive Failure in Eukaryotes and Highly Expressed Core Loci

Alongside exponential false-negative decay on transfers older than $50\text{–}100\text{ Myr}$ (such as land-plant terrestrialization transfers at $450\text{–}750\text{ Ma}$ or early Archaeplastida acquisitions at $>1,100\text{ Ma}$), Generation 1 methods suffer **catastrophic false-positive inflation** due to endogenous intragenomic heterogeneity:

1. **Translational Selection on Conserved Vertical `CORE` Genes:** In both bacteria and eukaryotes, highly expressed vertical housekeeping genes—ribosomal proteins (`rpl`/`rps`), elongation factors (`EF-Tu`, `EF-1α`), chaperonins (`GroEL`, `HSP70`), and histones—experience intense tRNA-pool translational selection (Sharp & Li, 1987) that drives their `CAI`, `GC3s`, and $k$-mer spectra `3–6` standard deviations away from the chromosomal median (Figure M3A). Without an orthology or phylogeny filter, naive $k$-mer/codon scanners routinely flag the cell's most ancient vertical core machinery as "recent HGT" (Guindon & Perrière, 2001; Becq et al., 2010).
2. **Eukaryotic Isochores, GC-Biased Gene Conversion (`gBGC`), and CpG Islands:** Mammalian, avian, monocot (`Poaceae`), and algal chromosomes are partitioned into megabase-scale **GC isochores** (`35%` to `>65% GC`) and localized recombination hotspots where mismatch repair during meiotic heteroduplex resolution favors `G:C` over `A:T` alleles (`gBGC`), creating sharp `10–50%` local `GC3s` spikes across strictly vertical genes (Duret & Galtier, 2009). Unmethylated promoter `CpG` islands invert $\rho_{CG}^*$ from `~0.22` (methylated vertebrate bulk genome) to `~1.05`, triggering massive `Karlin` $\delta^*$ and `IVOM` spikes on native developmental transcription factors.
3. **Transposable Elements, Intron–Exon Architecture, and Cobiont Blindness:** Eukaryotic chromosomes intersperse `GC`-rich coding exons with `AT`-rich spliceosomal introns and young LTR-retrotransposon bursts (`Gypsy`, `Copia`) carrying viral/element-specific $k$-mer signatures. Worse still, if an unintegrated bacterial symbiont scaffold represents `2%` of a draft eukaryotic assembly, Generation 1 flags it as "chromosomal alien DNA" because parametric scanners possess no concept of syntenic host-gene anchoring, donor taxonomy, or phylogenetic nesting.

---

### 4.2 Generation 2 — Pairwise Alignment & Taxonomic Bitscore Surrogate Methods

By the late 2000s, rapid expansion of GenBank/RefSeq and breakthroughs in seed-and-extend protein aligners—`BLASTP` (Altschul et al., 1997), followed by `DIAMOND` (Buchfink et al., 2015, 2021; double-indexing with spaced seeds achieving `100–20,000×` speedup) and `MMseqs2` (Steinegger & Söding, 2017; prefilter $k$-mer index matrices)—enabled whole-proteome homology searches against tens of millions of taxonomically labeled proteins. **Generation 2** methods replaced sequence-intrinsic composition with **taxonomic bitscore and E-value surrogates** (Figure M3B). Their guiding premise is intuitive: if a query protein $q$ from host species $s$ was vertically inherited, its closest sequence hits outside its immediate focal clade ("self/skip") should reside in related vertical sister taxa ("ingroup"); conversely, if $q$ was horizontally acquired from a distant domain or phylum, its sequence similarity to foreign "outgroup" taxa will dramatically exceed its similarity to any background ingroup relative.

#### 4.2.1 Karlin–Altschul Statistics and the Instability of Best-BLAST Taxonomies

In local pairwise sequence alignment under substitution scoring matrix $\mathbf{M}$ (e.g., `BLOSUM62`) and affine gap penalties, an ungapped/gapped maximal segment pair achieves raw alignment score $S(q, h)$ between query $q$ (length $m$ amino acids) and database target $h$ (in a database of total residue length $N_{\text{db}}$). Under Karlin–Altschul extreme-value theory (Karlin & Altschul, 1990), the normalized **bitscore** $B(q, h)$ and **expectation value** $E(q, h)$ are:

$$B(q, h) = \frac{\lambda S(q, h) - \ln K}{\ln 2}, \qquad E(q, h) = m_{\text{eff}} \cdot N_{\text{db,eff}} \cdot 2^{-B(q, h)}$$

where $\lambda$ and $K$ are scoring-system parameters and $m_{\text{eff}}, N_{\text{db,eff}}$ are edge-corrected sequence and database lengths. Notice a critical mathematical distinction: **$B(q, h)$ depends solely on the pair $(q, h)$ and scoring matrix, whereas $E(q, h)$ scales linearly with total database size $N_{\text{db,eff}}$** and floats to exact IEEE-754 double-precision underflow (`0.0`) whenever $B(q, h) \gtrsim 1,030$ bits ($2^{-1030} \approx 10^{-310}$).

The earliest Generation 2 workflows simply flagged any eukaryotic gene whose top non-self `BLASTP` hit (`Best-BLAST`) belonged to Bacteria. Koski & Golding (2001) proved in their classic paper *"The closest BLAST hit is often not the nearest neighbor"* that naive Best-BLAST is profoundly inconsistent whenever evolutionary rates vary across lineages: if vertical sister lineages experienced accelerated divergence or secondary domain loss while a slow-evolving bacterial homolog retained ancestral amino-acid states, $B(q, h_{\text{bac}}) > B(q, h_{\text{sis}})$ occurs frequently without any horizontal transfer.

#### 4.2.2 Exact Formulations of `DarkHorse` (`LPI`), `Alien Index` (`AI`), `HGT Index` (`hU`), `CHS`, and `HGTector2`

To suppress single-hit Best-BLAST noise, Generation 2 introduced five progressively structured taxonomic surrogate formulations:

1. **`DarkHorse` Lineage Probability Index (`LPI`; Podell & Gaasterland, 2007):** Rather than accepting only the single highest-scoring hit, `DarkHorse` retains a candidate hit window $\mathcal{H}(q)$ of homologs within a relative bitscore margin of the top non-self match, maps every hit $h \in \mathcal{H}(q)$ onto the NCBI taxonomic hierarchy, and computes a lineage distance $d_{\text{tax}}(q, h) \in [0, 1]$ scaled inversely by the number of shared taxonomic rank steps between query $q$ and target $h$. Weighting by genome-wide empirical priors $P_{\text{prior}}(d_{\text{tax}})$ across the query proteome yields a composite **Lineage Probability Index** $LPI(q) \in [0, 1]$, where low $LPI$ values ($LPI < 0.2\text{–}0.3$) indicate phylogenetic discordance relative to the rest of the host proteome.

2. **Alien Index (`AI`; Gladyshev, Meselson & Arkhipova, 2008; `Alienness`, Rancurel et al., 2017):** Partition the reference database relative to a chosen recipient-clade boundary (e.g., Metazoa or Viridiplantae) into three disjoint taxonomic compartments:
   - $\mathcal{S}$ (`self` / `skip`): the recipient focal clade containing query $q$;
   - $\mathcal{I}$ (`ingroup`): related vertical background clades sharing the higher taxonomic supergroup (e.g., non-metazoan Eukaryota, or non-recipient Streptophyta/Chlorophyta) excluding $\mathcal{S}$;
   - $\mathcal{O}$ (`outgroup`): putative distant donor clades outside the supergroup (e.g., Bacteria, Archaea, Viruses, or cross-kingdom eukaryotic supergroups).

   Let $E_{\text{in}} = \min_{h \in \mathcal{I}} E(q, h)$ and $E_{\text{out}} = \min_{h \in \mathcal{O}} E(q, h)$ denote the minimum alignment E-values in $\mathcal{I}$ and $\mathcal{O}$ (setting $E = 1$ or `NA` when no hit achieves the search cutoff). Gladyshev et al. (2008) defined the natural-logarithm Alien Index in bdelloid rotifers as:

   $$\text{AI}_{\ln}(q) = \ln\!\left(E_{\text{in}} + e^{-200}\right) - \ln\!\left(E_{\text{out}} + e^{-200}\right)$$

   where the regularization pseudocount $e^{-200} \approx 1.38 \times 10^{-87}$ prevents $-\infty$ singularities when `BLASTP` underflows $E_{\text{out}} \to 0.0$ (capping maximum contrast when $E_{\text{in}} = 1$ at $\text{AI}_{\ln} \approx 200$). Modern pipelines including `HGTstart` standardize this formula to base-10 orders of magnitude with IEEE-safe underflow floor $10^{-200}$:

   $$\text{AI}_{10}(q) = \log_{10}\!\left(E_{\text{in}} + 10^{-200}\right) - \log_{10}\!\left(E_{\text{out}} + 10^{-200}\right) = \frac{\text{AI}_{\ln}(q)}{\ln 10} \quad \text{(for } E \gg 10^{-87}\text{)}$$

   Thus, Gladyshev's canonical bdelloid threshold $\text{AI}_{\ln} \ge 45$ corresponds mathematically to $E_{\text{out}} / E_{\text{in}} \le e^{-45} \approx 2.86 \times 10^{-20}$, i.e., $\text{AI}_{10} \approx 19.54$, while $\text{AI}_{10} \ge 10$ (`HGTstart` preset `M3`) enforces a $10^{10}$-fold E-value advantage in favor of the outgroup donor.

3. **HGT Index (`hU`; Boschetti et al., 2012; Crisp et al., 2015):** Because $\text{AI}$ saturates once both $E_{\text{in}}$ and $E_{\text{out}}$ fall below $e^{-200}$ (or $10^{-200}$) on long multi-domain proteins ($>600\text{ aa}$, where both alignments easily exceed $700$ bits and yield $\text{AI} = 0$ despite a $300$-bit donor advantage!), Boschetti et al. (2012) and Crisp et al. (2015) formulated the bitscore-difference **HGT Index**:

   $$\text{hU}(q) = B_{\text{out}}(q) - B_{\text{in}}(q) = \max_{h \in \mathcal{O}} B(q, h) - \max_{h \in \mathcal{I}} B(q, h)$$

   Substituting the Karlin–Altschul relation $E = m_{\text{eff}} N_{\text{db,eff}} 2^{-B}$ reveals the exact algebraic coupling between $\text{AI}_{10}$ and $\text{hU}$ in the unsaturated regime ($10^{-200} \ll E_{\text{out}}, E_{\text{in}} \ll 1$):

   $$\text{AI}_{10}(q) \approx \left(\log_{10} 2\right)\,\text{hU}(q) \approx 0.30103 \cdot \text{hU}(q)$$

   Unlike $\text{AI}$, however, $\text{hU}$ never saturates at $B > 700\text{ bits}$ and is completely invariant to reference database size $N_{\text{db,eff}}$.

4. **Consensus Hit Support (`CHE` / `CHS`):** Both $\text{AI}$ and $\text{hU}$ rely on **extreme-order statistics** ($\min$ over $\mathcal{O}$ vs. $\min$ over $\mathcal{I}$). Because sample extrema exhibit maximal sensitivity to single rogue database outliers, consensus hit indices compute the fraction of observed outgroup homologs $v \in \mathcal{O}_{\text{obs}}(q)$ whose score strictly beats the best observed ingroup benchmark:

   $$\text{CHS}(q) = \frac{100}{|\mathcal{O}_{\text{obs}}(q)|} \sum_{v \in \mathcal{O}_{\text{obs}}(q)} \mathbb{I}\!\left[B(q, v) > B_{\text{in}}(q)\right], \qquad \text{CHE}(q) = \frac{100}{|\mathcal{O}_{\text{obs}}(q)|} \sum_{v \in \mathcal{O}_{\text{obs}}(q)} \mathbb{I}\!\left[E(q, v) < E_{\text{in}}(q)\right]$$

5. **`HGTector2` — Self-Normalized Three-Group Weight Sums and 2D Kernel Density Clustering (Zhu, Kosoy & Dittmar, 2014):** To replace arbitrary user-picked cutoffs (`AI > 30` or `hU > 30`) with proteome-adaptive statistical thresholds, `HGTector2` partitions all non-query hits of each protein $g$ in a query genome into `self` ($\mathcal{S}$, immediate focal species/genus), `close` ($\mathcal{C}$, vertical sister clade), and `distal` ($\mathcal{D}$, all external phyla/domains), normalizes each hit bitscore by the query's self-alignment bitscore $B(g, g)$ to remove protein-length dependence, and sums normalized weights within each compartment:

   $$w_{\text{self}}(g) = \sum_{h \in \mathcal{S}(g)} \frac{B(g, h)}{B(g, g)}, \qquad w_{\text{close}}(g) = \sum_{h \in \mathcal{C}(g)} \frac{B(g, h)}{B(g, g)}, \qquad w_{\text{distal}}(g) = \sum_{h \in \mathcal{D}(g)} \frac{B(g, h)}{B(g, g)}$$

   Across all $M$ proteins of the query proteome, `HGTector2` estimates univariate or 2D Gaussian/silverman **Kernel Density Estimators (KDE)** over $(w_{\text{close}}, w_{\text{distal}})$:

   $$\hat{f}_H(x, y) = \frac{1}{M |\mathbf{H}|^{1/2}} \sum_{g=1}^{M} \mathcal{K}\!\left(\mathbf{H}^{-1/2} \begin{bmatrix} x - w_{\text{close}}(g) \\ y - w_{\text{distal}}(g) \end{bmatrix}\right)$$

   identifying the primary vertical gene cloud (high $w_{\text{close}}$) and calling HGT candidates in the atypical low-$w_{\text{close}}$ valley coupled with elevated $w_{\text{distal}}$ above the KDE saddle point.

#### 4.2.3 Five Structural Blind Spots of Generation 2 Surrogate Scores

Despite enabling fast whole-proteome screening in $O(|Q| \cdot |DB| / S_{\text{index}})$ time, all pairwise surrogate methods share **five deep structural flaws** that prevent standalone Generation 2 tools from achieving publication-grade accuracy:

> [!WARNING]
> **Proposition 4.2 (Polarity Blindness of Symmetric Pairwise Surrogates).** *Every pairwise similarity metric satisfying $B(q, h) \approx B(h, q)$—including `AI`, `hU`, `DarkHorse LPI`, and `HGTector2` $(w_{\text{close}}, w_{\text{distal}})$—is topologically incapable of distinguishing an **incoming acquisition** ($\mathcal{O} \to \mathcal{S}$, focal query as receptor) from a **reverse outgoing donation** ($\mathcal{S} \to \mathcal{O}$, focal query as donor).*

**Proof.** Suppose an ancestral vascular plant lineage evolved a lineage-specific metabolic enzyme $g$ at $350\text{ Ma}$ (retained across angiosperms and ferns with moderate vertical divergence, e.g., $B(q_{\text{eudicot}}, h_{\text{fern}}) = 260\text{ bits}$), and at $40\text{ Ma}$ an angiosperm host **donated** $g$ horizontally to a phloem-feeding insect or vascular wilt fungus $h_{\text{out}} \in \mathcal{O}$ (Figure M3B, right). Because $q_{\text{eudicot}}$ and $h_{\text{out}}$ diverged only $40\text{ Ma}$ ago whereas $q_{\text{eudicot}}$ and $h_{\text{fern}}$ (its closest non-angiosperm `ingroup` relative once `skip` = Angiospermae is excluded) diverged $380\text{ Ma}$ ago, clock-like sequence evolution guarantees $d(q_{\text{eudicot}}, h_{\text{out}}) \ll d(q_{\text{eudicot}}, h_{\text{fern}})$, yielding $B_{\text{out}} \approx 410 > B_{\text{in}} = 260$, $\text{hU} = +150$, $\text{AI}_{10} \gg +35$, low $w_{\text{close}}$ (if `self` = Angiospermae), and high $w_{\text{distal}}$! Thus, every Generation 2 surrogate declares the endogenous plant donor gene an "incoming insect/fungal-to-plant HGT"—inverting the arrow of evolution $180^\circ$. Determining polarity requires evaluating **rooted asymmetrical clade nesting** (whether $\mathcal{S}$ nests inside $\ge 2$ basal lineages of $\mathcal{O}$, or $\mathcal{O}$ nests inside $\ge 2$ basal lineages of $\mathcal{S}$), information completely discarded when a phylogenetic matrix is collapsed to pairwise vector extrema. $\blacksquare$

Beyond polarity blindness, four additional vulnerabilities compromise Generation 2:

- **Single-Outlier Amplification of Self-Phylum Database Contamination:** Because $B_{\text{out}} = \max_{h \in \mathcal{O}} B(q, h)$ is a pure maximum operator, a *single* misassembled bacterial draft genome in NCBI RefSeq containing one contaminating plant or animal contig (e.g., `99%` identical *Arabidopsis*/*Brassica* actin or $\beta$-carbonic anhydrase inside a bacterial WGS entry) instantly sets $B_{\text{out}} \approx B_{\text{self}}$, inflating $\text{hU} > +200$ across every vertical plant ortholog unless clade purity, self-clade guards, and `CHS` consensus are enforced.
- **Uneven Taxonomic Database Density Skewing Cumulative Sums (`HGTector2` & `DarkHorse`):** In public databases, model clinical bacterial genera (*Escherichia*, *Salmonella*, *Staphylococcus*, *Pseudomonas*) are represented by tens of thousands of near-identical proteomes, whereas basal eukaryotic phyla (Glaucophyta, Rhodophyta, Cryptophyta, Choanoflagellata, basal Fungi) may contain fewer than $5\text{–}15$ genomes. Because `HGTector2` sums bitscore weights across top hits ($w_{\text{close}}, w_{\text{distal}}$), sparse representation in $\mathcal{C}$ depresses $w_{\text{close}}$ artificially while dense bacterial clusters inflate $w_{\text{distal}}$, shifting vertical genes of poorly sampled eukaryotic phyla across the KDE HGT boundary unless phylum/class/species sampling caps are applied prior to scoring.
- **Domain-Only Partial Alignment Artifacts:** Local aligners optimize maximal segment pairs (`MSP`). A 950-aa eukaryotic receptor kinase consisting of a lineage-specific extracellular domain fused to a universally conserved 280-aa serine/threonine kinase domain can score $B_{\text{out}} = 215\text{ bits}$ across the conserved catalytic domain against slow-evolving cyanobacterial/myxobacterial kinases while scoring $B_{\text{in}} = 185\text{ bits}$ against fast-evolving protist kinases, generating false positive $\text{hU} = +30$ unless full-family alignment and phylogenetic topology confirm actual nesting within the bacterial clade.
- **Empty-Ingroup (`NA`) Collapse on Lineage-Specific Orphans:** Whenever a recent or clade-specific prokaryote-to-eukaryote transfer has **zero** vertical homologs in $\mathcal{I}$ outside the recipient clade $\mathcal{S}$, $E_{\text{in}}$ and $B_{\text{in}}$ are undefined (`NA`). Legacy Generation 2 scripts that require both $E_{\text{in}}$ and $E_{\text{out}}$ to be finite silently discard the cleanest, least ambiguous orphan transfers in the genome—producing a documented **`9.2×` recall collapse** (Section 5.5).

---

### 4.3 Generation 3 — Explicit Phylogenetic Tree Scanning & Duplication-Transfer-Loss (`DTL`) Reconciliation

Recognizing that horizontal gene transfer is fundamentally a **phylogenetic topological discordance** between a locus genealogy $G$ and the organismal species phylogeny $S$, **Generation 3** methods (2012–2023) elevated explicit phylogenetic tree reconstruction and tree reconciliation to the core inference engine (Figure M3C). Generation 3 software divides into two algorithmic sub-families: **(i) Gene-tree topological clade/clan scanners** (`AvP` [Koutsovoulos et al., 2022], `HGTphyloDetect` [Yuan et al., 2023], `MetaCHIP` [Song et al., 2019]) that build maximum-likelihood (`ML`) gene trees for pre-filtered candidate loci and evaluate local donor/recipient clade support; and **(ii) Formal Duplication-Transfer-Loss (`DTL`) species-tree/gene-tree reconciliation algorithms** (`Notung` [Stolzer et al., 2012], `RANGER-DTL 2.0` [Bansal et al., 2012, 2018], `ALE` [Szöllősi et al., 2013], and `GeneRax` [Morel et al., 2020]) that embed a rooted gene tree $G$ inside a rooted species tree $S$ under parsimony or birth–death–transfer probabilistic likelihood.

#### 4.3.1 Parsimony DTL Reconciliation (`Notung`, `RANGER-DTL 2.0`) and Probabilistic Amalgamation (`ALE`, `GeneRax`)

Let $S = (V_S, E_S)$ be a rooted binary species tree and $G = (V_G, E_G)$ be a rooted binary gene tree with leaf-to-species mapping $\mathcal{L}: L(G) \to L(S)$. A **DTL reconciliation** $\phi = (\mathcal{M}, \mathcal{E}, \Theta)$ maps every internal gene-tree vertex $u \in I(G)$ to a species-tree vertex $\mathcal{M}(u) \in V_S$, assigns an evolutionary event label $\mathcal{E}(u) \in \{\mathbb{S}\text{ (speciation)}, \mathbb{D}\text{ (duplication)}, \mathbb{T}\text{ (transfer)}\}$, and—for each transfer node $u$ with $\mathcal{E}(u) = \mathbb{T}$—specifies which daughter edge $(u, u')$ crosses horizontally from donor species $\mathcal{M}(u)$ to a non-ancestral, non-descendant recipient species $\mathcal{M}(u') \notin \operatorname{Anc}_S(\mathcal{M}(u)) \cup \operatorname{Desc}_S(\mathcal{M}(u))$, inducing implied gene losses $\mathbb{L}$ along skipped branches of $S$.

In **maximum-parsimony DTL reconciliation** (`RANGER-DTL 2.0`, `Notung`), users specify non-negative event penalty weights $(\delta, \tau, \lambda)$ for duplication, transfer, and loss, respectively, and minimize the total reconciliation cost:

$$C^*(G, S; \delta, \tau, \lambda) = \min_{\phi \in \Phi(G, S)} \Big[\,\delta\,N_{\mathbb{D}}(\phi) + \tau\,N_{\mathbb{T}}(\phi) + \lambda\,N_{\mathbb{L}}(\phi)\,\Big]$$

Letting $c(u, x)$ denote the minimum cost of reconciling the subtree $G_u$ rooted at $u$ (with children $u_1, u_2$) when $u$ is mapped to species node $x \in V_S$ (with children $x_L, x_R$), dynamic programming (`DP`) evaluates three recurrence branches in bottom-up post-order over $u \in I(G)$ and $x \in V_S$:

$$c(u, x) = \min\!\Big\{\, c_{\mathbb{S}}(u, x),\; c_{\mathbb{D}}(u, x),\; c_{\mathbb{T}}(u, x) \,\Big\}$$

where:

$$\begin{aligned}
c_{\mathbb{S}}(u, x) &= \min\Big[\, \tilde{c}(u_1, x_L) + \tilde{c}(u_2, x_R),\;\; \tilde{c}(u_1, x_R) + \tilde{c}(u_2, x_L) \,\Big] \\
c_{\mathbb{D}}(u, x) &= \delta + \tilde{c}(u_1, x) + \tilde{c}(u_2, x) \\
c_{\mathbb{T}}(u, x) &= \tau + \min\!\Big[\, \tilde{c}(u_1, x) + \min_{y \in V_S \setminus \mathcal{F}(x)} c(u_2, y),\;\; \tilde{c}(u_2, x) + \min_{y \in V_S \setminus \mathcal{F}(x)} c(u_1, y) \,\Big]
\end{aligned}$$

Here $\tilde{c}(v, x)$ accumulates loss penalties $\lambda \cdot d_{\text{loss}}(x, z)$ over descendant placements $z \in \operatorname{Desc}_S(x)$, and $\mathcal{F}(x) = \operatorname{Anc}_S(x) \cup \operatorname{Desc}_S(x)$ is the set of vertically related species nodes forbidden as horizontal recipients from $x$. By precomputing best-receiver tables $\min_{y \notin \mathcal{F}(x)} c(v, y)$ at each gene node $v$ via two passes over $S$, Bansal et al. (2012) reduced undated parsimony DTL evaluation for a single rooted $(G, S)$ pair from $O(|V_G| \cdot |V_S|^2)$ to $O(|V_G| \cdot |V_S|)$.

Because single point-estimate ML gene trees constructed from short alignments ($150\text{–}400\text{ aa}$) often contain poorly supported branches that generate spurious DTL events, **probabilistic DTL frameworks** integrate sequence alignment uncertainty directly into reconciliation:
- **`ALE` (Amalgamated Likelihood Estimation; Szöllősi et al., 2013):** Takes a Bayesian MCMC posterior sample of gene trees (e.g., from `PhyloBayes` or `MrBayes`), extracts empirical **Conditional Clade Probabilities (CCPs)** $P_{\text{CCP}}(\gamma \to \gamma_1, \gamma_2 \mid A)$, and integrates the joint sequence-plus-DTL birth–death likelihood over all exponentially many amalgamated gene topologies reconstructible from observed splits:
  $$L_{\text{ALE}}(A \mid S; \delta, \tau, \lambda) \approx \sum_{G \in \mathcal{G}_{\text{CCP}}} P_{\text{CCP}}(G \mid A)\,P_{\text{BDT}}(G \mid S; \delta, \tau, \lambda)$$
- **`GeneRax` (Morel et al., 2020):** Jointly optimizes the maximum-likelihood gene tree $G^*$ under Subtree Prune and Regraft (`SPR`) moves to maximize the product of the phylogenetic sequence likelihood (`PLL` / substitution model $\mathcal{M}_{\text{seq}}$) and the undated DTL reconciliation probability:
  $$G^* = \arg\max_{G} \Big[\, \ln P(A \mid G, \mathcal{M}_{\text{seq}}) + \ln P_{\text{DTL}}(G \mid S; \delta, \tau, \lambda) \,\Big]$$

Meanwhile, **hybrid Generation 2/3 tree-scanning pipelines** such as **`AvP` (`Alienness vs Predictor`; Koutsovoulos et al., 2022)** pre-screen a query proteome with `Alienness` (`AI > 0`), cluster homologs with `OrthoFinder`/BLAST, infer `FastTree` or `IQ-TREE` gene trees, midpoint-root each tree, and classify the local sister/ancestral neighborhood around the query clade as `HGT`, `HGT-NT` (non-testable), or `Complex/Vertical`. **`MetaCHIP` (Song et al., 2019)** similarly combines all-vs-all BLAST bitscore enrichment across user-supplied prokaryotic metagenome-assembled genome (`MAG`) bins with gene-tree inspection to detect intra-community prokaryotic transfers.

#### 4.3.2 Temporal Inconsistency NP-Hardness, Cost-Ratio Sensitivity, and Open-World Breakdown

While Generation 3 represents a major conceptual advance over pairwise bitscores, formal mathematical analysis reveals **four severe limitations** that explain why DTL reconcilers and first-generation tree scanners cannot serve as standalone genome-wide HGT engines across complex eukaryotes or Tree-of-Life campaigns:

1. **The Time-Consistency Paradox and NP-Hardness of Undated DTL Reconciliation:**
   Why was the dynamic programming recurrence $c(u, x)$ above computable in polynomial time $O(|V_G| \cdot |V_S|)$? Only because each subproblem $c(u_1, \cdot)$ and $c(u_2, \cdot)$ was solved **independently without enforcing global chronological ordering across transfers**! On an undated species tree $S$, independent DP transitions routinely infer mutually contradictory "time-travel" transfer cycles (Figure M3C, right): for example, transfer $\tau_1$ exports a gene from branch $e_A$ into branch $e_C$ (implying $t(e_A) \ge t(e_C)$), while elsewhere in the same gene family transfer $\tau_2$ exports a descendant copy from an *ancestor* of $e_C$ back into a *descendant* of $e_A$ (implying $t(e_C) > t(e_A)$)!

   > [!IMPORTANT]
   > **Theorem 4.3 (NP-Hardness of Temporally Consistent DTL Reconciliation; Ovadia et al., 2011; Tofigh et al., 2011).** *Given a rooted binary gene tree $G$, an undated rooted binary species tree $S$, leaf mapping $\mathcal{L}$, and positive event costs $(\delta, \tau, \lambda)$, deciding whether there exists a **temporally consistent** (acyclic time-ordered) DTL reconciliation $\phi$ of total cost $\le K$ is **NP-complete** (and finding $C_{\text{TC}}^*(G, S)$ is **NP-hard**).*

   *Proof Sketch.* Tofigh et al. (2011) and Ovadia et al. (2011) construct a polynomial-time reduction from **Minimum Feedback Vertex Set** / **3-SAT**: variable truth assignments are encoded as pairs of competing horizontal transfer choices between gadget subtrees of $S$ such that selecting inconsistent literal assignments closes a directed temporal precedence cycle in the induced species-time partial order $\prec_\phi$, forcing additional high-cost duplications and losses exceeding budget $K$. Enforcing exact time consistency without an externally dated ultrametric species tree $S_{\text{dated}}$ segmented into $H$ discrete time slices (which inflates `ALE` dynamic programming complexity to $O(|V_G| \cdot |V_S|^2 \cdot H)$ and requires knowing exact divergence ages of every bacterial, viral, protist, fungal, plant, and animal lineage simultaneously!) is computationally intractable.

2. **Closed-World Species-Tree Requirement vs. Open-World Cross-Kingdom HGT Discovery:**
   Every DTL algorithm (`RANGER-DTL`, `ALE`, `GeneRax`, `Notung`) requires a **complete, pre-specified, fully resolved, rooted species tree $S$ containing every single species present in every gene tree $G$**. When studying intra-clade co-evolution among 40 sequenced *Cyanobacteria* or 30 *Aspergillus* strains, building $S$ is straightforward. However, in open-world eukaryotic or pangenomic HGT discovery across the `124` taxonomic buckets of the Tree of Life (`69.59 million` reference proteins in the `thin` database—`136.38 million` in `fat`—across Bacteria, Archaea, Giant Viruses, SAR/Protists, Fungi, Plants, and Animals), any candidate nuclear locus might retrieve top homologs from an unexpected soil *Planctomycetota*, a marine *Mimiviridae*, an uncultured *Asgardarchaeota* MAG, and a chytrid fungus! No unified, accurately dated, single-copy ultrametric species tree exists spanning cellular domains plus polyphyletic Viruses, and feeding an incomplete species tree $S$ into DTL forces any unsampled donor's homologs onto existing branches—fabricating cascading phantom transfers across $S$.

3. **Extreme Sensitivity to $(\delta, \tau, \lambda)$ Event-Cost Ratios and Midpoint-Rooting Long-Branch Attraction (`LBA`):**
   Consider a single ancient duplication at the root of $K$ eukaryotic clades followed by $k$ independent vertical gene losses vs. one horizontal transfer penalty $\tau$ (Figure M3C, left). Parsimony DTL prefers HGT whenever:
   $$\tau < \delta + k\,\lambda \iff \frac{\tau}{\lambda} < \frac{\delta}{\lambda} + k$$
   Under `RANGER-DTL`'s standard default weights $(\delta = 2, \tau = 3, \lambda = 1)$, **merely $k = 2$ vertical losses ($\delta + 2\lambda = 4 > 3 = \tau$) already cause parsimony DTL to prefer invoking horizontal gene transfer over vertical inheritance with two losses!** Across whole eukaryotic proteomes where independent gene loss is ubiquitous ($k = 3\text{–}8$ across protists, fungi, and animals), shifting $\tau/\lambda$ modestly from `3` to `6` alters genome-wide DTL transfer counts by `200%–500%` (Sjostrand et al., 2014; Bansal et al., 2018). Equally perilous, tools like `AvP` and `HGTphyloDetect` rely on **midpoint rooting** (placing the root halfway along the longest leaf-to-leaf patristic path). Whenever a newly transferred gene undergoes rapid adaptive neofunctionalization or relaxed constraint in a recipient insect/fungus/parasite, its accelerated branch becomes the longest path in the unrooted tree—pulling the midpoint root directly onto the recipient branch (Figure M4D) and flipping an incoming or outgoing nested clade into a basal sister clade!

4. **Complete Absence of Physical Genomic Context (`GFF3` Synteny & Chimera Veto) and Pangenome Intractability:**
   Pure tree reconcilers (`RANGER-DTL`, `ALE`, `GeneRax`, `Notung`) and tree scanners (`HGTphyloDetect`) operate exclusively on FASTA alignments and Newick trees; they never inspect chromosomal `GFF3` coordinates, `100-N` scaffolding gaps, or scaffold-wide foreign ORF density. If a draft animal or plant assembly contains 500 co-assembled *Pseudomonas* cobiont genes, every single one produces an ironclad bacterial-nested ML gene tree ($100\%$ bootstrap, $p_{\text{AU}} < 10^{-10}$) and is confidently called a "high-support horizontal transfer" by `ALE`, `GeneRax`, `RANGER-DTL`, and `AvP` unless separately decontaminated! Furthermore, running Bayesian MCMC + `ALE` amalgamation across `100+` eukaryotic proteomes ($\sim 3.5 \times 10^6$ proteins $\to >50,000$ multi-copy families) requires millions of CPU-hours and fails to complete at modern pangenome scale.

---

### 4.4 Generation 4 — Integrated Synteny-Anchored, Contamination-Hardened, Polarized & Chronologically Bounded Frameworks (`HGTstart v1.0.0`)

The cumulative lessons of Generations 1–3 make clear that **no single biological signal—neither sequence composition, nor pairwise alignment bitscores, nor isolated gene-tree topology—is sufficient on its own to establish horizontal gene transfer with both high recall and near-zero false positives**. Generation 4 methodology, architected and realized in **`HGTstart v1.0.0`** (detailed mathematically in Part III, Chapters 7–10), resolves this decades-long impasse by coupling six orthogonal evidentiary layers into a single deterministic, HPC-sharded pipeline (Figure M3D; Table 4.1):

1. **Built-In Conserved `CORE` Negative-Control Auditing & Multi-Layer Orthology Partitioning (`Step 0`–`Step 1`):**
   Rather than pre-masking housekeeping genes and assuming zero false positives by fiat, `HGTstart` identifies unmasked BUSCO single-copy `CORE` markers (`COREids.txt`) in `Step 0` and routes them blindly through the exact same homology, tree-building, and inference engine as the rest of the proteome—providing a live, empirical per-run specificity audit (**`0 / 80,269` `CORE` false positives across `1,565` benchmarked assemblies**). Simultaneously, `OMAmer` Hierarchical Orthologous Groups (`HOGs`) paired with `REvolutionH-tl 2.0.1` Best-Match Graph (`BMG`) speciation/duplication (`S`/`D`) typing partition deep paralogs and post-WGD ohnologs *before* tree sampling, collapsing `100+` pangenomes sublinearly onto shared family pools.

2. **Phylogeny-Coupled 3-Set Metrics with Native Empty-Ingroup Orphan Baseline (`nestedin13c`):**
   Instead of computing `AI` and `hU` on raw database-wide BLAST tables tainted by partial domain hits and over-sampled model bacteria, `HGTstart` first performs taxonomy-balanced round-robin homolog sampling (`-tt/-py/-cs/-sf` across `124` curated `RefSeq + GTDB R232` taxonomic buckets), builds the trimmed ML gene tree (`FastTree` or `IQ-TREE2`), and evaluates `AI`, `hU`, patristic branch-length advantage `hBL`, and consensus support `CHE`/`CHS`/`CHBL` **strictly across the mutually exclusive `skip` (receptor), `ingroup` (vertical relatives $\setminus$ `skip`), and `outgroup` (nested donor) leaf sets on that tree**. Crucially, whenever a genuine lineage-specific transfer leaves `ingroup` empty (`|ingroup| = 0` with finite `outgroup`), `nestedin13c` applies the mathematically exact no-hit baseline ($E_{\text{in}} = 1.0$, $S_{\text{in}} = 0.0$, $\text{hBL} = 100.0$, audited via `OrphanAIPseudocount`), eliminating the `9.2×` false-negative recall collapse without sacrificing specificity. Users can additionally activate `--prefilter-min-hu` in `Step 1` for provably lossless pruning of uninformative vertical trees prior to MSA/ML inference.

3. **Multi-Layer Physical Chromosomal Synteny, Cobiont & `>=10-N` Chimera Gatekeepers (`Step 2`):**
   `HGTstart` couples phylogenetic nesting directly to physical `GFF3`/FASTA genome architecture across four anti-contamination barriers: (i) `hgtstartdb` clade-purity curation, (ii) self-clade `MSMH_OUT` leak veto, (iii) whole-scaffold cobiont rejection whenever $\ge 50\%$ of physical loci carry foreign best hits (`scaffold_foreign_best_hits`) or $>50\%$ are HGT candidates (`scaffold_hgt_gt_half`), and (iv) mandatory bilateral verification of `-flank-n` distinct protein-coding host neighbors (at user-selectable taxonomic rank `-txr 1/2/3` via two-stage Swiss-Prot + `thin` MMseqs2 voting), enforcing a hard physical contiguity break across any assembly gap of **`>= 10` consecutive `N`/`n` bases** (`contig_flanks.py`).

4. **Unrooted Edge-Split Discovery Decoupled from `s4b` Local-Spine Outgroup-Assisted (`OA`) & MAD Rooting Polarity:**
   `HGTstart` discovers nested splits on the unrooted tree topology (immune to display-root artifacts) and then determines directional polarity (`asReceptor` [further partitioned into `asReceptorHGT` vs. organellar `asReceptorEGT`], `asDonor`, or conservative `unresolved`) by requiring **strict unanimity** across all Minimal Ancestor Deviation (`MAD`) roots within the `--root-window 0.05` sensitivity band, reinforced by `s4b-local-spine-outgroup-assist-v1` (`--direction-outgroup-assist`) coherent external outgroup voting and vetoing (`outgroup_root_flip_veto`). In empirical stress testing across 24 notorious reverse-transfer trees, this architecture reduced polarity inversions to **`0 / 24` (`100%` reverse safety)**.

5. **Automated Constrained Likelihood Hypothesis Testing (`IQ-TREE RELL --au-test`):**
   For formal statistical defense against differential vertical loss or stochastic branch error, `blocks/auTest` constructs the constrained vertical-monophyly null tree $H_0$ forcing `(recipient clade + vertical ingroup)` monophyly, optimizes both unconstrained ML and $H_0$-constrained trees in `IQ-TREE`, and executes a `10,000`-replicate RELL **Approximately Unbiased (`AU`) test** ($p_{\text{AU}} < 0.05$).

6. **WGD Event Consolidation & Bounded Geological Coexistence Dating (`timeHGT` + `--infer-geological-bounds`):**
   Finally, post-transfer WGD/tandem duplicates are consolidated into unique evolutionary acquisition events via $\text{EventKey} = (\text{Species Taxid}, \text{DonorNode}, \text{HOG})$, and `blocks/timeHGT` replaces misleading single-node point dates with **bounded evolutionary transfer intervals** $[T_{\text{lower}}, T_{\text{upper}}]$ derived from fossil-calibrated `treePL` penalized likelihood (`TimeLine.txt` exact crown calibrations) intersected with donor–recipient geological coexistence ceilings.

#### Table 4.1. Cross-Generational Paradigm Synthesis Across Computational HGT Methodologies (1990s–2026)

| Architectural Dimension | Generation 1: Parametric & Intrinsic Skew (1990s–2008) | Generation 2: Pairwise Alignment Surrogates (2008–2018) | Generation 3: Gene-Tree & DTL Reconciliation (2012–2023) | Generation 4: Integrated Synteny-Polarized Pangenomics (`HGTstart v1.0.0`) |
|---|---|---|---|---|
| **Primary Evidentiary Signal** | Local `GC`/`GC3s`, Karlin $\delta^*$, $k$-mer Markov / `IVOM`, codon COA | Pairwise `BLASTP`/`DIAMOND` `AI`, `hU`, `LPI`, 2D bitscore KDE | Rooted ML/Bayesian gene tree vs. closed species tree DTL or midpoint clan scan | Coupled 124-bucket ML tree 3-set metrics + `s4b` OA/MAD polarity + GFF3 synteny + AU + bounded clock |
| **Reference Database Requirement** | None (single-chromosome self-scan) | Unstructured or rank-grouped `NR`/`RefSeq` protein DB | Closed user-built gene families + complete rooted species tree $S$ | Tiered `thin`/`middle`/`fat` (`RefSeq + GTDB R232` + patched Eukaryota + `TimeLine.txt`) |
| **Detectable Age Horizon** | Recent only (`< 50–100 Myr`; erased by exponential amelioration) | Recent to deep (`0–1,500+ Myr`, bounded by sequence homology) | Recent to deep (`0–1,500+ Myr`, subject to $(\delta,\tau,\lambda)$ cost priors) | Recent to deep (`0–2,000+ Myr`; `M1` branch-length preset rescues ancient ameliorated HGTs) |
| **Transfer Polarity (`Receptor` vs `Donor`)** | None (assumes all atypical windows are incoming) | **Blind** ($d(A,B)=d(B,A)$ yields $\text{AI}>0$ when focal taxon is donor!) | Inferred via species-tree DTL or midpoint root (vulnerable to LBA root flips) | **Unanimous MAD (`0.05` window) + `s4b` Outgroup-Assisted (`OA`) spine voting** (`0/24` inversions) |
| **Lineage-Specific Orphan Handling** | Detectable if compositionally skewed | **Fails (`E_in = NA`)** unless rescued (`9.2×` recall collapse) | Often dropped by `<4`-taxon or missing-ingroup reconciliation filters | **Native exact baseline** ($E_{\text{in}}=1.0, S_{\text{in}}=0.0, \text{hBL}=100.0$, `OrphanAIPseudocount`) |
| **Cobiont & `100-N` Chimera Immunity** | **Zero** (flags entire cobiont contigs as "genomic islands") | **Zero** in standalone scorers (`AI`/`hU`/`HGTector2`) | **Zero** in DTL engines (`RANGER-DTL`, `ALE`, `GeneRax`, `Notung`) | **4-layer physical defense**: $\ge 50\%$ scaffold veto + `>=10-N` break + bilateral `-flank-n` (`0/305` decoys) |
| **EGT vs. Exogenous HGT Separation** | None | None (conflates plastid/mitochondrial EGT with bacterial HGT) | Manual only (unless custom endosymbiotic species network supplied) | **Automated topological disambiguation** (`asReceptorEGT` vs `asReceptorHGT` + CRASH rules) |
| **Built-In Negative Control & Stats** | Window $Z$-score / HMM posterior (40–70% eukaryotic FP!) | Heuristic `AI`/`hU` cutoffs or proteome KDE valley | Bootstrap / DTL parsimony support / `ALE` posterior frequency | **Unmasked Step-0 BUSCO `CORE` audit (`0/80,269` FP)** + `10,000`-rep `IQ-TREE RELL --au-test` |
| **Evolutionary Chronology Output** | None (qualitative "recent vs ameliorated") | None | Relative species-tree slice (only if dated ultrametric $S$ supplied) | **Bounded `[T_lower, T_upper]` Mya** (`treePL` crown-calibrated stem + donor coexistence ceiling) |
| **100+ Eukaryotic Pangenome Scaling** | Fast ($O(M \cdot L)$) but unusable due to FP/FN collapse | Fast ($O(M \cdot |Q| \cdot |DB|)$) without joint family orthology | **Intractable** for open-world DTL / MCMC across 124 donor buckets | **Sublinear shared HOG/BMG pooling** + `--case N` NVMe HPC sharding (`1,565` genomes validated) |

---

## Chapter 5: The Seven Deadly Artifacts and Confounders in Genome-Wide HGT Discovery

No domain of comparative genomics has experienced more high-profile retractions, post-publication refutations, and order-of-magnitude estimate revisions than eukaryotic and pangenomic horizontal gene transfer discovery (Keeling & Palmer, 2008; Martin, 2017; Salzberg, 2017; Cote-L'Heureux et al., 2022). Across twenty-five years of whole-genome studies, false claims and catastrophic sensitivity losses have not arisen randomly; instead, they recur predictably across **seven canonical structural artifacts and biological confounders** (Figure M4, Panels A–G):

1. **Artifact I (False Positive):** *Microbial cobiont, endophyte, and endosymbiont contig co-assembly* (`Section 5.1`);
2. **Artifact II (False Positive):** *Scaffolding `100-N` chimeric fusions and self-phylum reference database contamination* (`Section 5.2`);
3. **Artifact III (False Positive):** *Ancient gene duplication coupled with massive differential vertical gene loss* (`Section 5.3`);
4. **Artifact IV (Polarity Error / False Incoming Call):** *Reverse-transfer polarity inversion (`Focal Taxon -> Partner` miscalled as `Partner -> Focal Taxon`)* (`Section 5.4`);
5. **Artifact V (Catastrophic False Negative):** *Empty-ingroup / lineage-specific orphan `AI` collapse* (`Section 5.5`);
6. **Artifact VI (Biological Category Error):** *Primary organellar and secondary/tertiary (`CRASH`) endosymbiotic gene transfer (`EGT`) vs. exogenous `HGT` conflation* (`Section 5.6`);
7. **Artifact VII (Chronological Distortion):** *Unconstrained point-age node illusions vs. bounded `[T_crown, T_stem]` and donor–recipient coexistence intervals* (`Section 5.7`).

Each subsection below dissects one artifact through three lenses: **(a) Historical cautionary tales from peer-reviewed genomic controversies**, **(b) Formal mathematical and genomic diagnostic signatures**, and **(c) Exact algorithmic and experimental remedies implemented in `HGTstart v1.0.0`**.

![Figure M4. Diagnostic Atlas of the Seven Deadly Artifacts and Confounders in Genome-Wide HGT Discovery.](figures/Fig_M04_Seven_Deadly_HGT_Artifacts_Atlas.png)

*Figure M4. Diagnostic atlas of the seven deadly artifacts and confounders in genome-wide HGT discovery (`Panels A–G`). **(A) Microbial cobiont contig co-assembly:** Unintegrated bacterial, fungal, or *Wolbachia* symbiont contigs carry 100% foreign ORFs with extreme `AI >> 45` and zero host-affiliated neighbors (e.g., the tardigrade *Hypsibius dujardini* 17.5% HGT claim revised to `<1.2%` after cobiont removal); `HGTstart` eliminates `100%` (`848 / 848` cobiont proteins and `451 / 451` fungal contaminant scaffolds) via whole-scaffold $\ge 50\%$ foreign-hit vetoes and bilateral `-flank-n` host synteny verification. **(B) Scaffolding `100-N` chimeric fusions & tainted reference DBs:** Mate-pair/Hi-C scaffolding across `100-N` gaps artificially links exogenous bacterial contigs to host chromosomes, while misassembled RefSeq bacterial records carrying plant sequences (e.g., rogue *Corynebacterium* entries inside angiosperm $\beta$-carbonic anhydrase clades) corrupt single-hit `AI`/`hU` maxima; `HGTstart` breaks physical contiguity at any `>=10-N` gap (`0 / 305` decoys across `38` regimes) and enforces `hgtstartdb` clade purity, self-clade `MSMH_OUT` guards, and `CHS` consensus. **(C) Ancient paralogy & differential vertical loss:** Sparse eukaryotic database sampling caused `223` vertebrate genes lost in *Drosophila* and *Caenorhabditis* to mimic bacterial-to-human HGT (Lander et al. 2001 -> Salzberg et al. 2001); `HGTstart` combines 124-bucket balanced sampling, `OMAmer` HOG + `REvolutionH-tl` BMG `S`/`D` paralog separation, and unmasked BUSCO `CORE` controls (`0 / 80,269` FP). **(D) Reverse-transfer polarity inversion:** When an angiosperm donates a gene (`BtPMaT1`, `VdAve1`, `PME`, `GH17`, `TLP`) to an insect or fungus, symmetric pairwise alignment yields `AI >> 0` and midpoint rooting suffers long-branch attraction (`LBA`) onto the fast-evolving recipient branch; `HGTstart`'s `s4b` local-spine Outgroup-Assisted (`OA`) plus MAD `0.05`-window unanimity assigns `Role = asDonor` (`0 / 24` inversions). **(E) Empty-ingroup orphan `AI` collapse:** Clean singleton transfers with zero background ingroup homologs (`ingroup = Ø`) yield `E_in = NA` in legacy tools, collapsing recall `9.2×` (`12.6% -> 1.4%`); `HGTstart` applies the exact no-hit baseline ($E_{\text{in}}=1.0, S_{\text{in}}=0.0, \text{hBL}=100.0$). **(F) Plastid & CRASH secondary endosymbiosis EGT-vs-HGT conflation:** Serial `1°` cyanobacterial/$\alpha$-proteobacterial and `2°/3°` red/green-algal plastid transfers into `CRASH`/`SAR` hosts inflate bacterial HGT counts unless topologically partitioned into `asReceptorEGT` (`2,496` pan-plant loci) vs. exogenous `asReceptorHGT` (`7,385` loci). **(G) Unconstrained point-age node illusion vs. bounded coexistence chronology:** Single-node crown or stem point dates ignore branch uncertainty and donor origin ceilings; `timeHGT` + `--infer-geological-bounds` compute `[T_crown(Receptor), min(T_stem(Receptor), T_ceiling(Donor))]` (`Spearman` $\rho = 0.958$).*

---

### 5.1 Artifact I — Microbial Cobiont, Endophyte, and Symbiont Contig Co-Assembly

#### 5.1.1 Historical Cautionary Tales: From the 17.5% Tardigrade Controversy to *Wolbachia* and Bryophyte Microbiomes

Whole-genome shotgun (`WGS`) DNA extracted from multicellular organisms, field-collected algae, marine invertebrates, soil nematodes, or non-axenic bryophytes almost inevitably co-purifies genomic DNA from intracellular endosymbionts, gut microbiota, surface biofilms, and endophytic fungi—collectively termed **cobionts**. When sequenced with short-read or unbinned long-read technologies, abundant cobiont chromosomes assemble into discrete kilobase-to-megabase contigs deposited alongside host nuclear chromosomes inside the public assembly FASTA.

The most famous illustration of cobiont-driven HGT inflation occurred in November 2015, when Boothby et al. (*PNAS*, 2015) reported that the eutardigrade *Hypsibius dujardini* had acquired **`17.5%` of its entire gene complement (`6,663` protein-coding genes)** via horizontal gene transfer primarily from bacteria—proposing that extreme cryptobiosis and desiccation-induced DNA double-strand breaks turned tardigrade chromosomes into an indiscriminate sponge for foreign DNA. Within months, independent re-analyses by Koutsovoulos et al. (*PNAS*, 2016), Delmont & Eren (2016), Bemm et al. (2016), and high-contiguity axenic resequencing by Yoshida et al. (*PLoS Biology*, 2017) demonstrated that the `UNC` *H. dujardini* draft assembly was heavily co-assembled with non-integrated bacterial cobionts (`Bacteroidota`, `Pseudomonadota`, `Actinomycetota`). Plotting contig read coverage against `G+C` content (`Taxon-Annotated GC-Coverage` / `BlobTools` space) revealed distinct low-coverage bacterial clouds: the vast majority of the `6,663` putative HGT genes sat on **purely prokaryotic scaffolds completely devoid of eukaryotic introns, eukaryotic promoters, or physically linked metazoan flanking genes**, with near-zero paired-end or PacBio reads bridging bacterial and metazoan contigs. Once cobiont scaffolds were removed and chromosomal linkage (`-flank-n`) was required, the true horizontally acquired fraction in *H. dujardini* and *Ramazzottius varieornatus* fell by more than an order of magnitude to **`0.7%–1.6%`**.

Closely analogous cobiont traps pervade arthropod and plant comparative genomics:
- **Intracellular *Wolbachia* (`Alphaproteobacteria`) vs. Genuine Nuclear *nuwt* Integrations:** Over `40–60%` of terrestrial arthropod species and filarial nematodes harbor maternally inherited cytoplasmic *Wolbachia*. Unfiltered insect WGS assemblies routinely include `0.5–1.4 Mb` of free cytoplasmic *Wolbachia* scaffolds (`800–1,200` bacterial ORFs), which naive `AI` or `DTL` pipelines misreport as massive bacterial HGT bursts. Yet genuine chromosomal transfers from *Wolbachia* into host nuclei (`nuwts`) *also* occur—such as the nearly complete *Wolbachia* chromosome integrated into chromosome 2L of *Drosophila ananassae* (Hotopp et al., 2007) and functional toxin genes like cytolethal distending toxin `cdtB` in drosophilids and aphids—making physical linkage to native host chromosomal flanks the sole decisive computational discriminator between cytoplasmic symbiont contamination and true chromosomal integration.
- **Endophytic Bacteria and Mycorrhizal Fungi in Non-Vascular Land Plants and Macroalgae:** Early hornwort, moss, liverwort, and marine brown-algal (`PhaeoExplorer`) draft genomes sequenced from wild gametophytes or thalli frequently contained `50–800` co-assembled endophytic *Rhizobiales*, *Burkholderiales*, *Cyanobacteria*, or chytrid/ascomycete contigs that inflated apparent early land-plant and stramenopile HGT waves until scaffold-level synteny gating was enforced.

#### 5.1.2 Formal Diagnostic Signatures

Let $S_k$ denote an assembled contig or scaffold containing $M_k$ annotated physical protein-coding loci $(g_{k,1}, g_{k,2}, \dots, g_{k,M_k})$ ordered by genomic midpoint coordinate, and let $\mathcal{T}_{\text{host}}(r)$ denote the host organism's taxonomic clade at verification rank $r \in \{\text{Phylum}, \text{Kingdom}, \text{Superkingdom}\}$. An unintegrated cobiont contig exhibits four concordant quantitative signatures (Figure M4A):

1. **Scaffold Foreign-Hit Dominance:** Defining the foreign best-hit locus fraction on scaffold $S_k$ over classifiable loci $M_k^{\text{cls}}$ as:
   $$F_{\text{foreign}}(S_k) = \frac{1}{M_k^{\text{cls}}} \sum_{j=1}^{M_k} \mathbb{I}\!\left[\operatorname{Tax}_r\!\big(h_1(g_{k,j})\big) \neq \mathcal{T}_{\text{host}}(r)\right]$$
   cobiont contigs concentrate near $F_{\text{foreign}}(S_k) \in [0.80, 1.00]$, whereas genuine eukaryotic chromosomes containing isolated HGT loci or small operonic HGT islands (`1–5` genes) satisfy $F_{\text{foreign}}(S_k) \ll 0.05$.
2. **Zero Verified Host Syntenic Flanks:** Let $N_{\text{up}}^{\text{host}}(g)$ and $N_{\text{dn}}^{\text{host}}(g)$ count the verified host-affiliated coding loci upstream and downstream of candidate $g$ on the same contiguous sequence segment. On an unintegrated cobiont contig, $\min\big(N_{\text{up}}^{\text{host}}(g), N_{\text{dn}}^{\text{host}}(g)\big) = 0$.
3. **Absence of Spliceosomal Introns and Eukaryotic Polyadenylation:** Bacterial cobiont ORFs exhibit intron density $\rho_{\text{intron}} = 0$ introns/kb CDS, canonical Shine–Dalgarno `-8..-12 bp` `AGGAGG` motifs upstream of `ATG`/`GTG`/`TTG` start codons, and drop to zero expression in poly(A)-selected eukaryotic mRNA-seq libraries despite appearing in DNA-seq or rRNA-depleted total RNA libraries.
4. **Discrepant Sequencing Depth and Tetranucleotide Manifold:** Mapping raw WGS reads back to the assembly yields a bimodal depth ratio $D(S_k) / D_{\text{nuclear}} \neq 1.0$ (reflecting non-stoichiometric symbiont titer per host cell) and separation in `UMAP`/`PCA` tetranucleotide composition space.

#### 5.1.3 Exact Algorithmic Remedies in `HGTstart v1.0.0`

`HGTstart` (`Step 2`, `HGT_context_filter`) eliminates unintegrated cobiont contigs deterministically without requiring raw FASTQ sequencing reads—critical when analyzing hundreds of public GenBank/Phytozome assemblies where raw reads are terabytes in size or unavailable:

- **Whole-Scaffold Foreign Majority Veto (`scaffold_foreign_best_hits` & `scaffold_hgt_gt_half`):** Prior to locus-level flank acceptance, every scaffold $S_k$ is audited across all annotated physical protein-coding loci (collapsing alternative splice isoforms of the same gene locus so multi-isoform host genes cannot artificially dilute counts). Any scaffold satisfying $F_{\text{foreign}}(S_k) \ge 0.50$ or $N_{\text{HGT}}(S_k) / M_k > 0.50$ is flagged as probable exogenous cobiont contamination, rejecting `100%` of candidates on $S_k$ and logging exact rejection codes in `HGT_context_filter.tsv`.
- **Bilateral Two-Stage Physical Flanking Verification (`-flank-n`, `-txr`):** Contiguous HGT candidates are grouped into physical islands $[a, b]$, and `HGTstart` scans outward both upstream ($j < a$) and downstream ($j > b$) to verify at least `-flank-n` independent protein-coding neighbors on **each** side:
  $$\min\!\Big(N_{\text{up}}^{\text{host}}([a, b]; r),\; N_{\text{dn}}^{\text{host}}([a, b]; r)\Big) \ge n_{\text{flank}}$$
  Each neighbor is first screened against curated **Swiss-Prot** (requiring $\ge 3 / 5$ non-self top subjects matching $\mathcal{T}_{\text{host}}(r)$) and, if unresolved, against the 124-bucket **`thin`** reference database via `MMseqs2` (`-s 5.7`, requiring a strict majority of host-rank over foreign-rank votes among the top 5 classifiable non-host subjects). Unclassified/zero-hit orphan neighbors neither pass nor fail the gate; the scanner extends outward to the next classifiable locus. Across the cross-domain decontamination stress benchmark (`848` real cobiont proteins and `451` fungal contaminant scaffolds), `-flank-n 1` paired with scaffold vetoes achieved **`100.0%` cobiont rejection (`848 / 848` and `451 / 451`)** while retaining `100%` of verified nuclear transfers.

---

### 5.2 Artifact II — Scaffolding `100-N` Chimeric Fusions and Self-Phylum Reference Database Contamination

#### 5.2.1 Historical Cautionary Tales: Artificial `N`-Gap Chromosome Stitching and Tainted Bacterial Genomes in RefSeq

Even when a pipeline implements a basic GFF3 neighbor check ("verify that gene $i-1$ and gene $i+1$ in the GFF3 table match the host kingdom"), two insidious technical artifacts regularly defeat naive synteny scripts (Figure M4B):

1. **Scaffolding Mis-Joins Across `100-N` Gaps:** During genome scaffolding with mate-pair libraries, optical maps (`Bionano`), or `Hi-C` chromatin proximity ligation (`3D-DNA`, `YaHS`, `SALSA2`), low-level chimeric read pairs or repetitive restriction motifs occasionally insert a small `2–15 kb` bacterial cobiont contig into an internal assembly gap—or append it to the telomeric end—of a bona fide host nuclear chromosome, separating the bacterial contig from adjacent host contigs by standard assembler gap placeholders of **`100` (or `10–1,000`) consecutive `N` bases** (`NNNN...`). A GFF3 parser that simply indexes gene rank order $(i-1, i, i+1)$ along `Chr01` sees `Host_Gene_L` on the left and `Host_Gene_R` on the right, falsely certifying the sandwiched bacterial contig as "chromosomally integrated into `Chr01`" despite zero continuous nucleotide assembly across either junction!
2. **Eukaryotic-into-Prokaryotic Reference Database Contamination in NCBI RefSeq/GenBank:** Conversely, public prokaryotic reference databases harbor thousands of contaminated draft bacterial assemblies generated on multiplexed Illumina sequencing lanes (index hopping, carryover, or wet-lab reagent/human/plant dust contamination). Large-scale audits using `ConTerminator` (Steinegger & Salzberg, *Genome Biology*, 2020) and Kryukov & Imanishi (2016) uncovered over **2.1 million contaminated sequences across RefSeq and GenBank**, including draft *Corynebacterium*, *Pseudomonas*, *Staphylococcus*, *Bacillus*, and *Mycobacterium* WGS assemblies containing short contigs of `98–100%` identical angiosperm (*Arabidopsis*, *Oryza*, *Glycine*, *Zea*) nuclear genes—notably plant **$\beta$-carbonic anhydrases (`βCA`)**, RuBisCO small subunits, actins, and ubiquitin! When a plant genome is queried against an uncleaned RefSeq database using a Generation 2 `AI` or `hU` pipeline, every vertical plant `βCA` hits the rogue "*Corynebacterium*" plant-contaminant protein at `E = 0.0` (`B_out = 580` bits vs. basal algal `B_in = 340` bits), fabricating a phantom "recent Actinobacteria $\to$ Angiosperm HGT" that passes every host synteny test because the query *is* a genuine chromosomal plant gene!

#### 5.2.2 Formal Diagnostic Signatures

- **`N`-Gap Chimera Signature:** Let $G_{\text{seq}}[x_1 : x_2]$ denote the intergenic genomic sequence spanning between candidate locus $g_i$ and putative host flank $g_{\text{flank}}$. A chimeric scaffolding junction contains a run of ambiguous bases $N^k$ with $k \ge 10$ (standard assemblers emit $k = 10, 25, 50, 100,$ or $500$) and lacks single continuous long reads (`PacBio HiFi` / `ONT`) spanning from the foreign CDS into the verified host CDS.
- **Tainted Reference Database Signature:** Let $h^* = \arg\max_{h \in \mathcal{O}} B(q, h)$ be the top-scoring putative donor sequence (`MSMH_OUT`). If $h^*$ is a eukaryotic contaminant mislabeled with a bacterial `TaxID`:
  1. Outgroup consensus collapses: $B(q, h^*) \gg B_{\text{in}}(q)$, yet `CHS` across independent bacterial genera/classes in $\mathcal{O}$ approaches $0\%$ (`1–2` outlier bacterial accessions at `>90%` amino-acid identity while all other `>10,000` genomes of that bacterial phylum lack the gene or diverge below `<30%` identity);
  2. On the ML gene tree, $h^*$ nests **deeply inside the recipient eukaryotic crown clade** (`Angiospermae`) on a near-zero branch (`<0.02` substitutions/site) rather than the query nesting inside a diversified bacterial donor clade!

#### 5.2.3 Exact Algorithmic Remedies in `HGTstart v1.0.0`

`HGTstart` neutralizes both halves of Artifact II through four coupled mechanisms:

1. **Hard Physical Contiguity Break at `>= 10` Consecutive `N`/`n` Bases (`contig_flanks.py` & `--prefilter-flanks`):** `HGTstart` splits every chromosome/scaffold coordinate map at every run of $\ge 10$ consecutive `N`/`n` bases prior to flanking-gene traversal. Host neighbors separated from a candidate HGT locus by an `N`-gap (`10-N`, `100-N`, etc.) are treated identically to scaffold boundaries (`code 3` in `HGT_filtered__flanking_info`), making it impossible for scaffolding spacers to launder co-assembled bacterial contigs. In our 38-regime decoy stress suite (`305` bacterial decoys injected as 1-gene and 7-gene islands at scaffold ends and across `100-N` internal gaps), `HGTstart` achieved **`0 / 305` false positives across all `38` regimes (`100.0%` interception)**.
2. **Tiered `hgtstartdb` Reference Curation (`RefSeq + GTDB R232` & `exclude/subdb/`):** During database construction, `hgtstartdb` clusters phyla/classes/genera via `mmseqs linclust` (`70% / 80% / 90%`), cross-validates prokaryotic records against **GTDB R232** quality-controlled species clusters (`gtdb_phylum_map.tsv`), and quarantines anomalous/chimeric reference records into isolated `exclude/subdb/` reservoirs.
3. **Self-Clade Leak Guard (`_has_self_clade_msmh_out`):** Before candidate retention, `inferHGT` verifies that `MSMH_OUT` and the partner donor clade do not resolve taxonomically or topologically to the query's own vertical clade.
4. **Multi-Component Rooted Polarity Veto:** Even if a single mislabeled bacterial contaminant survived inside a public database and nested inside `Angiospermae`, `HGTstart`'s `nestedin13c` polarity engine observes a **single isolated bacterial tip nested inside $\ge 2$ basal plant clades**—which corresponds to the topological geometry of `Plant -> Bacteria` (`Role = asDonor` or rogue contaminant), *never* `Bacteria -> Plant` (`asReceptor`, which strictly requires the plant clade to nest inside $\ge 2$ distinct taxonomic donor sub-lineages!).

---

### 5.3 Artifact III — Ancient Gene Duplication Coupled with Massive Differential Vertical Gene Loss

#### 5.3.1 Historical Cautionary Tales: The 2001 Human Genome 223-Gene Bacterial HGT Claim and Salzberg's Refutation

In February 2001, the International Human Genome Sequencing Consortium's landmark *Nature* paper presenting the draft human genome (Lander et al., *Nature*, 2001, pp. 903–904) announced a sensational evolutionary conclusion: **`223` human protein-coding genes (`113` confirmed after initial PCR/manual checks)** had been transferred horizontally from bacteria directly into the vertebrate lineage! The consortium's rationale relied on Generation 2 BLAST taxonomy against the database available in late 2000: each of the `223` human proteins shared strong sequence similarity with bacterial homologs (`E < 10^-10`) while returning **zero** detectable homologs in the four non-vertebrate eukaryotic proteomes sequenced at that time (*Drosophila melanogaster*, *Caenorhabditis elegans*, *Saccharomyces cerevisiae*, and *Arabidopsis thaliana*). Arguing that independent gene loss across all four non-vertebrate lineages was unparsimonious, Lander et al. invoked direct bacteria-to-vertebrate HGT (including clinically famous enzymes such as monoamine oxidase `MAO` and core metabolic dehydrogenases).

Within four months, three independent phylogenomic critiques—Salzberg, White, Peterson & Eisen (*Science*, 2001), Stanhope et al. (*Nature*, 2001), and Roelofs & Van Haastert (*Nature*, 2001)—demolished the claim:
- Salzberg et al. (2001) showed mathematically and empirically that sampling only 4 non-vertebrate crown eukaryotes (two of which—*D. melanogaster* and *C. elegans*—belong to a single derived protostome superphylum, Ecdysozoa, notorious for streamlined genome reduction, while *S. cerevisiae* lost thousands of ancestral eukaryotic genes during fermentative specialization!) created a massive **taxonomic sampling blind spot**. When unpublished ESTs and emerging draft sequences from the social amoeba *Dictyostelium discoideum*, non-ecdysozoan lophotrochozoans, basal chordates, oomycetes, and green algae were added, `>80%` of the `113` genes immediately gained intermediate eukaryotic branches bridging vertebrates and bacteria, reducing the candidate list from `223` to `<40` (and subsequently to near zero genuine bacterial-to-vertebrate transfers once Crisp et al. [2015] vs. Salzberg [2017] re-evaluated remaining cases).
- Stanhope et al. (2001) constructed explicit ML phylogenetic trees for `28` flagship human candidates and demonstrated that vertebrate sequences did **not** nest inside any specific bacterial phylum; instead, Vertebrata branched at the base alongside Eukaryota as a sister group to all Bacteria—the classic signature of an **ancient ancestral cellular/LECA gene (or ancient pre-eukaryotic paralog)** retained in vertebrates and bacteria while independently lost in ecdysozoan models and budding yeast (Figure M4C).

#### 5.3.2 Formal Probabilistic & Topological Signatures of Paralogy + Differential Loss

Why does differential vertical loss mimic HGT so effectively under naive methods? Suppose an ancestral eukaryotic locus existed at the Last Eukaryotic Common Ancestor (`LECA`) and underwent independent lineage-specific loss along $k$ sampled non-focal eukaryotic branches with per-branch loss probability $p_{\text{loss}} \in (0.3, 0.6)$ over $1.5\text{ Gyr}$ (empirically routine for non-essential metabolic enzymes). Under sparse sampling of $K = 3$ independent non-focal supergroups, the probability of observing **zero** surviving non-focal eukaryotic homologs by pure vertical loss is $p_{\text{loss}}^K \in [0.027, 0.216]$: across $20,000$ ancestral genes, **540 to 4,320 purely vertical genes** will lack homologs in all 3 sampled non-focal eukaryotes! Worse still, if an ancient pre-LECA duplication produced two deep paralogs $(\alpha, \beta)$ and the focal species retained $\alpha$ while sister eukaryotes retained only $\beta$, pairwise comparison aligns focal $\alpha$ to bacterial $\alpha$ ($B_{\text{out}}$ high) and to sister eukaryotic $\beta$ ($B_{\text{in}}$ low), yielding positive $\text{AI}$ and $\text{hU}$ even across dense databases!

Topologically, however, **Ancient Paralogy / Differential Loss** and **True HGT** produce sharply distinct tree geometries (Figure M4C):
- Under **Differential Loss / Deep Paralogy**, the focal eukaryotic clade branches **outside** bacterial phylum crown radiations (either sister to all Bacteria, or within a deep paralog clade $\alpha$ containing scattered basal protists/archaea without nesting inside any derived bacterial class/order), and forcing vertical monophyly $H_0$ incurs minimal log-likelihood penalty ($\Delta\ln L$ small, $p_{\text{AU}} \ge 0.05$).
- Under **True Exogenous HGT**, the recipient clade nests **asymmetrically and with high bootstrap support inside a specific derived donor clade** (flanked basally by $\ge 2$ sequential donor sub-lineages, e.g., nesting inside `Order Burkholderiales`, sister to `Paraburkholderia`, outgrouped by `Ralstonia` and `Gammaproteobacteria`), and vertical monophyly $H_0$ is decisively rejected ($p_{\text{AU}} \ll 0.05$).

#### 5.3.3 Exact Algorithmic Remedies in `HGTstart v1.0.0`

`HGTstart` eradicates differential-loss and paralog-inflation false positives across **five coordinated architectural barriers**:

1. **Broad 124-Bucket Multi-Kingdom Reference Coverage with Round-Robin Taxonomic Balancing (`-tt/-py/-cs/-sf`):** By indexing `124` prokaryotic, viral, and eukaryotic taxonomic buckets (`RefSeq + GTDB R232`, including Glaucophyta, Rhodophyta, Chlorophyta, Streptophyta, Amoebozoa, Discoba, Stramenopiles, Alveolata, Rhizaria, Cryptophyta, Haptophyta, Choanoflagellata, basal Fungi, and Lophotrochozoa/Cnidaria/Porifera) and enforcing round-robin per-phylum (`-py 100`), per-class (`-cs 50`), and per-species (`-sf 10`) tree sampling caps, `HGTstart` guarantees that rare surviving eukaryotic homologs are never drowned out by `10,000` *E. coli* hits during tree construction.
2. **Three-Layer Ortholog/Paralog Separation (`OMAmer HOG` + `REvolutionH-tl 2.0.1` BMG `S`/`D` Typing):** Deep paralogs $(\alpha, \beta)$ are partitioned into distinct Hierarchical Orthologous Groups (`Step 0`) and Best-Match Graph speciation-connected orthologous units (`Step 1`) *before* inference, while post-transfer WGD/tandem duplicates are collapsed in `Step 2` via $\text{EventKey} = (\text{Species Taxid}, \text{DonorNode}, \text{HOG})$ (`HGT_events.txt`), preventing post-HGT plant/vertebrate whole-genome duplications from multiplying single transfers 4- to 16-fold.
3. **Strict Multi-Component Donor Nesting (`nestedin13c`):** Basal sister relationships `(Eukaryota_Query, All_Bacteria)` do **not** satisfy directional nesting; `asReceptor` strictly requires the query clade to be topologically nested inside $\ge 2$ distinct taxonomic components of the donor lineage across every informative root.
4. **Live Unmasked Step-0 BUSCO `CORE` Specificity Monitor (`0 / 80,269` FP):** Every run automatically tests hundreds of ancient universal/kingdom single-copy `CORE` genes—including fast-evolving and patchily lost vertical loci—confirming **`0 / 80,269` false positives (`100.000%` specificity)** across `1,565` assemblies.
5. **Automated Constrained `IQ-TREE RELL --au-test` (`blocks/auTest`):** Directly tests and rejects the vertical-monophyly null hypothesis $H_0$ via `10,000` RELL bootstrap replicates ($p_{\text{AU}} < 0.05$; `35 / 35` verified benchmark rejections).

---

### 5.4 Artifact IV — Reverse-Transfer Polarity Inversion (Focal Clade as Donor Misclassified as Incoming HGT)

#### 5.4.1 Historical Cautionary Tales: Plant-to-Insect (`BtPMaT1`, `BtFAD2-9`) and Plant-to-Fungus (`VdAve1`, `TLP`, `GH17`, `PME`) Transfers Inverted by Host-Centric Screens

For decades, comparative genomics operated under an implicit taxonomic chauvinism: prokaryotes and fungi were assumed to be universal HGT *donors*, whereas multicellular plants and animals were viewed strictly as *recipients* (or non-participants). Over the past decade, high-resolution functional genomics overturned that assumption by uncovering spectacular **eukaryote-to-eukaryote and plant-to-herbivore/pathogen transfers** in which land plants served as the **evolutionary donor**:

- **`BtPMaT1` and `BtFAD2-9` in the Sweetpotato Whitefly *Bemisia tabaci*:** Xia et al. (*Cell*, 2021) discovered that *B. tabaci* horizontally acquired a functional **phenolic glucoside malonyltransferase (`BtPMaT1`)** directly from an angiosperm host plant (`~35–80 Ma`), enabling the insect to neutralize toxic plant defense flavonoids in its gut; *B. tabaci* similarly acquired plant-like $\Delta 12$ polyunsaturated fatty-acid desaturases (`BtFAD2-9`) and thaumatin-like defense genes.
- **`VdAve1` in the Vascular Wilt Fungus *Verticillium dahliae*:** de Jonge et al. (*PNAS*, 2012) proved that the fungal virulence effector **`Ave1` (`VdAve1`)**—recognized by the tomato `Ve1` immune receptor—is a plant natriuretic peptide (`PNP`) horizontally transferred **from land plants into *Verticillium*** (and shared with select plant-pathogenic bacteria like *Xanthomonas*).
- **Cell-Wall Modifying & Defense Families (`PME`, `GH17`, `TLP`) Donated by Plants to Phytophagous Insects, Nematodes, Oomycetes, and Rhizosphere Bacteria:** Pectin methylesterases (`PME`), endo-$\beta$-1,3-glucanases (`GH17`), and osmotin/thaumatin-like proteins (`TLP`) originated and diversified sequentially across bryophytes, lycophytes, ferns, gymnosperms, and angiosperms, and were subsequently donated horizontally from vascular plants into phytophagous beetles, gall midges, plant-parasitic nematodes, vascular fungi, and endophytic bacteria.

Now consider what happens when a researcher runs a **plant-centric whole-genome HGT screen** (querying *Arabidopsis thaliana*, *Solanum lycopersicum*, or `123` Archaeplastida proteomes against `NR`/`RefSeq`) using any Generation 2 surrogate (`Alien Index`, `Alienness`, `hU`, `HGTector2`) or a midpoint-rooted Generation 3 scanner (`AvP`, `HGTphyloDetect`):
1. Because *B. tabaci* `BtPMaT1` or *V. dahliae* `VdAve1` branched off from inside derived `Eudicotyledons` (`<80 Ma` ago), its sequence similarity to *Solanum*/*Arabidopsis* query proteins ($B_{\text{out}} \approx 420$ bits against Metazoa/Fungi!) vastly exceeds the eudicot protein's similarity to non-seed-plant `ingroup` homologs in mosses, ferns, or green algae ($B_{\text{in}} \approx 240$ bits, diverged `450–900 Ma` ago)!
2. Every symmetric pairwise metric therefore yields massive positive scores ($\text{AI}_{10} > +40$, $\text{hU} > +180$, $\text{CHS} = 100\%$) and **falsely classifies the native angiosperm `PMaT`, `PNP/Ave1`, `PME`, `GH17`, or `TLP` gene family as an "incoming Insect $\to$ Plant or Fungus $\to$ Plant HGT"**!
3. Worse still, once shifted into recipient insect or fungal genomes, `BtPMaT1` and `VdAve1` experienced strong positive/adaptive rate acceleration, creating a long terminal branch inside the eudicot crown (Figure M4D). **Midpoint rooting** bisects the longest leaf-to-leaf path, placing the tree root directly on the fast-evolving insect/fungal branch—artificially pulling the recipient out to the base of the tree and tricking midpoint-rooted tree scanners into "confirming" incoming HGT!

#### 5.4.2 Formal Topological Asymmetry Proof

Let $Q \subset L(T)$ denote all tips on unrooted binary gene tree $T$ belonging to the query supergroup (e.g., `Archaeplastida`), $P \subset L(T)$ denote all tips belonging to the interacting partner clade (e.g., `Arthropoda` or `Ascomycota`), and $O_{\text{ext}} \subset L(T) \setminus (Q \cup P)$ denote phylogenetically disjoint external outgroup phyla (e.g., `Bacteria` or `Amoebozoa` for an intra-eukaryotic transfer, or phylum-disjoint `Bacteria`/`Archaea` for an interdomain transfer). Once $T$ is rooted at its true ancestral edge $r^*$ anchored by $O_{\text{ext}}$ (or clock-consistent Minimal Ancestor Deviation across basal spine branches):

- **Incoming Reception (`Role = asReceptor`):** $\operatorname{LCA}_{T(r^*)}(Q_{\text{focal}}) \prec \operatorname{LCA}_{T(r^*)}(P)$, with $Q_{\text{focal}}$ nested inside $\ge 2$ sequential monophyletic sub-lineages $(P_1, P_2, \dots)$ of donor clade $P$:
  $$\Big(\; P_1,\;\big(\; P_2,\; Q_{\text{focal}} \;\big)\;\Big)$$
- **Outgoing Donation (`Role = asDonor`):** $\operatorname{LCA}_{T(r^*)}(P_{\text{focal}}) \prec \operatorname{LCA}_{T(r^*)}(Q)$, with partner $P_{\text{focal}}$ nested inside $\ge 2$ sequential basal-to-derived vertical grades $(Q_{\text{basal}}, Q_{\text{mid}}, Q_{\text{derived}})$ of the query lineage (e.g., `Bryophyta` $\to$ `Polypodiopsida` $\to$ `Gymnospermae` $\to$ `(Angiospermae, Bemisia_BtPMaT1)`):
  $$\Big(\; Q_{\text{basal}},\;\Big(\; Q_{\text{mid}},\;\big(\; Q_{\text{derived}},\; P_{\text{focal}} \;\big)\;\Big)\;\Big)$$

#### 5.4.3 Exact Algorithmic Remedies in `HGTstart v1.0.0`

`HGTstart` (`blocks/nestedin13c_src/phylo.c`, `s4b-local-spine-outgroup-assist-v1`) solves Artifact IV with mathematical rigor:

1. **Minimal Ancestor Deviation (`MAD`) Sensitivity-Band Voting (`--root-method mad --root-window 0.05`):** Rather than trusting fragile midpoint rooting (which assumes strict ultrametricity and collapses under recipient rate acceleration), `nestedin13c` computes Tria et al.'s (2017) relative ancestor deviation across **every** edge $e \in E(T)$ (optimizing exact analytical root offset $\rho^* \in [0, \ell_e]$), retains all candidate roots within $5\%$ of the global optimum ($\text{AD}(r) \le 1.05 \cdot \text{AD}_{\min} + 10^{-12}$), contracts weakly supported internal edges (`< DirectionCutoff`), and tallies `ReceptorVotes` vs. `DonorVotes` across every root scenario (`RootScenarios`).
2. **`s4b` Local-Spine Outgroup-Assisted (`OA`) Polarity Resolution & Flip Veto (`--direction-outgroup-assist`):** For all coherent external outgroup clades $O_k \subset O_{\text{ext}}$ (`n_og >= 2`, monophyletic on $T$, taxonomically disjoint from both $Q$ and $P$, and strictly prokaryotic/phylum-disjoint on interdomain prokaryote–eukaryote trees so secondary eukaryotic recipients can never masquerade as root outgroups!), `nestedin13c` evaluates directional nesting when rooted on each valid $O_k$ edge:
   - **Outgroup Veto (`outgroup_root_flip_veto`):** If MAD voted `asReceptor` (`role == 1`) but *any* valid external outgroup root votes `asDonor` (`og_don > 0`), the call is immediately vetoed to `Role = unresolved`!
   - **Consistent Outgroup + MAD Tie-Breaking (`consistent_outgroup_and_mad`):** When MAD scenarios yield `0:0` ambiguity on deep/divergent trees without opposing votes, unanimous `OA` outgroup votes cleanly resolve `asReceptor` vs. `asDonor`.
3. **Empirical Benchmark Proof (`0 / 24` Polarity Inversions):** Across our curated 24-locus reverse-transfer stress benchmark (spanning eukaryote-to-prokaryote transfers and canonical plant-to-insect/fungus donations including `BtPMaT1`, `BtFAD2-9`, `VdAve1`, `TLP`, `GH17`, and `PME`), `HGTstart` with `--direction-outgroup-assist` committed **`0 / 24` polarity inversions (`100.0%` reverse safety)**, labeling outgoing donations explicitly as `Role = asDonor` so downstream incoming HGT catalogs (`Role == asReceptor`) remain 100% pure.

---

### 5.5 Artifact V — Empty-Ingroup / Lineage-Specific Orphan `AI` Collapse (Catastrophic False-Negative Dropout)

#### 5.5.1 Mechanism and Empirical Discovery of the `9.2×` Recall Collapse

While Artifacts I–IV generate false positives, **Artifact V** represents a devastating, widely overlooked **false-negative bug** embedded inside the mathematical definition of three-compartment surrogate filters (`skip`, `ingroup`, `outgroup`).

Consider the cleanest possible horizontal gene transfer event in nature: a soil bacterium (`Bacillota` or `Actinomycetota`) transfers a novel biosynthetic enzyme or stress-detoxification protein—belonging to a strictly prokaryotic gene family that **never existed in LECA or any ancestral eukaryote**—into the chromosome of a single plant species (e.g., *Arabidopsis thaliana*), a single beetle (*Agrilus planipennis*), or the common ancestor of a monophyletic fungal genus (`Aspergillus`). When we build the homology pool and ML gene tree for this locus and partition the tree leaves into `HGTstart`'s three disjoint compartments relative to the recipient node:
- **`skip` ($\mathcal{S}$, Receptor Clade):** Contains the query sequence (plus any orthologous copies within the recipient species/clade sharing that same acquisition event);
- **`outgroup` ($\mathcal{O}$, Donor Clade):** Contains `40–150` bacterial homologs with strong sequence homology ($E_{\text{out}} = 10^{-95}$, $S_{\text{out}} = 340\text{ bits}$) and high bootstrap support nesting $\mathcal{S}$ inside `Bacillota`;
- **`ingroup` ($\mathcal{I}$, Background Vertical Relatives $\setminus \mathcal{S}$):** Contains **zero sequences ($\mathcal{I} = \emptyset$)**, precisely *because* no other eukaryote outside the recipient clade ever possessed this prokaryotic gene family!

What happens in legacy `Alien Index`, `hU`, `CHS`, and early tree-coupled scripts when $\mathcal{I} = \emptyset$? Because $E_{\text{in}} = \min_{h \in \emptyset} E(q, h)$ and $S_{\text{in}} = \max_{h \in \emptyset} B(q, h)$ take extrema over an **empty set**, naive implementations return `E_in = NA` (or $+\infty$ / `NULL`), propagating `AI = NA`, `hU = NA`, `hBL = NA`, and `CHS = NA`! Any downstream filter enforcing `AI >= 10` or `hU >= 25` evaluates `NA >= 10` as `False` and **silently deletes the candidate**! Paradoxically, a genuine transfer that happens to share faint, noisy `32-bit` partial-domain similarity (`E_in = 0.08`) with an unrelated eukaryotic protein survives with `AI = +93.9`, whereas a **purer** prokaryote-only transfer with zero eukaryotic background noise (`E_in = NA`) is thrown away!

In controlled ablation testing across our whole-proteome empirical benchmark (`Figure 1, Panel E`), disabling empty-ingroup handling (`No Orphan` mode) caused whole-proteome HGT recall to plummet **`9.2-fold` (`12.6%` $\to$ `1.4%`)**, erasing nearly nine out of ten bona fide lineage-specific and recent prokaryotic acquisitions!

#### 5.5.2 Exact Mathematical Remedy: The Native Empty-Ingroup Baseline (`OrphanAIPseudocount`)

In `HGTstart v1.0.0`, `blocks/nestedin13c_src/hgt.c` resolves Artifact V from first principles by mapping an empty vertical ingroup ($\mathcal{I} = \emptyset$, conditioned on a non-empty, finite `outgroup` $\mathcal{O} \neq \emptyset$) to its **exact null-alignment statistical boundary** in Karlin–Altschul theory:

$$\mathcal{I} = \emptyset \;\land\; |\mathcal{O}_{\text{finite}}| > 0 \implies \begin{cases} E_{\text{in}}^{(0)} = 1.0 & (\text{expected random background match ceiling}) \\ S_{\text{in}}^{(0)} = 0.0\text{ bits} & (\text{zero vertical alignment information}) \\ B_{\text{in}}^{(0)} \to \infty \implies \text{hBL}^{(0)} = +100.0,\; \text{CHBL}^{(0)} = 100.0\% \end{cases}$$

Substituting $(E_{\text{in}}^{(0)} = 1.0, S_{\text{in}}^{(0)} = 0.0)$ into the core 3-set metric equations yields continuous, monotonically well-ordered scores without arbitrary post-hoc constants:

$$\begin{aligned}
\text{AI}_{10}\big(q \mid \mathcal{I} = \emptyset\big) &= \log_{10}\!\left(1.0 + 10^{-200}\right) - \log_{10}\!\left(E_{\text{out}} + 10^{-200}\right) = -\log_{10}\!\left(E_{\text{out}} + 10^{-200}\right) \\
\text{hU}\big(q \mid \mathcal{I} = \emptyset\big) &= S_{\text{out}} - 0.0 = S_{\text{out}} \\
\text{CHE}\big(q \mid \mathcal{I} = \emptyset\big) &= \frac{100}{|\mathcal{O}|}\,\big|\{v \in \mathcal{O} : E_v < 1.0\}\big|, \qquad \text{CHS}\big(q \mid \mathcal{I} = \emptyset\big) = \frac{100}{|\mathcal{O}|}\,\big|\{v \in \mathcal{O} : S_v > 0.0\}\big|
\end{aligned}$$

Notice two crucial properties of this formulation:
1. **Threshold Continuity & Weak-Hit Protection:** An orphan candidate with only a marginal, dubious outgroup alignment (say $E_{\text{out}} = 10^{-4}$, $S_{\text{out}} = 42\text{ bits}$) receives $\text{AI}_{10} = 4.0$ and $\text{hU} = 42.0$, and is **still properly rejected** under `M3` (`-minAI 10` requires $E_{\text{out}} \le 10^{-10}$) or `M4` (`-minAI 45 -minHU 70`), preventing low-complexity sequence noise from leaking through!
2. **Orthogonal Synteny Guardrail & Full Auditability:** Every rescued orphan locus must still pass `Step 2` whole-scaffold purity, `>=10-N` gap breaking, bilateral `-flank-n` verified host-neighbor anchoring, and unrooted/rooted donor-clade nesting (`>= 2` donor components), while column 59 (`OrphanAIPseudocount = yes/no`) in `HGT_final_info.txt` transparently records every locus evaluated under the empty-ingroup baseline. Consequently, `HGTstart` recovers the full `9.2×` singleton/lineage-specific recall while maintaining **`0 / 80,269` BUSCO `CORE` false positives** and **`0 / 305` bacterial decoy leaks**.

---

### 5.6 Artifact VI — Primary Organellar and Secondary/Tertiary (`CRASH`) Endosymbiotic Gene Transfer (`EGT`) vs. Exogenous `HGT` Conflation

#### 5.6.1 Historical Cautionary Tales: Cyanobacterial Plastids, Diatom "Green-Algal Mosaicism," and `PhaeoExplorer` Brown Algae

Eukaryogenesis and the evolution of photosynthesis were driven by **symbiogenetic organellar integrations** accompanied by massive **Endosymbiotic Gene Transfer (`EGT`)** from the engulfed endosymbiont's degenerating chromosome into the host nucleus (Timmis et al., 2004; Ponce-Toledo et al., 2019; detailed biologically in Part I, Chapter 1):
1. **Mitochondrial `1° EGT` (`~1.8–2.0 Ga`):** Hundreds of ancestral $\alpha$-proteobacterial genes transferred into the nuclear genome of LECA;
2. **Primary Plastid `1° EGT` (`~1.5–1.6 Ga`):** Roughly `1,500–2,500` ancestral cyanobacterial gene families transferred into the nuclear ancestor of **Archaeplastida** (`Glaucophyta` + `Rhodophyta` + `Viridiplantae` [`Chlorophyta` + `Streptophyta`]);
3. **Secondary and Tertiary Plastid `2°/3° EGT` Across the `CRASH` Taxa (`Cryptophytes`, `Rhizaria` [chlorarachniophytes, *Paulinella*], `Alveolates` [dinoflagellates, apicomplexans], `Stramenopiles` [diatoms, brown algae/kelps, chrysophytes], and `Haptophytes`):** Eukaryotic phagotrophs engulfed photosynthetic red or green eukaryotic algae, reducing the engulfed alga to a four-membrane-bound complex plastid (occasionally retaining a vestigial eukaryotic algal nucleus—the **nucleomorph**—in cryptophytes and chlorarachniophytes) and transferring hundreds of **cyanobacterial-origin + red/green-algal nuclear genes** into the new `CRASH` host nucleus (Figure M4F)!
4. **Ongoing Intracellular Organelle-to-Nucleus DNA Leaks (`IGT`: `numts` and `nupts`):** Continuous non-homologous insertion of extant mitochondrial (`numt`) and plastid (`nupt`) genome fragments into plant, animal, and protist nuclear chromosomes.

Ignoring the boundary between organellar `EGT`/`IGT` and episodic free-living **exogenous `HGT`** has sparked major phylogenomic controversies:
- **Inflating Exogenous Bacterial HGT in Land Plants:** Any naive bacterial homology scan across land plants retrieves thousands of nuclear-encoded chloroplast metabolic, photosynthetic, and ribosomal proteins of primary cyanobacterial EGT origin (plus ancient mitochondrial $\alpha$-proteobacterial EGT proteins). Counting these `~2,500` organellar EGT loci as "episodic horizontal gene transfers from free-living bacteria" overstates exogenous bacterial HGT frequency by `>33%` and distorts functional enrichment toward thylakoid photosynthesis and plastid translation!
- **The Diatom & Haptophyte "Cryptic Green-Algal Endosymbiont" Debate (*Phaeodactylum*, *Thalassiosira*, *Emiliania*, *Ectocarpus*):** When Bowler et al. (*Nature*, 2008) and Moustafa et al. (*Science*, 2009) analyzed the diatom genomes *Phaeodactylum tricornutum* and *Thalassiosira pseudonana* (which carry red-algal-derived secondary plastids), automated gene-tree pipelines flagged `>1,700` diatom nuclear genes clustering with **green algae (`Viridiplantae`)** rather than red algae—prompting the famous hypothesis of an ancient cryptic green-algal endosymbiosis preceding red-algal plastid capture. Subsequent re-evaluations with expanded red-algal (`Rhodophyta`) taxon sampling and stricter `EGT` vs. `HGT` phylogenetic criteria (Deschamps & Moreira, 2012; Dorrell et al., *Science*, 2017; Ponce-Toledo et al., 2019) showed that early databases contained only a single tiny extremophilic red alga (*Cyanidioschyzon merolae*, `16.5 Mb`, which had lost `>40%` of ancestral Archaeplastida genes!): whenever *C. merolae* lacked an ancestral `1°` plastid EGT gene retained by both Viridiplantae and secondary red-algal plastid hosts (`Stramenopiles`, `Haptophytes`, `Cryptophytes`), naive pipelines misread shared `1°/2°` plastid EGT as either green-algal endosymbiosis or independent bacterial HGT!

#### 5.6.2 Formal Topological Disambiguation Rules and `HGTstart v1.0.0` Remedies

`HGTstart` directly disentangles organellar `EGT`/`IGT` from strict exogenous `HGT` through **taxonomic DAG patching and explicit topological clade rules**:

1. **Automated Supergroup Taxonomic Graph Patching (`patch_taxdump.py`):** Standard NCBI `nodes.dmp` scatters photosynthetic lineages across polyphyletic ranks (`Viridiplantae`, `Rhodophyta`, `Glaucocystophyceae`, `Stramenopiles`, `Alveolata`, `Haptophyta`, `Cryptophyceae`). At startup, `HGTstart` automatically validates and patches the local taxonomy DAG to unify `Archaeplastida` and photosynthetic `Chromalveolate`/`CRASH` supergroups while enriching red-algal, glaucophyte, and stramenopile representation across all three `hgtstartdb` tiers (`thin`/`middle`/`fat`).
2. **Formal Partition of `asReceptorEGT` vs. `asReceptorHGT` (and `nupt`/`numt` Filtering):**
   - **Recent `nupt`/`numt` (`IGT`) Exclusion:** Nuclear fragments sharing `>= 95–99%` nucleotide identity directly with the host's own extant plastome or chondriome (`Organelle` RefSeq records) without independent nuclear evolution are segregated from exogenous HGT discovery.
   - **Organellar `EGT` (`asReceptorEGT`):** In `Archaeplastida` campaigns, acquisitions rooted at the pan-Archaeplastida / basal Viridiplantae–Rhodophyta–Glaucophyta node (often co-clustering with secondary `CRASH` plastid carriers that inherited the same plastid gene via `2° EGT`) and deriving from `Cyanobacteriota` (plastid ancestor) or `Alphaproteobacteria` / `Pseudomonadota` mitochondrial ancestors are explicitly classified into the **`asReceptorEGT`** compartment (`2,496` pan-Archaeplastida loci across `123` clean genomes). Similarly, in `CRASH` / `PhaeoExplorer` stramenopile screens (`124` brown-algal and stramenopile genomes), secondary red/green-algal plastid heritage clades are isolated via `CRASH` supergroup masks, preventing secondary plastid EGT from inflating bacterial HGT calls (`1,068` strictly non-endosymbiotic HGTs retained across `91` carrier assemblies).
   - **Strict Exogenous `HGT` (`asReceptorHGT`):** Non-organellar transfers (e.g., from `Actinomycetota`, `Bacillota`, `Planctomycetota`, `Bacteroidota`, `Myxococcota`, `Fungi`, `Viruses`, `Archaea`, or derived post-endosymbiotic `Cyanobacteriota` subclades acquired specifically into derived streptophyte/land-plant nodes long after primary plastid origin) are classified cleanly as **`asReceptorHGT`** (`7,385` pan-Archaeplastida loci), enabling both inclusive total horizontal influx (`9,881` loci) and pure non-endosymbiotic `HGT` evolutionary analyses without conflation.

---

### 5.7 Artifact VII — Unconstrained Point-Age Node Illusions vs. Bounded `[T_crown, T_stem]` and Donor–Recipient Coexistence Chronology

#### 5.7.1 Chronological Fallacies: Why Single-Node Point Estimates Fabricate "HGT Bursts" and Paradoxical Pre-Donor Transfers

Once an HGT event is validated and polarized, macroevolutionary investigations ask *when* in Earth history the transfer occurred—for instance, whether horizontal gene acquisitions coincided with Neoproterozoic oxygenation, Cryogenian Snowball Earth glaciations, Ordovician–Silurian land-plant terrestrialization (`~450–500 Ma`), or Cretaceous angiosperm–insect co-radiation (`~100–140 Ma`). Unfortunately, traditional HGT dating studies frequently commit **two severe chronological errors** (Figure M4G):

1. **The Single-Point Crown-or-Stem Node Illusion:** Suppose a bacterial gene was transferred somewhere along the **stem branch** leading to the last common ancestor of Embryophyta (land plants), after Embryophyta diverged from Zygnematophyceae (`T_stem(R) ≈ 580–620 Ma`) and before extant bryophytes and tracheophytes diverged at the Embryophyta crown (`T_crown(R) ≈ 470–515 Ma`), or even more dramatically along a `500-Myr` stem branch leading to a sparsely sampled relict phylum like `Ginkgoales` (`T_stem ≈ 340 Ma`, `T_crown ≈ 5 Ma`!). Assigning the transfer a **single point age** equal to $T_{\text{crown}}(\mathcal{R})$ artificially piles continuous `300-Myr` stem acquisitions onto a single `0-Myr`-wide spike at the crown radiation—fabricating illusory "punctuated bursts of HGT at clade origins"! Conversely, assigning the point age $T_{\text{stem}}(\mathcal{R})$ shifts recent pre-crown transfers hundreds of millions of years too deep into geological history.
2. **Violation of the Donor-Clade Geological Coexistence Ceiling ("Pre-Donor Time Travel"):** Worse still, many phylostratigraphic studies map HGT events solely onto the **recipient species tree** without checking the evolutionary age of the **donor subclade**! Suppose a gene is present across a recipient clade with stem divergence $T_{\text{stem}}(\mathcal{R}) = 1,280\text{ Ma}$ and crown divergence $T_{\text{crown}}(\mathcal{R}) = 450\text{ Ma}$, and its gene tree nests deeply inside a derived terrestrial fungal or actinobacterial donor family whose own stem origin in calibrated timetree databases is $T_{\text{ceiling}}(\mathcal{D}) = 920\text{ Ma}$ (Figure M4G, left). Any point or interval estimate placing the transfer in $(920\text{ Ma}, 1,280\text{ Ma}]$ is **physically and evolutionarily impossible**: the donor lineage did not yet exist! Furthermore, if an uncalibrated or rate-distorted molecular clock estimates a gene-tree recipient crown age *older* than the donor clade's existence ceiling ($T_{\text{crown}}(\mathcal{R}) > T_{\text{ceiling}}(\mathcal{D})$), either rate heterogeneity (`heterotachy`), taxonomic misrooting, or an extinct/unsampled ghost sister lineage has distorted the clock.

#### 5.7.2 Exact Mathematical Algebra of Bounded Coexistence Dating in `HGTstart v1.0.0` (`timeHGT` + `--infer-geological-bounds`)

`HGTstart` (`blocks/timeHGT`) replaces unconstrained point-age guesswork with **rigorously bounded evolutionary transfer intervals** combining fossil-calibrated penalized-likelihood gene-tree chronograms (`treePL`; Smith & O'Meara, 2012) and taxonomic donor–recipient coexistence intersection algebra:

1. **Penalized-Likelihood Gene-Tree Dating (`treePL` on Compatible `TimeLine.txt` Crown Calibrations):**
   For every directionally resolved event (`Role` $\in \{\text{asReceptor}, \text{asDonor}\}$ with a valid native `RootedTree` and retained MSA of $L_{\text{sites}}$ columns), `timeHGT` maps curated divergence calibrations from `<db>/routinedatabase/TimeLine.txt` strictly onto **monophyletic, topology-compatible crown nodes** on the gene tree (never averaging parent/child nodes) and minimizes the `treePL` penalized-likelihood objective over branch rates $\mathbf{r} = (r_e)_{e \in E}$ and node ages $\mathbf{t} = (t_v)_{v \in I}$:
   $$\mathcal{J}(\mathbf{r}, \mathbf{t}; \rho_{\text{smooth}}) = -\sum_{e \in E} \Big[\, b_e \ln(r_e\,\Delta t_e) - r_e\,\Delta t_e \,\Big] + \rho_{\text{smooth}} \sum_{e \in E \setminus E_{\text{root}}} \big(r_e - r_{\operatorname{parent}(e)}\big)^2$$
   subject to $t_{\min}(v) \le t_v \le t_{\max}(v)$ for all calibrated nodes $v \in \mathcal{V}_{\text{cal}}$, where $b_e = \ell_e \cdot L_{\text{sites}}$ is expected substitutions on branch $e$, $\Delta t_e = t_{\operatorname{parent}(e)} - t_{\operatorname{child}(e)} > 0$, and $\rho_{\text{smooth}}$ is the rate-smoothing penalty (`-smooth 100.0` default). Let $\hat{t}_{\text{child}}$ and $\hat{t}_{\text{parent}}$ denote the resulting dated ages of the recipient clade's crown node and its immediate stem-parent attachment node on the gene tree.

2. **Donor–Recipient Geological Coexistence Intersection Algebra (`--infer-geological-bounds`):**
   Independently of `treePL`, `timeHGT` resolves the taxonomic existence intervals of the inferred donor node $\mathcal{D}$ (`DNtime` $= [T_{\text{crown}}(\mathcal{D}), T_{\text{stem}}(\mathcal{D})]$) and recipient node $\mathcal{R}$ (`RNtime` $= [T_{\text{crown}}(\mathcal{R}), T_{\text{stem}}(\mathcal{R})]$) from `TimeLine.txt` (and optional TimeTree JSON caches), defining the **maximum geological coexistence ceiling**:
   $$T_{\text{ceiling}}(\mathcal{D}, \mathcal{R}) = \min\!\Big(\, T_{\text{upper}}(\mathcal{D}),\; T_{\text{stem}}(\mathcal{R}) \,\Big)$$
   where $T_{\text{upper}}(\mathcal{D})$ is the stem-origin ceiling of the specific nested donor subclade.
   - **When `treePL` converges with compatible calibrations (`TreePLStatus = dated_conditional`):** `timeHGT` verifies temporal consistency ($\hat{t}_{\text{child}} \le T_{\text{ceiling}}$; flagging clock rate distortion if violated) and truncates the upper stem bound at the coexistence ceiling:
     $$\big[T_{\text{lower}},\, T_{\text{upper}}\big] = \Big[\,\hat{t}_{\text{child}},\; \min\!\big(\hat{t}_{\text{parent}},\, T_{\text{ceiling}}(\mathcal{D}, \mathcal{R})\big)\,\Big]$$
     explicitly labeling `IntervalMeaning = recipient_stem_conditional_not_confidence_interval` so users never confuse a physical evolutionary branch span with a Gaussian standard error.
   - **When `treePL` lacks internal calibrations on small/orphan trees (`--infer-geological-bounds`):** `timeHGT` analytically intersects the recipient stem window with donor subclade coexistence bounds to populate `InferredTimeHGT` (`[T_lower, T_upper]`), `InferredMidpointMya` ($\frac{1}{2}[T_{\text{lower}} + T_{\text{upper}}]$), and explicit `TimeInferenceBasis` audit provenance (columns 60–63 of `HGT_final_info.txt`).

Across `296` independently fossil-calibrated plant transfer loci spanning `9` land-plant and algal evolutionary tiers, `timeHGT` achieved a **node-median Spearman rank correlation of $\rho = 0.958$** (`locus-level` $\rho = 0.910$; cross-domain `5,846`-event benchmark $\rho = 0.89$), while bounded geological coexistence intervals covered **`98.6%` of pan-Archaeplastida events** and **`89.7%`–`90.1%` across all eukaryotic and archaeal kingdoms** without a single pre-donor chronological paradox.

---

## Chapter 6: Comprehensive Architectural & Capability Matrix Across 12 HGT Software Tools

Selecting an appropriate horizontal gene transfer inference framework—or designing an orthogonal multi-tool validation strategy for peer review—requires evaluating candidate software not merely on whether it outputs a list of "putative HGT IDs," but across the **twenty-four engineering, statistical, taxonomic, physical-context, and chronological capabilities** required to defeat the seven deadly artifacts cataloged in Chapter 5. This chapter synthesizes a complete **24-criterion × 12-tool architectural comparison matrix** spanning all four methodological generations (`Section 6.1`), derives exact asymptotic runtime, memory, and disk I/O scaling laws for single-proteome ($M = 1$) and 100-genome pangenome ($M = 100$) campaigns (`Section 6.2`), and provides an operational decision flowchart and orthogonal cross-validation protocol (`Section 6.3`).

---

### 6.1 Full 24-Criterion × 12-Tool Technical Capability Matrix

We evaluate **`HGTstart v1.0.0`** alongside eleven widely cited open-source HGT software packages spanning parametric/hybrid machine learning (**`ShadowCaster`** [Sánchez-Soto et al., 2020]), pairwise taxonomic alignment surrogates (**`Alienness`** [Rancurel et al., 2017], **`DarkHorse`** [Podell & Gaasterland, 2007], **`HGTector2`** [Zhu et al., 2014]), gene-tree topological scanners and community pipelines (**`AvP`** [Koutsovoulos et al., 2022], **`HGTphyloDetect`** [Yuan et al., 2023], **`MetaCHIP`** [Song et al., 2019]), and formal parsimony or probabilistic Duplication-Transfer-Loss (`DTL`) reconcilers (**`Notung`** [Stolzer et al., 2012], **`RANGER-DTL 2.0`** [Bansal et al., 2018], **`ALE`** [Szöllősi et al., 2013], **`GeneRax`** [Morel et al., 2020]).

#### Table 6.1. Complete 24-Criterion × 12-Tool Architectural & Algorithmic Capability Matrix

| # | Evaluation Criterion | `HGTstart v1.0.0` | `HGTector2` | `AvP` | `Alienness` | `DarkHorse` | `RANGER-DTL 2.0` | `ALE` | `GeneRax` | `Notung` | `HGTphyloDetect` | `MetaCHIP` | `ShadowCaster` |
|---:|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **1** | **Methodological Generation** | **Gen 4** (Integrated) | Gen 2 (KDE) | Gen 2+3 (Hybrid) | Gen 2 (Web AI) | Gen 2 (LPI) | Gen 3 (Pars. DTL) | Gen 3 (Prob. DTL) | Gen 3 (ML+DTL) | Gen 3 (Pars. DTL) | Gen 2+3 (Hybrid) | Gen 2+3 (MAGs) | Gen 1+2 (SVM) |
| **2** | **End-to-End Raw FASTA-to-HGT** | **Yes** (`Step 0–2`) | Partial (needs search) | Partial (needs AI+OF) | Yes (Web BLAST) | Partial (needs BLAST) | No (trees only) | No (MCMC trees) | No (MSA + $S$ tree) | No (trees only) | Yes (FASTA in) | Yes (MAG bins) | Yes (Prok FASTA) |
| **3** | **Eukaryote + Prokaryote Scope** | **Universal (All Domains)** | Universal | Eukaryotes focus | Eukaryotes focus | Universal | Universal (closed $S$) | Universal (closed $S$) | Universal (closed $S$) | Universal (closed $S$) | Universal | Prokaryotic MAGs | Prokaryotes only |
| **4** | **Open-World Discovery (No $S$)** | **Yes (124-bucket DB)** | Yes | Yes | Yes | Yes | **No** (needs full $S$) | **No** (needs full $S$) | **No** (needs full $S$) | **No** (needs full $S$) | Yes | Closed MAG set | Yes |
| **5** | **Dual `NCBI` + `GTDB R232` Tax** | **Yes (native + patch)** | NCBI / GTDB | NCBI only | NCBI only | NCBI only | User labels only | User labels only | User labels only | User labels only | NCBI only | GTDB / NCBI | NCBI only |
| **6** | **Tiered Curated DB (`thin/mid/fat`)** | **Yes (`hgtstartdb`)** | Custom `diamond` DB | User `NR`/custom | Fixed web DB | User `NR` DB | None | None | None | None | User `NR` DB | None (all-vs-all) | Local Prok DB |
| **7** | **Round-Robin Taxon Balancing** | **Yes (`-tt/-py/-cs/-sf`)** | Per-taxid cap | Basic hit cap | None | Hit window | Manual | Manual | Manual | Manual | Top-hit cap | Bin-based | None |
| **8** | **Step-0 Unmasked `CORE` Control** | **Yes (`COREids.txt`)** | No | No | No | No | No | No | No | No | No | Single-copy tree | No |
| **9** | **Multi-Index (`AI`+`hU`+`hBL`+`CHS`)** | **Yes (tree-coupled)** | `w_close/distal` KDE | `AI` / `AHS` prefilter | `AI` only | `LPI` only | None | None | None | None | `AI` + tree scan | Bitscore + tree | $k$-mer SVM + hit |
| **10** | **Native Orphan `E_in=1` Rescue** | **Yes (exact baseline)** | Partial (`w_close=0`) | Often `HGT-NT` / NA | Heuristic floor | Skewed `LPI` | N/A | N/A | N/A | N/A | Drops `NA` | N/A | N/A |
| **11** | **Explicit ML Gene-Tree Inference** | **Yes (`FastTree`/`IQ-TREE`)** | Optional / external | Yes (`FastTree`/`IQ`) | **No** | **No** | External input | External MCMC | Internal `PLL` SPR | External input | Yes (`FastTree`/`IQ`) | Yes (`FastTree`) | **No** |
| **12** | **Polarized `Receptor` vs `Donor`** | **Yes (`asReceptor/Donor`)** | **No** (symmetric) | Partial (midpoint) | **No** (symmetric) | **No** (symmetric) | Yes (cost-prior) | Yes (rate-prior) | Yes (rate-prior) | Yes (cost-prior) | Partial (midpoint) | Yes (within bins) | **No** |
| **13** | **MAD + `s4b` Outgroup-Assist Root** | **Yes (`0.05` band + OA)** | N/A | **No** (midpoint) | N/A | N/A | `optRoot` DTL cost | Amalgamated root | DTL likelihood root | DTL parsimony root | **No** (midpoint) | Midpoint / outgroup | N/A |
| **14** | **EGT vs HGT (`CRASH`/Organelle)** | **Yes (`asReceptorEGT`)** | No | Manual config | No | No | No | No | No | No | No | N/A | N/A |
| **15** | **Whole-Scaffold Cobiont Veto** | **Yes ($\ge 50\%$ foreign)** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | Partial (bin QC) | **No** |
| **16** | **Bilateral `-flank-n` Host Synteny** | **Yes (2-stage `-txr`)** | **No** | Optional post-check | **No** | **No** | **No** | **No** | **No** | **No** | **No** | Basic flank check | **No** |
| **17** | **`>=10-N` Chimera Gap Breaking** | **Yes (`contig_flanks`)** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | **No** | **No** |
| **18** | **HOG/BMG WGD Event Dedup** | **Yes (`OMAmer`+`BMG`)** | **No** (per-gene) | Basic `OrthoFinder` | **No** (per-gene) | **No** (per-gene) | DTL dup nodes | DTL dup rates | DTL dup rates | DTL dup/cond. | **No** (per-gene) | Flanking block | **No** |
| **19** | **Formal `IQ-TREE RELL AU` Test** | **Yes (`--au-test` $H_0$)** | **No** | **No** | **No** | **No** | **No** | Posterior freq. | **No** | **No** | **No** | **No** | **No** |
| **20** | **Fossil-Calibrated Dating (`treePL`)** | **Yes (`timeHGT`)** | **No** | **No** | **No** | **No** | **No** | Needs dated $S$ | **No** (undated) | **No** | **No** | **No** | **No** |
| **21** | **Bounded Donor–Host Coexistence** | **Yes (`[T_min, T_max]`)** | **No** | **No** | **No** | **No** | **No** | Time-sliced $S$ only | **No** | **No** | **No** | **No** | **No** |
| **22** | **Joint Multi-Genome Pangenomics** | **Yes (`multigenomes`)** | Per-proteome batch | Single-clade focus | Single proteome | Single proteome | Per-family batch | Per-family batch | MPI per-family | GUI / batch CLI | Single proteome | Multi-MAG cohort | Single genome |
| **23** | **SLURM/HPC Case Sharding & NVMe** | **Yes (`--case` / resume)** | Manual | Nextflow/Snakemake | Web queue | Manual | Manual | Manual | MPI (`mpirun`) | Manual | Manual | Multithreaded | Multithreaded |
| **24** | **Built-In Codon, Intron & HTML UI** | **Yes (`HGT_report.html`)** | Scatter plots | Classification TSV | Web HTML table | Text TSV | Recon text files | `.uml_rec` text | Newick/XML | Java GUI | Summary TSV | Plots + TSV | FASTA + TSV |

#### 6.1.1 Critical Engineering Profiles of the Eleven External Tools Relative to `HGTstart v1.0.0`

- **`HGTector2` (Zhu et al., 2014):** The strongest standalone Generation 2 software due to its self-normalized three-compartment bitscore weight formulation and automated KDE bandwidth thresholding. However, because it relies on pairwise alignment sums rather than rooted tree topology or GFF3 synteny, `HGTector2` cannot resolve donor-vs-receptor polarity (misclassifying outgoing plant/animal donations as incoming HGT), passes 100% of unintegrated cobiont contigs and `100-N` scaffolding chimeras unless pre-filtered externally, and counts post-transfer WGD duplicates as separate gene-level hits without orthology-event consolidation.
- **`AvP` (`Alienness vs Predictor`; Koutsovoulos et al., 2022):** Bridges Generation 2 (`AI` / `AHS` prefiltering) and Generation 3 (automated `FastTree`/`IQ-TREE` local neighborhood classification) with optional GFF3 neighbor inspection. Its primary vulnerabilities are **midpoint rooting** (which inverts polarity under recipient branch acceleration), lack of `>=10-N` gap-break chimera protection or whole-scaffold $\ge 50\%$ cobiont vetoes, drop-out or `HGT-NT` ambiguity on empty-ingroup orphans, absence of organellar `EGT` vs. `HGT` separation, and lack of molecular-clock dating or `AU` hypothesis testing.
- **`Alienness` (Rancurel et al., 2017) and `DarkHorse` (Podell & Gaasterland, 2007):** Rapid Generation 2 first-pass taxonomic screens (`AI` web portal and `LPI` bitscore-window ranker, respectively). Useful solely as permissive candidate enrichers; never sufficient as primary evidence because neither builds alignments/trees, tests synteny, resolves polarity, or filters cobionts.
- **`RANGER-DTL 2.0` (Bansal et al., 2018) and `Notung` (Stolzer et al., 2012):** Fast polynomial-time parsimony DTL reconcilers ($O(|V_G|\cdot|V_S|)$ in `RANGER-DTL`) with multi-optimal reconciliation sampling and `optRoot` unrooted gene-tree rooting. Ideal for tracing gene-family evolution **inside a closed, fully sequenced prokaryotic or fungal clade with a known species tree $S$**, but mathematically unusable for open-world cross-kingdom HGT screening where donors arise unpredictably from `124` cellular and viral taxonomic buckets, sensitive to $(\delta, \tau, \lambda)$ cost priors, vulnerable to undated time-inconsistent transfer cycles, and blind to cobiont contamination.
- **`ALE` (Szöllősi et al., 2013) and `GeneRax` (Morel et al., 2020):** Gold-standard probabilistic DTL engines for focal gene-family co-evolution (`ALE` marginalizing over Bayesian MCMC CCPs; `GeneRax` jointly optimizing sequence likelihood + undated DTL via MPI `PLL`). Like parsimony DTL, both strictly require a complete closed species tree $S$ containing every leaf taxon, provide zero physical GFF3 flanking/cobiont decontamination, and incur prohibitive computational cost across open-world multi-kingdom pangenomes (`ALE` requiring converged MCMC chains per family).
- **`HGTphyloDetect` (Yuan et al., 2023), `MetaCHIP` (Song et al., 2019), and `ShadowCaster` (Sánchez-Soto et al., 2020):** Domain-specialized pipelines. `HGTphyloDetect` automates BLAST + midpoint tree scanning for single queries without synteny decontamination, `s4b` outgroup polarity, WGD deduplication, or dating; `MetaCHIP` excels specifically at detecting intra-community HGT **among co-occurring prokaryotic MAGs within a single metagenome** (missing transfers from external unsampled phyla and inapplicable to eukaryotes); `ShadowCaster` targets prokaryotic genomic islands via $k$-mer/codon SVMs plus taxonomic shadows and suffers high false-positive rates on eukaryotic isochores and ancient ameliorated transfers.

---

### 6.2 Asymptotic Runtime, Memory, and I/O Scaling Analysis ($O(\cdot)$ per Proteome and per 100-Genome Pangenome)

When scaling HGT discovery from a single bacterial genome ($4,000$ proteins) to a single complex eukaryotic proteome ($|Q| = 35,000$ proteins) or a **100-genome eukaryotic pangenome** ($M = 100$, $\sum_{m=1}^M |Q_m| \approx 3.5 \times 10^6$ proteins against a `thin` reference database of $|DB| = 6.96 \times 10^7$ proteins across $B = 124$ taxonomic buckets), algorithmic scaling determines whether a campaign finishes overnight on a standard cluster or stalls after six months of exhausted scratch IOPS and out-of-memory (`OOM`) crashes.

#### 6.2.1 Exact Asymptotic Complexity Decomposition Across Methodological Paradigms

Let $|Q|$ denote proteins per proteome, $M$ the number of analyzed genomes, $\bar{L} \approx 380\text{ aa}$ mean protein length, $|DB|$ reference database size, $K_{\text{cand}} \ll |Q|$ the number of candidate families surviving homology pre-screening, $N_T$ the capped homolog count per gene tree (`-tt`, typically $150\text{–}250$ tips), and $L_A$ the trimmed alignment column width:

1. **Generation 1 (Intrinsic $k$-mer / HMM Genome Scan):**
   $$T_{\text{Gen1}}(M) = O\!\left(M \cdot L_{\text{nt}}\right), \qquad \text{RAM}_{\text{Gen1}} = O\!\left(4^k + L_{\text{chr}}\right)$$
   Completes in `< 1` minute per genome (`< 2` CPU-hours for 100 genomes), but produces unusable scientific output on ancient transfers and eukaryotes (`>40–70%` FP, `~0%` recall beyond `100 Myr`).

2. **Generation 2 (Independent Per-Genome Pairwise Alignment + KDE):**
   $$T_{\text{Gen2}}(M) = O\!\left(\frac{M \cdot |Q| \cdot \bar{L} \cdot |DB|}{S_{\text{idx}}} + M \cdot |Q| \log |Q|\right), \qquad \text{RAM}_{\text{Gen2}} = O\!\left(\text{Index}(|DB|)\right)$$
   where $S_{\text{idx}}$ is the spaced-seed / $k$-mer prefilter speedup of `DIAMOND`/`MMseqs2`. Scales linearly in $M$, requiring `~16–64 GB` RAM depending on reference index streaming, **but performs $M\times$ redundant searches across shared orthologs** and omits all tree inference, polarity, and synteny gating.

3. **Generation 3 (Closed-World Probabilistic/Joint DTL Across $F$ Families, e.g., `ALE` / `GeneRax`):**
   - *Bayesian MCMC + Dated `ALE` (`H` time slices on species tree $S$ with $|V_S|$ nodes):*
     $$T_{\text{ALE}}(F) = O\!\left(F \cdot N_{\text{MCMC}} \cdot N_T \cdot L_A \cdot |\Sigma|^2 \;+\; F \cdot |V_{\text{CCP}}| \cdot |V_S|^2 \cdot H\right), \qquad \text{RAM}_{\text{ALE}} = O\!\left(|V_{\text{CCP}}| \cdot |V_S| \cdot H\right)$$
   - *Undated `GeneRax` (`R` SPR optimization rounds):*
     $$T_{\text{GeneRax}}(F) = O\!\left(F \cdot R \cdot N_T^2 \cdot \big(L_A |\Sigma|^2 + |V_S|\big)\right)$$
   Attempting to include even $1,000$ representative donor + recipient species across the Tree of Life ($|V_S| = 1,999$, $H = 500$) across $F = 25,000$ eukaryotic gene families yields $|V_S|^2 \cdot H \approx 2 \times 10^9$ DP transitions *per family* on top of $10^6$-generation MCMC sampling—exceeding **$10^6$ CPU-hours** and `>128 GB` RAM per large family!

4. **Generation 4 (`HGTstart v1.0.0` Sublinear Cross-Species HOG/BMG Pooling + Native C Inference):**
   Rather than running $M$ proteomes independently (`O(M · |Q|)` trees!), `HGTstart -mode multigenomes` maps all $M \cdot |Q|$ proteins in `Step 0` onto `OMAmer` Hierarchical Orthologous Groups ($O(M \cdot |Q| \cdot \bar{L})$ exact $k$-mer family lookup in minutes!) and partitions shared orthologous units via `REvolutionH-tl` BMG (`Step 1`). Because orthologous gene families saturate sublinearly across a clade (Heaps'-law pangenome growth $F_{\text{orth}}(M) = F_0 \cdot M^\beta$ with $\beta \in [0.18, 0.35]$, yielding a **pangenome compression factor $\gamma(M) = \frac{F_{\text{orth}}(M)}{M \cdot |Q|} \approx 0.11\text{–}0.24$ for $M = 100\text{–}125$ genomes**—a **`4× to 9×` reduction in homology searches, MSAs, and ML trees**!), combined with lossless `--prefilter-min-hu` tree pruning (retaining fraction $\eta \ll 1$ of informative pools) and taxonomic cap $N_T = O(B)$ independent of $|DB|$:

   $$T_{\text{HGTstart}}(M) = \underbrace{O\!\left(M |Q| \bar{L}\right)}_{\text{Step 0 HOG + BUSCO}} + \underbrace{O\!\left(F_{\text{orth}}(M) \cdot C_{\text{pool}}(|DB_{\text{tier}}|)\right)}_{\text{Step 1 Shared 2-Round Pool}} + \underbrace{O\!\left(\eta F_{\text{orth}}(M) \cdot \big[N_T \log N_T \cdot L_A\big]\right)}_{\text{Step 1 Capped MSA + FastTree}} + \underbrace{O\!\left(\eta F_{\text{orth}}(M) \cdot N_T^2 + M \cdot N_{\text{flank}}\right)}_{\text{Step 2 nestedin13c (MAD+OA) + 2-Stage Flanks}}$$

   Notice three engineering breakthroughs in this complexity equation:
   - **Capped Tree Size $N_T$ Decouples Phylogenetics from Database Growth:** Regardless of whether `RefSeq + GTDB R232` grows to $10^8$ or $10^9$ sequences, round-robin sampling (`-tt 250 -py 100 -cs 50 -sf 10`) bounds every gene tree to $N_T \le 250 + N_{\text{query\_rep}}$ leaves! Thus `FAMSA`/`MAFFT` alignment, `FastTree` ($O(N_T^{1.5} L_A)$), and `nestedin13c` exact C MAD+`s4b` OA rooting ($O(N_T^2)$, executing in `< 5 milliseconds` per tree in native C!) run in **constant bounded time and `< 200 MB` RAM per worker**!
   - **Two-Stage Outward Flanking Search Evaluates Only Immediate Neighbors of Candidates:** Instead of searching all $3.5 \times 10^6$ pangenome proteins against `NR` to verify synteny, `Step 2` extracts *only* the $2 \cdot n_{\text{flank}}$ immediate physical neighbors around surviving HGT islands ($N_{\text{flank}} \ll 0.02 \cdot |Q|$), resolving `>80%` instantly against compact **Swiss-Prot** before querying unresolved flanks against `thin` (`MMseqs2 -s 5.7`).
   - **Lock-Free Embarrassingly Parallel `--case N` Sharding & Local NVMe Scratch (`--node-scratch`):** Because `Step 1` shards strictly along disjoint `HOG`/family boundaries (`--case 500` or `--case 10000`, verified at `10,000 / 10,000` completion across `495` bacterial genomes), inter-worker communication during `Step 1` is **strictly zero**, scaling linearly across `100–4,000` SLURM cores while staging ephemeral pool files on node-local NVMe SSDs (`SLURM_TMPDIR`) to protect shared Lustre/GPFS metadata servers.

#### Table 6.2. Empirical Runtime, Peak RAM, and Disk Footprint Across 1-Proteome and 100-Genome Campaigns

| Software Framework | 1 Eukaryotic Proteome (`~30,000` aa, 16 CPU cores) | 100-Genome Eukaryotic Pangenome (`~3.2M` aa, 500 SLURM cores) | Peak RAM per Worker | Temporary Scratch Disk (`100` Genomes) | Primary Bottleneck at Pangenome Scale |
|---|---|---|---|---|---|
| **`HGTstart v1.0.0` (`thin` DB, `FastTree`)** | **`1.2 – 3.5 hours`** (`--step all`, `-th 2 -pj 8`) | **`8 – 22 hours` wall-clock** (`~4×–8×` HOG compression, `--case 500`) | **`8 – 18 GB`** (`thin`); `24–48 GB` (`fat`) | **`40 – 120 GB`** (`-sss` / `--node-scratch`) | Round-2 `MMseqs2`/`DIAMOND` & optional `--au-test` |
| **`HGTstart v1.0.0` (`middle` + `--au-test` + `-timeHGT`)** | **`3.0 – 7.5 hours`** | **`18 – 38 hours` wall-clock** | **`16 – 32 GB`** | **`90 – 220 GB`** | `IQ-TREE` `10,000`-rep RELL on retained candidates |
| **`HGTector2` (`DIAMOND` vs `NR`)** | `1.5 – 4.0 hours` | `15 – 40 hours` (`100×` independent runs; no shared HOGs) | `16 – 64 GB` | `150 – 400 GB` (raw `.daa`/TSV) | Redundant `100×` whole-proteome `NR` alignments |
| **`AvP` (`Alienness` + `OrthoFinder` + `IQ-TREE`)** | `6.0 – 18.0 hours` | `4 – 12 days` (quadratic `OrthoFinder` all-vs-all across `3.2M` aa) | `32 – 128 GB` | `300 – 900 GB` | All-vs-all `OrthoFinder` graph + unsharded `IQ-TREE` |
| **`RANGER-DTL 2.0` *(post-MSA/tree only)*** | `0.3 – 1.5 hours` *(excludes search/MSA/ML tree!)* | *Inapplicable to open-world 124-bucket DB* (`>10` days closed-clade) | `4 – 24 GB` | `20 – 80 GB` | Requires pre-built trees & closed species tree $S$ |
| **`GeneRax` *(MPI closed-clade only)*** | `8 – 30 hours` *(closed clade only)* | `7 – 25+ days` *(closed species tree $S \le 200$ taxa only)* | `32 – 128+ GB` | `150 – 500 GB` | Joint `PLL` + DTL SPR across multi-copy families |
| **`ALE` *(Bayesian MCMC + Dated DTL)*** | `40 – 200+ hours` *(closed clade)* | **Intractable** (`> 6 months` / `>10^6` CPU-h for MCMC convergence) | `32 – 256 GB` (`O(|V_CCP|·|V_S|·H)`) | `0.5 – 2.5 TB` (MCMC tree traces) | Per-family MCMC chain convergence + $O(|V_S|^2 H)$ DP |

---

### 6.3 Method Selection Decision Flowchart and Orthogonal Cross-Validation Protocol

Even though `HGTstart v1.0.0` provides the only unified end-to-end solution spanning decontamination, polarity, orthology deduplication, formal `AU` topology testing, and bounded geological chronology, high-impact comparative genomics studies occasionally benefit from **orthogonal cross-validation** on targeted biological sub-questions (for example, reconstructing fine-grained internal gene-conversion and duplication–transfer–loss histories inside a closed 40-genome bacterial genus after `HGTstart` discovers the family, or mapping `att` tRNA attachment boundaries of recent clinical integrative conjugative elements). Figure 6.1 formalizes the practitioner's method-selection workflow across biological study designs.

```mermaid
flowchart TD
    Start["Start: Define Biological Scope & Input Data"] --> Q1{"Open-World Cross-Kingdom / Tree-of-Life HGT Discovery?"}
    Q1 -->|"Yes (Eukaryotes, Plants, Animals, Fungi, Protists, or Broad Prokaryotes)"| Q2{"Genome Assembly + GFF3 Coordinates Available?"}
    Q2 -->|"Yes (Recommended Standard)"| H1["Primary Engine: HGTstart v1.0.0 (singlegenome / multigenomes)"]
    H1 --> H2["Configure Stringency & Polarity: M3 Default (or M1 for Ancient Fungi/Deep Euk) + -flank-n 1..2 + --direction-outgroup-assist"]
    H2 --> H3["High-Stakes Claims & Chronology: Enable --au-test (IQ-TREE RELL H0) + -timeHGT --infer-geological-bounds"]
    Q2 -->|"No (Transcriptome / Protein-Only FASTA)"| H4["Run HGTstart v1.0.0 (-mode singleseq / multiseqs or Proteome-Only Mode)"]
    H4 --> H5["Mandatory Guardrail: Use Stricter Preset (M3/M4) + --direction-outgroup-assist + --au-test & Flag Unanchored Contigs"]
    Q1 -->|"No (Strictly Closed Intra-Clade / Single Metagenome Study)"| Q3{"Specific Closed-System Objective?"}
    Q3 -->|"Intra-Community Transfer Between Co-Assembled Prokaryotic MAGs"| M1["Run HGTstart multigenomes (GTDB R232) + Cross-Check Community Edges with MetaCHIP"]
    Q3 -->|"Branch-by-Branch Co-Evolution Inside One Known Closed Clade (<100 Species)"| M2["Discover & Decontaminate Loci in HGTstart v1.0.0 -> Reconcile Focal Clean Family with GeneRax or ALE"]
    Q3 -->|"Recent Clinical Bacterial Mobile Island Att-Site / Integrase Boundaries (<50 Myr)"| M3["Validate Donor & Polarity in HGTstart v1.0.0 -> Map Integrase/tRNA Borders with IslandPath-DIMOB"]
```

#### 6.3.1 Three Gold-Standard Cross-Validation Protocols for High-Impact Peer Review

> [!TIP]
> **Reviewer Defense Playbook: Pairing `HGTstart v1.0.0` with Targeted Orthogonal Confirmation.** When submitting flagship HGT discoveries (such as novel cross-kingdom metabolic acquisitions, insect detoxification transfers, or ancient plant terrestrialization pulses) to top-tier journals (*Nature*, *Science*, *Cell*, *Nature Methods*, *iMeta*, *PNAS*), apply the following three-tier verification hierarchy:

1. **Tier 1 — Mandatory Genome-Wide `HGTstart v1.0.0` Core Evidence Loop (100% of Candidates):**
   - Report the live unmasked Step-0 BUSCO `CORE` false-positive rate (`COREids.txt` $\cap$ `HGTids.txt` $= \emptyset$, e.g., `0 / 43,420` across `123` plants) directly in your *Methods* section as an internal empirical negative control.
   - Require bilateral physical flanking verification (`-flank-n 1` or `2` at appropriate `-txr`, with `>=10-N` gap breaking active) and inspect `HGT_context_filter.tsv` to document exact cobiont and chimera rejection counts.
   - Require explicit directional resolution (`Role == asReceptor`, partitioned into `asReceptorHGT` vs. `asReceptorEGT` where endosymbiosis applies) under `--root-method mad --root-window 0.05 --direction-outgroup-assist`, segregating outgoing donations (`Role == asDonor`) and ambiguous roots (`Role == unresolved`).
2. **Tier 2 — Statistical & Chronological Hardening on Flagship Functional Families (`--au-test` + `-timeHGT` + `fat` Tier):**
   - Re-verify top biological focal families against the **`fat` (`90%` genus-level)** reference database tier using **`-tbt iqtree`** (`IQ-TREE2` full model selection + ultrafast bootstrap / SH-aLRT) plus **`--au-test`** (`10,000` RELL replicates confirming $p_{\text{AU}} < 0.05$ against constrained vertical monophyly $H_0$).
   - Report bounded evolutionary transfer intervals `[YoungerBound, OlderBound] Mya` from `-timeHGT --infer-geological-bounds` (never bare single-node point estimates!), verifying donor–recipient geological coexistence (`TimeConstraintStatus`).
3. **Tier 3 — Wet-Lab & Multi-Omics Domestication Closure (`compare`, `codonUsage`, `intron`, Long-Read Junctions):**
   - Confirm eukaryotic chromosomal domestication across `HGTstart`'s built-in `compare`, `codonUsage`, and `intron` modules: acquisition of canonical `GT–AG` spliceosomal introns shared across recipient orthologs, amelioration of `GC3s`/`CAI` toward `CORE` distributions with increasing `InferredMidpointMya`, active poly(A)+ mRNA transcription and purifying selection (`Ka/Ks < 0.3`), and—for contested single-species recent integrations—continuous single-molecule `PacBio HiFi`/`ONT` read spanning or PCR amplification across both host-to-HGT chromosomal junctions.

With the conceptual biology of Part I and the methodological history, mathematical failure theorems, seven-artifact diagnostic atlas, and 12-tool architectural matrix of Part II established, **Part III (Chapters 7–10)** now opens the hood of `HGTstart v1.0.0` to document every database data structure, dual-taxonomy algorithm, C/Python pseudocode routine, and mathematical equation powering its five-stage engine.

---

# Part III: The HGTstart Reference Database Architecture and Algorithmic Engine

Parts I and II established the evolutionary mechanisms of horizontal gene transfer across cellular and viral domains and demonstrated why classical composition-based surrogates (Generation 1), uncalibrated pairwise bitscore ratios (Generation 2), and species-tree-dependent duplication-transfer-loss (`DTL`) reconcilers (Generation 3) each fail under realistic genomic conditions—most notably cobiont contig co-assembly, `100-N` scaffolding chimeras, database self-clade leakage, lineage-specific empty-ingroup orphans, reverse-transfer polarity inversions, endosymbiotic (`EGT`) conflation, and unconstrained molecular-clock distortions.

Part III presents the complete mathematical, data-structural, and software-engineering specification of **`HGTstart v1.0.0`**—a Generation 4 phylogeny-coupled, synteny-gated, outgroup-polarized, and bounded-clock discovery engine engineered to operate seamlessly from a single protein query on a laptop to thousand-proteome comparative campaigns across the Tree of Life. Every data schema, asymptotic complexity bound, threshold inequality, and algorithmic procedure documented across Chapters 7–10 corresponds directly to the production Python 3 and POSIX C11 implementation distributed in `HGTstart v1.0.0`.

![Figure M5. Complete technical architecture of the HGTstart v1.0.0 reference database ecosystem, unified caller dispatcher, and sixteen stateless algorithmic blocks mapped across logical phases Step 0 through Step 5.](figures/Fig_M05_HGTstart_Database_and_5Step_Engine_Architecture.png)

*Figure M5. Complete technical blueprint of `HGTstart v1.0.0`. Layer I illustrates the decoupled multi-kingdom reference database (`-db`), combining three redundancy-reduced sequence tiers (`thin`, `middle`, `fat`), record-conserving orphan (`EX`) family profile libraries (`ex_profiles_v1/`), an auto-patched dual taxonomic knowledge graph (`NCBI TaxDump` + `GTDB R232`), and fossil-calibrated divergence anchors (`TimeLine.txt`). Layer II traces how the single POSIX entrypoint (`./hgtstart`) isolates bundled executables (`vendor/`), enforces cryptographic taxonomy patching, and routes invocations through five specialized callers (`singleseq`, `multiseqs`, `singlegenome`, `multigenomes`, `hgtstartdb`) into sixteen stateless execution blocks (`blocks/*` and `lib/*`) organized across six logical algorithmic phases (Step 0 through Step 5; executed via CLI `-step 0`, `-step 1`, and `-step 2`).*

To clarify how the user-facing command-line stages (`-step 0`, `-step 1`, `-step 2`, or `-step all`) map onto the underlying modular block architecture depicted in **Figure M5**, Table 7.0 summarizes the exact correspondence between CLI checkpoint boundaries, logical algorithmic phases, and source modules.

| Logical Algorithmic Phase | CLI Stage Boundary | Primary `blocks/*` & Native Binaries | Core `lib/*` & `tools/*` Modules | Mathematical & Engineering Responsibility |
|---|---|---|---|---|
| **Database Layer** (`hgtstartdb`) | Pre-built or standalone `callers/hgtstartdb` | `callers/hgtstartdb` | `patch_taxdump.py`, `gtdb_convert.py`, `build_ex_family_db.py`, `build_ex_profiles.py`, `build_ex_search.py`, `build_ex_variant.py`, `recover_numeric80.py`, `ex_family_global.py` | Multi-kingdom proteome/transcriptome ingestion, `thin`/`middle`/`fat` taxonomic `linclust` compression, Bayesian logistic posterior decontamination, `EXF` HMM/MMseqs2 profile compilation, and dual `NCBI` + `GTDB R232` + `TimeLine.txt` curation. |
| **Step 0** (Conserved `CORE` & HOG Anchoring) | `-step 0` (`--step0-part plan\|inputs\|K\|merge`) | `blocks/coregene`, `blocks/annotate`, `blocks/buildhog` | `fixformat.py`, `protein_quality.py`, `query_bmg.py`, `query_orthology.py`, `family_id_store.py`, `tools/busco.sh`, `tools/compact_family_id_tables.py` | FASTA/GFF3 normalization, $\ge 40\text{ aa}$ QC, unmasked `BUSCO` single-copy `CORE` negative-control extraction, single-load `OMAmer` HOG assignment, `REvolutionH-tl` Best-Match Graph (`BMG`) `S/D` paralog splitting, and shared `scandb` construction. |
| **Step 1** (Multi-Index Homology Screening) | `-step 1` (Phase 1a; `--case N --case-id K`) | `blocks/exsearch`, `blocks/buildhog` | `ex_search.py`, `prefilter`, `early_prefilter.py`, `prefilter_replay.py`, `tools/mmseqs_records.py` | Two-round `MAIN` + `EX` cascade (`mmseqs_profile_s6` family gate + ungapped residual screen + formal `MMseqs2`/`DIAMOND`/`BLASTP` search with full-bucket `--dbsize`), taxonomic hit partitioning (`skip`/`ingroup`/`outgroup`), and lossless `-pfhu` tree-pruning prefilter. |
| **Step 2** (Syntenic Flank & Cobiont Gatekeepers) | `-step 0` (`--prefilter-flanks`) & `-step 2` (`flank:1..M`) | `blocks/inferHGT` | `genomic_context.py`, `contig_flanks.py`, `hgt_context_filter.py`, `flank_swissprot.py`, `flank_votes.py`, `flanking_blast`, `tools/plant_coverage_gate.py` | Isoform-invariant GFF3/GTF coding-locus indexing, $\ge 10\text{-N}$ / `100-N` scaffold-gap breaking, circular replicon wrapping, whole-scaffold $\ge 50\%$ foreign/HGT chimera vetoes, and bilateral `-flank-n` (`Swiss-Prot` + `thin` top-5 majority) host verification. |
| **Step 3** (Balanced Trees & `OA` Polarity) | `-step 1` (Phase 1b) & `-step 2` (`1..N`) | `blocks/buildtree`, `blocks/native/*/nestedin13c` (`nestedin13c_src/*`), `blocks/inferHGT`, `blocks/auTest` | `taxonomy_canonical.py`, `donor_policy.py`, `tree_labels.py`, `orphan_ai.py`, `native_direction.py`, `direction_s4a.py`, `au_test.py` | Species-first heap-balanced taxon sampling (`-tt/-py/-cs/-sf`), 12-step alignment/trimming chain, `FastTree`/`IQ-TREE2` ML inference, native C 3-set metrics (`AI`, `hU`, `hBL`, `CHE`, `CHS`, `CHBL`) with empty-ingroup baseline, `s4a`/`s4b` local-spine `OA` + MAD rooting, and constrained `RELL` `--au-test`. |
| **Step 4** (Pangenome Consolidation & `timeHGT`) | `-step 2` (`finalize` / `merge`) | `blocks/acrossgenomes`, `blocks/timeHGT` | `caller_steps.py` (`dedup_hgt_events`), `thresholds.py` | Post-transfer WGD/paralog event deduplication (`EventKey = (Taxid, DonorNode, HOG)`), species-by-orthogroup matrix & ancestral node projection, `EGT`-vs-`HGT` stratification, `treePL` fossil-clock dating, `--infer-geological-bounds` coexistence algebra, and `M1–M4` tiers. |
| **Step 5** (Annotation, Domestication & Reports) | `-step 2` (`annotate` / `species:1..M`) | `blocks/annotate`, `blocks/codonUsage`, `blocks/intron`, `blocks/compare`, `blocks/visualization` | `swissprot_annotation.py`, `functional_enrichment.py`, `ko_resolver.py`, `sequence_logo.py`, `report_interactive.py`, `clean_deliverables.py` | Multi-ontology functional annotation (`OGFamily`, `KO`, `KEGG`, `GO`, `Pfam`, `InterPro`, `eggNOG`, `PANTHER`), `codonw` CAI/GC3s/ENC amelioration, `KaKs_Calculator` $d_N/d_S$, intron gain & splice-motif logos, and interactive `HGT_report.html` packaging. |

---

## Chapter 7: The HGTstart Multi-Kingdom Reference Database (`hgtstartdb`), Dual Taxonomy (`NCBI` + `GTDB R232`), and Calibrated `TimeLine.txt`

Every phylogenetic or similarity-based HGT detector is bounded fundamentally by the taxonomic completeness, sequence purity, and phylogenetic calibration of its underlying reference database. If a reference database over-represents model bacterial and animal species by three orders of magnitude relative to basal protists, glaucophytes, or archaea, naive top-$K$ BLAST searches saturate entirely within a single over-sequenced genus, starving gene trees of both vertical ingroup relatives and basal outgroups. Conversely, if a reference database incorporates uncurated public assemblies without removing misannotated microbial cobiont contigs, foreign contaminants deposited inside eukaryotic RefSeq records masquerade as "vertical eukaryotic homologs," suppressing true HGT signals while triggering spurious reverse-transfer artifacts.

`HGTstart v1.0.0` addresses these database pathologies at the architectural level through `callers/hgtstartdb` and the `tools/build_ex_*` indexing suite. Together, they construct a decoupled, cryptographically audited reference ecosystem (`-db <dir>`) spanning Archaea, Bacteria, Viruses, Protists/`SAR` (`Stramenopiles`, `Alveolata`, `Rhizaria`, `Cryptophyta`, `Haptophyta`), `Amoebozoa`, `Excavata`, `Apusozoa`, Fungi, Plants (`Archaeplastida`: `Viridiplantae`, `Rhodophyta`, `Glaucophyta`), unicellular Opisthokonts, and Metazoa.

---

### 7.1 Design Philosophy, Multi-Tier Redundancy Compression, Bayesian Database Decontamination, and `EX` Family-Profile Indexing

#### 7.1.1 Taxonomic Completeness Without Model-Clade Over-Saturation

Public sequence repositories exhibit extreme sampling skew: a handful of clinical bacterial genera (*Escherichia*, *Salmonella*, *Staphylococcus*, *Klebsiella*, *Pseudomonas*) and agricultural model eukaryotes account for tens of millions of near-identical proteins, whereas deep evolutionary lineages essential for resolving ancient eukaryotic and prokaryotic transfers (such as `Glaucophyta`, `Rhodophyta`, `Cryptophyta`, `Haptophyta`, `Choanoflagellata`, `Ichthyosporea`, and DPANN/Asgard `Archaea`) contain orders of magnitude fewer assemblies.

Rather than applying a flat global clustering threshold—which either collapses distinct species across slowly evolving eukaryotic classes (at `50–70%` global identity) or retains hundreds of thousands of redundant clinical strains (at `95–100%` global identity)—`HGTstart` couples **rank-stratified taxonomic bucketing** (`hgtstartdb dedup --taxlevel` and `hgtstartdb slim --variant`) with **three-tier hierarchical `mmseqs linclust` compression**:

1. **`fat` Tier (`--taxlevel genus --threshold 0.90`):** Partitions raw 7-column `.genomic` records (`species`, `taxid`, `description`, `proteinID`, `PEP`, `cdsID`, `CDS`) by NCBI **genus** and clusters proteins within each genus at `90%` sequence identity (`80%` bidirectional coverage; `136,437,513` protein records screened across `3,354` shards, `54,921` flagged contaminants removed, **`136,382,592` retained proteins** indexing `2,723,420` HOGs and `167,260` Pfam/domain keys). Preserves fine-grained intra-class and intra-order strain diversity for high-resolution donor pinpointing.
2. **`middle` Tier (`--variant middle`, Class-grouped `0.80` identity):** Re-clusters `subdb/` buckets within taxonomic **classes** at `80%` sequence identity (`80%` bidirectional coverage; `94,153,140` screened across `3,303` shards, `17,433` removed, **`94,135,707` retained proteins** indexing `2,494,040` HOGs and `167,010` Pfam keys) while strictly conserving canonical sequence numeric identifiers (`NID`s) and paired coding DNA sequences (`CDS`). Balances taxonomic granularity with memory and runtime efficiency for clade-wide comparative scans.
3. **`thin` Tier (`--variant thin`, Phylum-bucketed `0.70` identity across `124` taxonomic buckets):** Clusters sequences within `Kingdom--Phylum` buckets (`subdb/sub_<Kingdom--Phylum>.*`; phyla with $\ge 200$ sequences receive dedicated buckets, minor phyla $< 200$ group into `sub_combined_*`, and oversized $>1\text{ GiB}$ phyla split into `--pN` sub-buckets, yielding **`124` active taxonomic buckets** in `subdb_list.txt`) at `70%` sequence identity (`mmseqs linclust --min-seq-id 0.70 -c 0.80 --cov-mode 0`; `69,931,315` screened, `3,866` removed, **`69,927,449` retained** in the independent September build, and **`69,588,659` representative proteins** in the frozen 31 October release derived from the merged `fat` reference). Empirically, when benchmarked across `1,608` matched query proteomes (`25,702,726` query proteins spanning `82` query clade bins), the `124`-bucket `thin` tier achieves `~85.0%` query proteome coverage inside a compact workstation footprint, enabling complete whole-genome and pangenome phylogenetic scans without sacrificing deep donor or vertical-ingroup representation.

> **Important (Rank-Bounded Clustering Invariant):** Because `hgtstartdb` executes `mmseqs linclust` * strictly inside* disjoint taxonomic rank partitions (genus, class, or phylum) rather than globally across the Tree of Life, a bacterial sequence and a eukaryotic HGT sequence—even if `99%` identical following a recent horizontal transfer—can **never** be merged into a single cluster representative. Every taxonomic lineage retains its own independent sequence evidence.

#### 7.1.2 Authoritative On-Disk Layout, BGZF Virtual-Offset Indexes, and Read-Only Triplets

Every valid `HGTstart v1.0.0` reference database (`-db`) adheres to a strict dual-reservoir layout separating domain/orthogroup-annotated proteins (**`MAIN` pool**, `subdb/` + `idx/`) from unannotated or lineage-specific orphan proteins (**`EX` pool**, `exclude/subdb/` + `ex_profiles_v1/` + `ex_search_v1/`):

```text
<db_root>/
├── subdb/                                # Authoritative MAIN taxon-bucketed sequence store
│   ├── taxid2bucket.tsv                  # Deterministic taxid -> Kingdom--Phylum bucket map
│   ├── sub_<Kingdom--Phylum>.pep         # Consolidated 8-col protein records (n_XXX@@taxid ...)
│   ├── sub_<Kingdom--Phylum>.offset      # Binary byte-offset table for O(1) pread() retrieval
│   └── <Kingdom--Phylum>/                # Family-partitioned authoritative triplets (primary-subdb-v1)
│       ├── hog/HOG:<ID>.{fasta,cds,annot}
│       ├── pfam/PF<NNNNN>.{fasta,cds,annot}
│       └── vog/<VOG_ID>.{fasta,cds,annot}
├── idx/                                  # Global domain & orthogroup inverted indexes
│   ├── pfidx.gz      (+ pfidx.sqlite)    # Pfam accession -> tab-separated NID posting list
│   ├── hogidx.gz     (+ hogidx.sqlite)   # OMAmer HOG ID  -> tab-separated NID posting list
│   ├── pfam_ga.tsv                       # Per-family Pfam domain Gathering Thresholds (GA)
│   └── subdb_lookup/<Bucket>.sqlite      # Disposable SHA256-fingerprinted NID->triplet index
├── exclude/subdb/                        # Residual unannotated orphan (EX) phylum reservoirs
│   ├── subdb_list.txt                    # <Kingdom--Phylum>\t<record_count> manifest
│   └── sub_<Kingdom--Phylum>.faa         # Residual unannotated FASTA (+ .dmnd / .mmseqs)
├── search/subdb/ & recovered/subdb/      # Full-phylum & profile-recovered numeric EX views
├── mapping/<Kingdom--Phylum>.sqlite      # Dense numeric source_key <-> NID/SHA256/offset table
├── ex_profiles_v1/                       # Real MSA-derived EX family profile libraries
│   ├── families.hmm (+ .h3f/.h3i/.h3m/.h3p)
│   └── profiles     (+ .dbtype=2/.index/_h/.idx)
├── ex_search_v1/                         # Pre-indexed s=6 representative & residual EX views
└── routinedatabase/                      # Taxonomic, evolutionary-clock & domain knowledge base
    ├── taxdump/                          # Auto-patched nodes.dmp, names.dmp, merged.dmp, .hgtstart_patched.md5
    ├── gtdb_phylum_map.tsv               # NCBI taxid -> GTDB R232 prokaryotic phylum map
    ├── TimeLine.txt                      # Curated molecular-fossil crown divergence ages (Mya)
    ├── timetree_boundaries/*.json        # Optional TimeTree5 study-spread boundary cache
    ├── oma/omamerdb.h5                   # Hierarchical Orthologous Group k-mer database
    ├── pfam/Pfam.hmm (+ viruses.hmm)     # Pressed Pfam-A & viral vOG HMM libraries
    └── swissprot/                        # Curated Swiss-Prot DIAMOND DB & multi-ontology map
```

Two systems-engineering optimizations inside `blocks/buildhog` and `lib/subdb_sequences.py` eliminate I/O bottlenecks when thousands of cluster workers query `-db` simultaneously:
- **BGZF Virtual-Offset Random Seeking (`_load_idx_random` in `blocks/buildhog`):** Compressed global inverted indexes (`pfidx.gz` ~`500 MB`, `hogidx.gz` ~`660 MB`) pair with lightweight SQLite virtual-offset indexes (`key2offset(key, voffset)`). Because a single gene family queries at most `1` HOG key and `1–20` Pfam accessions, `buildhog` decodes the 64-bit BGZF virtual offset into `(block_offset = voffset >> 16, within_block = voffset & 0xffff)` and inflates only the exact `64 KB` deflate block containing each posting list—reducing index lookup latency from `~4.5 s` of full-file gzip streaming to `< 3 ms`.
- **Translation-Verified Authoritative Triplets (`POLICY = 'primary-subdb-v1'` in `lib/subdb_sequences.py`):** Downstream functional modules (`codonUsage`, `compare`, `intron`) frequently require the exact nucleotide `CDS` corresponding to a reference donor protein (`MSMH_OUT`). Rather than maintaining an unsynchronized secondary nucleotide database, `subdb_sequences.py` resolves `(accession, taxid, nid)` against SHA-256-verified `.annot` manifests under `subdb/<Bucket>/{hog,pfam,vog}/`, extracts the paired `.fasta` protein and `.cds` nucleotide sequences, and tests in-frame translation across all standard genetic codes (`translation_tables(protein, dna)`), labeling each record `translation_verified`, `protein_cds_mismatch`, or `cds_absent_in_primary_subdb`. Even on read-only network mounts (`EROFS` / `EACCES`), `subdb_sequences.py` falls back seamlessly to streaming `.annot` verification without mutating `-db`.

#### 7.1.3 Bayesian Logistic Posterior Database Decontamination (`hgtstartdb filter`)

Public multi-kingdom sequence repositories inevitably inherit misassembled cobiont contigs and cross-sample index-hopping contaminants (for example, bacterial or fungal scaffolds deposited inside eukaryotic draft assemblies, or rogue plant coding sequences embedded inside draft bacterial RefSeq entries such as misassembled *Corynebacterium* records inside angiosperm $\beta$-carbonic anhydrase or agmatine iminohydrolase trees). If left inside `-db`, a foreign contaminant mislabeled with a recipient-clade `@@taxid` causes genuine HGTs in that family to observe an artificially inflated "vertical ingroup" bitscore $S_{\text{in}} \approx S_{\text{out}}$, collapsing $\text{AI} \to 0$ and $\text{hU} \to 0$. Conversely, an overly aggressive database filter that deletes any minority-taxon sequence inside a cross-domain cluster risks erasing genuine ancient HGTs from the reference database!

`hgtstartdb filter` resolves this dilemma via a continuous **Bayesian logistic posterior contamination model** (`_export_suspicious` in `callers/hgtstartdb`, lines 5437–5514). The key biological insight is that *recent assembly contamination* and *ancient evolutionary HGT* occupy distinct regimes in joint `(sequence identity, minority fraction, taxonomic distance)` space: recent cobiont contaminants share `95–100%` amino-acid identity with their true microbial source clade, anciently transferred homologs diverge to `< 70%` identity, and the `70–95%` grey zone requires continuous probabilistic scoring rather than hard binary thresholding.

Within each `OMAmer` HOG (using exact in-Python greedy single-linkage clustering `_cluster_small_hog` for small HOGs and parallel multi-process `mmseqs linclust` for large HOGs and `N/A` pools), sequences are first grouped at a deliberately permissive **clustering floor** `--filter-id` ($\theta_{\text{floor}} = 0.70$) so that the entire `70–100%` identity spectrum enters a single assessment cluster. Let $C$ denote a cluster whose dominant phylum (falling back to kingdom, then superkingdom if phylum is unassigned) accounts for fraction $p_{\text{maj}} > \mu$ of cluster members, where $\mu$ is `--majority` (default $\mu = 0.90$). Every sequence $s \in C$ belonging to a minority taxon with cluster fraction $p_s < 1 - \mu$ is evaluated under the logistic posterior:

$$P(\text{contam} \mid s) = \sigma\!\left(\ln\!\left(\frac{\pi}{1 - \pi}\right) + \beta_1 \, d(T_s, T_{\text{maj}}) + \beta_2 \left(-\ln p_s\right) + \beta_3 \left(\text{sim}(s, C_{\text{maj}}) - \text{sim}_{\text{mid}}\right)\right)$$

where $\sigma(z) = \frac{1}{1 + e^{-z}}$ is the logistic link function and each term carries an explicit probabilistic interpretation:
1. **Prior Log-Odds $\ln\!\left(\frac{\pi}{1-\pi}\right)$:** Sets the baseline prior $\pi = 1 - \mu$ (for default $\mu = 0.90$, $\pi = 0.10$ and $\ln(\pi / (1-\pi)) = -\ln 9 \approx -2.1972$), encoding the prior expectation that contamination is a minority event within an established orthogroup.
2. **Taxonomic Graph Distance $\beta_1 \, d(T_s, T_{\text{maj}})$:** $d(T_s, T_{\text{maj}})$ is the unweighted shortest-path edge count in the `nodes.dmp` taxonomic tree between the minority taxon $T_s$ and majority taxon $T_{\text{maj}}$ (counting unranked intermediate nodes as single steps), weighted by `--weight-distance` ($\beta_1 = 1.0$). For genuine vertical homologs at $>70\%$ identity, cross-clade survival probability decays exponentially with taxonomic path length $d$, making the log-likelihood ratio linear in $d$.
3. **Minority Surprisal $\beta_2 (-\ln p_s)$:** Measures the self-information (Shannon surprisal in nats) of observing taxon $T_s$ at frequency $p_s = |C_{T_s}| / |C|$ inside cluster $C$, weighted by `--weight-ratio` ($\beta_2 = 1.0$). An isolated `1-in-200` singleton ($-\ln(0.005) = 5.30$) exhibits much stronger accidental-mixing evidence than a clade represented across `8` independent species in a `100`-member cluster ($-\ln(0.08) = 2.53$).
4. **Continuous Identity Contrast $\beta_3 (\text{sim} - \text{sim}_{\text{mid}})$:** $\text{sim}(s, C_{\text{maj}}) \in [0.70, 1.00]$ is the exact amino-acid sequence identity between minority sequence $s$ and the majority-taxon cluster representative, centered at the neutral HGT-vs-contamination midpoint `--sim-mid` ($\text{sim}_{\text{mid}} = 0.825$) and scaled by `--weight-sim` ($\beta_3 = 20.0$). At $\text{sim} = 0.98$ (recent cobiont leak), $\beta_3(\text{sim} - \text{sim}_{\text{mid}}) = +3.10$; at $\text{sim} = 0.72$ (ancient diverged HGT), $\beta_3(\text{sim} - \text{sim}_{\text{mid}}) = -2.10$, strongly protecting bona fide ancient transfers!

A minority sequence is flagged when $P(\text{contam} \mid s) \ge \tau_{\text{conf}}$ (`--min-conf`, default `0.90`, calibrated across empirical benchmark F1 plateaus spanning `0.50–0.95`). Across the `14,000`-sequence spike-in benchmark, this filter flagged **`480 / 480`** high-identity (`95–100%`) cross-phylum/cross-domain contaminants, **`85 / 120`** lower-identity (`70–80%`) cross-phylum spike-ins, **`0 / 40`** within-phylum transfers, and **`0 / 13,360`** unspiked controls; across full production screening, it flagged and removed **`3,866`** (`thin`, `0.00553%`), **`17,433`** (`middle`, `0.01852%`), and **`54,921`** (`fat`, `0.04025%`) discordant protein records. In `--mode export`, flagged sequences and full diagnostic posteriors (`nid`, `confidence`, `taxon`, `main_taxon`, `distance`, `ratio`, `taxid`) are written to `suspicious.fasta` and `suspicious.report.tsv` for human audit; in `--mode delete`, `hgtstartdb filter` purges confirmed contaminant `NID`s directly from `seq/*.pep.gz`, `seq/*.cds.gz`, `idx/pfidx.gz`, and `idx/hogidx.gz` in place.

#### 7.1.4 Record-Conserving Orphan (`EX`) Family-Profile Compression (`tools/build_ex_*.py`)

Across large multi-kingdom databases, `15–35%` of valid proteins lack any `Pfam-A` domain above the gathering threshold (`GA`) and do not map to an existing `OMAmer` HOG. Historically, pipelines dumped all such unannotated proteins into a monolithic `excluded.faa` (`exclude/` reservoir), forcing every unannotated query gene to execute a brute-force all-vs-all `DIAMOND` or `MMseqs2` search against tens of millions of unindexed orphan sequences—and leaving lineage-specific HGT families without a stable orthogroup identifier (`OGFamily`).

`HGTstart v1.0.0` transforms the `exclude/` reservoir into a structured, profile-indexed **Global `EX` Family Database** through a five-stage, record-conserving numeric build pipeline (`tools/recover_numeric80.py` $\to$ `tools/ex_family_global.py` $\to$ `tools/build_ex_family_db.py` $\to$ `tools/build_ex_profiles.py` $\to$ `tools/build_ex_search.py`, plus `tools/build_ex_variant.py` for zero-duplication tier variants):

1. **Header-Free Dense Numeric Keying (`recover_numeric80.py`):** Public FASTA headers frequently suffer from truncation, non-ASCII characters, or duplicate accessions across legacy exports. `recover_numeric80.py` eliminates string-header joins altogether: within each phylum bucket $b$ containing $N_b$ raw sequences, it reads dense 0-based `MMseqs2` source keys $k \in \{0, 1, \dots, N_b - 1\}$ via memory-mapped `MMseqsData` (`tools/mmseqs_records.py`), clusters each bucket at `80%` identity and `80%` bidirectional coverage (`mmseqs linclust --min-seq-id 0.8 -c 0.8 --cov-mode 0 --alignment-mode 3`), verifies byte-for-byte SHA-256 sequence conservation against exported representatives, and serializes little-endian unsigned 32-bit arrays `raw_to_rep.u32` and `representative_source_keys.u32`.
2. **Weighted Global 30%-Identity Family Discovery (`ex_family_global.py`):** Concatenated `80%` representatives across all buckets are clustered globally at `30%` sequence identity and `80%` bidirectional coverage (`cluster30`). Crucially, `ex_family_global.py` weights each `80%` representative $r$ by its **pre-deduplication raw gene multiplicity** $w_r = |\{k : \text{parent}[k] = r\}|$ rather than counting collapsed cluster names:
   $$N_{\text{orig}}(F) = \sum_{r \in F} w_r$$
   Every global cluster achieving $N_{\text{orig}}(F) \ge 5$ original genes (`minimum_original_genes = 5`) is promoted to a qualified global `EX` family assigned a deterministic identifier `EXF%09d` (e.g., `EXF000014823`). Every bucket record $k$ receives `raw_family.u32[k] = fam_id` ($>0$ if qualified, $0$ if residual), with strict conservation check $\sum_b |\text{raw\_family}_b| = \sum w_r$.
3. **Immutable Full-Phylum Search View & Disjoint Partitioning (`build_ex_family_db.py` & `build_ex_variant.py`):** Each raw protein $k$ in bucket $b_i$ is assigned a collision-free UUID-namespaced numeric identifier:
   $$\text{NID}(b_i, k) = \texttt{n\_}\langle\text{nid\_namespace}\rangle\langle b_i\text{:03d}\rangle\langle k\text{:012d}\rangle\texttt{@@}\langle\text{taxid}\rangle$$
   and indexed into `mapping/<bucket>.sqlite` (`PRIMARY KEY nid`, `family`, `taxid`, `source_key`, `original_header`, `sha256`, `offset`, `length`). All $N_b$ records are written to `search/subdb/sub_<bucket>.faa` (preserving true database size for formal `DIAMOND` and `MMseqs2` E-value calculation) and partitioned losslessly into disjoint `recovered/subdb/` (`family > 0`) and `exclude/subdb/` (`family == 0`) views. `build_ex_variant.py` enables additional clustering variants to share the immutable `search/` indices via symlinks while swapping only the SQLite `family` column.
4. **Dual `HMMER` + `MMseqs2` (`dbtype=2`) Profile Compilation with `MAFFT` Repair (`build_ex_profiles.py`):** Qualified `EXF` families are sharded round-robin (`shard = (family - 1) % S`, default `96` shards) using all original member genes (`NSEQ >= 5`). Within each shard, `mmseqs result2msa --msa-format-mode 2 --filter-msa 0` builds center-star multiple sequence alignments anchored on each family's validated `80%` center representative. Whenever `result2msa` emits pathological `DUMMY` placeholder rows or alters member counts on low-complexity `G/A/C/T/N`-rich proteins, `alignment_repair()` automatically realigns the exact original family members via `mafft --amino --anysymbol --auto`, verifying 100% ungapped residue conservation before writing `# STOCKHOLM 1.0` records. From the validated Stockholm archive (`families.sto`), `build_ex_profiles.py` compiles **both**:
   - Pressed profile HMMs (`hmmbuild --amino --informat stockholm` $\to$ `hmmpress -f ex_profiles_v1/families.hmm`), and
   - Native `MMseqs2` profile databases (`mmseqs convertmsa` $\to$ `mmseqs msa2profile --match-mode 1 --match-ratio 0.5 --filter-msa 0 --msa-type 2`, verified via binary header `struct.unpack('<I', dbtype)[0] & 0xffff == 2`, indexed with `createindex -s 6 -k 5`).

#### 7.1.5 Lossless Micro-Delta ID-Table Compaction (`family_id_store.py` & `compact_family_id_tables.py`)

When `HGTstart` scales to massive prokaryotic or eukaryotic pangenomes (for example, `495` bacterial genomes decomposed into `>80,000` orthology-split units), storing plaintext `primary.tsv` and `Database_sequences_id.txt` mapping tables (`~666 MB` per unit) inside every unit directory would consume `~50 TiB` of redundant disk space. To eliminate this bottleneck without sacrificing a single byte of reproducibility, `lib/family_id_store.py` and `tools/compact_family_id_tables.py` implement a **SHA-256-verified shared-base + Run-Length-Encoded (`RLE`) micro-delta codec**:
1. For any multi-unit family `<fam_root>/units/*`, the first completed unit seeds an immutable, `flock`-guarded compressed base table `<fam_root>/shared_id_base.gz` (`gzip` level 6, `mtime=0`) accompanied by `shared_id_base.json` recording exact `sha256`, `bytes`, and `lines`.
2. Every unit $u$ encodes its `primary.tsv` and `Database_sequences_id.txt` byte streams against the base line dictionary `line_to_idx` as a sequence of contiguous index-run tuples `[start_line, run_length]` interleaved with literal insertion operations `['+', utf8_lines]` (or a zero-overhead `dbseq_tail` slice whenever `Database_sequences_id.txt` extends `primary.tsv` as a strict prefix).
3. Before unlinking the plaintext duplicates and committing `units/<u>/id_tables.delta.gz` (`zlib` level 6), `encode_unit_delta_bytes()` executes a **mandatory in-memory roundtrip proof**:
   $$\text{SHA256}\!\left(\text{Decode}(\text{payload},\ \text{shared\_id\_base})\right) \equiv \text{SHA256}(\text{original\_bytes})$$
   For regular single-unit families where `primary.tsv` and `Database_sequences_id.txt` are byte-identical on distinct inodes, `compact_family_id_tables.py` atomically hardlinks them via `os.link()`. On empirical 495-genome bacterial cohorts, this lossless codec compresses `4.56 TiB` of ID tables down to `0.35 GiB`—a **`99.992%` physical disk reduction** with zero loss of line order or byte fidelity.

---

### 7.2 Dual Taxonomic Graph Engine: Patched `NCBI` Lineage DAG, `@@taxid` Protocol, `GTDB R232` Harmonization, and Plastid/`CRASH` Rules

#### 7.2.1 Why Raw `NCBI TaxDump` Fails Eukaryotic HGT Inference—and How `patch_taxdump.py` Fixes It

In phylogenetic HGT detection, taxonomic hierarchy defines the boundary between vertical inheritance (`skip` and `ingroup`) and horizontal acquisition (`outgroup`). However, an unmodified `NCBI taxdump` (`nodes.dmp` + `names.dmp`) exhibits two structural defects for eukaryotic macroevolution:
1. **Flat Primary Plastid Supergroup (`Archaeplastida`):** Unmodified NCBI places `Viridiplantae` (`33090`), `Rhodophyta` (`2763`), and `Glaucocystophyceae` (`38254`) as separate children under `Eukaryota` (`2759`) without a shared `Archaeplastida` grouping node.
2. **Absent `Chromalveolate` / `SAR+Haptista+Cryptista` Grouping:** Photosynthetic and heterotrophic secondary-plastid lineages (`Sar` `2698737`, `Haptista` `2608109`, `Cryptophyceae` `3027`) lack a unified supergroup node in standard NCBI dumps, fragmenting donor/receptor LCA resolution across stramenopiles, alveolates, rhizarians, haptophytes, and cryptophytes.

> **Caution (The `nodes.dmp` Last-Line-Wins Trap):** Attempting to patch `nodes.dmp` manually by prepending custom lines at the top of the file **silently fails** in virtually every bioinformatics parser (including Python dictionary loaders and C hash maps), because the original NCBI definition of `taxid` `33090` or `2763` further down in the `~200 MB` file overwrites the earlier parent pointer!

`HGTstart` eliminates this hazard via `lib/patch_taxdump.py`, invoked automatically as a mandatory pre-flight guard (`ensure_taxdump_patched(db)`) by `./hgtstart` and `blocks/acrossgenomes` before any caller reads the taxonomy tree:

```text
================================================================================
ALGORITHM 7.1: Idempotent Cryptographic TaxDump Patching (lib/patch_taxdump.py)
================================================================================
INPUT:  Database root D containing <D>/routinedatabase/taxdump/{nodes.dmp, names.dmp}
CONSTANTS:
  CUSTOM_TAXA = { 233: (parent=2759, rank="kingdom", name="Chromalveolate"),
                  243: (parent=2759, rank="clade",   name="Archaeplastida") }
  REPARENT    = { 3027: 233 (Cryptophyceae),  2608109: 233 (Haptista),
                  2698737: 233 (Sar),         33090: 243 (Viridiplantae),
                  38254: 243 (Glaucophyta),   2763: 243 (Rhodophyta) }

1. MD5 FINGERPRINT GUARD:
   guard_file <- taxdump / ".hgtstart_patched.md5"
   current_md5 <- StreamMD5(nodes.dmp, chunk_size = 1 MiB)
   if guard_file exists and FirstToken(guard_file) == current_md5:
       return taxdump   // O(1) fast path when already patched; detects fresh NCBI swaps!

2. SINGLE-OCCURRENCE REWRITE (patch_nodes & patch_names):
   Stream nodes.dmp -> tmp/nodes.dmp tracking written_taxids:
     • If taxid in CUSTOM_TAXA: drop duplicate lines; rebuild canonical 13-column row
       with parent = CUSTOM_TAXA[taxid].parent, rank = CUSTOM_TAXA[taxid].rank.
     • If taxid in REPARENT: drop duplicate lines; replace cols[1] <- REPARENT[taxid].
     • Append any CUSTOM_TAXA absent from input stream at EOF.
   Stream names.dmp -> tmp/names.dmp ensuring unique "scientific name" rows for 233, 243.

3. POST-WRITE READBACK VERIFICATION & ATOMIC SWAP:
   Verify every taxid in (CUSTOM_TAXA U REPARENT) occurs EXACTLY ONCE in tmp/nodes.dmp
   with expected parent; abort via SystemExit on any discrepancy (never proceed on bad tree).
   Backup originals to *.bak.<timestamp>, atomic os.replace(), write new MD5 to guard_file.
================================================================================
```

#### 7.2.2 The `@@taxid` Leaf-Tagging Protocol and Canonical Clade Equivalence (`v3`)

Across all alignments, BLAST/MMseqs2 hit files, and Newick gene trees, `HGTstart v1.0.0` enforces a self-describing **3-term + `@@taxid` sequence naming contract**:

$$\underbrace{\texttt{Term1}}_{\text{Canonical Kingdom/Clade}}\texttt{--}\underbrace{\texttt{Term2}}_{\text{Phylum}}\texttt{--}\underbrace{\texttt{Species\_Name}}_{\text{Genus\_species}}\texttt{.}\underbrace{\texttt{ProteinID}}_{\text{Accession / NID}}\texttt{@@}\underbrace{\texttt{Taxid}}_{\text{Integer }\ge 1}$$

For example: `Viridiplantae--Streptophyta--Arabidopsis_thaliana.Ath_HGT_01@@3702` or `Bacteria--Bacillota--Bacillus_subtilis.n_0048192@@1423`. When `exclude/subdb/` buckets or compact intermediate tables emit bare numeric identifiers (`n_0048192@@1423`), `lib/tree_labels.py` (`format_bare_nid_3term` and `ensure_global_bare_nid_backfill`) deterministically reconstructs the 3-term prefix from `@@taxid` via `nodes.dmp`, `names.dmp`, and `merged.dmp` prior to Step 2/3 tree screening, recording an atomic `.bare_nid_backfill.json` receipt (schema v2).

Because sequences in a single gene tree originate simultaneously from multiple historical and modern nomenclature conventions—(1) dotted `OMAmer`/`subdb` headers (`Archaeplastida.Viridiplantae--`, `Opisthokonta.Metazoa--`, `Opisthokonta.Fungi--`), (2) `exclude/subdb` headers (`NA--Discosea--`, `NA--Euglenozoa--`, bare viral realms `*virae--`), and (3) NCBI 2024/2025 ICNP revised prokaryotic kingdoms (`Bacillati`, `Pseudomonadati`, `Thermotogati`, `Fusobacteriati` for Bacteria; `Methanobacteriati`, `Thermoproteati`, `Promethearchaeati`, `Nanobdellati` for Archaea)—`lib/taxonomy_canonical.py`, `lib/donor_policy.py` (`POLICY = 'canonical-clade-equivalence-v3'`), and `blocks/nestedin13c_src/hgt.c` (`leaf_matches_single_taxon`) enforce **identical** canonical clade resolution in both Python and compiled C.

Table 7.1 lists all **22 default canonical donor/recipient categories** (`DEFAULT_DONOR_CATEGORIES`) and their dual prefix + `nodes.dmp` ancestor-taxid resolution rules.

| Canonical Clade Keyword | Authoritative Ancestor `Taxid(s)` | Accepted `Term1` / `Term2` Aliases & Prefix Equivalence Rules |
|---|---|---|
| **`Bacteria`** | `2` | `Bacteria`, plus NCBI 2024/2025 kingdoms `Bacillati`, `Pseudomonadati`, `Thermotogati`, `Fusobacteriati`. |
| **`Archaea`** | `2157` | `Archaea`, plus `Methanobacteriati`, `Thermoproteati`, `Promethearchaeati`, `Nanobdellati`. |
| **`Viruses`** | `10239` | `Viruses`, all 17 ICTV realms/kingdoms (`Riboviria`, `Duplodnaviria`, `Varidnaviria`, `Monodnaviria`, `Adnaviria`, `Ribozyviria`, `Bamfordvirae`, `Heunggongvirae`, `Orthornavirae`, `Pararnavirae`, `Shotokuvirae`, `Sangervirae`, `Loebvirae`, `Trapavirae`, `Helvetiavirae`, `Abadenavirae`, `Zilligvirae`), and any `Term1` token ending in `*virae` or `*viria`. |
| **`Fungi`** | `4751` | `Fungi`, `Opisthokonta.Fungi` (explicitly split from `Metazoa`; bare `Opisthokonta` disambiguated via `@@taxid`). |
| **`Metazoa`** | `33208` | `Metazoa`, `Opisthokonta.Metazoa` (never merged with `Fungi` or unicellular opisthokonts). |
| **`Viridiplantae`** | `33090` | `Viridiplantae`, `Archaeplastida.Viridiplantae`, or `Term2` $\in$ `{Streptophyta, Chlorophyta, Prasinodermophyta, Tracheophyta}`. |
| **`Rhodophyta`** | `2763` | `Rhodophyta`, `Archaeplastida.Rhodophyta`, or `Term2 == Rhodophyta`. |
| **`Glaucophyta`** | `38254`, `3027285`, `2762` | `Glaucophyta`, `Glaucocystophyceae`, `Archaeplastida--Glaucophyta`, or basal `Eukaryota--NA--...@@2762` (*Cyanophora*). |
| **`Stramenopiles`** | `33634` | `Stramenopiles`, `Chromalveolate--Stramenopiles`, `NA--Stramenopiles`. |
| **`Alveolata`** | `33630` | `Alveolata`, `Chromalveolate--Alveolata`, `NA--Alveolata`. |
| **`Cryptophyta`** | `3027` | `Cryptophyta`, `Cryptophyceae`, `Chromalveolate--Cryptophyta`, `Chromalveolate--Cryptophyceae`. |
| **`Haptophyta`** | `2830` | `Haptophyta`, `Chromalveolate--Haptophyta`. |
| **`Rhizaria`** | `543769` | `Rhizaria`, `Chromalveolate--Rhizaria`. |
| **`Amoebozoa`** | `554915` | `Amoebozoa`, or `Term1`/`Term2` $\in$ `{Discosea, Evosea, Tubulinea, Archamoebae, Mycetozoa, Eumycetozoa}` (rescues `NA--Discosea`). |
| **`Excavata`** | `2611352`, `2611341` | `Excavata`, `Discoba`, `Metamonada`, `Euglenozoa`, `Fornicata`, `Heterolobosea`, `Parabasalia`, `Preaxostyla` (rescues `NA--Euglenozoa`). |
| **`Apusozoa`** | `172820` | `Apusozoa` (`Thecamonadea` / apusomonads). |
| **Unicellular Opisthokonts (5 clades)** | `28009`, `127916`, `42461`/`2687318`, `2686027`, `1536429` | Evaluated as 5 distinct canonical clades: **`Choanoflagellata`**, **`Ichthyosporea`**, **`Filasterea`**, **`Rotosphaerida`**, and **`Aphelida`**. |
| **`NA`** (Unclassified only) | *(none)* | Matches **strictly** `Term1 == "NA"` and `Term2` $\in \{\texttt{""}, \texttt{"NA"}\}$—never `NA--Discosea` and never gene/species substrings containing `"NA"` (e.g., `NACA1`). |

Two subtle invariants in `hgt.c` and `taxonomy_canonical.py` prevent catastrophic false positives:
1. **Prefix-Only Token Parsing:** `leaf_matches_single_taxon()` strips the protein ID and species suffix before matching clade keywords so that a eukaryotic gene named `NACA1` or `VIRUS_LIKE_1` can never match `-don NA` or `-don Viruses`.
2. **Recipient-First (`optionals`-Before-`donor`) Bipartition Screening (`abip_check_ingroup` in `hgt.c`):** When evaluating leaves on the query side of a tree split, `nestedin13c` tests membership in `optionals` (the query's own canonical recipient clade) *before* testing `donor` (preserving only the historic intra-kingdom `-don Fungi -opt Fungi` exception), and `should_skip_donor()` bars parent supergroups (`Archaeplastida`, `Chromalveolate`, `Opisthokonta`) from running as "foreign donors" against their own member phyla. Consequently, vertical host-clade homologs can **never** leak into `donor_seqs` or `MSMH_OUT`.

#### 7.2.3 Prokaryotic `GTDB R232` Harmonization (`lib/gtdb_convert.py` & `--gtdb-tip-taxa`)

While `NCBI Taxonomy` provides unmatched coverage across eukaryotes and viruses, historical NCBI prokaryotic ranks contain legacy polyphyletic groupings (e.g., splitting or lumping within `Firmicutes`/`Bacillota`, `Proteobacteria`/`Pseudomonadota`, and candidate phyla radiation `Patescibacteria`). To harmonize prokaryotic HGT inference with modern genome-phylogeny taxonomy without breaking eukaryotic `taxid` compatibility, `HGTstart v1.0.0` integrates **Genome Taxonomy Database (`GTDB R232`)** across two complementary interfaces:

1. **Automated `DonorNodeGTDB` Phylum Re-Rendering (`add_gtdb_donor_column` in `lib/gtdb_convert.py`):**
   `routinedatabase/gtdb_phylum_map.tsv` maps each prokaryotic NCBI `taxid` to its majority-rule `GTDB R232` phylum derived from `bac120` and `ar53` release metadata. After `inferHGT` writes `HGT_final_info.txt`, `add_gtdb_donor_column()` inspects each row:
   - Under topology-coupled native direction inference (`DirectionMethod` starting with `native-`, `s4a-`, or `s4b-`), `gtdb_convert.py` deliberately uses the topologically resolved **`DonorTaxid`** (rather than `MSMH_OUT`, which is a sequence-screening representative and need not equal the rooted donor LCA!), reads `HGT_direction/<hash>.json` to locate the exact NCBI `phylum`-rank segment inside `DonorNode` (e.g., `Bacteria.Firmicutes.Bacilli`), and replaces that segment with the `GTDB R232` phylum (`Bacteria.Bacillota_A.Bacilli`), writing the harmonized string to **`DonorNodeGTDB`** (leaving eukaryotic donors blank).
2. **Tree-Level `GTDB` Species-Cluster Tip Overrides (`--gtdb-tip-taxa` / `HGT_FACTOR_B_TIP_TAXA_FILE`):**
   In `nestedin13c` (`phylo.c` lines 642–667 and 912–913), local-spine polarity voting (`vote_at_root`) requires at least **two distinct background taxa** (`unique_blocks >= 2`) so that paralogous copies from a single species cannot masquerade as independent donor lineages. Passing `--gtdb-tip-taxa <tsv>` maps prokaryotic tree tips directly to `GTDB R232` species clusters (`s__...`), preventing over-split NCBI strain taxids from artificially satisfying the two-species diversity requirement or under-split legacy taxids from masking distinct prokaryotic species.

#### 7.2.4 Plastid and `CRASH` Secondary Endosymbiosis Disambiguation (`EGT` vs `HGT`)

In photosynthetic eukaryotes—primary plastid-bearing `Archaeplastida` (`Viridiplantae`, `Rhodophyta`, `Glaucophyta`) and secondary/tertiary plastid-bearing lineages across `SAR`, `Haptophyta`, `Cryptophyta`, and `Euglenozoa`—hundreds to thousands of nuclear genes trace back to **Endosymbiotic Gene Transfer (`EGT`)** from the cyanobacterial plastid progenitor or from engulfed red/green algal endosymbionts. Conflating vertical post-endosymbiotic `EGT` heritage with episodic ecological `HGT` grossly distorts evolutionary rate estimates.

In `blocks/acrossgenomes` (`conn_node_is_egt`, lines 1653–1787), `HGTstart` partitions directionally resolved transfers (`asReceptor` and `asDonor`) into a four-quadrant **`EGT / HGT × asReceptor / asDonor`** matrix using an explicit taxonomic clade grammar over the resolved partner lineage (`DonorNode` when `Role == asReceptor`; `ReceptorNode` when `Role == asDonor`):

$$\text{IsEGT}(\text{Node}) = \mathbb{I}\!\left(\exists\, s \in \text{Split}(\text{Node}, \texttt{"."}) : \texttt{"Cyanobact"} \sqsubseteq s \;\lor\; \exists\, c \in \mathcal{C}_{\text{CRASH}},\ c \sqsubseteq s\right)$$

where $\mathcal{C}_{\text{CRASH}}$ (`CONN_CRASH`) comprises the **30 curated plastid-associated chromalveolate/SAR/cryptophyte/haptophyte clades**:
`Chromalveolate`, `Chromalveolata`, `Rhizaria`, `Stramenopiles`, `Alveolata`, `Haptophyta`, `Cryptophyceae`, `Cryptophyta`, `Haptista`, `Sar`, `Ochrophyta`, `Bacillariophyta`, `Chrysophyceae`, `Eustigmatophyceae`, `Dictyochophyceae`, `Pelagophyceae`, `Raphidophyceae`, `Bolidophyceae`, `PX clade`, `Oomycota`, `Dinophyceae`, `Dinoflagellata`, `Ciliophora`, `Apicomplexa`, `Colpodellida`, `Perkinsozoa`, `Cercozoa`, `Foraminifera`, `Imbricatea`, and `Bigyra`.

> **Tip (Interpreting the Four Gene-Flow Quadrants):** When analyzing an `Archaeplastida` cohort, `asReceptor` loci with `IsEGT(DonorNode) == True` (`asReceptor EGT`, `rEGT`) capture cyanobacterial plastid transfers and Archaeplastida–CRASH plastid-network exchanges, whereas `asReceptor` loci with `IsEGT(DonorNode) == False` (`asReceptor HGT`, `rHGT`, e.g., `Bacillota`, `Actinomycetota`, `Pseudomonadota`, `Fungi`, `Viruses`) isolate non-plastid horizontal acquisitions. Note that mitochondrial $\alpha$-proteobacterial (`Alphaproteobacteria` / `Rickettsiales`) ancient proto-mitochondrial genes typically appear as pan-eukaryotic `CORE` orthologs (and thus possess populated eukaryotic `ingroup` clades with negative `AI` and `hU`), whereas recent *Wolbachia* or *Agrobacterium* transfers into terminal hosts are retained as genuine `asReceptor HGT` events once verified by native host flanking genes.

---

### 7.3 Calibrated `TimeLine.txt` Molecular-Fossil Clock Database and Custom Database Construction Recipes (`hgtstartdb`)

#### 7.3.1 Structure, Audit Rules, and Crown-vs-Stem Lookup Algebra of `TimeLine.txt`

To anchor both taxonomic coexistence bounds (`DNtime`, `RNtime`) and penalized-likelihood molecular-clock dating (`blocks/timeHGT`), `<db>/routinedatabase/TimeLine.txt` stores curated molecular-fossil crown divergence ages across prokaryotic, eukaryotic, and viral clades in a four-column (plus optional provenance tag) tab-delimited schema:

```text
# Rank/Domain    Taxon_Name             NCBI_Taxid    Crown_Age_Mya    [Optional_Source_Tag]
Eukaryota        Arabidopsis_thaliana   3702          110
Eukaryota        Streptophyta           35493         470
Eukaryota        Viridiplantae          33090         1000
Eukaryota        Eukaryota              2759          1800
Bacteria         Bacillota              1239          2800
Bacteria         Bacteria               2             4000
```

When `blocks/timeHGT` loads `TimeLine.txt` via `load_timeline(path, taxonomy)` (lines 171–205), it enforces strict metrological hygiene:
1. **Canonical `merged.dmp` Normalization:** Every `raw_taxid` is mapped to `taxid_canon = taxonomy.canonical(raw_taxid)` so deprecated NCBI synonyms merge cleanly onto current nodes.
2. **Conflict Exclusion Audit (`HGT_timeline_audit.json`):** If multiple rows resolve to the same `canonical_taxid` with *identical* positive ages, they collapse into one anchor preserving all `source_records`; if two rows map to the same `canonical_taxid` with *discrepant* ages, **both** are rejected and logged in `HGT_timeline_audit.json` rather than arbitrarily picking one or averaging incompatible paleontological priors.
3. **Crown-vs-Stem Divergence Lookup (`lineage_age_bounds` in `blocks/timeHGT`, lines 616–648):** For any canonical taxon $u$ with root-to-taxon lineage path $\mathcal{P}(u) = (r_0 = 1, r_1, \dots, r_{k-1}, r_k = u)$:
   $$T_{\text{crown}}(u) = \begin{cases} \text{TimeLine}[u] & \text{if } u \in \text{TimeLine} \\ \text{None} & \text{otherwise} \end{cases}$$
   $$T_{\text{stem}}(u) = \min\Big\{\text{TimeLine}[a] \;\Big|\; a \in \{r_0, \dots, r_{k-1}\} \cap \text{TimeLine}\Big\}$$
   If $u \notin \text{TimeLine}$ (uncalibrated crown), a lower crown floor $T_{\text{lower}}(u) = \max\{\text{TimeLine}[d] : u \in \mathcal{P}(d)\}$ is recovered from calibrated descendants (or $0.0\text{ Mya}$ when $T_{\text{stem}}(u)$ exists), yielding the formatted lineage age interval `DNtime` / `RNtime` = `"<T_crown>-<T_stem>"` (e.g., `"2800-4000"` Mya). When ancestor calibrations are sparse, `DOMAIN_ORIGIN_CEILING_MYA` provides physical domain origin ceilings (`3,936.0 Mya` for `Bacteria [2]`, `Archaea [2157]`, and `Viruses [10239]`; `2,101.0 Mya` for `Eukaryota [2759]`; and `LUCA_UPPER_MYA = 4,280.0 Mya` in `direction_s4a.py`).
4. **Optional `TimeTree5` Study-Spread Cache (`--timetree-dir` / `parse_timetree_boundary`):** When JSON payloads from TimeTree5 are staged under `routinedatabase/timetree_boundaries/<taxid>.json`, `direction_s4a.py` audits HTTP status codes and **HTTP-200 semantic errors** (`resp.get('error')`, `missing_ids`, or `taxon_id != expected_taxid`), extracting `[sensitivity_min_mya, sensitivity_max_mya]` across `adjusted_age`, `precomputed_age`, confidence intervals, and individual `study_data` estimates to detect young-donor coexistence violations during Step 2/3 direction inference.

#### 7.3.2 Building Custom Reference Databases with `callers/hgtstartdb`

Researchers studying newly sequenced non-model clades (e.g., novel marine protists from `MMETSP` transcriptomes, custom metagenome-assembled genomes `MAGs`, or private industrial fungal collections) can build a bespoke `HGTstart` database from scratch—or merge custom genomes into an official release—using the 12-subcommand `callers/hgtstartdb` pipeline:

```bash
# ==============================================================================
# RECIPE 7.1: Full Custom Reference Database Construction (fat -> middle/thin + EX)
# ==============================================================================
DB_SRC="/data/custom_sources"        # Contains Genome/, MMETSP/, and/or refseq/
DB_WORK="/data/custom_hgtstart_fat"
ROUTINE="/data/hgtstart_routinedatabase"  # Contains taxdump/, Pfam.hmm, omamerdb.h5, TimeLine.txt

# Step 1: Parse raw assemblies (.fna + .gff3 + .faa) & MMETSP transcriptomes
#         into standardized 7-column *.genomic TSVs (with six-frame CDS orientation)
python3 callers/hgtstartdb acquire \
  --source "${DB_SRC}" --outdir "${DB_WORK}" \
  --taxonomy "${ROUTINE}/taxdump" --taxid "${DB_SRC}/genome_taxids.tsv" --threads 16

# Step 2: Rank-stratified deduplication (genus @ 90% = fat; class @ 80% = middle; phylum @ 70% = thin)
python3 callers/hgtstartdb dedup \
  --input "${DB_WORK}" --taxonomy "${ROUTINE}/taxdump" \
  --taxlevel genus --threshold 0.90 --threads 32

# Step 3: Domain & orthogroup annotation (Pfam hmmscan + OMAmer HOG + optional vOG viruses.hmm)
python3 callers/hgtstartdb annotate \
  --input "${DB_WORK}/genomic_rep/all.rep" \
  --pfam "${ROUTINE}/pfam/Pfam.hmm" \
  --oma "${ROUTINE}/oma/omamerdb.h5" \
  --vog "${ROUTINE}/pfam/viruses.hmm" \
  --taxonomy "${ROUTINE}/taxdump" --threads 32

# Step 4: Compile compressed seq/*.{pep,cds}.gz, idx/{pfidx,hogidx}.gz, and exclude/excluded.faa
python3 callers/hgtstartdb build --workdir "${DB_WORK}" -j 16

# Step 5: Partition excluded orphans into Kingdom--Phylum buckets (exclude/subdb/)
python3 callers/hgtstartdb ex-subdb --workdir "${DB_WORK}" --threads 16

# Step 6: Run Bayesian logistic posterior decontamination (audit suspicious.report.tsv, then delete)
python3 callers/hgtstartdb filter \
  --database "${DB_WORK}" --mode export --taxonomy "${ROUTINE}/taxdump" \
  --filter-id 0.70 --majority 0.90 --sim-mid 0.825 --min-conf 0.90 \
  --filter-workers 16 --output "${DB_WORK}/suspicious.fasta"

# Step 7 (Optional): Slim fat DB into phylum-bucketed 70% thin tier or merge into an existing DB
python3 callers/hgtstartdb slim \
  --source "${DB_WORK}" --target "/data/custom_hgtstart_thin" \
  --variant thin --routinedatabase "${ROUTINE}" --threads 32

# Step 8: Patch custom taxdump & attach custom TimeLine.txt
cp /data/custom_TimeLine.txt /data/custom_hgtstart_thin/routinedatabase/TimeLine.txt
python3 lib/patch_taxdump.py --taxdump /data/custom_hgtstart_thin/routinedatabase/taxdump --inplace
```

When the unannotated orphan pool (`exclude/subdb/`) is large (`> 10^6` sequences), administrators can additionally compile the full `EXF` profile cascade (`recover_numeric80.py` $\to$ `ex_family_global.py` $\to$ `build_ex_family_db.py` $\to$ `build_ex_profiles.py` $\to$ `build_ex_search.py`) so unannotated queries benefit from $O(1)$ `mmseqs_profile_s6` family classification and global `EXF%09d` orthogroup tracking.

---

## Chapter 8: Step 0 & Step 1 — Conserved `CORE` Anchoring (`coregene`/`buildhog`) and Multi-Index Homology Screening (`exsearch`)

Once the decoupled reference database (`-db`) and patched taxonomic DAG are verified, `HGTstart v1.0.0` enters its first two algorithmic phases: **Step 0 (`coregene`, `annotate`, `buildhog`)**, which establishes conserved vertical `CORE` negative-control anchors, resolves deep ortholog-versus-paralog gene-family boundaries, and compiles shared domain/orthogroup search pools (`scandb`); and **Step 1 (`exsearch`, `lib/ex_search.py`, `lib/early_prefilter.py`)**, which executes multi-index homology screening across both annotated (`MAIN`) and orphan (`EX`) sequence reservoirs, partitions homologs across the taxonomic lineage tree, and applies lossless bitscore/interval prefiltering prior to tree construction.

---

### 8.1 Step 0 Conserved `CORE` Orthogroup Extraction, Built-In Negative Control Architecture, and Multi-Layer `HOG`/`BMG` Paralog Resolution

#### 8.1.1 Input Normalization, $\ge 40\text{ aa}$ Quality Gate, and Global `Query_sequences_id.txt` Registration

Before any statistical or phylogenetic calculation begins, Step 0 (`lib/fixformat.py`, `lib/protein_quality.py`, and `lib/caller_steps.py`) normalizes heterogeneous user inputs (`-fl`, `-id`, `-gnm`, `-gff3/-gtf/-gff`):
1. **Header Sanitization & Minimum Peptide Length Gate (`>= 40 aa`):** FASTA headers are stripped of whitespace suffixes, internal stop asterisks (`*`), and Newick-reserved punctuation; duplicate protein IDs within an input proteome raise an immediate hard error rather than silently overwriting entries. Ultra-short peptide fragments (`< 40` amino acids) are excluded up front because short oligopeptides lack sufficient Shannon information to yield bitscores above random domain noise ($S_{\max} \lesssim 65\text{ bits}$) and produce unstable star topologies under maximum-likelihood inference.
2. **Global Numeric Query Registration (`Query_sequences_id.txt`):** Every accepted query protein across $1 \dots N$ species receives a unique internal numeric identifier `n_<6d_index>@@<taxid>` mapped bijectively to its 3-term taxonomic display name (`Clade--Phylum--Species.ProtID@@taxid`), original `Shortname` (`hid`), source proteome path, `OMAmer` HOG assignment, and functional summary in `Query_sequences_id.txt`. In multi-species runs (`multiseqs`, `multigenomes`), synthetic species prefixes (`s01__` / `A001_`) prevent accession collisions during joint tree inference and are cleanly stripped by `clean_deliverables.py` when publishing per-species `<stem>_dir/` outputs.

#### 8.1.2 Unmasked `BUSCO` `CORE` Extraction and the Built-In Per-Run False-Positive Monitor (`blocks/coregene`)

A foundational methodological weakness of previous HGT pipelines is the absence of an internal, unmasked negative-control calibration within every empirical genome run. Many legacy workflows either pre-mask conserved vertical genes before screening (hiding their true false-positive rate on vertical loci experiencing rate acceleration or incomplete lineage sorting) or report candidate lists with zero per-assembly specificity diagnostics.

`HGTstart v1.0.0` introduces an **Unmasked Conserved `CORE` Negative-Control Architecture** implemented in `blocks/coregene` and `tools/busco.sh`:
1. **Hermetic `BUSCO` Protein-Mode Execution (`tools/busco.sh`):** Given the query organism's NCBI `taxid`, `lib/taxonomy.py` (`resolve_lineage`) walks the patched `nodes.dmp` ancestor chain from species to superkingdom to select the most specific local `BUSCO` `odb10` dataset under `<db>/routinedatabase/lineages/` (with optional `--auto-lineage-euk` fallback). `tools/busco.sh` unsets host `PYTHONPATH`, `PYTHONHOME`, `LD_LIBRARY_PATH`, and `BUSCO_CONFIG_FILE` variables, executing the bundled `BUSCO` runtime in `--offline -m proteins` mode to identify complete conserved marker orthologs (`COREids.txt`).
2. **Cryptographic Reuse Validation (`validate_completed_busco`):** When resuming large multi-hundred-genome campaigns (`--step0-part`), `blocks/coregene` never trusts an existing `busco_<lineage>/` directory blindly. Instead, `validate_completed_busco()` verifies 100% of the marker set against `dataset.cfg`, confirms `input_fasta.st_mtime_ns <= full_table.st_mtime_ns`, cross-checks exact amino-acid sequences inside `busco_sequences/single_copy_busco_sequences/*.faa` against the live input FASTA, verifies summary counts against `short_summary.json`, and locks SHA-256 digests (`input_sha256`, `dataset_config_sha256`, `table_sha256`, `summary_sha256`) into an exclusive write-once receipt `hgtstart.reuse_verified.json`.
3. **Dual-Mode Role of Step-0 `CORE` Loci (`-prefilter off` Unmasked Benchmark vs. `-prefilter on` Production Bypass):**
   - **Default Unmasked Mode (`-prefilter off`, Benchmark & Audit Default):** Step 0 **does not mask or remove** `CORE` proteins from the Step 1 / Step 2 HGT discovery queue. Every `CORE` locus $\mathcal{C}_{\text{CORE}}$ traverses the exact same homology search, MSA trimming, ML tree reconstruction, `nestedin13c` bipartition screening, and `OA` polarity pipeline as the rest of the proteome. Let $\mathcal{H}_{\text{final}}$ denote the set of retained HGT calls in `HGT_final_info.txt`. Evaluating $\mathcal{C}_{\text{CORE}}$ blindly yields an **Internal Empirical False-Positive Rate (`FPR`) Estimator**:
     $$\widehat{\text{FPR}}_{\text{CORE}} = \frac{\left|\mathcal{H}_{\text{final}} \cap \mathcal{C}_{\text{CORE}}\right|}{\left|\mathcal{C}_{\text{CORE}}\right|}$$
     Across the full `HGTstart v1.0.0` cross-domain validation atlas (`1,565` assemblies spanning `Archaeplastida`, `Metazoa`, `Fungi`, `SAR`, `Bacteria`, and `Archaea`), unmasked evaluation achieved **`0 / 80,269` BUSCO `CORE` false positives** ($\widehat{\text{FPR}}_{\text{CORE}} = 0.00000\%$, Wilson 95% upper bound $< 4.8 \times 10^{-5}$). If a user misconfigures `-opt`, supplies an incorrect `-id` taxid, or analyzes a severely contaminated assembly without GFF3 flanks, $\widehat{\text{FPR}}_{\text{CORE}} > 0$ immediately flags the pathology.
   - **Production Acceleration Mode (`-prefilter on`, Early Step-0 `CORE` Bypass):** When `-prefilter on` is enabled for routine large-scale genome or pangenome production campaigns, `lib/family_flow.py` (`cs.load_step0_core_nids`) directly bypasses pure Step-0 `CORE` queries, subgroups, and cross-species orthology units **before** `REvolutionH-tl` BMG orthology splitting, Pfam/vOG `hmmscan`, `MAIN`/`EX` homology search, MSA, and ML tree reconstruction (`reason = 'step0_core_bypass'`, `core_bypass = true`), while strictly **retaining any mixed orthogroup/subgroup that contains one or more non-`CORE` foreground proteins** so divergent xenologs or paralogs sharing a broad root HOG are never dropped. All bypassed counts are logged transparently in `<workdir>/prefilter_summary.json` and `results/prefilter/prefilter_summary.json` (`core_skipped`, `core_skipped_representatives`).
   - **Matched Vertical Baseline for Post-Transfer Domestication (Step 5 in Both Modes):** In both `-prefilter off` and `-prefilter on`, all Step-0 `COREids.txt`, protein FASTA, CDS, and GFF3 coordinate tables remain 100% intact (`COREids.txt` strictly excludes `HGTids.txt`), providing `blocks/codonUsage`, `blocks/intron`, `blocks/compare`, and `blocks/visualization` with an age-anchored, constitutively expressed vertical benchmark inside the exact same host nuclear genome.

#### 8.1.3 Three-Layer Ortholog/Paralog Partitioning (`OMAmer` $\to$ `REvolutionH-tl` `BMG` $\to$ `MMseqs2`) and `buildhog` Shared Pools

In whole-genome (`singlegenome`) and pangenome (`multigenomes`) modes, grouping query proteins across species before homology search and tree building reduces redundant computation by an order of magnitude—but naive sequence clustering (`BLAST`/`MCL`) conflates deep out-paralogs and post-WGD subfamilies, polluting shared search pools with extraneous domains and forcing hundreds of paralogous copies onto overcrowded gene trees.

`HGTstart v1.0.0` (`-clust hog+revolutionhtl`, the production default) resolves orthology and paralogy prior to tree inference through a **three-layer hierarchical decomposition** (`blocks/annotate`, `lib/query_bmg.py`, `lib/query_orthology.py`, and `blocks/buildhog`):

1. **Layer 1 — Single-Load Batch `OMAmer` HOG Assignment (`blocks/annotate`):**
   Legacy pipelines that spawned `32` parallel `omamer search` worker processes per node suffered catastrophic `>300 GB` RAM overflows because each process independently loaded the `~9 GB` HDF5 k-mer table `omamerdb.h5`. `blocks/annotate` eliminates this bottleneck by concatenating the entire query batch into one multi-sequence FASTA, dynamically detecting the platform-specific `omamer` thread ceiling (`_omamer_max_t`: `32` on macOS `v2.1.0`, `24` on Linux HPC `v2.0.3`), loading `omamerdb.h5` **once**, verifying exact 1-to-1 query-to-row conservation (`Counter(actual) == Counter(expected)`), and atomically committing the HOG table via `os.replace()`.
2. **Layer 2 — Within-HOG Best-Match Graph (`BMG`) Speciation/Duplication Splitting (`REvolutionH-tl 2.0.1`):**
   Whenever an `OMAmer` HOG spans $\ge 2$ distinct query `taxid`s, `lib/query_bmg.py` executes an isolated within-HOG all-vs-all `DIAMOND` search (fixing effective database size to the HOG's exact amino-acid residue total, $E \le 10^{-5}$, identity $\ge 25\%$, bidirectional coverage $\ge 50\%$) and constructs a directed **Best-Match Graph (`BMG`)** analyzed via `REvolutionH-tl 2.0.1` (`target-length` score normalization, `0.95` best-hit tolerance window). Internal nodes of the inferred event tree are typed as **`S` (speciation)** or **`D` (duplication)**. Cutting at `D` edges partitions the broad HOG into maximal **`S`-connected orthologous units**—cleanly separating ancient pre-transfer out-paralogs and post-WGD duplicate subfamilies into independent tree units (`results/query_orthology/members.tsv` and `gene_trees.tsv.gz`) without splintering true cross-species orthologs!
3. **Layer 3 — High-Identity Representative Projection & Two-Stage `Pfam` `GA`/Bias-Filtered `scandb` (`blocks/buildhog`):**
   Within each orthologous unit, `MMseqs2` clusters near-identical species copies ($\ge 90\%$ identity, $\ge 95\%$ bidirectional coverage within the `0.95` species window) and selects up to `2` sequence representatives (`groups.tsv`). `blocks/buildhog` then constructs the family's shared reference search library (`search_db.faa` / `scandb`) by querying **only the subgroup representatives' domains** (preventing rare domain fusions on peripheral paralogs from polluting the shared pool):
   - **Two-Stage `Pfam` Filtering (`parse_pf_pool` in `blocks/buildhog`, lines 97–164):** Every `hmmscan --tblout` domain match against `Pfam.hmm` must pass **three** simultaneous query-side gates:
     $$E_{\text{full}} \le 10^{-5}, \qquad S_{\text{dom}} \ge \text{GA}(\text{Pfam\_acc}), \qquad B_{\text{dom}} \le S_{\text{dom}}$$
     where $\text{GA}(\text{Pfam\_acc})$ is the curated per-family domain Gathering Threshold loaded from `idx/pfam_ga.tsv`, and $B_{\text{dom}} > S_{\text{dom}}$ (`filtered_bias`) eliminates low-complexity compositional-bias false positives (e.g., coiled-coil or Pro/Gly-rich repeats) where HMMER's null2 composition bias correction exceeds the alignment score itself!
   - **Tri-Index Union (`pfidx` $\cup$ `hogidx` $\cup$ `vogidx`):** `buildhog` retrieves all reference `NID`s matching the surviving Pfam keys (`pfidx.gz` via BGZF random seek) and the family's `OMAmer` HOG (`hogidx.gz`). If—and only if—both `Pfam` and `HOG` yield zero hits, `buildhog` triggers a whole-group viral fallback scan against `routinedatabase/pfam/viruses.hmm` (`parse_vog_pool`, $E \le 10^{-5}$, querying `vogidx`) before routing remaining unannotated proteins to the `EX` orphan cascade.

---

### 8.2 High-Throughput Multi-Index Homology Search Cascade and Taxonomic Hit Partitioning

#### 8.2.1 Memory-Mapped `MMseqsData` Reader and the Three-Stage `EX` Cascade (`blocks/exsearch` & `lib/ex_search.py`)

For query families lacking `MAIN` (`Pfam`/`HOG`/`vOG`) annotations—or when complementing `MAIN` pools with unannotated taxonomic diversity from `exclude/subdb/`—`blocks/exsearch` invokes `lib/ex_search.py` (`PARAMETERS` v7). Searching millions of orphan proteins across all `124` active taxonomic buckets (`28,727,259` raw `EX` records: `24,700,452` Bacteria, `518,253` Archaea, `3,400,274` Eukaryota, `108,259` Viruses, and `21` unresolved) naively would dominate total pipeline wall-clock time. `lib/ex_search.py` accelerates orphan homology discovery by an order of magnitude while preserving **exact full-bucket formal alignment statistics** through a three-stage numeric cascade:

```text
================================================================================
ALGORITHM 8.1: Three-Stage Numeric EX Homology Cascade (lib/ex_search.py v7)
================================================================================
INPUT:  Query FASTA Q, validated EX DB D, formal engine E in {mmseqs, diamond, blastp}
PARAMS: recovered_s = 6, recovered_kmer = 5, recovered_candidate_evalue = 100.0,
        recovered_evalue = 1e-5, recovered_max_seqs = 200000,
        residual_min_ungapped_score = 15, residual_max_seqs = 200000,
        formal_evalue = 1e-5, query_batch_size = 4

STAGE 1 — EXHAUSTIVE MSA-PROFILE FAMILY GATE (gate()):
  1. Create zero-copy symlink view of ex_profiles_v1/profiles (MMseqs dbtype == 2)
     EXCLUDING adjacent .idx k-mer tables to force official exhaustive profile mode.
  2. In batches of 250 queries, run:
       mmseqs search qdb profile_view res tmp --exhaustive-search 1 -s 6 -k 5 \
         -e 100 --max-seqs 200000
  3. Dual-threshold family routing per query q:
     • Retrieval set F_cand(q)  <- { EXF_id : E_reported <= 100.0 }
     • Classification F_cls(q)  <- { EXF_id : E_reported <= 1e-5 } (unique best -> OGFamily)
     • Hard completeness guard: if |hits(q)| >= 200000, ABORT with RuntimeError
       (never silently publish a truncated family gate!).

STAGE 2 — PER-BUCKET UNGAPPED RESIDUAL SCREEN + SQLITE FAMILY EXPANSION:
  Sort queries by F_cand(q) to maximize candidate overlap in batches of 4 (B_m).
  For each phylum bucket b in ex_search_manifest.json (parallel across buckets):
    1. Screen residual unclustered sequences (family == 0):
         mmseqs ungappedprefilter qdb ex_search_v1/<b>/residual pref \
           --min-ungapped-score 15 --max-seqs 200000
       Map hit indices -> original dense numeric keys R_b(q) via residual_source_keys.u32.
    2. Expand qualified family members M_b(q) from mapping/<b>.sqlite:
         SELECT family, source_key FROM records WHERE family IN F_cand(q)
    3. Form exact numeric candidate set C_b(q) = M_b(q) U R_b(q).

STAGE 3 — ZERO-COPY SUBDB VIEW & FORMAL ENGINE SCORING WITH INVARIANT --dbsize:
  For each 4-query batch B_m with U = Union_{q in B_m} C_b(q) != empty:
    1. Materialize zero-copy numeric sub-database preserving original source keys:
         mmseqs createsubdb keys.txt search/subdb/sub_<b>.faa.mmseqs subset --subdb-mode 1
    2. Dynamic hit cap: k_b = min(max(50, N_raw(b) // 10), 10000).
    3. Execute user's selected formal engine E with EXACT FULL-BUCKET EFFECTIVE SIZE:
       • If E == mmseqs:  ungappedprefilter(qdb, subset) -> align(qdb, FULL_DB, -e 1e-5 -a 1)
       • If E == diamond: diamond blastp --sensitive -e 1e-5 -k k_b --dbsize Residues(b)
       • If E == blastp:  blastp -evalue 1e-5 -max_target_seqs k_b -dbsize Residues(b)
    4. Filter batch hits strictly to nid_key in C_b(q) and emit <root>/<q>/<b>.tsv.
================================================================================
```

> **Mathematical Note (Why Stage 3 Preserves Exact Full-Database E-Values):** A subtle statistical bug in many two-stage cascade pipelines is computing final E-values against the *reduced candidate FASTA* rather than the original database size $M_{\text{residues}}(b)$, which artificially deflates $E = K \cdot m \cdot M \cdot e^{-\lambda S}$ by $10^2\text{--}10^4\times$ and distorts $\text{AI} = \log_{10}(E_{\text{in}}) - \log_{10}(E_{\text{out}})$. In Algorithm 8.1, `MMseqs2` runs `align` directly against `FULL_DB` (referencing `subset` keys without renumbering), while `DIAMOND` and `BLASTP` explicitly pass `--dbsize meta['residues']` / `-dbsize meta['residues']` recorded from the conserved full phylum bucket! Thus, every hit's bitscore and E-value are identical to an exhaustive full-phylum formal search.

#### 8.2.2 Phylogeny-Coupled 3-Set Taxonomic Partitioning (`Self/Skip`, `Ingroup`, `Outgroup`)

In Generation 2 BLAST-only tools, homology hits are partitioned into `Ingroup` and `Outgroup` using a fixed user-supplied taxonomic cut-rank (for instance, skipping the host genus or order and treating the host kingdom as `Ingroup`), completely divorced from any phylogenetic tree. That fixed-rank approximation fails whenever: (a) a horizontal transfer occurred into the common ancestor of an entire order, class, or phylum (so co-descendant recipients inside the host kingdom contaminate `Ingroup` and erase `AI`/`hU` unless the user manually guesses the exact ancestral transfer rank!), or (b) multiple paralogs or domain-only hits appear in BLAST tables that do not even align onto the gene tree.

`HGTstart v1.0.0` solves both problems by evaluating its directional metrics **on the homologs present on the reconstructed gene tree**, dynamically coupled to each candidate nested bipartition (`HgtInfo` in `blocks/nestedin13c_src/hgt.c`, lines 405–705, and mirrored during pre-tree taxonomic ladder surveys in `lib/prefilter`):

Let $\mathcal{L}(T)$ denote the set of all terminal leaf sequences on gene tree $T$ containing focal query $q$. For any evaluated nested candidate split at `NodeLevel` $\ell$, $\mathcal{L}(T)$ is partitioned into four mutually exclusive subsets (three active comparison sets plus uninvolved distant leaves):

1. **`skip` ($\mathcal{S}_\ell$, Candidate Receptor Clade + Query Exclusion):**
   Contains all co-nested recipient-clade homologs (`real_receptor` / `optional_seqs`) that cluster monophyletically with $q$ inside the transferred clade. Together with $q$ itself, $\mathcal{S}_\ell \cup \{q\}$ defines the observed **Receptor Clade**, whose taxonomic lowest common ancestor in the patched `nodes.dmp` DAG is:
   $$A_{\text{rec}} = \text{LCA}_{\text{tax}}\!\left(\mathcal{S}_\ell \cup \{q\}\right)$$
   Represented root-first as the lineage vector `ancestor_of_receptor` $= (r_0 = 1, r_1, \dots, r_{m-1}, r_m = A_{\text{rec}})$. All sequences in $\mathcal{S}_\ell$ (sorted by ascending E-value) are reported in column `MSMH_IN` of `HGT_final_info.txt`, and **all** members of $\mathcal{S}_\ell \cup \{q\}$ are excluded from `ingroup` so that shared post-transfer vertical descendants never penalize their own ancestral acquisition!
2. **`outgroup` ($\mathcal{O}_\ell$, Candidate Donor Clade):**
   Contains all tree leaves belonging to the nested foreign donor clade (`real_donor` / `donor_seqs`, $|\mathcal{O}_\ell| \ge \texttt{-mdn}$). Its lowest-E-value sequence is reported as **`MSMH_OUT`** (`out_name`).
3. **`ingroup` ($\mathcal{I}_\ell$, Background Vertical Relatives):**
   Constructed dynamically by `hgtinfo_find_ingroup()` (`hgt.c`, lines 662–698): a tree leaf $v \in \mathcal{L}(T)$ enters $\mathcal{I}_\ell$ if and only if $v \notin \mathcal{S}_\ell \cup \{q\}$ **and** $v$'s root-first taxonomic lineage shares the first $m - 1$ ancestral nodes $(r_0, r_1, \dots, r_{m-1})$ immediately above the receptor clade LCA $A_{\text{rec}}$:
   $$\mathcal{I}_\ell = \Big\{\, v \in \mathcal{L}(T) \setminus (\mathcal{S}_\ell \cup \{q\}) \;\Big|\; \text{Parent}_{\text{tax}}(A_{\text{rec}}) \in \text{Ancestors}_{\text{tax}}(v) \,\Big\}$$
   Biologically, $\mathcal{I}_\ell$ captures all *non-transferred sister lineages within the host's parent taxonomic clade* (for example, if a transfer occurred at the base of `Brassicaceae`, $A_{\text{rec}} = \text{Brassicaceae}$, $\mathcal{S}_\ell$ holds all transferred `Brassicaceae` orthologs, and $\mathcal{I}_\ell$ automatically collects vertical homologs in sister `Malvids` / `Streptophyta` / `Viridiplantae`!).

---

### 8.3 Exact Mathematical Formulations of `AI`, `hU`, `hBL`, Consensus Hit Support (`CHE`, `CHS`, `CHBL`), Empty-Ingroup Baseline & Orphan Rescue, and the Lossless Tree-Pruning Theorem

#### 8.3.1 Exact Equations of the Six Phylogeny-Coupled Directional Metrics (`hgt.c`)

For focal query $q$ and candidate level $\ell$ with vertical ingroup set $\mathcal{I}_\ell$ and foreign donor outgroup set $\mathcal{O}_\ell$, let $E(q, v) \ge 0$ and $S(q, v) \ge 0$ denote the round-2 homology search E-value and bit-score (`_2refseq_merged`) between $q$ and leaf $v$, and let $B(q, v) = d_T(q, v) \ge 0$ denote the exact patristic branch-length distance (in amino-acid substitutions per site) along the edges of ML gene tree $T$ computed by breadth-first tree traversal (`distances()` in `phylo.c`, lines 164–192).

Define the six setwise extrema over finite observed values in $\mathcal{I}_\ell$ and $\mathcal{O}_\ell$:

$$E_{\text{in}} = \min_{v \in \mathcal{I}_\ell} E(q, v), \qquad S_{\text{in}} = \max_{v \in \mathcal{I}_\ell} S(q, v), \qquad B_{\text{in}} = \min_{v \in \mathcal{I}_\ell} d_T(q, v)$$

$$E_{\text{out}} = \min_{v \in \mathcal{O}_\ell} E(q, v), \qquad S_{\text{out}} = \max_{v \in \mathcal{O}_\ell} S(q, v), \qquad B_{\text{out}} = \min_{v \in \mathcal{O}_\ell} d_T(q, v)$$

When both $\mathcal{I}_\ell$ and $\mathcal{O}_\ell$ contain finite observations, `hgtinfo_calculate()` (`blocks/nestedin13c_src/hgt.c`, lines 701–863) computes three primary directional contrast indices and three consensus distribution indices (each rounded to 2 decimal places via `round2`):

1. **Alien Index (`AI`, Log-10 E-Value Contrast):**
   $$\text{AI} = \operatorname{round}_2\!\Big(\log_{10}\!\left(E_{\text{in}} + 10^{-200}\right) - \log_{10}\!\left(E_{\text{out}} + 10^{-200}\right)\Big)$$
   Here $\varepsilon_E = 10^{-200}$ prevents IEEE-754 double-precision underflow when alignments achieve `E = 0.0` ($\log_{10}(10^{-200}) = -200$). Note that `HGTstart` uses **base-10 logarithms** ($\log_{10}$, not natural $\ln$), so $\text{AI} = +10.0$ signifies directly that the best donor-clade hit achieves an E-value **10 orders of magnitude** smaller ($10^{-10}\times$) than the best vertical ingroup relative.

2. **HGT Bit-Score Support Margin (`hU`):**
   $$\text{hU} = \operatorname{round}_2\!\left(S_{\text{out}} - S_{\text{in}}\right)$$
   Because Karlin–Altschul bit-scores $S = (\lambda S_{\text{raw}} - \ln K)/\ln 2$ depend solely on the scoring matrix (`BLOSUM62`) and pairwise alignment residues—independent of database residue count $M$ and immune to `E = 0.0` saturation at `~180` identical residues—$\text{hU}$ retains linear discriminative power even on long proteins (`> 600 aa`) where both $E_{\text{in}}$ and $E_{\text{out}}$ underflow to `0.0` (yielding $\text{AI} = 0.0$ despite $S_{\text{out}} = 1,100$ vs $S_{\text{in}} = 650 \implies \text{hU} = +450.0$!).

3. **Normalized Patristic Branch-Length Contrast (`hBL`):**
   $$\text{hBL} = \operatorname{round}_2\!\left(100 \times \frac{B_{\text{in}} - B_{\text{out}}}{B_{\text{in}} + B_{\text{out}} + 10^{-6}}\right) \in (-100,\, +100]$$
   Unlike `AI` and `hU`, which measure pairwise `BLOSUM62` local-alignment similarity, `hBL` measures **phylogenetic substitution proximity** directly on the trimmed maximum-likelihood gene tree (`LG` rate matrix), correcting for multiple hits at saturated sites. Positive $\text{hBL}$ confirms that $q$ sits closer in patristic tree distance to the donor clade than to any vertical ingroup relative (for example, $B_{\text{out}} = 0.45$ vs $B_{\text{in}} = 0.55 \implies \text{hBL} = +10.0$; $B_{\text{out}} = 0.98$ vs $B_{\text{in}} = 1.00 \implies \text{hBL} = +1.0$).

4. **Strict Directional Consensus Hit Support Percentages (`CHE`, `CHS`, `CHBL`):**
   Single-extremum metrics (`AI`, `hU`, `hBL`) can be fooled if a single misannotated contaminant sequence inside a `50`-member donor clade happens to share high similarity with $q$, while the remaining `49` donor sequences are distant (`S < S_in`). `calc_ch()` (`hgt.c`, lines 639–659) guards against single-sequence database leaks by measuring the **percentage ($0\text{--}100\%$) of finite observed `outgroup` leaves that strictly outperform the single best `ingroup` extremum**:
   $$\text{CHE} = \operatorname{round}_2\!\left(100 \times \frac{\left|\left\{v \in \mathcal{O}_\ell^{\text{obs}} : E(q, v) < E_{\text{in}}\right\}\right|}{\left|\mathcal{O}_\ell^{\text{obs}}\right|}\right)$$
   $$\text{CHS} = \operatorname{round}_2\!\left(100 \times \frac{\left|\left\{v \in \mathcal{O}_\ell^{\text{obs}} : S(q, v) > S_{\text{in}}\right\}\right|}{\left|\mathcal{O}_\ell^{\text{obs}}\right|}\right)$$
   $$\text{CHBL} = \operatorname{round}_2\!\left(100 \times \frac{\left|\left\{v \in \mathcal{O}_\ell^{\text{obs}} : d_T(q, v) < B_{\text{in}}\right\}\right|}{\left|\mathcal{O}_\ell^{\text{obs}}\right|}\right)$$
   where $\mathcal{O}_\ell^{\text{obs}}$ is the subset of $\mathcal{O}_\ell$ with finite observed values. Notice two critical mathematical properties enforced in `v1.0.0`:
   - `calc_ch()` **never flips direction** when the ingroup extremum outperforms the outgroup (if no outgroup member beats $S_{\text{in}}$, $\text{CHS} = 0.0\%$, never $100\%$).
   - In `lib/thresholds.py` (`METRIC_CUTOFF_POLICY = 'finite-inclusive-zero-active-v1'`), `-minCH` gates the sequence-consensus pair **`min(CHE, CHS) >= minCH`** while keeping `CHBL` strictly diagnostic, because a single accelerated branch inside a large prokaryotic donor clade can depress `CHBL` without impugning unanimous sequence-level homology (`CHE = 100%`, `CHS = 100%`). Furthermore, all lower bounds (`-minAI`, `-minHU`, `-minHBL`, `-minCH`) are **finite, inclusive, and active at zero**: missing (`NA`) or non-finite values always fail, and negative `hBL` is floored at `0.0` when tested against `-minHBL 0` (so `-minHBL > 0`, e.g. `-minHBL 1`, strictly requires positive patristic proximity $B_{\text{out}} < B_{\text{in}}$).

#### 8.3.2 The Empty-Ingroup Orphan Paradox, Native No-Hit Baseline, and `OrphanAIPseudocount` Rescue

Consider a genuinely novel prokaryotic metabolic enzyme transferred horizontally into *Arabidopsis thaliana* (or into the ancestor of land plants) from a soil *Bacillus* donor, where **no ancestral vertical homolog ever existed in eukaryotes** (`de novo` cross-domain innovation). On the reconstructed ML gene tree:
- `skip` ($\mathcal{S}_\ell$) contains the recipient plant ortholog(s);
- `outgroup` ($\mathcal{O}_\ell$) contains dozens of bacterial donor homologs with $E_{\text{out}} = 10^{-85}$ and $S_{\text{out}} = 310\text{ bits}$;
- **`ingroup` ($\mathcal{I}_\ell$) is mathematically empty ($\mathcal{I}_\ell = \emptyset$, `h->ingroup.len == 0`)**, because zero non-transferred eukaryotic relatives exist anywhere on the tree!

In legacy HGT detectors (and when empty-ingroup handling is disabled), an empty $\mathcal{I}_\ell$ leaves $E_{\text{in}}, S_{\text{in}}, B_{\text{in}}$ undefined (`NA`), causing `AI(CHE) = NA(NA)` and silently discarding the purest `de novo` horizontal acquisitions in the genome! Across our controlled whole-proteome ablation benchmark (Panel E of the empirical validation atlas), disabling empty-ingroup handling (`No Orphan` regime) **collapses HGT recall by `9.2×`** (`12.6%` $\to$ `1.4%`)!

`HGTstart v1.0.0` eliminates this `9.2×` recall collapse through a rigorous two-tier empty-ingroup architecture:

1. **Native C Empty-Ingroup Baseline (`hgt.c`, lines 709–765, `v1.0.0` Default):**
   Whenever `h->ingroup.len == 0` (after excluding `skip` and `query`) **and** `outgroup` possesses finite empirical homology observations (`out_name != "NA"` and `isfinite(out_ev)`), `nestedin13c` natively substitutes the exact Karlin–Altschul **null no-hit boundary values** for the absent vertical ingroup—namely expected random hit count $E_{\text{in}}^{(0)} = 1.0$, null bit-score $S_{\text{in}}^{(0)} = 0.0\text{ bits}$, and maximal relative patristic contrast $B_{\text{in}}^{(0)} \to \infty$:
   $$\text{AI}_{\text{orphan}} = \operatorname{round}_2\!\Big(\log_{10}\!\left(1.0 + 10^{-200}\right) - \log_{10}\!\left(E_{\text{out}} + 10^{-200}\right)\Big) = \operatorname{round}_2\!\Big(-\log_{10}\!\left(E_{\text{out}} + 10^{-200}\right)\Big)$$
   $$\text{hU}_{\text{orphan}} = \operatorname{round}_2\!\left(S_{\text{out}} - 0.0\right) = \operatorname{round}_2(S_{\text{out}}), \qquad \text{hBL}_{\text{orphan}} = 100.0, \qquad \text{CHBL}_{\text{orphan}} = 100.0$$
   $$\text{CHE}_{\text{orphan}} = 100 \times \frac{\left|\{v \in \mathcal{O}_\ell^{\text{obs}} : E(q, v) < 1.0\}\right|}{\left|\mathcal{O}_\ell^{\text{obs}}\right|}, \qquad \text{CHS}_{\text{orphan}} = 100 \times \frac{\left|\{v \in \mathcal{O}_\ell^{\text{obs}} : S(q, v) > 0.0\}\right|}{\left|\mathcal{O}_\ell^{\text{obs}}\right|}$$
   Notice how naturally these boundary values interact with `M1–M4` thresholds: an orphan candidate with a weak spurious outgroup hit ($E_{\text{out}} = 10^{-6}, S_{\text{out}} = 22$) yields $\text{AI}_{\text{orphan}} = 6.0, \text{hU}_{\text{orphan}} = 22.0$ and is cleanly rejected under `M3` (`-minAI 10 -minHU 25`), whereas a bona fide bacterial transfer ($E_{\text{out}} = 10^{-45}, S_{\text{out}} = 165$) yields $\text{AI}_{\text{orphan}} = 45.0, \text{hU}_{\text{orphan}} = 165.0$ and passes metric screening to face mandatory GFF3 syntenic flank verification!

2. **Explicit Audit & Legacy-Table `OrphanAIPseudocount` Rescue (`lib/orphan_ai.py`):**
   When re-filtering historical candidate tables produced before the native C baseline (or when explicitly auditing orphan pseudocounts via `--orphan-ai-pseudocount`, `POLICY = 'orphan-ai-pseudocount-ein1-v2'`), `lib/orphan_ai.py` enforces **five strict safety gates** before rescuing any `AI = NA` candidate:
   - `AI` must literally equal `NA` (any finite `AI < 0` row has real vertical ingroup homologs beating the donor and is **never** touched);
   - All metric rejection flags must belong exclusively to `_RESCUABLE_MISSING` (`missing_or_nonfinite_{AI,CHE,HU,CHS,HBL,CHBL}`);
   - `MSMH_OUT` must belong to an allowed exogenous microbial donor domain (`--orphan-ai-donor-domains`, default `Bacteria,Archaea,Fungi,Viruses`) and pass `_has_self_clade_msmh_out == False`;
   - Raw BLAST/MMseqs2 evidence (`_2refseq_merged`) must verify $E_{\text{out}} \le \tau_{E,\max}$ (`--orphan-ai-max-eout`, default $10^{-10}$, guaranteeing $\text{PseudoAI} \ge 10.0$);
   - Rescued candidates are logged to `HGT_orphan_ai_rescue.tsv`, tagged in column `OrphanAIPseudocount`, must satisfy all active `-minAI/-minHU/-minHBL/-minCH` thresholds, and **cannot bypass genomic flank filtering** (`--nofilter` never retains a rescued orphan row!).

#### 8.3.3 The Two-Round Prefilter and `--prefilter-min-hu` (`-pfhu`) Lossless Tree-Pruning Theorem

In whole-proteome eukaryotic or prokaryotic campaigns, `85–95%` of host genes are purely vertical loci whose top homologs inside the host kingdom vastly outscore any foreign domain ($S_{\text{in}} \gg S_{\text{out}}$, $\text{hU} \ll 0$). Constructing 250-tip `MAFFT`/`FAMSA` alignments and `FastTree`/`IQ-TREE` phylogenies for tens of thousands of strongly vertical genes wastes substantial CPU time—yet any pre-tree sequence filter risks dropping genuine HGTs if its pre-tree score underestimates the post-tree `nestedin13c` score!

`lib/prefilter` and `lib/early_prefilter.py` (`POLICY = 'main-ex-before-pool-v2-species'`, enabled via `-prefilter on -pfhu <num> -pfai <num> -pfchs <num>`, with default `-pfhu 60`, `-pfai 10`, `-pfchs 80`) solve this problem via **Taxonomic Ladder Surveying + Exact Database-Size Interval Propagation**:

> **Mathematical Theorem 8.1 (Lossless Bit-Score Margin & Bounded-AI Tree Pruning):**
> Let $q$ be a query protein searched in Round 1 against the complete `MAIN` (`scandb`) and `EX` (`ex_search`) reservoirs using formal alignment scoring. Let $\mathcal{T}_{\text{ladder}}(q) = \{(\mathcal{S}_r, \mathcal{I}_r)\}_{r=1}^R$ denote the complete ascending sequence of taxonomic rank boundaries from the query species up to the domain/superkingdom boundary (`survey_levels`).
> 1. **Bit-Score Database-Size Invariance:** Because pairwise bit-scores $S(q, v)$ depend solely on the alignment pair $(q, v)$ and scoring matrix—invariant to bucket partitioning and independent of tree topology—for any post-tree nested split whose sampled tree leaves $\mathcal{L}(T)$ are drawn from the Round-1 hit universe $\mathcal{U}(q)$ with $\mathcal{I}_\ell \subseteq \mathcal{I}_{r^*}$ and $\mathcal{O}_\ell \subseteq \mathcal{O}_{r^*}$, if the Round-1 upper bound satisfies $\max_{r} \text{hU}_{\text{ladder}}^{(r)}(q) < \tau_{\text{hU}}$ on a two-sided informative species split (or pure ingroup $S_{\text{out}} = 0$), $q$ cannot achieve a pure exogenous donor advantage $\ge \tau_{\text{hU}}$ at that taxonomic boundary.
> 2. **Exact `AI` Interval Bounding Across Unnormalized Bucket E-Values (`early_prefilter.py`, lines 124–133):** When Round-1 hits combine searches across buckets of unknown or differing residue counts $M_b \in [1, 2^{64}]$, raw E-values scale linearly with database size ($E_{\text{true}} / M_{\text{true}} \in [E_{\text{raw}} / 2^{64},\, E_{\text{raw}}]$). `early_prefilter.py` propagates exact analytical interval bounds $[\text{AI}_{\text{low}}, \text{AI}_{\text{high}}]$:
>    $$\text{AI}_{\text{low}} = \log_{10}\!\left(\frac{E_{\text{in}}}{2^{64}} + \varepsilon\right) - \log_{10}\!\left(E_{\text{out}} + \varepsilon\right), \qquad \text{AI}_{\text{high}} = \log_{10}\!\left(E_{\text{in}} + \varepsilon\right) - \log_{10}\!\left(\frac{E_{\text{out}}}{2^{64}} + \varepsilon\right)$$
>    A query is rejected (`decision = 'reject'`) **only** when $\text{AI}_{\text{high}} < \tau_{\text{AI}}$ (or when `winner == 'INGROUP'` / `hU < pfhu` across all ladder levels with verified two-sided species evidence). Whenever the uncertainty interval straddles the cutoff ($\text{AI}_{\text{low}} < \tau_{\text{AI}} \le \text{AI}_{\text{high}}$) or species evidence on either side is incomplete (`insufficient_species_on_one_or_both_sides`), `early_prefilter.py` conservatively emits `decision = 'unresolved'` and **forwards the gene to full Step 1 tree construction**!

Empirically (Panel E of the `HGTstart` benchmark suite), enabling Step-1 prefiltering at `-pfhu 60` (`--prefilter-min-hu 60`) combines **Stage-0 pure-`CORE` early bypass** (`reason = 'step0_core_bypass'`, eliminating `hmmscan`, `MAIN`/`EX` alignment, and tree inference for 100%-`CORE` subgroups while safeguarding mixed `CORE`+non-`CORE` HOGs and recording `core_skipped` in `prefilter_summary.json`) with **Round-1 taxonomic-ladder pruning** of non-informative vertical trees, achieving **`0.0%` loss in downstream recall or $F_1$** (`0` false positives on Vertebrata `T06`). Saved `.prefilter.json` receipts also support instant in-memory threshold replay and bidirectional `-prefilter on` $\leftrightarrow$ `-prefilter off` incremental retuning via `re_evaluate_record()` (`reconcile_prefilter_retune` / `--prefilter-from-off` / `--trees-from-off`) without re-running `DIAMOND` or `MMseqs2` on unaffected families.

---

## Chapter 9: Step 2 & Step 3 — Syntenic Host-Flank Gatekeepers (`native`), Cobiont Decontamination, Phylogenetic Reconstruction (`buildtree`), and Outgroup-Assisted Polarity (`nestedIn13` / `inferHGT` / `auTest`)

Even when a candidate protein exhibits strong sequence similarity to an exogenous clade ($\text{AI} \gg 10, \text{hU} \gg 25$) and nests deeply inside a bacterial or fungal branch on a gene tree, **tree topology alone cannot distinguish a bona fide chromosomal HGT integrated into the host nuclear genome from an unintegrated microbial cobiont scaffold co-assembled during whole-genome shotgun sequencing**—nor can an unrooted gene tree distinguish an *incoming* acquisition (`asReceptor`) from an *outgoing* reverse donation (`asDonor`).

Chapter 9 documents the two decisive structural and phylogenetic engines of `HGTstart v1.0.0`: **Step 2 (`genomic_context.py`, `contig_flanks.py`, `hgt_context_filter.py`, `flank_votes.py`, `plant_coverage_gate.py`)**, which proves physical chromosomal integration across assembly gaps and cobiont chimeras; and **Step 3 (`buildtree`, `blocks/native/*/nestedin13c` [`nestedin13c_src/*`], `inferHGT`, `auTest`)**, which reconstructs balanced multi-kingdom maximum-likelihood phylogenies, resolves transfer polarity via Minimal Ancestor Deviation (`MAD`) and Local-Spine Outgroup-Assisted (`OA`) rooting, and formally tests the vertical-monophyly null hypothesis $H_0$ via constrained `IQ-TREE RELL --au-test`.

---

### 9.1 Step 2 Genomic Context & Anti-Contamination Gatekeepers: `GFF3` Locus Indexing, `-flank-n` Synteny Rules, Cobiont Purity, `100-N` Chimera Detection, and Coverage Gates

#### 9.1.1 Isoform-Invariant `GFF3`/`GTF` Physical Coding-Locus Indexing (`lib/genomic_context.py`)

Real-world eukaryotic genome annotations (RefSeq, Ensembl, Phytozome, JGI, Augustus/BRAKER3) vary wildly in structural conventions: some encode 3-level `gene` $\to$ `mRNA` $\to$ `CDS` hierarchies with URL-escaped `ID=`/`Parent=` tags; others provide flat `GTF` `CDS` lines linked only by `gene_id "..." ; transcript_id "..."`; and heavily annotated model genomes often list `5–15` alternative splice isoforms per physical locus alongside non-coding `lncRNA`, `tRNA`, `rRNA`, and `snoRNA` genes.

If a flanking-gene filter naively counted FASTA records or GFF `mRNA` rows along a chromosome:
1. A single native host gene with `3` splice isoforms adjacent to an HGT candidate would falsely satisfy `-flank-n 3` using only **one** physical neighbor!
2. Non-coding `tRNA`/`rRNA` genes (which produce zero protein BLAST hits) or anonymous short ORFs (`< 40 aa`) would either block flanking checks or falsely trigger outward jumps.
3. Duplicate IDs appearing across unplaced alleles or multi-file `multigenomes` inputs (`Chr1` in Species A colliding with `Chr1` in Species B) would corrupt chromosomal synteny lookups.

`lib/genomic_context.py` (`FLANK_LOCUS_POLICY = 'cds-protein-id-min40-outward-v2'`) eliminates every one of these failure modes through a deterministic **Directed Acyclic Graph (`DAG`) Locus Resolver** (`_chrom_loci` and `_assemble`, lines 88–263):
- **Cycle-Checked Transcript-to-Gene Ancestry Resolution:** Every `CDS` and transcript record recursively resolves its `Parent`, `transcript_id`, and `gene_id` pointers to root physical gene anchors (`resolve_record` with explicit cycle detection `if token in stack: raise ValueError`), stripping producer prefixes (`gene:`, `transcript:`, `protein:`, `cds:`) while preserving exact aliases.
- **Strict Protein-Coding Locus Filtering:** Exon lines never spawn separate loci, and RNA-only genes (`ncRNA`, `tRNA`, `rRNA`, `lncRNA`, `pseudogene` lacking `CDS` `protein_id`) are excluded before coordinate ordering. Every surviving physical locus $L_{c,p}$ ($p = 1, 2, \dots, N_c$ sorted strictly by 1-based genomic `(start, end, strand)` independent of GFF file order) bundles **all** of its splice isoforms `position_proteins[c][p]` into **one** countable physical unit!
- **Multi-Species Namespace Isolation & Global Ambiguous-ID Quarantining:** In `multiseqs` and `multigenomes` runs, `read_merged_gene_locations()` namespaces scaffolds as `annotation<k>::<scaffold>` while preserving original labels in `chrom_labels`. Any protein or gene alias occurring at $>1$ physical locus (`len(occurrences[alias]) > 1`) is placed into `ambiguous_ids` and removed from global lookup maps so that trans-spliced or duplicated IDs can never fabricate a syntenic neighbor on the wrong contig.

#### 9.1.2 `>=10-N` / `100-N` Scaffolding-Gap Chimera Splitting and Circular Replicon Wrapping (`lib/contig_flanks.py`)

A notorious source of HGT false positives in draft scaffolded assemblies (especially Hi-C, mate-pair, or optical-map scaffolds) is **scaffolding chimerism**: an assembly scaffolder joins a short `3 kb` bacterial cobiont contig to a `5 MB` host eukaryotic chromosome across a `100-N` (`NNNN...`) scaffolding gap! On the GFF3 coordinate axis, the bacterial gene now appears immediately adjacent to a bona fide eukaryotic chromosomal gene—fooling any GFF3-only synteny tool that ignores the underlying nucleotide `.fna` sequence.

`lib/contig_flanks.py` (`MARKER = '##hgtstart-flank-contigs-v1 '`, invoked automatically via `--prefilter-flanks` or Step 0/2 context preparation) severs chimeric scaffold linkages directly at the nucleotide level:

1. **Exact `>= 10-N` Contig Interval Partitioning (`genome_intervals`, lines 9–33):**
   Streaming the raw genome FASTA (`-gnm`) in binary mode (handling arbitrary line wrapping and mixed-case `N`/`n`), `genome_intervals(path, gap_n=10)` compiles the pattern `[Nn]{10,}` and extracts every 1-based inclusive gap interval $[a_g, b_g]$ of **10 or more consecutive ambiguous bases** (catching standard `10-N`, `50-N`, and NCBI `100-N` scaffolding gaps alike).
2. **Cryptographic Context Binding (`contigs.json` + `context.gff3`):**
   `contig_flanks.annotate()` serializes scaffold lengths, gap intervals, and GFF3 `region` circularity flags (`Is_circular=true`) into `contigs.json`, computes `SHA256(contigs.json)`, and prepends `##hgtstart-flank-contigs-v1 contigs.json <sha256>` to `context.gff3`. Any subsequent mutation of genome coordinates invalidates the SHA-256 stamp and aborts rather than reading stale contig splits.
3. **Sub-Scaffold Segment Isolation & Circular Replicon Origin Rotation (`partition`, lines 82–113):**
   Using binary search (`bisect_left`) over gap endpoints, every chromosome `chrom` is split into physically contiguous, gap-free **contig segments** `contig_groups[chrom]`:
   - Any gene annotation whose `[start, end]` span physically straddles an `>= 10-N` assembly gap (`gaps[seg][0] <= hi`) is isolated into its own 1-gene blocked singleton `(pos,)` (`contig_gap_loci`), preventing chimeric gap-spanning gene models from borrowing neighbors from either side!
   - Outward flanking scans (`outward()`) operate **strictly inside the focal gene's gap-free contig segment**—so a `100-N` scaffolding gap acts as a hard physical wall (`code = 3`, contig boundary)!
   - Conversely, for genuinely closed circular chromosomes, plasmids, or organellar replicons (`Is_circular=true` with zero internal gaps, `chrom in contig_rings`), `outward()` wraps cleanly modulo `len(order)` around the FASTA origin with half-circle radius cap `limit = (len(order) - 1) // 2` so origin-adjacent bacterial or archaeal HGTs are never falsely penalized by artificial linear linearization! If a circular replicon contains $\ge 1$ assembly gap, `partition()` rotates the coordinate origin immediately past `gaps[0][1]` and splits the gapped ring into linear gap-free arcs.

#### 9.1.3 Contiguous HGT Block Coalescing, Whole-Scaffold Cobiont Vetoes, and Bilateral `-flank-n` Voting

Horizontal gene transfers frequently arrive as multi-gene metabolic operons (e.g., `2–7` contiguous bacterial biosynthetic loci transferred as one chromosomal island) or undergo local tandem duplication immediately after integration. If a flanking filter required native host genes at distance $\pm 1$ from *every individual HGT gene*, adjacent HGTs inside a genuine tandem pair or transferred operon would mutually disqualify each other!

`lib/hgt_context_filter.py` (`candidate_context`) and `blocks/inferHGT` (`run_hgt_filter`) resolve multi-gene islands while enforcing **four orthogonal anti-contamination barriers**:

1. **Barrier 1 — Pre-Consensus Self-Clade Leak Guard (`_has_self_clade_msmh_out`):**
   Before candidate consensus selection, `inferHGT` tests whether `MSMH_OUT` resolves via `is_same_recipient_clade()` (both 3-term prefix and `@@taxid` `nodes.dmp` ancestry) to the query's own recipient clade; any self-clade leak is immediately vetoed.
2. **Barrier 2 — Whole-Scaffold Foreign Best-Hit Veto (`scaffold_foreign_best_hits`, `inferHGT` lines 1714–1723):**
   In all genome modes (`singlegenome`, `multigenomes`, and `multiseqs` with GFF), counting each physical locus once regardless of isoform multiplicity, let $N_c = |\text{posmap}(c)|$ denote the total number of physical coding loci on scaffold $c$, and let $N_{c,\text{foreign}}$ denote the number of physical loci whose consensus top hit fails `_compare_tax()` at taxonomic resolution `-txr`. If:
   $$2 \cdot N_{c,\text{foreign}} \ge N_c \quad \Longleftrightarrow \quad \frac{N_{c,\text{foreign}}}{N_c} \ge 0.50$$
   the entire scaffold is flagged `scaffold_foreign_best_hits` as an unintegrated exogenous cobiont contig, rejecting every candidate on $c$.
3. **Barrier 3 — Whole-Scaffold HGT Density Veto (`scaffold_hgt_gt_half`, `hgt_context_filter.py` lines 58–59):**
   Independently, let $H_c$ denote the number of distinct physical coding loci on scaffold $c$ harboring HGT candidates. If:
   $$2 \cdot H_c > N_c \quad \Longleftrightarrow \quad \frac{H_c}{N_c} > 0.50$$
   every candidate on scaffold $c$ is rejected with `scaffold_hgt_gt_half`. Together, Barriers 2 and 3 eliminate `100%` of pure cobiont contigs (`848 / 848` cobiont proteins and `451 / 451` fungal contaminant scaffolds in our empirical stress suite) even when a cobiont contig contains dozens of genes!
4. **Barrier 4 — Contiguous Block Coalescing & Two-Stage Bilateral `-flank-n` Host Verification (`select_flanks` & `flank_votes.py`):**
   Within each gap-free contig segment `ordered`, maximal contiguous runs of HGT-candidate loci $B = (\text{ordered}[i], \dots, \text{ordered}[\text{end}])$ are coalesced into a single **HGT Block** sharing outer physical boundaries (`up = i` upstream loci, `down = len(ordered) - end - 1` downstream loci). If `up < flank_n` or `down < flank_n`, the block is immediately excluded (`insufficient_upstream_genes` / `insufficient_downstream_genes`). Otherwise, `select_flanks()` scans outward from both block boundaries (`step = -1` upstream, `step = +1` downstream) until `-flank-n` (`1`, `2`, or `3`; default `1`) **verified host-affiliated coding loci** ($\ge 40\text{ aa}$) are confirmed on **both** sides:
   - **Zero-Hit Outward Extension vs Missing-Protein Halt:** Orphan host genes that yield zero database hits (`unassessed`) or short peptides (`< 40 aa`, `excluded_short`) do **not** satisfy `-flank-n`; the frontier automatically extends outward to the next coding locus! Conversely, if an annotated flanking `CDS` `protein_id` is omitted from the user's input `-fl` FASTA (`unassessed_missing_protein`), outward extension **halts** on that side rather than silently skipping over an unscreened protein.
   - **Two-Stage Taxonomic Rank Voting (`Swiss-Prot` Fast Screen $\to$ `thin` `MMseqs2 -s 5.7` Confirmation, `lib/flank_votes.py`):**
     At user-selected taxonomic resolution `-txr` (`1` = **Phylum**, `2` = **Kingdom**, `3` = **Superkingdom** [default]), every eligible flanking protein is first batch-screened against curated `Swiss-Prot`: among the top `5` distinct non-host subjects (`tid != host_taxid`) ranked by bitscore, if tie-guaranteed host-rank matches satisfy $\text{guaranteed}_{\text{same}} \ge 3$ out of $5$, the flank is immediately certified native (`code = 2`). Any flank not certified by `Swiss-Prot` (`needs_thin`) is searched against the full `thin` reference via `flanking_blast` (`MMseqs2 -s 5.7`, `POLICY = 'flank-mmseqs-s5.7-top5-majority-v1'`), requiring strictly more host-rank votes than foreign-rank votes (`same_votes > other_votes`) among the top 5 classifiable non-host subjects (`round2-best-bits-outward-v2`). A foreign-winning flank (`code = 1`, `foreign_upstream_hit` / `foreign_downstream_hit`) or unresolvable tie (`no_thin_majority_*`) rejects the HGT block and records the exact locus-by-locus audit in `HGT_context_filter.tsv`, `HGT_flank_evidence.tsv`, and `HGT_flank_selection.json`.

#### 9.1.4 Frozen-Denominator Assessment Coverage Gates (`tools/plant_coverage_gate.py` & `lib/native_assessability.py`)

In large distributed HPC campaigns (`--case N`), a subtle silent failure mode of parallel pipelines is **partial shard drop-out**: if `3` out of `1,000` cluster jobs fail due to node preemption or I/O timeout, naive result collators treat unassessed genes as non-HGTs, silently deflating recall! `HGTstart` prevents silent drop-outs via atomic per-donor native C receipts (`<outHGT>.assessability.tsv` written via `mkstemp` + `rename` in `nestedin13c/main.c`, lines 598–625), labeling every input tree `PROCESSED`, `UNASSESSABLE_SINGLE_TIP`, or `ERROR_*`. Furthermore, during benchmark and validation campaigns, `tools/plant_coverage_gate.py` (`inspect(work, case_count, roster, expected_sha)`) verifies `SHA256(roster) == expected_sha` against a pinned `{POSITIVE, NEGATIVE, CORE}` denominator TSV and confirms `all_roster_units_have_processed_tree == True` across all shards before permitting downstream evaluation.

---

### 9.2 Balanced Multi-Kingdom Taxon Sampling, 12-Stage Alignment Trimming, and Maximum-Likelihood Tree Inference (`blocks/buildtree`)

#### 9.2.1 Species-First Heap-Balanced Taxon Sampling (`pick()` in `blocks/buildtree`)

Suppose a query protein searches `scandb` + `exclude/subdb/` and recovers `18,000` significant homologs: `15,500` from *Pseudomonadota* and *Bacillota*, `2,200` from *Chordata* and *Ascomycota*, `250` from *Streptophyta*, `35` from *Chlorophyta*/*Rhodophyta*, and `15` from *Archaea*. If a tree builder selected the top `250` hits by raw E-value or bitscore, `100%` of the tree tips would come from two bacterial phyla—excluding every vertical plant `Ingroup` homolog (`QueryMembers`) and every basal archaeal `Outgroup`, destroying both 3-set metrics and rooted polarity!

`blocks/buildtree` (`sampling_budget`, `sampling_taxa`, and `pick`, lines 1125–1289) solves taxon-sampling skew via a **Species-First Multi-Level Min-Heap Round-Robin Sampler** governed by four hierarchical caps:
- **Total Homolog Budget (`-tt`):** Default `auto` sets $M_{\text{total}} = \max(250,\ 2 \times B_{\text{phylum}})$, where $B_{\text{phylum}}$ is the number of active phylum buckets in `subdb_list.txt` (yielding `~150–250` high-coverage tips on the final trimmed tree, plus all focal query/orthologous-unit representatives merged unconditionally via `merge_fasta()`).
- **Per-Phylum / Upper-Group Cap (`-py`):** Default $C_{\text{phy}} = 100$ (resolved along `phylum -> kingdom -> superkingdom/domain` in `nodes.dmp`; missing ranks never synthesize fake `NA` phyla).
- **Per-Class Cap (`-cs`):** Default $C_{\text{cls}} = 50$ (applied to actual NCBI `class` nodes; lineages lacking a formal taxonomic class skip the class cap rather than pooling unrelated phyla into one `"NA"` bucket).
- **Per-Species Cap (`-sf`):** Default $C_{\text{sp}} = 10$ (strains sharing one NCBI `species` taxid share a single species quota).

```text
================================================================================
ALGORITHM 9.1: Species-First Two-Heap Taxon Sampling (blocks/buildtree::pick)
================================================================================
INPUT:  Deduplicated Round-2 hit records H, caps (M_total, C_phy, C_cls, C_sp), TaxDump
OUTPUT: Taxonomically balanced homolog list R (|R| <= M_total)

1. GROUP & SORT BY SPECIES:
   For each unique NID hit h in dedup_by_nid(H):
     taxa(h) <- sampling_taxa(h.nid)   // (species, real_class, upper_phylum, breadth)
     Append (hit_quality(h), h, taxa(h)) to species_hits[taxa(h).species]
   For each sp: sort species_hits[sp] by ascending hit_quality tuple
     (best bitscore descending, E-value ascending, identity descending).

2. SPECIES-ROUND HEAP SELECTION (round r = 0 .. C_sp - 1):
   Initialize counts: upper_cnt = {}, class_cnt = {}, breadth_cnt = {}, bal_cnt = {}
   For r = 0 to min(C_sp, max_sp |species_hits[sp]|) - 1:
     a. Collect 1 candidate h_{sp,r} from every species sp having > r hits whose
        upper_cnt[upper] < C_phy AND class_cnt[cls] < C_cls.
     b. Build two-level lexicographic min-heaps:
        • Within each breadth group b, build class_heaps[b] ordered by:
            (0 if real_class_unseen else 1, bal_cnt[cls], hit_quality, cls)
        • Across all breadth groups, build upper_heap ordered by:
            (0 if breadth_unseen else 1, top_class_unseen, breadth_cnt[b],
             top_class_cnt, top_hit_quality, b)
     c. Pop (b*, cls*, h*) from upper_heap -> class_heaps[b*], append h* to R,
        increment counts, and re-push updated heap heads if below (C_cls, C_phy)
        until upper_heap is empty or |R| == M_total.
   Return R  (homologs extracted in exact Pick order; query sequences appended last).
================================================================================
```

Because Round $r = 0$ visits **every uncovered phylum (`breadth_unseen == 0`) and every uncovered taxonomic class (`real_class_unseen == 0`) across the Tree of Life** before any phylum receives a second representative, Algorithm 9.1 guarantees that vertical recipient-clade homologs (`QueryMembers`), nested donor homologs (`PartnerMembers`), and distant basal outgroups (`Archaea` / deep `Bacteria` / basal `Eukaryota`) are **all** preserved on the tree even when one donor genus has `50,000` database hits! Overall time complexity is $O(|H|\log|H| + M_{\text{total}}\log G)$, completing in `< 25 ms` per gene family.

#### 9.2.2 The 12-Stage Alignment, Gap-Island Masking (`7× Remove_orphan`), and Trimming Chain

Raw multi-kingdom protein alignments frequently contain lineage-specific insertions, terminal annotation extensions, and short misaligned "orphan amino-acid islands" floating inside wide gap blocks (`---KLV---`), which inflate terminal branch lengths and induce long-branch attraction (`LBA`). `run_alignment_chain()` (`blocks/buildtree`, lines 1591–1720) executes a deterministic **12-stage progressive alignment and structural sanitization chain**:

1. **Adaptive Aligner Dispatch (`-align auto|muscle|mafft|famsa`):**
   When `-align auto` (default) is active, `buildtree` dispatches by sequence count $N_{\text{seq}}$:
   - $N_{\text{seq}} < 100$: **`MUSCLE`** (`muscle -in clean.fa -out mft0`, capping ultra-long $>3,000\text{ aa}$ proteins that overflow pairwise DP memory in `MUSCLE`);
   - $100 \le N_{\text{seq}} < 500$: **`MAFFT`** (`mafft --amino --thread <th > --anysymbol --quiet`, where `--amino` prevents `G/A/C/T/N`-rich low-complexity proteins from being misclassified as DNA and `--anysymbol` preserves standard IUPAC selenocysteine `U` and pyrrolysine `O` without crashing!);
   - $N_{\text{seq}} \ge 500$: **`FAMSA`** (`famsa -t <th> clean.fa mft0`, ultra-fast $O(N\log N)$ medoid/guide-tree progressive alignment up to $100,000\text{ aa}$).
2. **Coarse Column Trimming (`TrimAl` Pass 1):** `trimal -in mft0 -out mft -gt 0.2` removes columns with $>80\%$ gaps (`gap threshold 0.2`), followed by `trimal -keepheader` and header normalization (`clean_alignment_headers`).
3. **Seven-Pass Orphan Gap-Island Masking (`7× Remove_orphan`, lines 1682–1695):**
   Short isolated stretches of $1 \dots A$ amino acids flanked by $\ge G_1$ upstream gaps and $\ge G_2$ downstream gaps (`-{G1}[AA]{1..A}-{G2}`, anchored to sequence termini when $G_1 < 2$ or $G_2 < 2$) are converted into pure gap characters across **seven progressive `(G1, A, G2)` passes**:
   $$(2,\, 6,\, 2) \;\longrightarrow\; (3,\, 10,\, 0)_{\text{N-term}} \;\longrightarrow\; (0,\, 10,\, 3)_{\text{C-term}} \;\longrightarrow\; (1,\, 10,\, 3)_{\text{N-term}} \;\longrightarrow\; (3,\, 10,\, 1)_{\text{C-term}} \;\longrightarrow\; (3,\, 15,\, 3) \;\longrightarrow\; (5,\, 20,\, 5)$$
   This 7-pass filter surgically excises non-homologous exon-boundary overhangs and domain-linker noise that column-only trimmers leave behind.
4. **Relative Sequence Length Filter (`fst_filterbylen`):** Drops severely truncated sequences shorter than `10%` (`frac = 0.10`) of the alignment length.
5. **Stringent Core-Site Trimming (`TrimAl` Pass 2):** `trimal -gt 0.7` retains only high-occupancy homologous columns present in $\ge 70\%$ of sequences (`gap threshold 0.7`).
6. **Absolute Ungapped Residue Gate & PHYLIP Serialization (`fst_filterbylen_abs(50)` $\to$ `fasta2relaxedPhylip`):** Drops any sequence retaining `< 50` ungapped amino-acid residues in the conserved core block (requiring $\ge 3$ surviving sequences overall, and verifying that the focal query survived trimming!) before writing relaxed sequential PHYLIP (`<base>.phylip`) and retained clean FASTA (`alignmentdir/<Shortname>.fas`).

#### 9.2.3 Maximum-Likelihood Tree Reconstruction (`FastTree` vs `IQ-TREE2`)

From the trimmed PHYLIP alignment, `run_tree()` (`blocks/buildtree`, lines 1751–1790) infers an unrooted maximum-likelihood phylogeny with branch lengths (substitutions/site) and local/bootstrap branch supports (`0–100` scale):
- **High-Throughput Production Default (`-tbt FastTree`):** Executes `FastTree -quiet -nopr -lg -spr 4 -mlacc 2`, fitting the `LG` amino-acid replacement matrix with `CAT20` site-rate approximation, `4` rounds of Subtree-Pruning-and-Regrafting (`-spr 4`), high-accuracy likelihood optimization (`-mlacc 2`), and Shimodaira–Hasegawa (`SH`-like) local branch support values (achieving `~7.6 s` vs `27 min` for `-slownni` on 250-tip trees with equivalent clade placement accuracy).
- **Full Maximum-Likelihood Bootstrap Mode (`-tbt iqtree`):** Verifies $N_{\text{seq}} \ge 4$ (required for quartet split support) and runs `IQ-TREE2` under the `LG` amino-acid substitution model (`-m LG -fast -b 100` in automated genome-wide Step 1 workers so internal support labels are populated for `nestedin13c`'s `-ssn`/`-asn` gates; for publication-grade targeted single-family confirmation or standalone tree re-estimation, `IQ-TREE2` additionally supports full gamma-distributed rate heterogeneity `LG+G4` with `1,000` ultrafast bootstrap and SH-aLRT replicates `-m LG+G4 -B 1000 -alrt 1000`). Short PHYLIP identifiers are then mapped 1-to-1 back to full `3-term + @@taxid` taxonomic labels (`lib/tree_labels.py`) into `treedir/<QueryFullName>.treefile`.

---

### 9.3 Topological Nesting (`nestedin13c` C Engine), `s4b` Local-Spine Outgroup-Assisted (`OA`) Rooting, `EGT`-vs-`HGT` Polarity, and Constrained `IQ-TREE RELL --au-test`

![Figure M6. Mathematical geometry of native C MAD sensitivity-window rooting, s4b Local-Spine Outgroup-Assisted (OA) 4-way polarity voting, post-hoc constrained IQ-TREE RELL AU vertical-H0 testing, and dual-regime timeHGT dating.](figures/Fig_M06_OA_Polarity_Rooting_and_Bounded_timeHGT_Algebra.png)

*Figure M6. Mathematical geometry of polarity inference, topology hypothesis testing, and bounded evolutionary dating in `HGTstart v1.0.0`. Part A (top) depicts: (A1) analytical Minimal Ancestor Deviation (`MAD`) optimization across active tree edges within the `5%` sensitivity band (`RootWindow = 0.05`), Union-Find weak-edge contraction (`support < 70%`), and `Factor A` local-spine unique background taxon counting (`local_spine_unique_bg`); (A2) the four rooted topological outcomes (`asReceptor` exogenous HGT, `asReceptor` plastid/CRASH EGT, `asDonor` outgoing/reverse transfer resolved by `s4b` external outgroups, and `unresolved` sister/conflict states); and (A3) post-hoc constrained `IQ-TREE` `10,000`-replicate multiscale `RELL` Approximately Unbiased (`--au-test`) rejection of vertical monophyly $H_0$. Part B (bottom) illustrates: (B1) Regime 1 `treePL` penalized-likelihood ultrametric branch dating (`TreePLStatus = treePL_dated`) anchored on validated `TimeLine.txt` speciation crowns; and (B2) Regime 2 `--infer-geological-bounds` donor–recipient coexistence interval intersection `[T_lower, T_upper]` with phylogenetic mean-height ratio refinement.*

#### 9.3.1 Architecture of the Native POSIX C11 Engine (`blocks/nestedin13c_src/`) vs Legacy Java/Python Ports

Historically, tree-based HGT screening relied on `blocks/nestedIn13.jar` (Java) or its pure-Python port `blocks/nestedIn13.py`. At pangenome scale (`100,000+` trees $\times$ `21` donor categories), JVM startup overhead, garbage-collection pauses, and lack of native multi-scenario `MAD`/`OA` rooting made Java/Python execution prohibitive. `HGTstart v1.0.0` introduces **`nestedin13c` (`v3.0.0-native-root-direction`)**, a zero-dependency ANSI C11 / `pthreads` engine (`blocks/nestedin13c_src/{main.c, newick.c, phylo.c, hgt.c, taxonomy.c, util.c}`, compiled to `blocks/native/{linux,mac}/nestedin13c`, `~105 KB` binary) that parses Newick trees, roots via exact `MAD`, evaluates query-centered bipartitions, scores `s4a`/`s4b` local-spine polarity, and computes 3-set metrics at **`>1,500` trees per second per core**.

#### 9.3.2 Unrooted Query-Centered Bipartition Discovery (`hgt.c` & `phylo.c`)

A fundamental design invariant of `nestedin13c` is **decoupling candidate discovery from root placement**:
1. Upon parsing a Newick tree (`parse_tree` in `phylo.c`, lines 193–255), `nestedin13c` strips any artificial degree-2 serialization root (`deg == 2`), merging its two incident branches into a single unrooted edge of length $\ell_a + \ell_b$ carrying conservative support $\min(\text{support}_a, \text{support}_b)$, sorts tip indices lexicographically for IEEE-754 summation determinism, and precomputes all-pairs patristic distances `dist[u*n + v]` and topological hop counts `hops[u*n + v]`.
2. For every active internal edge $e = (u, v)$ (`phy_splits` and `abip_check_ingroup`), removing $e$ induces a query-centered bipartition $\mathcal{L}(T) = \mathcal{L}_q(e) \sqcup \mathcal{L}_{\text{far}}(e)$, where $\mathcal{L}_q(e)$ is the half containing query $q$ and $N_{\text{far}}(e) = |\mathcal{L}_{\text{far}}(e)|$ (`outgroup_count`).
3. Every non-query leaf $l \in \mathcal{L}_q(e) \setminus \{q\}$ is classified sequentially (recipient `optionals` first, then `donor`, then `ignored`, else `irrelevant`, lines 355–382), yielding `nb_donor` $= |\mathcal{D}_e|$, `n_opt` $= |\mathcal{S}_e|$, and `n_irr` $= |\mathcal{X}_e|$. The edge receives status scores:
   $$\text{baseStatus}(e) = \begin{cases} +1 & \text{if } |\mathcal{D}_e| \ge 1 \text{ and } |\mathcal{X}_e| = 0 \\ -1 & \text{if } |\mathcal{D}_e| \ge 1 \text{ and } 1 \le |\mathcal{X}_e| \le 2 \\ 0 & \text{if } |\mathcal{D}_e| \ge 1 \text{ and } |\mathcal{X}_e| \ge 3 \\ -3 & \text{if } |\mathcal{D}_e| = 0 \end{cases}, \qquad \text{ogStatus}(e) = \begin{cases} 0 & \text{if } N_{\text{far}}(e) \ge \texttt{-ogs} \\ -100 & \text{otherwise} \end{cases}$$
   where `-ogs` (`min_outgroup_size`, default `3`) ensures at least 3 distant leaves sit on the opposite side of the split.
4. Let $\text{flag}_1(e) = \mathbb{I}(\text{support}(e) \ge \texttt{-cut})$ (with compound SH-aLRT/UFBoot strings `"88.5/96"` requiring **every** `/` component to reach `-cut`) and $\text{flag}_2(e) = \mathbb{I}(\text{support}(e) > 0)$. An edge $e$ forms an accepted candidate nesting level if:
   $$\Big(\text{baseStatus}(e) + \text{ogStatus}(e) > 0\Big) \;\;\lor\;\; \Big(\text{baseStatus}(e) == 0 \;\land\; \text{flag}_1(e) == 1 \;\land\; |\mathcal{D}_e| \ge \texttt{-mdn} \;\land\; (|\mathcal{S}_e| + 1) \ge \texttt{-mrn}\Big)$$
   (the latter donor-subclade relaxation allowing large, strongly supported non-binary subtrees where $\ge 3$ third-party leaves co-occur deeper on the query side, while still enforcing donor/receptor multiplicity and downstream rooted-spine purity!).
5. Deduplicating identical donor-leaf sets via `donor_key` and sorting accepted levels by ascending clade size $|\mathcal{D}_e| + |\mathcal{S}_e|$ (`NodeLevel = 1, 2, ...`, smallest/most specific nested clade first), let $N_{\text{strong}} = \sum \text{flag}_1$ and $N_{\text{weak}} = N_{\text{total}} - N_{\text{strong}}$. The tree passes topological candidacy (`fate > 1`, `hgt.c` lines 1380–1390) if and only if:
   $$\Big(N_{\text{strong}} > \texttt{-ssn}\Big) \;\;\lor\;\; \Big(N_{\text{strong}} == \texttt{-ssn} \;\land\; (N_{\text{strong}} + N_{\text{weak}}) \ge \texttt{-asn}\Big)$$
   Under default `-ssn 2 -asn 2`, at least **two** distinct nested internal nodes along the spine must carry branch support $\ge \texttt{-cut}$!

#### 9.3.3 Exact Mathematical Formulation & Complete Pseudocode of Native `MAD` Rooting and `s4b` Local-Spine Outgroup-Assisted (`OA`) Polarity

Unrooted bipartition candidacy (`fate > 1`) proves that a small clade containing $q$ is topologically separated from the rest of the tree by nested donor branches—but it **cannot** determine whether $q$ jumped *into* the donor clade (`asReceptor`) or whether a small partner subclade jumped *out of* $q$'s host lineage (`asDonor`). Determining direction requires rooting the gene tree and evaluating multi-root sensitivity.

**1. Analytical Minimal Ancestor Deviation (`MAD`) Rooting (`phy_root` in `phylo.c`, lines 308–435):**
Following Tria et al. (2017), first collapse zero-distance identical tip duplicates into $N_{\text{eff}}$ effective tips (requiring $N_{\text{eff}} \ge 3$ and finite branch lengths). For any active edge $e = (u, v)$ of length $\ell_e$ inducing tip split $\mathcal{L}_{\text{eff}} = L_e(u) \sqcup R_e(v)$, placing a candidate root $r(e, x)$ at offset $x \in [0, \ell_e]$ from endpoint $u$ yields root-to-tip distances $d(r, i) = d(u, i) + x$ for $i \in R_e(v)$ and $d(r, i) = d(u, i) - x$ for $i \in L_e(u)$ (using $d(v, i) = d(u, i) - \ell_e$). For any pair of tips $(i, j)$ with patristic distance $d_{ij} = d_T(i, j) > 0$, ultrametric clock adherence predicts the midpoint ancestor sits at $d_{ij}/2$ from both tips; its normalized deviation is $\delta_{ij}(e, x) = \frac{|d(r, i) - d(r, j)|}{d_{ij}}$ for cross-split pairs (and fixed $\frac{|d(u, i) - d(u, j)|}{d_{ij}}$ for same-side pairs).

Minimizing the mean squared relative ancestor deviation across cross-split pairs $i \in L_e(u), j \in R_e(v)$ yields the exact closed-form analytical optimum $x_e^*$:

$$x_e^* = \operatorname{clip}_{[0,\, \ell_e]}\!\left(-\frac{\displaystyle\sum_{i \in L_e(u)}\sum_{j \in R_e(v)} \frac{\Delta_{u}(i, j)}{d_{ij}^2}}{\displaystyle 2 \sum_{i \in L_e(u)}\sum_{j \in R_e(v)} \frac{1}{d_{ij}^2}}\right), \qquad \Delta_u(i, j) = d_T(u, i) - d_T(u, j)$$

Evaluating the root-mean-square Ancestor Deviation across **all** $\binom{N_{\text{eff}}}{2}$ effective tip pairs with $d_{ij} > 0$:

$$\text{AD}(e, x_e^*) = \sqrt{\frac{1}{P_{\text{pairs}}} \sum_{\substack{1 \le i < j \le N_{\text{tip}} \\ \text{eff}[i]=\text{eff}[j]=1,\, d_{ij}>0}} \left(\frac{d_T(u, i) - d_T(u, j) + \sigma_e(i, j)\cdot 2x_e^*}{d_{ij}}\right)^2}$$

where $\sigma_e(i, j) = 0$ if $i, j$ lie on the same side of $e$, $+1$ if $i \in L_e(u), j \in R_e(v)$, and $-1$ if $i \in R_e(v), j \in L_e(u)$. Define **`RootMAD`** $= \min_{e} \text{AD}(e, x_e^*)$. Because rate acceleration on transferred stems can flatten the `MAD` objective across neighboring branches, `phy_root` collects **every** distinct root scenario within the relative sensitivity band `RootWindow` ($w = 0.05$, `5%` default; deduplicating roots coinciding at shared vertices within $10^{-12}$ via `pushroot`):

$$\mathcal{R}_{\text{MAD}}(w) = \Big\{\, r_k = (e,\ x_e^*,\ \text{AD}(e, x_e^*)) \;\Big|\; \text{AD}(e, x_e^*) \le \text{RootMAD} \cdot (1 + w) + 10^{-12} \,\Big\}$$

Here **`RootScenarios`** $= |\mathcal{R}_{\text{MAD}}(w)|$ (with `RootStatus` $= \texttt{"mad\_unique"}$ if $|\mathcal{R}| = 1$, $\texttt{"mad\_ambiguous"}$ if $|\mathcal{R}| > 1$, $\texttt{"outgroup"}$ / $\texttt{"outgroup\_unavailable"}$ under `--root-method outgroup`, or $\texttt{"unrooted\_sensitivity"}$ under `--root-method none`).

**2. Step-by-Step Pseudocode of `s4a`/`s4b` Local-Spine Outgroup-Assisted (`OA`) Polarity (`phylo.c`, lines 586–1101):**

```text
================================================================================
ALGORITHM 9.2: Native C Local-Spine & Outgroup-Assisted Polarity (phy_direction)
================================================================================
INPUT:  Unrooted tree T with root scenario set R = {r_0, ..., r_{K-1}} (best = r_best),
        focal query q, candidate host/skip leaves S, candidate partner leaves P,
        direction support cutoff C_dir = (cut > 0 ? cut : 70.0), mode fc_mode in {1: s4a, 2: s4b}
OUTPUT: Role in {asReceptor, asDonor, unresolved}, DirectionScore, audit tuple

STEP 1 — EXACT CANDIDATE MEMBER BITMASK & TAXON ID ASSIGNMENT:
  q_node  <- LCA_tax({q} U S);   p_node <- LCA_tax(P);   qp_lca <- LCA_tax({q} U S U P)
  For each tree tip i = 0 .. N_tip - 1 with label L_i:
    cls[i]  <- 1 if (L_i in {q} U S) else (2 if L_i in P else 4)   // 1=Query, 2=Partner, 4=External
    tids[i] <- GTDB_Override(L_i) if provided else LeafTaxid(L_i)  // Factor B species cluster
    Record tip_dom[i] in {'B','A','E','V','O'} and phylum taxid tip_phy[i].

STEP 2 — PER-ROOT CONTRACTED TOPOLOGY & LOCAL-SPINE VOTING (vote_at_root):
  Initialize ReceptorVotes <- 0, DonorVotes <- 0, best_mad_vote <- 0
  For each root scenario r_k in R (k = 0 .. K - 1):
    a. Union-Find Weak-Edge Contraction:
       Contract every internal edge e = (u, v) where length(e) == 0 OR support(e) < C_dir.
    b. Orient contracted tree from root r_k -> parent pointers par[z] and post-order masks:
       mask[z] <- bitwise OR of cls[i] over all tips i descending from contracted node z.
       Locate qlca = deepest node containing all cls==1 tips;
              plca = deepest node containing all cls==2 tips.
    c. Factor A Local-Spine Unique Background Taxon Count (local_spine_unique_bg(fg_lca, bg)):
       • If mask[fg_lca] & 4 != 0: return 0 (external clade contaminates foreground LCA!).
       • Define uncontaminated spine above fg_lca:
           Spine(fg_lca) = { anc = par[fg_lca], par[par[fg_lca]], ...  while (mask[anc] & 4) == 0 }
       • Find all pure-bg subtrees z (mask[z] == bg) attached DIRECTLY to Spine(fg_lca)
         (par[z] in Spine(fg_lca)). Map each bg tip's taxid tids[i] -> its subtree z;
         discard any taxid split across multiple spine subtrees ("multiple"), and count
         distinct single-owner background subtrees: U_bg(fg_lca, bg).
    d. Asymmetric Nesting Vote v_k:
       Q_in_P <- (U_bg(qlca, bg=2) >= 2);    P_in_Q <- (U_bg(plca, bg=1) >= 2)
       v_k    <- 1 (asReceptor) if (Q_in_P and not P_in_Q)
            else 2 (asDonor)    if (P_in_Q and not Q_in_P)
            else 0 (uninformative)
       Increment ReceptorVotes += (v_k == 1), DonorVotes += (v_k == 2);
       if k == best: best_mad_vote <- v_k.

STEP 3 — STRICT MAD UNANIMITY BASELINE:
  role <- asReceptor if (ReceptorVotes == K and K > 0)
     else asDonor    if (DonorVotes    == K and K > 0)
     else unresolved
  if RootStatus in {outgroup_unavailable, zero_distance_tree, missing_branch_lengths,
                    insufficient_effective_tips}:  role <- unresolved

STEP 4 — FACTOR C MONOPHYLETIC EXTERNAL OUTGROUP VETO & s4b TIE-BREAKING:
  Scan all internal edges e with support(e) >= C_dir for pure external monophyletic clades O:
    • Every tip in O must satisfy cls[i] == 4, not in clade(q_node), not in clade(p_node);
    • If interdomain (qp_lca in {1, 131567}): O must be prokaryotic ('B' or 'A') with
      known phylum disjoint from q_phyla and p_phyla, and LCA_tax(O) not in {1, 131567, 2};
      else (intradomain): O must lie strictly outside clade(qp_lca);
    • Require |O| >= 2 and LCA_tax(O) neither ancestor nor descendant of q_node or p_node.
    Evaluate v_og <- vote_at_root(midpoint(e)) across all M_og qualifying external outgroups:
      og_rec <- count(v_og == 1);   og_don <- count(v_og == 2)
  Apply Outgroup Gate:
    • VETO: If (role == asReceptor and og_don > 0) or (role == asDonor and og_rec > 0):
        role <- unresolved;  reason <- "outgroup_root_flip_veto"
    • RESCUE (when role == unresolved and M_og > 0):
        In s4a (strict default, fc_mode == 1): require unanimous O AND best_mad_vote agreement
          (og_rec == M_og and DonorVotes == 0 and ReceptorVotes > 0 and best_mad_vote == 1 -> asReceptor;
           symmetric for asDonor).
        In s4b (--direction-outgroup-assist, fc_mode == 2): unanimous O resolves 0:0 MAD ties!
          If og_rec == M_og and DonorVotes == 0 -> role <- asReceptor ("consistent_outgroup_and_mad")
          If og_don == M_og and ReceptorVotes == 0 -> role <- asDonor ("consistent_outgroup_and_mad")

STEP 5 — SUMMARY METRICS & MULTI-LEVEL CONFLICT SCRUBBING (lib/native_direction.py):
  InformativeRoots    <- ReceptorVotes + DonorVotes
  DirectionScore      <- max(ReceptorVotes, DonorVotes) / RootScenarios   (0.0 .. 1.0)
  DirectionPvalue     <- NA   (explicitly non-parametric sensitivity ratio, never a fake p-value)
  DirectionPreference <- asReceptor if ReceptorVotes > DonorVotes else (asDonor if DonorVotes > ReceptorVotes else unresolved)
  If multiple NodeLevel candidates or overlapping donor runs for the same gene emit BOTH
  asReceptor and asDonor: set CandidateDirectionConflict = "yes", scrub Role -> unresolved!
================================================================================
```

Why does `s4b` (`--direction-outgroup-assist`) achieve **`0 / 24` (`0.0%`) reverse-polarity inversions** across our curated prokaryote-recipient reverse-transfer benchmark? Because when a eukaryote donates a fast-evolving gene into one bacterial subclade, long-branch attraction (`LBA`) along the accelerated eukaryotic or transferred stem frequently pulls the `MAD` root onto the middle of the transfer branch, creating a `0:0` sister split (`ReceptorVotes = 0, DonorVotes = 0`) or partial-window tie (`1:0` across `2` MAD scenarios). In `s4b`, an independent, phylum-disjoint monophyletic bacterial/archaeal outgroup $O$ (`support >= 70%`, $|O| \ge 2$) anchors the true basal root outside both $Q$ and $P$: if $100\%$ of external outgroups vote unanimously (`og_don == M_og`) with zero opposing `MAD` votes, polarity resolves cleanly without guessing—and if any external outgroup disagrees with `MAD` (`og_don > 0` when `MAD` voted `asReceptor`), `outgroup_root_flip_veto` conservatively demotes the call to `unresolved`!

*(Optional Stage-2 Extensions in `lib/direction_s4a.py`: When `timetree_boundaries/` JSON caches are present, `Factor D` [`TimeWindowEvaluator`] additionally vetoes any directional call where a young donor clade postdates an ancient multi-species eukaryotic recipient crown [`vetoed_asReceptor_young_donor_violates_recipient_crown`]; and when `--direction-local-dtl` is explicitly requested, `Factor E` [`LocalDTLReconciler`] executes exact $O(|G|\cdot|S|)$ Bansal–Alm–Kellogg dynamic programming comparing transfer-free duplication-loss cost $C_{\text{DL}}^*$ (`dup=2.0, loss=1.0`) against duplication-transfer-loss cost $C_{\text{DTL}}^*$ (`transfer=3.0`) across `ncbi_left`, `ncbi_right`, and `gtdb_r232_hybrid` polytomy refinements, promoting `unresolved` loci only when $C_{\text{DTL}}^* < C_{\text{DL}}^*$ holds invariantly across all refinements with zero opposing `MAD` votes.)*

#### 9.3.4 Automated Post-Hoc Constrained Vertical-Monophyly Hypothesis Testing (`blocks/auTest` / `lib/au_test.py`)

Reviewers of high-impact HGT studies routinely ask: *"Even if the unconstrained maximum-likelihood tree places the query inside a bacterial clade with 85% bootstrap support, is the alternative vertical-inheritance topology statistically rejected by the alignment site likelihoods?"*

Enabling `--au-test` (`--au-replicates 10000`, `--au-threads <int>`) automates Shimodaira's (2002) **Multiscale Bootstrap Approximately Unbiased (`AU`) Topology Test** via `IQ-TREE2` across every row of `HGT_final_info.txt` (`lib/au_test.py`):
1. **Alignment & Clade Partitioning (`build_constraint`, lines 212–232):**
   `Resolver` locates the retained trimmed alignment (`filesdir/<nid>.phy.txt` or `alignmentdir.tar.gz::alignmentdir/<Shortname>.fas`) and maps every sequence to its canonical clade via `canonical_clade_for_leaf()`. Let $q$ be the focal query, $\mathcal{I}_{\text{clade}} = \{v \neq q : \text{CanonicalClade}(v) == \text{CanonicalClade}(q)\}$ be all co-sampled homologs from the query's own canonical recipient clade, and $\mathcal{O}_{\text{other}} = \mathcal{L} \setminus (\{q\} \cup \mathcal{I}_{\text{clade}})$ be all non-recipient sequences.
   - Guard conditions explicitly return auditable skip codes rather than crashing: `SKIPPED_NO_ALIGNMENT`, `SKIPPED_TOO_FEW_SEQUENCES` ($|\mathcal{L}| < 4$), `SKIPPED_NO_INGROUP_CONSTRAINT` ($|\mathcal{I}_{\text{clade}}| = 0$, e.g., pure orphan HGTs where no vertical host homolog exists to form a monophyly constraint!), or `SKIPPED_TRIVIAL_CONSTRAINT` ($|\mathcal{O}_{\text{other}}| < 2$, where an unrooted bipartition `((q, i_1), (o_1))` is topologically trivial).
2. **Vertical-Inheritance Null Constraint $H_0$ & Dual ML Optimization (`run_one`, lines 262–289):**
   `au_test.py` writes the vertical-monophyly Newick multifurcating constraint tree:
   $$T_{H_0}^{\text{constraint}} = \Big(\big(q,\, i_1,\, \dots,\, i_m\big),\; \big(o_1,\, \dots,\, o_k\big)\Big);$$
   and fits **both** the unconstrained ML tree $T_{\text{ML}}$ (`iqtree -s aln.fasta -m LG -nt 1 -seed 12345 -fast -pre ml`) and the best $H_0$-constrained ML tree $T_{H_0}$ (`iqtree -s aln.fasta -m LG -nt 1 -seed 12345 -fast -g h0.constraint.nwk -pre h0`) under identical substitution parameters and fixed RNG seed `12345`.
3. **10,000-Replicate Multiscale `RELL` `AU` Evaluation:**
   Concatenating $T_{\text{ML}}$ and $T_{H_0}$ into `trees.nwk`, `IQ-TREE2` computes exact site-wise log-likelihoods $\ell_s(T_{\text{ML}}), \ell_s(T_{H_0})$ across all alignment columns $s = 1 \dots L$, generates $B = 10,000$ Resampling of Estimated Log-Likelihoods (`RELL`, `-zb 10000 -au -n 0`) multiscale bootstrap replicates, and outputs:
   $$\texttt{AU\_Delta\_lnL} = \ln L(T_{\text{ML}}) - \ln L(T_{H_0}) \ge 0, \qquad \texttt{AU\_p\_Value} = p_{\text{AU}}(T_{H_0}) \in [0, 1]$$
   $$\texttt{AU\_Reject\_Vertical\_H0} = \begin{cases} \texttt{"yes"} & \text{if } p_{\text{AU}}(T_{H_0}) < \alpha \;\; (\alpha = 0.05) \\ \texttt{"no"} & \text{if } p_{\text{AU}}(T_{H_0}) \ge \alpha \end{cases}$$
   Appending the four columns atomically to `HGT_final_info.txt` and writing full 16-column diagnostics (`lnL_ML`, `lnL_H0`, `Sequences`, `IngroupWithQuery`, `Outgroup`, `Replicates`, `Model`) to `HGT_au_test_summary.tsv`. Across our 35-locus cross-kingdom validation panel, **`35 / 35` (`100%`)** focal HGT calls significantly rejected vertical monophyly $H_0$ ($p_{\text{AU}} < 0.05$).

---

## Chapter 10: Step 4 & Step 5 — Pangenome Family Consolidation (`acrossgenomes`), Bounded Geological Dating (`timeHGT`), Multi-Tier Presets (`M1–M4`), and Downstream Functional Blocks (`annotate`, `codonUsage`, `intron`, `compare`, `visualization`)

Completing per-gene topological screening, `OA` polarity voting, and syntenic host-flank decontamination yields a high-purity catalog of horizontally transferred protein-coding loci (`HGT_final_info.txt`). However, turning a locus-level catalog into rigorous macroevolutionary and functional biology requires solving four final analytical challenges:
1. **Event-vs-Gene Disentanglement & Pangenome Projection (`dedup_hgt_events` & `blocks/acrossgenomes`):** Collapsing post-transfer whole-genome duplications (`WGD`) and tandem expansions into independent ancestral acquisition events and projecting their presence/absence across multi-species phylogenies;
2. **Dual-Regime Evolutionary Chronology (`blocks/timeHGT`):** Estimating transfer branch intervals `[YoungerBound, OlderBound]` on clock-eligible trees via penalized-likelihood `treePL` fossil calibration while bounding `~90–99%` of remaining lineage-specific, 2-tip, or uncalibrated loci via `--infer-geological-bounds` donor–recipient coexistence interval algebra;
3. **Domain-Calibrated Stringency Selection (`M1–M4`):** Navigating the Pareto frontier between ancient divergent transfers (`M1`) and ultra-conservative cross-domain calls (`M3`/`M4`); and
4. **Automated Multi-Omics Host Domestication Assays (`annotate`, `codonUsage`, `intron`, `compare`, `visualization`):** Quantifying codon usage amelioration, spliceosomal intron gain, `5'/3'-UTR` acquisition, domain reorganization, and purifying selection ($\omega = d_N/d_S$) relative to vertical `CORE` controls and exogenous `MSMH_OUT` donor homologs.

---

### 10.1 Multi-Genome Orthogroup Aggregation (`buildhog` & `acrossgenomes`), `-mrn` Receptor Clade Size Rules, `WGD` Event Deduplication, and Ancestral Acquisition Projection

#### 10.1.1 Post-Transfer `WGD`/Paralog Event Deduplication (`dedup_hgt_events`)

In vascular plants, teleost fishes, fungi, and ciliates, a single ancestral bacterial gene acquired `300 Mya` frequently undergoes `2–4` subsequent rounds of whole-genome duplication (`WGD`) or local tandem amplification, leaving `8–30` extant paralogous copies inside a single modern genome. Reporting raw locus counts (`|HGTids.txt|`) as "number of HGT events" inflates evolutionary transfer rates by `2–5×`!

`lib/caller_steps.py` (`dedup_hgt_events`, lines 3626–3688) separates **extant HGT gene repertoire** (`HGTids.txt`, preserving every functional copy for downstream RNA-seq, `Ka/Ks`, and synteny assays) from **unique evolutionary acquisition events** (`HGT_events.txt`) via a three-component composite equivalence key:

$$\text{EventKey}(g) = \Big(\text{Taxid}(g),\; \text{EffectiveDonor}(g),\; \text{OGFamily}(g)\Big)$$

where:
- $\text{Taxid}(g)$ is the canonical NCBI `taxid` of the carrier species extracted from `Query_sequences_id.txt` (`n_XXXXXX@@<taxid>`);
- $\text{OGFamily}(g)$ is the pre-assigned Step-0 `OMAmer` hierarchical orthologous group (`HOG:...`, or audited global `EXF%09d` family); and
- $\text{EffectiveDonor}(g)$ prevents false collapsing of directionally unresolved genes via a strict non-merging sentinel:
  $$\text{EffectiveDonor}(g) = \begin{cases} \texttt{DonorNode}(g) & \text{if } \texttt{Role}(g) \in \{\texttt{asReceptor},\, \texttt{asDonor}\} \text{ and } \texttt{DonorNode}(g) \notin \{\texttt{""}, \texttt{"NA"}, \texttt{"."}\} \\ \texttt{"unresolved:"} \,\|\, \texttt{Shortname}(g) & \text{otherwise} \end{cases}$$

Every equivalence class under $\text{EventKey}(g)$ collapses post-HGT paralogs sharing the same host species, ancestral donor lineage, and orthologous family into **one** canonical representative written to `HGT_events.txt` (for example, collapsing `9,881` clean Archaeplastida `M3` HGT genes into `5,358` evolutionary events), while `ParalogRep` and `OGFamily` in `HGT_final_info.txt` preserve complete locus-to-event provenance.

#### 10.1.2 Mathematical & Evolutionary Role of Receptor Clade Size (`-mrn`) and Donor Multiplicity (`-mdn`)

During `nestedin13c` bipartition evaluation (`hgt.c`, lines 1168–1187), let $n_q = |\mathcal{S}_\ell| + 1$ denote the observed query-lineage clade size (query plus co-nested `optionals` receptor homologs) and $n_p = |\mathcal{D}_\ell|$ denote the co-nested partner/donor clade size. `nestedin13c` enforces directional multiplicity asymmetrically according to inferred `Role`:

$$\text{PassMultiplicity}(\text{Role}, n_q, n_p) = \begin{cases} (n_p \ge \texttt{-mdn}) \;\land\; (n_q \ge \texttt{-mrn}) & \text{if } \text{Role} == \texttt{asReceptor} \\ (n_q \ge \texttt{-mdn}) \;\land\; (n_p \ge \texttt{-mrn}) & \text{if } \text{Role} == \texttt{asDonor} \\ \big((n_p \ge \texttt{-mdn}) \land (n_q \ge \texttt{-mrn})\big) \;\lor\; \big((n_q \ge \texttt{-mdn}) \land (n_p \ge \texttt{-mrn})\big) & \text{if } \text{Role} == \texttt{unresolved} \end{cases}$$

Understanding the interaction between `-mrn` (default `2`) and `-flank-n` (default `1`) is essential for experimental design:
- **Clade-Synapomorphy Regime (`-mrn 2`, Default):** Requires at least **two** distinct recipient sequences (`query` + $\ge 1$ co-nested vertical ortholog from a related recipient species, or an established paralogous pair) to co-nest inside the donor clade (`n_q >= 2`), alongside `-mdn 2` donor homologs. In legacy assembly-free pipelines lacking GFF3 flanking checks, `-mrn 2` served as a statistical proxy against single-library sequencing contamination (since identical sequencing contaminants rarely assemble independently across two distinct host species).
- **Singleton & Lineage-Specific Discovery Regime (`-mrn 1` + `-flank-n >= 1`):** When physical chromosomal integration is already proven by GFF3/nucleotide synteny (`-flank-n 1` or `2` + `>=10-N` contig breaking + whole-scaffold chimera vetoes), requiring `-mrn 2` penalizes **species-specific recent acquisitions** and taxonomically sparse phyla (such as `Glaucophyta` or isolated orders represented by a single sequenced genome!). Empirically (Benchmark Panel E), relaxing `-mrn 2` $\to$ `-mrn 1` under active flank gating raises whole-proteome `F1` (`14.1%` $\to$ `17.8%` on raw uncurated plant cohorts; $>93\%$ on curated proteomes) with **zero loss in specificity** (`0 / 80,269` `CORE` false positives).

#### 10.1.3 Pangenome Matrix Construction and Ancestral Node Projection (`blocks/acrossgenomes`)

Across multi-genome cohorts (`multigenomes` producing $N_{\text{sp}}$ per-species `<stem>_dir/` directories), `blocks/acrossgenomes` synthesizes comparative pangenome architecture across **five integrated subcommands**:

1. **`make-tree` (Patched Taxonomy Phylogeny & Deterministic Leaf Ordering):**
   Extracts each species' canonical `@@taxid` from `Query_sequences_id.txt` (or `HGT_final_info.txt`), builds the exact rooted taxonomic hierarchy from patched `nodes.dmp` + `names.dmp` via `ete3` (`build_tree_ete3`, labeling internal nodes `"rank|TaxonName"`), ladderizes the topology, and emits `.nwk` (`format=8`), `.species_order` (top-to-bottom leaf alignment key), and `.clade_map` (phylum/class color assignments). Using directory stems as leaf keys prevents NCBI genus renamings (e.g., *Thalassiosira* $\leftrightarrow$ *Conticribra*) from desynchronizing tree tips and heatmap rows.
2. **`build-matrix` (Binary Species-by-Orthogroup Presence Matrix & Prevalence Tiers):**
   Aggregates `asReceptor` HGT loci across all $N_{\text{sp}}$ species by orthologous group $g \in \mathcal{G}$ (resolving `OGFamily` / `OMAmer` HOG / `SuperFamilyTerm`), constructing the binary incidence matrix $M \in \{0, 1\}^{N_{\text{sp}} \times |\mathcal{G}|}$ where $M_{s,g} = 1$ iff species $s$ carries $\ge 1$ retained `asReceptor` HGT in group $g$. Orthogroups are stratified into three evolutionary prevalence tiers—ancient/widespread clades (`> 10` carrier species), intermediate shared acquisitions (`2–10` / `1–10` carrier species), and species-specific singletons (`= 1` species)—while per-species summaries (`.species_stats.tsv`) tally total HGT genes, distinct HGT families, prokaryotic-donor count (`Bacteria` + `Archaea`), and eukaryotic-donor count.
3. **Ancestral Acquisition Node Projection & `NNLS` Ultrametric Branch Layout (`plot-panelA`, `plot-html`, `plot-connection`):**
   For every HGT orthogroup $g$ carried by species subset $\mathcal{S}(g) = \{s : M_{s,g} = 1\}$ sharing compatible donor ancestry, its most parsimonious ancestral entry point on the host species tree $T_{\text{host}}$ is projected onto the receptor clade LCA node $u_{\text{acq}}(g) = \text{LCA}_{T_{\text{host}}}(\mathcal{S}(g))$ (tracked directly per locus via `ReceptorNode` and `ReceptorTaxid`). In `plot-connection`, internal host and donor tree nodes with `TimeLine.txt` ages are fitted onto a unified geological time axis (`0–4,290 Mya`) via constrained **Non-Negative Least Squares (`scipy.optimize.nnls`)** so every parent branch satisfies $t(\text{parent}) \ge t(\text{child})$, rendering publication-ready vector `SVG`/`PNG` panels and zero-dependency offline `ECharts` interactive HTML dashboards (`chord` donor-phylum-to-receptor-node ribbons, `EGT/HGT × asDonor/asReceptor` quadrants, and stacked receptor-node bar charts).

---

### 10.2 `timeHGT`: `treePL` Penalized-Likelihood Fossil Calibration Paired with `--infer-geological-bounds` Coexistence Interval Algebra

Assigning a single unconstrained point estimate ("this HGT occurred at `312.4 Mya`") to a horizontally transferred gene is statistically indefensible: a horizontal transfer occurs *somewhere along the stem branch* connecting the donor lineage split (`parent_R`, upper age bound) to the basal diversification of the recipient crown clade (`child_R`, lower age bound). Moreover, while multi-species HGT clades embedded inside taxon-rich trees support formal molecular-clock rate smoothing (`treePL`), single-species orphan transfers (`-mrn 1`), 2-tip alignments, or trees whose sampled vertical clades contain paralogous duplicates cannot be calibrated directly by `treePL` without violating molecular-clock assumptions.

`blocks/timeHGT` solves both problems through a **Dual-Regime Bounded Evolutionary Chronology Engine**, controlled via `-timeHGT` and `--infer-geological-bounds` (`--include-exogenous-unresolved`, `--fill-inferred-timehgt`), and audited across four dedicated columns in `HGT_final_info.txt`: **`TreePLStatus`**, **`InferredTimeHGT`**, **`InferredMidpointMya`**, and **`TimeInferenceBasis`**.

#### 10.2.1 Regime 1: `treePL` Penalized-Likelihood Recipient-Stem Dating (`TreePLStatus = 'treePL_dated'`)

For every directionally resolved candidate (`Role` $\in \{\texttt{asReceptor}, \texttt{asDonor}\}$ with `CandidateDirectionConflict != 'yes'`, a valid native `RootedTree` of $\ge 3$ tips, positive total branch length, and a verified retained alignment of $L_{\text{sites}} > 0$ columns), `prepare_event()` and `date_event()` (`blocks/timeHGT`, lines 225–295 and 650–1090) execute a rigorous six-step calibration protocol:

1. **Exact Recipient-Stem Identification (`recipient_branch`, lines 225–271):**
   Confirming non-overlapping canonical `DonorTaxid` ($D$) and `ReceptorTaxid` ($R$), `recipient_branch()` locates the unique node pair $(\text{child}_R, \text{parent}_R)$ on the native rooted gene tree such that:
   $$\text{Tips}(\text{child}_R) \subseteq \mathcal{L}_R, \qquad \emptyset \neq \Big(\text{Tips}(\text{parent}_R) \setminus \text{Tips}(\text{child}_R)\Big) \subseteq \mathcal{L}_D$$
   (requiring $q \in \text{Tips}(\text{child}_R)$ when `Role == asReceptor`, and breaking multi-branch ties via exact set equality $\text{Tips}(\text{child}_R) \equiv \text{QueryMembersJSON}$ or $\text{PartnerMembersJSON}$).
2. **Five-Gate Speciation Crown Calibration Validator (`calibration_candidates`, lines 650–707):**
   Every internal node $u$ whose descendant tip LCA `taxid(u)` appears in `TimeLine.txt` is tested as a candidate fossil-molecular crown anchor—and **rejected** (with full JSON audit in `timeHGT/<hash>/evidence.json`) if it violates *any* of five biological validity rules:
   - *Rule C1 (No Donor–Recipient Mixing):* $\text{Tips}(u)$ must not simultaneously intersect $\mathcal{L}_D$ and $\mathcal{L}_R$ (a transferred clade's join with its donor reflects donor divergence, **not** host–donor superkingdom divergence!).
   - *Rule C2 (Monophyletic Speciation Basal Split & In-Paralog Purity, `_inparalog_monophyletic_ok`):* $\text{Tips}(u)$ must span $\ge 2$ resolved species, its immediate children must partition species into **strictly disjoint sets** ($\sum_{c} |\text{Species}(c)| = |\text{Species}(u)|$, guaranteeing $u$ is a speciation vertex rather than an ancient duplication vertex!), and any species with $>1$ copy inside $u$ must form a pure species-specific monophyletic clade.
   - *Rule C3 (Sampled Clade Completeness):* Every tip anywhere on the gene tree carrying `taxid(u)` in its lineage must reside inside $\text{Tips}(u)$ (`taxonomic clade is not monophyletic in the sampled gene tree` otherwise).
   - *Rule C4 (Induced NCBI Polytomy-Refinement Compatibility):* No internal split inside subtree $u$ may cross-cut a resolved taxonomic subclade of `taxid(u)`.
   - *Rule C5 (Temporal Monotonicity):* For every nested pair $\text{Tips}(u_{\text{young}}) \subsetneq \text{Tips}(u_{\text{old}})$, require $\text{Age}(u_{\text{old}}) > \text{Age}(u_{\text{young}})$; conflicting pairs are mutually excluded.
3. **Penalized-Likelihood `treePL` Optimization with Coexistence Upper Ceilings (`date_event`, lines 994–1070):**
   `timeHGT` writes `treepl.cfg` (`numsites = L_sites`, `smooth = 100.0`, `thorough`), fixing each validated crown anchor `cal_k` (`min = max = age_mya`) and adding non-conflicting inequality ceilings: `rootbound` ($\max \le T_{\text{root\_ceiling}}$), `stembound` on $\text{parent}_R$ ($\max \le T_{\text{ceil}} = \min(T_{\text{stem}}(D), T_{\text{stem}}(R))$), and `recbound` on $\text{child}_R$ ($\max \le T_{\text{crown}}(R)$). After `treePL` converges, `node_ages()` verifies strict ultrametricity across every internal node (`max(depths) - min(depths) <= max(1e-5, 1e-4 * age)`) and checks fixed-anchor fidelity within `rel_tol = 1e-4`.
4. **Coexistence Rate-Distortion Guard:**
   Let $t_{\text{younger}} = \text{Age}(\text{child}_R)$ and $t_{\text{older}} = \text{Age}(\text{parent}_R)$. Because a transfer between donor clade $D$ and recipient clade $R$ cannot physically predate the stem origin of either participating lineage ($T_{\text{ceil}} = \min(T_{\text{stem}}(D), T_{\text{stem}}(R))$):
   - If $t_{\text{younger}} > T_{\text{ceil}} \cdot (1 + 10^{-4})$, extreme substitution-rate distortion pushed the recipient crown older than lineage coexistence; `date_event` rejects the distorted clock fit (`rate distortion outside donor/recipient lineage coexistence window`) and routes the locus to `HGT_time_skipped.tsv` (and Regime 2 geological bounding if active).
   - Otherwise, $t_{\text{older}} \leftarrow \min(t_{\text{older}}, T_{\text{ceil}})$, yielding the conditional recipient-stem interval $[t_{\text{younger}}, t_{\text{older}}]\text{ Mya}$ (`TreePLStatus = 'treePL_dated'`, `TimeInferenceBasis = 'treePL_calibrated_recipient_stem'`).

#### 10.2.2 Regime 2: `--infer-geological-bounds` Coexistence Interval Intersection Algebra (`infer_geological_bounds`)

Whenever an HGT event lacks compatible single-copy `TimeLine.txt` crown anchors on its gene tree (for instance, singleton `-mrn 1` transfers, compact HOG-projected trees, or prokaryotic trees without internal fossil crowns), passing `--infer-geological-bounds` activates exact **Donor $\times$ Recipient Geological Coexistence Interval Algebra** (`infer_geological_bounds` in `blocks/timeHGT`, lines 358–614):

```text
================================================================================
ALGORITHM 10.1: Bounded Geological Coexistence & Branch-Ratio Algebra (timeHGT)
================================================================================
INPUT:  Undated HGT event e, patched Taxonomy DAG, TimeLine.txt,
        sampled cohort host taxids H_sampled, same-family carrier taxids C_fam
OUTPUT: Bounded interval InferredTimeHGT = [T_lower, T_upper] Mya,
        InferredMidpointMya, TreePLStatus, TimeInferenceBasis

1. DONOR EMERGENCE CEILING T_max(D):
   Resolve canonical donor taxid d_tid from DonorTaxid -> DonorNode -> LCA(MSMH_OUT).
   (d_crown, d_stem) <- lineage_age_bounds(d_tid, Taxonomy, TimeLine)
   T_max(D) <- d_stem  if d_stem != None
          else d_crown if d_crown != None
          else DomainOriginCeiling(d_tid)   // 3,936 Mya (Prok/Vir) or 2,101 Mya (Euk)

2. RECIPIENT CLADE LCA & ACQUISITION FLOOR T_min(R):
   Collect all verified host-scope carrier taxids R_obs = C_fam U {q_tid} U HostScope(MSMH_IN).
   Resolve rec_lca as the deeper of explicit ReceptorTaxid and LCA_tax(R_obs)
   (provided rec_lca does not overlap d_tid).
   (r_crown, r_stem) <- lineage_age_bounds(rec_lca, Taxonomy, TimeLine)
   If rank(rec_lca) == "species" OR (|UniqueSpecies(R_obs)| <= 1 and r_crown == None):
       T_min <- 0.0 Mya   // Terminal single-species acquisition can occur up to 0 Mya
   Else if r_crown != None:
       T_min <- r_crown   // Transfer preceded crown diversification of multi-species clade R
   Else:
       T_min <- max( { TimeLine[LCA_tax(u, v)] : u, v in R_obs } U { 0.0 } )

3. SAMPLED NON-CARRIER SISTER DIVERGENCE CEILING T_sister(R) & T_max(R):
   If Role == asReceptor and NonCarriers = (H_sampled \ R_obs) != empty:
       Walk upward along Ancestors(rec_lca) to the FIRST ancestor a* shared with >= 1
       species in NonCarriers that possesses a TimeLine[a*] age -> T_sister <- TimeLine[a*].
   CandCeil <- { x in {r_stem, T_sister} : x != None and x >= T_min }
   T_max(R) <- min(CandCeil) if CandCeil != empty
          else (r_crown if r_crown >= T_min else DomainOriginCeiling(rec_lca))

4. COEXISTENCE INTERSECTION [T_min, T_max]:
   If T_max(D) >= T_min:
       T_upper <- min(T_max(R), T_max(D))
       basis   <- "donor_stem_and_recipient_coexistence_bounded" if T_max(D) < T_max(R)
             else "recipient_stem_and_donor_coexistence_bounded"
   Else:   // Incomplete donor subclade sampling yielded T_stem(D_sub) < T_crown(R)
       T_upper <- max(T_min, T_max(R))
       basis   <- "recipient_stem_bounded_donor_subclade_younger"

5. PHYLOGENETIC BRANCH-HEIGHT PROPORTIONALITY REFINEMENT (when RootedTree exists):
   If native RootedTree uniquely identifies recipient stem (child_R, parent_R):
       Define recursive mean tip-to-node height:
         h_bar(u) = 0 if u is leaf else mean_{c in children(u)} (h_bar(c) + length(c))
       If h_bar(parent_R) > 1e-9 and 0 <= h_bar(child_R) < h_bar(parent_R):
           T_ratio <- T_upper * ( h_bar(child_R) / h_bar(parent_R) )
           If T_min < T_ratio <= T_upper:
               T_min <- T_ratio
               basis <- "phylo_branch_ratio_within_" + basis

6. EMIT BOUNDED INTERVAL & MIDPOINT:
   T_lower             <- max(0.0, min(T_min, T_upper))
   T_upper             <- max(T_lower, T_upper)
   InferredTimeHGT     <- "<T_lower>-<T_upper>"
   InferredMidpointMya <- 0.5 * (T_lower + T_upper)
   TreePLStatus        <- "no_treePL_inferred_geological_bounds"
   TimeInferenceBasis  <- "no_treePL:" + basis
================================================================================
```

Table 10.1 summarizes all **`TreePLStatus`** and **`TimeInferenceBasis`** provenance categories emitted by `blocks/timeHGT` (lines 1102–1140), which achieved **`Spearman ρ = 0.958`** against independent fossil-calibrated host node ages across `296` plant transfer loci while bounding **`98.6%`** of Archaeplastida HGTs and **`89.7%`** of HGTs across all cellular kingdoms.

| `TreePLStatus` Value | `TimeInferenceBasis` Value | Mathematical Meaning & Trigger Condition |
|---|---|---|
| **`treePL_dated`** | `treePL_calibrated_recipient_stem` | Full `treePL` penalized-likelihood chronogram (`smooth=100.0`) converged on $\ge 1$ validated monophyletic `TimeLine.txt` speciation crown anchor without coexistence rate distortion. Both `timeHGT` and `InferredTimeHGT` carry `[Younger-Older]`. |
| **`no_treePL_inferred_geological_bounds`** | `no_treePL:recipient_stem_and_donor_coexistence_bounded` | Bounded purely by taxonomic/pangenome coexistence where $T_{\max}(R) = \min(T_{\text{stem}}(R), T_{\text{sister}}(R)) \le T_{\max}(D)$ governs the upper transfer ceiling. |
| **`no_treePL_inferred_geological_bounds`** | `no_treePL:donor_stem_and_recipient_coexistence_bounded` | Bounded by donor clade emergence because the donor stem origin is younger than the recipient stem ceiling ($T_{\text{min}}(R) \le T_{\max}(D) < T_{\max}(R)$). |
| **`no_treePL_inferred_geological_bounds`** | `no_treePL:recipient_stem_bounded_donor_subclade_younger` | Sampled donor tips represent a crown subclade younger than $T_{\min}(R)$; ceiling safely falls back to $T_{\max}(R)$ rather than producing an inverted interval. |
| **`no_treePL_inferred_geological_bounds`** | `no_treePL:phylo_branch_ratio_within_<basis>` | Native `RootedTree` identified $(\text{child}_R, \text{parent}_R)$ with $0 \le \bar{h}(\text{child}_R) < \bar{h}(\text{parent}_R)$ and tightened $T_{\text{lower}} = T_{\text{upper}} \cdot \bar{h}(\text{child}_R)/\bar{h}(\text{parent}_R) > T_{\min}(R)$. |
| **`no_treePL_undated`** | `no_treePL:unresolved_or_overlapping_lineage` | `Role == unresolved` (unless `--include-exogenous-unresolved` is passed with verified foreign `MSMH_OUT`) or overlapping donor/recipient taxonomic boundaries; `InferredTimeHGT = NA`. |

---

### 10.3 Formal Mathematical Specification of Stringency Tiers `M1` through `M4` and Automated Functional/Domestication Blocks (`annotate`, `codonUsage`, `intron`, `compare`, `visualization`)

#### 10.3.1 Formal Set-Theoretic Specification of Stringency Presets `M1–M4` (`lib/thresholds.py`)

Every candidate locus $g$ reaching Step 2 threshold evaluation has already satisfied unrooted nested bipartition support (`fate > 1` at `-cut`, `-ssn`, `-asn`, `-ogs`, `-mrn`, `-mdn`) and physical genomic decontamination (`HGT_context_filter == retained` at `-flank-n`, `-txr`). Let $\mathcal{T}_{\text{topo+synteny}}$ denote this topologically and syntenically verified candidate set. Defining $\text{hBL}^+(g) = \max(0.0,\, \text{hBL}(g))$ and $\text{CH}_{\text{seq}}(g) = \min(\text{CHE}(g),\, \text{CHS}(g))$ under `METRIC_CUTOFF_POLICY = 'finite-inclusive-zero-active-v1'`, the four standardized `HGTstart` stringency tiers form structured decision regions over $(\text{AI},\, \text{hU},\, \text{hBL}^+,\, \text{CH}_{\text{seq}}) \in \mathbb{R}_{\ge 0}^3 \times [0, 100]$:

$$\mathcal{M}_1 \;\big(\texttt{M1\_hbl1\_clean}\big) = \Big\{\, g \in \mathcal{T}_{\text{topo+synteny}} \;\Big|\; \text{AI}(g) \ge 0 \;\land\; \text{hU}(g) \ge 0 \;\land\; \text{hBL}(g) \ge 1.0 \;\land\; \text{CH}_{\text{seq}}(g) \ge 0 \,\Big\}$$

$$\mathcal{M}_2 \;\big(\texttt{M2\_hu20\_ch50}\big) = \Big\{\, g \in \mathcal{T}_{\text{topo+synteny}} \;\Big|\; \text{AI}(g) \ge 0 \;\land\; \text{hU}(g) \ge 20.0 \;\land\; \text{hBL}^+(g) \ge 0 \;\land\; \text{CH}_{\text{seq}}(g) \ge 50.0\% \,\Big\}$$

$$\mathcal{M}_3 \;\big(\texttt{M3\_ai10\_hu25}\big) = \Big\{\, g \in \mathcal{T}_{\text{topo+synteny}} \;\Big|\; \text{AI}(g) \ge 10.0 \;\land\; \text{hU}(g) \ge 25.0 \;\land\; \text{hBL}^+(g) \ge 0 \;\land\; \text{CH}_{\text{seq}}(g) \ge 0 \,\Big\}$$

$$\mathcal{M}_4 \;\big(\texttt{M4\_wave\_strict}\big) = \Big\{\, g \in \mathcal{T}_{\text{topo+synteny}} \;\Big|\; \text{AI}(g) \ge 45.0 \;\land\; \text{hU}(g) \ge 70.0 \;\land\; \text{hBL}(g) \ge 1.0 \;\land\; \text{CH}_{\text{seq}}(g) \ge 80.0\% \,\Big\}$$

Table 10.2 synthesizes the mathematical properties, evolutionary target regimes, and empirical precision/recall operating points of `M1–M4` across `1,565` benchmarked genomes and `138` synthetic ground-truth transfers (`T1–T6`).

| Tier | Preset & Equivalent CLI Flags | Evolutionary Signal Geometry | Synthetic `T1–T6` Performance | Empirical `CORE` FP (`80,269` controls) & Recommended Domain Scope |
|---|---|---|---|---|
| **`M1`** (`M1_hbl1_clean`) | `-preset M1` (`-minAI 0 -minHU 0 -minHBL 1 -minCH 0 -dual-scope auto`) | Enforces ML patristic proximity ($B_{\text{out}} < 0.98\, B_{\text{in}}$) while relaxing sequence-level `BLOSUM62` saturation (`AI >= 0`, `hU >= 0`). | `Recall = 94.9%`, `Prec = 59.8%` (uncurated), `F1 = 73.4%` | **`0 / 80,269` (`0.000%` FP)**. Optimal for **Fungi** (`F1 = 92.3%`, `+42.3%` recall over `M4`) and **ancient Paleozoic/Neoproterozoic HGTs (`> 500 Mya`)** where `AI` has decayed. |
| **`M2`** (`M2_hu20_ch50`) | `-preset M2` (`-minAI 0 -minHU 20 -minHBL 0 -minCH 50 -dual-scope auto`) | Requires $\ge 20\text{ bit}$ donor margin supported by majority ($\ge 50\%$) consensus across sampled donor leaves; immune to `E = 0` long-protein `AI` compression. | `F1 = 89.7%` | **`0 / 80,269` (`0.000%` FP)**. Ideal for **Metazoa** (retaining ancient tandem arrays like *Drosophila* `cdtB`) and **Protists/`SAR`** with large multi-domain proteins. |
| **`M3`** (`M3_ai10_hu25`) | `-preset M3` (`-minAI 10 -minHU 25 -minHBL 0 -minCH 0 -dual-scope auto`) | Joint $10^{10}\times$ E-value asymmetry + $\ge 25\text{ bit}$ alignment advantage coupled with automated **Dual-Scope Cohort-LCA consolidation** (`lib/presets.py`, `lib/dual_scope.py`) in multi-species runs (`Scope 1: -opt self` $\cup$ `Scope 2: -opt LCA(cohort)` on multi-species non-`CORE` families, eliminating sister-recipient ingroup self-saturation). | **`Recall = 91.3%`, `Prec = 95.5%`, `F1 = 93.3%`** | **`0 / 80,269` (`0.000%` FP)**. **Recommended whole-proteome balanced default** across **Plants** (`11,401` total retained / `9,881` exogenous acquisitions across `123` genomes; `F1 = 93.5%`), **Animals** (*A. planipennis* `F1 = 93.8%`), and **Prokaryotes**. |
| **`M4`** (`M4_wave_strict`) | `-preset M4` (`-minAI 45 -minHU 70 -minHBL 1 -minCH 80 -dual-scope off`) | Strict 4-index intersection ($\mathcal{M}_4 \subsetneq \mathcal{M}_1 \cap \mathcal{M}_2 \cap \mathcal{M}_3$); isolates recent or ultra-conserved transfers beating vertical relatives by $\ge 10^{45}\times$. | `Prec = 100.0%`, `Recall = 76.8%`, `F1 = 86.9%` | **`0 / 80,269` (`0.000%` FP)**. Ultra-conservative confirmation of **recent Cenozoic/Mesozoic transfers** or metagenomic drafts lacking complete synteny. |

> **Caution (The `-minHBL >= 3..5` Cliff):** As proven analytically by $\text{hBL} = 100(B_{\text{in}} - B_{\text{out}})/(B_{\text{in}} + B_{\text{out}} + 10^{-6})$ and demonstrated across all four kingdoms in OFAT Panel K, when both donor and recipient branches have accumulated post-transfer substitutions ($B_{\text{out}} = 0.85, B_{\text{in}} = 0.92 \implies \text{hBL} = +3.95$), setting `-minHBL` above `1.0–2.0` (e.g., `>= 5.0`) causes true HGT recall to collapse precipitously toward `0%`. Never raise `-minHBL` above `1.0` for ancient or Mesozoic/Paleozoic scans!

#### 10.3.2 Automated Multi-Omics Functional & Post-Transfer Domestication Blocks (Step 5)

Once Step 4 finalizes `HGT_final_info.txt`, `HGTids.txt`, `COREids.txt`, and `HGT_events.txt`, Step 5 automatically executes **five downstream functional and evolutionary domestication blocks**—stratifying HGT loci by donor domain via `domain_cohort_of_leaf(MSMH_OUT)` (`lib/taxonomy_canonical.py`) into **`prohgt`** (`Bacteria`/`Archaea` donors), **`eukhgt`** (`Eukaryota` donors), **`virhgt`** (`Viruses` donors), and general **`hgt`**, and comparing them directly against both host vertical **`core`** (`COREids.txt`) and exogenous donor coding sequences (`MSMH_OUT` extracted from `subdb/`):

1. **Multi-Ontology Functional Annotation & Pathway Enrichment (`blocks/annotate`, `lib/swissprot_annotation.py`, `lib/functional_enrichment.py`, `lib/metabolic_pathway_plotter.py`):**
   Every retained candidate is annotated across **nine orthogonal functional vocabularies** in `HGT_final_info.txt`: `OGFamily` (native `OMAmer` `HOG:...` prioritized, falling back to audited global `EXF%09d`), `PfamTerm` (`GA`-verified `Pfam.hmm` domains), `KO` (`Kxxxxx` resolved via `lib/ko_resolver.py`), `KEGGTerm`, `GOTerm` (`C:`, `F:`, `P:`), `InterproscanTerm`, `EGGNOGTerm`, `PANTHERTerm`, and `SuperFamilyTerm` (via curated `Swiss-Prot` `DIAMOND` homology). In genome modes, `lib/functional_enrichment.py` tests over-representation of `GO`, `Pfam`, and `KEGG` pathways in `HGTids.txt` against the background host proteome using one-sided Fisher's exact / hypergeometric tail probabilities:
   $$p_{\text{enrich}}(t) = \sum_{j = k_t}^{\min(K_{\text{HGT}},\, M_t)} \frac{\binom{M_t}{j}\binom{N_{\text{bg}} - M_t}{K_{\text{HGT}} - j}}{\binom{N_{\text{bg}}}{K_{\text{HGT}}}}$$
   corrected for multiple hypothesis testing via Benjamini–Hochberg false discovery rate (`FDR`, $q \le 0.05$) and rendered as publication vector dot-plots and metabolic pathway diagrams (`compare/functional_enrichment/`).

2. **Codon Usage Amelioration & Compositional Convergence (`blocks/codonUsage`):**
   Newly acquired prokaryotic genes enter a eukaryotic nucleus carrying donor-like `GC3s` and synonymous codon preferences, then gradually ameliorate toward the host translational apparatus over tens to hundreds of millions of years. `blocks/codonUsage` splices phase-aware `CDS` sequences ($\ge 30\text{ nt}$) from `-gnm` + `-gff3`, invokes `codonw -all_indices -nomenu -nowarn` (handling native Linux ELF and macOS universal/Rosetta execution transparently), and computes per-gene **Codon Adaptation Index (`CAI`)**, **Effective Number of Codons (`ENC`, $\hat{N}_c \in [20, 61]$)**, **Frequency of Optimal Codons (`Fop`)**, **Codon Bias Index (`CBI`)**, **`GC`**, **third-position synonymous GC (`GC3s`)**, **`Gravy`** hydropathy, and **`Aromo`** aromaticity across `prohgt`, `eukhgt`, `core`, and `MSMH_OUT` donor CDSs (`MMSH_codon_features.tsv`). Non-parametric Mann–Whitney $U$ and Kruskal–Wallis tests (`lib/report_statistics.py`) quantify amelioration trajectories alongside vector comparative boxplots (`compare/codonusage/`).

3. **Spliceosomal Intron Gain, Phase Architecture, and Splice-Site Motif Logos (`blocks/intron` & `lib/sequence_logo.py`):**
   Acquiring spliceosomal introns is a hallmark of eukaryotic nuclear domestication of intronless prokaryotic genes (`prohgt`). `blocks/intron` first normalizes arbitrary GFF/GTF hierarchies into standardized `gene -> mRNA -> CDS/exon` models (`_normalize_gff`), extracts exact intronic, exonic, and intergenic nucleotide intervals, classifies intron codon phases (`Phase 0` between codons, `Phase 1` after nt 1, `Phase 2` after nt 2), screens extracted introns via `BLASTN` against host exons/intergenic regions to detect recent transposable-element or paralogous intron insertions, and computes position-weight Shannon information content (in bits, $0 \dots 2\text{ bits}$) across donor (`5'-GT` / exon–intron junction) and acceptor (`AG-3'` / intron–exon junction) windows:
   $$R_i = 2 - \left(-\sum_{b \in \{\text{A,C,G,T}\}} p_{i,b}\log_2 p_{i,b} + e_n\right), \qquad h_{i,b} = p_{i,b} \cdot R_i$$
   emitting crisp vector splice-site sequence logos (`*.splice_motif.svg`) comparing `prohgt`, `eukhgt`, and `core` splice junctions (`compare/intron/`).

4. **Multi-Dimensional Structural Convergence & Selective Constraint $d_N/d_S$ (`blocks/compare`):**
   `blocks/compare` integrates four quantitative domestication axes into `gene_features.tsv` and `comparison_summary.tsv`:
   - *Sequence & Dinucleotide Composition:* `GC` skew $\frac{G - C}{G + C}$, Karlin CpG and TpA dinucleotide odds ratios $\rho_{XY} = \frac{f_{XY}}{f_X f_Y}$, and Relative Synonymous Codon Usage (`RSCU`) cosine similarity against the host `CORE` codon centroid:
     $$\text{RSCU}_{a,c} = \frac{n_{a,c}}{\frac{1}{|C_a|}\sum_{c' \in C_a} n_{a,c'}}, \qquad \text{Sim}_{\text{RSCU}}(g, \text{CORE}) = \frac{\mathbf{r}(g) \cdot \bar{\mathbf{r}}(\text{CORE})}{\|\mathbf{r}(g)\|_2 \, \|\bar{\mathbf{r}}(\text{CORE})\|_2}$$
   - *Eukaryotic Gene Architecture:* `5'-UTR` and `3'-UTR` emergence lengths, exon count, and consensus splice-site strength.
   - *Domain Complexity:* `Pfam` domain count and domain packing density ($\text{domains} / \text{protein\_aa}$).
   - *Evolutionary Selective Regime ($\omega = d_N / d_S$):* Aligning each HGT protein and its translation-verified `MSMH_OUT` donor nucleotide `CDS` (`subdb_sequences.py`) in codon space and executing **`KaKs_Calculator`** (`YN`, Yang & Nielsen 2000), testing whether transferred loci evolve under active purifying selection ($\omega = d_N/d_S \ll 1$) rather than neutral pseudogenization ($\omega \approx 1$).

5. **Interactive Self-Contained Visualization & Nine-Artifact Normalization (`blocks/visualization`, `lib/report_interactive.py`, `lib/clean_deliverables.py`):**
   Finally, `blocks/visualization` and `lib/report_interactive.py` compile all phylogenetic, syntenic (`code 1` foreign flank, `code 2` native flank, `code 3` contig/gap end, `code 4` focal HGT, `code 5` co-localized HGT, `code 6` unclassified locus), chronological (`timeHGT` / `InferredTimeHGT`), and multi-omics comparison outputs into vector `.svg`/`.pdf` plates (`reportdir/`), tabular `.points.tsv` source-data sheets, and a zero-server, double-click-openable **`HGT_report.html`** dashboard with hover abbreviation tooltips (`_svg_add_tooltips`), interactive rooted Newick tree viewers, and clickable ontology cross-references. `lib/clean_deliverables.py` then seals each completed species directory (`<stem>_dir/`) into the standardized **9-artifact deliverable contract** (`HGT_final_info.txt`, `HGTids.txt`, `COREids.txt`, `HGT_report.html`, `reportdir/`, `compare/`, `alignmentdir.tar.gz`, `blastdir.tar.gz`, `treedir.tar.gz`), guaranteeing byte-reproducible archival across every scale of comparative genomics.

---

# Part IV: Installation, Complete CLI Reference Encyclopedia, Data Schemas, and HPC/Visual Operations

Part IV transitions from the biological, statistical, and algorithmic foundations of horizontal gene transfer (Parts I–III) to the definitive engineering specification and operational handbook for **`HGTstart v1.0.0`**. Every command-line flag, default threshold, subcommand, environment variable, directory path, and output column documented across Chapters 11–14 reflects the exact runtime contract of the `HGTstart v1.0.0` release. Chapter 11 establishes quantitative hardware sizing models, multi-platform installation procedures (Conda/Mamba, native C11/POSIX `nestedin13c` compilation, rootless Docker and Apptainer/Singularity HPC images, and reproducible Code Ocean compute capsules), external tool matrices, and automated verification suites. Chapter 12 specifies strict input file contracts—accompanied by a production Python pre-flight validator and isoform collapser—followed by the complete command-line reference encyclopedia covering the top-level `./hgtstart` dispatcher, all five callers (`singleseq`, `multiseqs`, `singlegenome`, `multigenomes`, and `hgtstartdb`), and all sixteen modular sub-blocks under `blocks/`. Chapter 13 dissects the dual-level output workspace anatomy and provides an exhaustive, column-by-column dictionary for all **63 columns** of the global `HGT_final_info.txt` table (together with its 32-column normalized per-species projection, optional `--au-test` columns, `HGT_direction/<hash>.json` audit schema, and programmatic `pandas`/`polars`/`tidyverse` recipes). Finally, Chapter 14 details production SLURM, PBS/Torque, and LSF job-array scaling for 100–1,000 genome campaigns, lock-free NVMe/RAM-disk `--node-scratch` staging, deterministic checkpoint/resume semantics, the four-skill `AcrossGenomes` interactive visual studio, and automated iTOL multi-ring annotation bundle generation.

---

## Chapter 11: System Requirements, Multi-Platform Installation, and Environment Verification

Deploying a Tree-of-Life phylogenomic HGT pipeline across scales ranging from a single candidate locus on a laptop to 1,000 eukaryotic or prokaryotic assemblies on a shared high-performance computing (HPC) cluster requires predictable resource budgeting and hermetic software isolation. `HGTstart v1.0.0` achieves both objectives through two architectural decisions: (1) decoupling the lightweight software engine (`< 15 MB` source and native C binaries) from the three redundancy-reduced reference database tiers (`thin`, `middle`, `fat`), and (2) routing all user executions through a single POSIX wrapper (`./hgtstart`) that scrubs host Python environment variables and binds deterministic binary shims inside `vendor/<platform>/`.

---

### 11.1 Hardware Sizing Matrix, Analytical Disk/RAM Formulas, and NVMe Scratch Planning

Unlike sequence-only BLAST wrappers whose computational cost scales linearly with query count, phylogenomic HGT inference exhibits distinct CPU, memory, and I/O bottlenecks across its three execution stages (`-step 0`, `-step 1`, and `-step 2`). Understanding how each stage consumes hardware resources prevents out-of-memory (`OOM`) scheduler terminations during `OMAmer` or `MMseqs2` indexing and avoids metadata contention on shared Lustre, GPFS, or NFS filesystems during massive gene-tree campaigns.

#### 11.1.1 Five-Scale Hardware Sizing Matrix

Table 11.1 summarizes empirical hardware profiles across five canonical campaign scales—from a single protein locus to a 500-genome bacterial pangenome campaign—evaluated under the `thin` (`70%` phylum-clustered), `middle` (`80%` class-clustered), and `fat` (`90%` genus-clustered) reference tiers.

| Campaign Archetype | Execution Mode & Sharding | Typical Query Volume ($P_{\text{raw}} \rightarrow F_{\text{trees}}$) | Recommended CPU Allocation | Peak RAM per Node / Worker | NVMe / Local Scratch IOPS & Capacity | Persistent Workdir Footprint (`default` / `-sss` / `--finalize`) | Typical Wall-Clock Runtime (`thin` DB, `FastTree`) |
|---|---|---|---|---|---|---|---|
| **1. Single Locus Audit** (`1` protein $\pm$ genomic flanks) | `-mode singleseq` (`--case 0`, unsharded) | $1$ target ($+2\text{--}6$ flank loci) $\rightarrow 1$ ML tree | `2–4` cores (`-th 4 -pj 1`) | `4–8 GB` (`thin`), `12 GB` (`fat`) | Standard SSD (`>1,000` IOPS, `2 GB` temp) | `35 MB` / `18 MB` / `12 MB` | `0.5–2.0 min` |
| **2. Single Eukaryotic Genome** (`1` species, e.g., *A. thaliana* or fungus) | `-mode singlegenome` (`--case 0` workstation or `--case 64` cluster) | $12,000\text{--}35,000$ proteins $\rightarrow 6,500\text{--}16,000$ HOG/BMG trees | `16–32` cores (`-th 2 -pj 8` or `-th 1 -pj 16`) | `16–32 GB` (Step 0 `OMAmer` + `BUSCO` peak ~`14 GB`) | Local NVMe SSD (`>15,000` IOPS, `25–50 GB` scratch) | `14–28 GB` / `4.5–8 GB` / `1.2–2.5 GB` | `1.5–4.5 h` (32 cores) |
| **3. 25-Genome Clade Scan** (e.g., fungal order or insect genus) | `-mode multigenomes` (`--case 200`, `--step0-part` + array) | $250,000\text{--}550,000$ proteins $\rightarrow 18,000\text{--}38,000$ cross-species trees | `128–256` cluster cores (`32–64` array workers $\times 4$ CPUs) | `24–32 GB` on Step 0/2 merge node; `8–12 GB` per Step 1 shard | Node-local NVMe / `/tmp` (`>30,000` IOPS, `40 GB` per active node via `--node-scratch`) | `85–160 GB` / `28–50 GB` / `12–22 GB` | `2.0–5.0 h` (256 cores) |
| **4. 125-Genome Eukaryotic Pangenome** (e.g., Archaeplastida or SAR supergroup) | `-mode multigenomes` (`--case 1000..2500`, full 3-stage distributed) | $2.2\text{M}\text{--}3.8\text{M}$ proteins $\rightarrow 65,000\text{--}120,000$ shared HOG/BMG trees | `512–1,024` cluster cores (`128–256` concurrent shards $\times 4$ CPUs) | `48–64 GB` on Step 0/2 coordinator; `8–16 GB` per Step 1 shard | Dedicated NVMe or `/dev/shm` RAM-disk (`>60,000` IOPS, `64–128 GB` node scratch; `--max-active-cases 256`) | `420–780 GB` / `130–220 GB` / `55–95 GB` | `4.5–11.0 h` (1,024 cores) |
| **5. 500-Genome Bacterial Campaign** (e.g., GTDB phylum or soil MAG cohort) | `-mode multigenomes` (`--case 2500..10000`, full 3-stage distributed) | $1.5\text{M}\text{--}2.5\text{M}$ proteins $\rightarrow 45,000\text{--}95,000$ prokaryotic family trees | `512–2,048` cluster cores (`256–512` concurrent shards $\times 4$ CPUs) | `32–64 GB` on merge node; `6–12 GB` per Step 1 shard | Node-local NVMe / RAM-disk (`>75,000` IOPS; avoids parallel FS metadata storms) | `310–600 GB` / `95–170 GB` / `45–80 GB` | `3.0–7.5 h` (1,024 cores) |

> **Tip (Why `multigenomes` Scales Sub-Linearly with Species Count):** In `multigenomes` mode, `HGTstart` performs **joint cross-species clustering** (`-clust hog+revolutionhtl`) over one unified `Query_sequences_id.txt`. Conserved vertical orthologs shared across $N = 125$ genomes collapse into a single `OMAmer` HOG and `REvolutionH-tl` speciation (`S`) unit, requiring only **one** shared `Pfam`/`vOG` pool (`scandb`) and **one** or two representative ML trees rather than $125$ redundant per-species searches. Consequently, scaling from $1$ genome to $125$ genomes increases tree construction volume by only $\sim 6\text{--}8\times$ rather than $125\times$.

#### 11.1.2 Analytical Resource Estimation Formulas

System administrators and bioinformaticians planning dedicated allocations on institutional clusters can estimate memory, CPU concurrency, scratch storage, and persistent disk capacity prior to job submission using four analytical sizing equations.

1. **Per-Case CPU & Memory Budget (`Step 1` Workers):**
   Within each Step 1 shard (`--case-id K`), the pipeline spawns `-pj` concurrent family workers, each permitted up to `-th` threads:
   $$\text{CPU}_{\text{case}} = \text{th} \times \text{pj}$$
   $$\text{RAM}_{\text{case}} \approx 1.5\text{ GB} + \text{pj} \times \left(0.65\text{ GB} + 0.18\text{ GB} \times \text{th} + \alpha_{\text{db}}\right)$$
   where $\alpha_{\text{db}}$ accounts for reference index memory residency per active worker ($\alpha_{\text{thin}} \approx 0.4\text{ GB}$, $\alpha_{\text{middle}} \approx 0.9\text{ GB}$, $\alpha_{\text{fat}} \approx 1.8\text{ GB}$). On an 8-core compute node allocation, setting `-th 1 -pj 8` maximizes family-level throughput while holding $\text{RAM}_{\text{case}}$ below `12 GB` on `thin`. When `-tbt iqtree` is used instead of `-tbt FastTree`, `-th 2 -pj 4` or `-th 4 -pj 2` provides better per-tree likelihood vectorization.

2. **Step 0 & Step 2 Coordinator Memory Formula:**
   During `OMAmer` annotation (`omamerdb.h5`), `BUSCO` profiling, and final cross-species collation:
   $$\text{RAM}_{\text{coord}} \approx \max\!\left(12\text{ GB},\; 6.5\text{ GB} + 2.2\text{ GB} \times 10^{-6} \cdot P_{\text{total}} + 0.04\text{ GB} \cdot N_{\text{species}}\right)$$
   where $P_{\text{total}}$ is the total number of ≥40 aa proteins across all $N_{\text{species}}$ input proteomes. Even for $P_{\text{total}} = 4 \times 10^6$ proteins across $N_{\text{species}} = 200$ genomes, $\text{RAM}_{\text{coord}} \approx 23.3\text{ GB}$, fitting comfortably inside a standard `32–64 GB` high-memory queue slot.

3. **Ephemeral Scratch Footprint & `--max-active-cases` Slot Bounding:**
   During Step 1, each active shard materializes temporary `scandb` FASTA pools, `MMseqs2`/`DIAMOND` temporary indexes, untrimmed alignments, and `TrimAl` intermediates before publishing compressed results. Without slot bounding, $C_{\text{active}}$ simultaneous shards consume:
   $$D_{\text{scratch}} \approx C_{\text{active}} \times \bar{s}_{\text{pool}} \times \beta_{\text{tier}}$$
   where $\bar{s}_{\text{pool}} \approx 85\text{ MB}$ is the mean transient working set per active case slot and $\beta_{\text{tier}} \in \{1.0, 1.7, 2.8\}$ corresponds to `{thin, middle, fat}`. Passing `--max-active-cases K` bounds $C_{\text{active}} \le K$ across the entire shared workdir via non-blocking POSIX file locks (`fcntl.flock` on `.hgtstart6/slots/0.lock .. (K-1).lock`), while passing `--node-scratch` diverts all transient I/O off the network filesystem onto node-local NVMe or `/dev/shm` RAM-disks.

4. **Persistent Storage Footprint Across Cleanup Modes:**
   Let $F_{\text{trees}}$ denote the number of evaluated representative gene trees and $H_{\text{ret}}$ denote the number of retained HGT loci across $N_{\text{species}}$ assemblies. Total persistent disk usage $D_{\text{persist}}$ under the three storage policies follows:
   $$D_{\text{persist}}(\text{default}) \approx 1.1\text{ MB} \cdot F_{\text{trees}} + 18\text{ MB} \cdot N_{\text{species}}$$
   $$D_{\text{persist}}(\texttt{-sss}) \approx 0.28\text{ MB} \cdot F_{\text{trees}} + 14\text{ MB} \cdot N_{\text{species}}$$
   $$D_{\text{persist}}(\texttt{--finalize}) \approx 0.12\text{ MB} \cdot H_{\text{ret}} + 11\text{ MB} \cdot N_{\text{species}}$$
   Inaddition to computed outputs, host storage must accommodate at least one reference database tier (`thin`: `~18 GB` unpacked; `middle`: `~46 GB` unpacked; `fat`: `~98 GB` unpacked). Storing `-db` on a fast read-mostly SSD volume or staging `routinedatabase/` onto shared flash storage yields a `1.8–3.4×` speedup during Step 0 and Step 1 Round-1 pool extraction.

#### 11.1.3 Parallel Filesystem Metadata & NVMe IOPS Considerations

On multi-tenant Lustre and GPFS clusters, metadata servers (`MDS`) throttle jobs that execute hundreds of thousands of small `open()`/`stat()`/`unlink()` calls per minute. `HGTstart v1.0.0` incorporates three native mitigations against metadata throttling:
- **SQLite & Offset-Indexed Reference Buckets (`subdb/*.pep` + `*.offset` + `idx/subdb_lookup/*.sqlite`):** Sequence retrieval performs direct byte-offset `pread` seeks into consolidated phylum archives instead of opening millions of individual single-sequence FASTA files.
- **Reusable Lock-Free Scratch Slots (`--node-scratch`):** Ephemeral `MMseqs2` database shards and alignment files live inside reusable node-local directories (`/tmp/hgtstart6-<uid>-<sha256>/slot<k>`) on XFS/ext4 NVMe or tmpfs `/dev/shm`, committing only final `.treefile`, `.fas`, and `_2refseq_merged` outputs back to the shared filesystem.
- **Tarball Deliverable Consolidation (`clean_deliverables.py`):** Upon Step 2 completion, per-species alignments, BLAST/MMseqs2 hit tables, and Newick gene trees are bundled into `alignmentdir.tar.gz`, `blastdir.tar.gz`, and `treedir.tar.gz`, reducing permanent inode consumption per species from $>10,000$ files to **9 root deliverables** (`< 45` total inodes including `reportdir/` and `compare/`).

---

### 11.2 Multi-Platform Installation: Conda/Mamba, Native C/Java Compilation, Rootless HPC Containers, and Code Ocean Capsule

`HGTstart v1.0.0` supports Linux (`x86_64`, kernel `>= 3.10`, glibc `>= 2.17`) and macOS (`arm64` Apple Silicon and `x86_64` Intel, macOS `>= 12.0`). Windows users should install inside **WSL2** (Ubuntu 22.04/24.04 LTS) with native Linux filesystem paths (`/home/<user>/...` rather than `/mnt/c/...` to avoid 9P DrvFs I/O penalties).

#### 11.2.1 Standard Conda / Mamba Installation (`environment.yml`)

The recommended installation path on workstations and user-managed cluster accounts uses `mamba` (or `conda` with the `libmamba` solver) to provision the exact `Python 3.11` scientific stack and all bioinformatics executables declared in `environment.yml`:

```yaml
# Verbatim environment.yml from HGTstart v1.0.0
name: hgtstart
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - python=3.11
  - numpy>=1.26
  - scipy>=1.11
  - pandas>=2.0
  - matplotlib>=3.7
  - biopython>=1.81
  - ete3>=3.1.3
  - pytables>=3.8
  - iqtree>=2.2
  - fasttree>=2.1
  - diamond>=2.1
  - mmseqs2>=15
  - blast>=2.14
  - hmmer>=3.3
  - mafft>=7.5
  - muscle>=3.8
  - famsa>=2.2
  - trimal>=1.4
  - treepl>=1.0
  - omamer>=2.0
  - busco>=5.5
  - revolutionhtl>=2.0
  - codonw
  - kaks_calculator2
  - make
  - c-compiler
```

Execute the four-step bootstrap sequence from a clean shell:

```bash
# Step 1: Clone the official HGTstart v1.0.0 repository
git clone https://github.com/Fanxiao-hh/HGTstart.git
cd HGTstart

# Step 2: Build and activate the isolated Conda/Mamba environment (~5-10 min)
mamba env create -f environment.yml
conda activate hgtstart

# Step 3: Compile native C11 nestedin13c and populate vendor/<platform>/ tool shims (<5 sec)
bash scripts/install_deps.sh

# Step 4: Verify version string and JSON runtime readiness
./hgtstart --version
./hgtstart --check-runtime
```

If certain specialized binaries (for example, an institutionally compiled AVX-512 `iqtree2`, custom `treePL`, or `KaKs_Calculator`) reside in non-Conda module directories alongside custom shared libraries, register them during `install_deps.sh` via `--extra-bin-dir` and `--extra-lib-dir`:

```bash
bash scripts/install_deps.sh \
  --extra-bin-dir /opt/bio/iqtree-2.3.6/bin \
  --extra-bin-dir /opt/bio/treePL/bin \
  --extra-lib-dir /opt/bio/treePL/lib
```

`scripts/install_deps.sh` automatically generates lightweight POSIX `#!/bin/sh` wrapper shims under `vendor/linux/` (or `vendor/mac/`) that export `LD_LIBRARY_PATH` (Linux) or `DYLD_LIBRARY_PATH` (macOS) before `exec`-ing each resolved binary.

> **Note (macOS Apple Silicon `arm64` Compatibility):** Several legacy Bioconda packages (`treepl`, `codonw`, `kaks_calculator2`) publish `osx-64` binaries alongside universal or native `osx-arm64` Python packages. On Apple Silicon Macs (`M1/M2/M3/M4`), if `mamba env create -f environment.yml` reports a missing `osx-arm64` build for `codonw` or `treepl`, create the environment with `CONDA_SUBDIR=osx-64 mamba env create -f environment.yml` (running seamlessly under Rosetta 2), while `scripts/install_deps.sh` still compiles `blocks/native/mac/nestedin13c` natively for `arm64` using AppleClang (`cc -O2`).

#### 11.2.2 Native C Engine Compilation (`blocks/nestedin13c_src`) and Java/Python Parity Engines

At the heart of Step 2 sits **`nestedin13c`** (`nestedin13c 3.0.0-native-root-direction`), a zero-dependency C11/POSIX (`libc` + `libm` + `libpthread`) implementation of unrooted topological nesting discovery, Minimal Ancestor Deviation (MAD) and outgroup rooting, phylogeny-coupled 3-set metrics (`AI`, `hU`, `hBL`, `CHE`, `CHS`, `CHBL`), and native empty-ingroup baselines ($E_{\text{in}}=1.0, S_{\text{in}}=0.0, \text{hBL}=100.0$). Compared with the legacy JVM engine (`blocks/nestedIn13.jar`) and pure-Python reference engine (`blocks/nestedIn13.py`), `nestedin13c` eliminates JVM startup overhead, reduces memory consumption by $>15\times$, and accelerates 100,000-tree scans by `30–65×` via native `pthread` work queues.

The source tree (`blocks/nestedin13c_src/`) consists of six modular C translation units and two standalone C unit-test suites:
- `main.c` — Apache Commons CLI-compatible argument parser, `pthread` worker pool, and file lock orchestration;
- `newick.c` — Zero-copy recursive/iterative Newick parser supporting arbitrary polytomies, quoted taxon labels, and bootstrap/branch-length annotations;
- `taxonomy.c` — In-memory NCBI `nodes.dmp`/`names.dmp`/`merged.dmp` DAG traversal and 14-group donor/receptor rank resolver;
- `phylo.c` & `phylo.h` — Patristic distance matrix calculation, native MAD root optimization across all edges within `--root-window`, outgroup monophyly verification, and edge contraction below `-cut`;
- `hgt.c` & `nestedin13.h` — Unrooted split screening, `skip`/`outgroup`/`ingroup` set partitioning, empty-ingroup baseline evaluation, and rooted `asReceptor`/`asDonor` vote aggregation;
- `util.c` — Arena/dynamic string and vector allocators;
- `test_newick.c` & `test_phylo.c` — Standalone C verification harnesses for Newick edge invariants and MAD rooting precision.

To manually compile, optimize for host CPU microarchitecture (e.g., `-O3 -march=native`), and run the C-level unit tests:

```bash
cd blocks/nestedin13c_src

# Clean, compile with host-tuned optimization, and execute C unit harnesses
make clean
make CC=gcc CFLAGS="-O3 -march=native -Wall -Wextra -std=gnu11 -D_GNU_SOURCE"
make test_newick test_phylo
./test_newick
./test_phylo

# Install into platform-specific native dispatch directory (linux or mac)
PLAT=$(uname -s | tr '[:upper:]' '[:lower:]' | sed 's/darwin/mac/')
mkdir -p "../native/${PLAT}"
cp nestedin13c "../native/${PLAT}/nestedin13c"
chmod 0755 "../native/${PLAT}/nestedin13c"
"../native/${PLAT}/nestedin13c" -version
# Expected: nestedin13c 3.0.0-native-root-direction
```

`blocks/inferHGT` resolves the inference binary in strict priority order: (1) explicit `-nestedin13c /path/to/nestedin13c` CLI override, (2) `blocks/native/<platform>/nestedin13c` (optionally cached in `HGTSTART_NATIVE_CACHE` on compute nodes to avoid shared-FS binary contention), and (3) automatic fallback to `blocks/nestedIn13.py` or `java -jar blocks/nestedIn13.jar` (requiring Java JRE `>= 11` only if the C binary is intentionally bypassed for legacy regression audits).

#### 11.2.3 Reference Database Acquisition (`scripts/download_db.sh`)

After installing the software stack, download one or more pre-built `RefSeq + GTDB R232` reference database tiers using `scripts/download_db.sh`, which supports automatic mirror failover (`auto`, `hgtstart`, `zenodo`, `sciencedb`) and cryptographic SHA-256 verification:

```bash
# Download and SHA-256-verify the compact 'thin' database (70% phylum clustering)
bash scripts/download_db.sh --tier thin --dest /data/databases/hgtstart_db

# Optional: download the 'fat' database (90% genus clustering) for fine-grained donor resolution
bash scripts/download_db.sh --tier fat --dest /data/databases/hgtstart_db --mirror auto
```

On first execution against a newly unpacked `-db` directory, `./hgtstart` automatically invokes `lib/patch_taxdump.py:ensure_taxdump_patched(db)` to inject canonical `Archaeplastida` and `Chromalveolate` supergroup nodes into `<db>/routinedatabase/taxdump/` idempotently (protected by atomic lockfile), ensuring consistent 14-group eukaryotic and prokaryotic donor/receptor resolution across all subsequent runs. Note that in read-only container mounts, you should trigger `./hgtstart -mode singleseq --help` or run one quick initialization command with write permission to `<db>/routinedatabase/taxdump/` **before** binding `-db` read-only (`:ro`).

#### 11.2.4 Docker & Rootless Apptainer / Singularity Containers for Multi-Tenant HPC

Most shared academic and national supercomputing centers disallow root privileges (`docker run`) on compute nodes and instead mandate rootless **Apptainer** (formerly **Singularity**) `.sif` images. Below are production, reproducible container definitions for both Docker and Apptainer.

**Production `Dockerfile` (`HGTstart v1.0.0`):**

```dockerfile
FROM condaforge/mambaforge:24.3.0-0

LABEL org.opencontainers.image.title="HGTstart" \
      org.opencontainers.image.version="v1.0.0" \
      org.opencontainers.image.licenses="GPL-3.0" \
      org.opencontainers.image.source="https://github.com/Fanxiao-hh/HGTstart"

ARG DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential gcc make curl ca-certificates procps \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/HGTstart
COPY environment.yml /opt/HGTstart/environment.yml

RUN mamba env create -f /opt/HGTstart/environment.yml \
    && mamba clean -afy

ENV PATH="/opt/conda/envs/hgtstart/bin:${PATH}" \
    MPLBACKEND="Agg" \
    LC_ALL="C.UTF-8"

COPY . /opt/HGTstart
RUN bash /opt/HGTstart/scripts/install_deps.sh \
    && ln -s /opt/HGTstart/hgtstart /usr/local/bin/hgtstart \
    && /opt/HGTstart/hgtstart --check-runtime

ENTRYPOINT ["/opt/HGTstart/hgtstart"]
CMD ["--help"]
```

Build and run with Docker on a Linux/macOS workstation (passing `--user $(id -u):$(id -g)` so output files inherit host ownership):

```bash
docker build -t hgtstart:1.0.0 .

# Execute Reviewer Demo inside Docker
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD/demo_docker_out:/work" \
  --entrypoint bash hgtstart:1.0.0 \
  -c "HGTSTART_DEMO_OUT=/work/demo_out bash /opt/HGTstart/demo/run_demo.sh"
```

**Rootless Apptainer / Singularity Definition (`HGTstart.def`) & Cluster Execution:**

```singularity
Bootstrap: docker
From: condaforge/mambaforge:24.3.0-0

%files
    . /opt/HGTstart

%post
    export DEBIAN_FRONTEND=noninteractive
    apt-get update && apt-get install -y --no-install-recommends \
        build-essential gcc make curl ca-certificates
    rm -rf /var/lib/apt/lists/*
    mamba env create -f /opt/HGTstart/environment.yml
    mamba clean -afy
    export PATH="/opt/conda/envs/hgtstart/bin:${PATH}"
    cd /opt/HGTstart && bash scripts/install_deps.sh
    chmod -R a+rX /opt/HGTstart /opt/conda/envs/hgtstart

%environment
    export PATH="/opt/HGTstart:/opt/conda/envs/hgtstart/bin:${PATH}"
    export MPLBACKEND="Agg"
    export LC_ALL="C.UTF-8"

%runscript
    exec /opt/HGTstart/hgtstart "$@"

%test
    /opt/HGTstart/hgtstart --version
    /opt/HGTstart/hgtstart --check-runtime
```

Build the immutable `.sif` file (using `--fakeroot` on cluster build nodes or converting directly from a Docker tarball) and run cleanly with isolated bind mounts:

```bash
# Build Apptainer SIF image without root privileges
apptainer build --fakeroot hgtstart_v1.0.0.sif HGTstart.def

# Pre-patch taxdump once while mounted read-write, then bind -db read-only (:ro) in production!
apptainer exec --cleanenv \
  --bind /scratch/databases/hgtstart_db_thin:/db:ro \
  --bind /scratch/projects/fungi25:/work \
  --bind "${SLURM_TMPDIR:-/tmp}:/node_scratch" \
  --env HGTSTART_NODE_SCRATCH=/node_scratch \
  hgtstart_v1.0.0.sif \
  hgtstart -mode singlegenome \
    -db /db -fl /work/A_nidulans.faa -id 162425 \
    -gnm /work/A_nidulans.fna -gff3 /work/A_nidulans.gff3 \
    -preset M1 -cut 70 -flank-n 1 -th 16 --node-scratch \
    -workdir /work/A_nidulans_out
```

> **Reviewer Guardrail (`--cleanenv` in Apptainer/Singularity):** Always pass `--cleanenv` (or `-e`) when launching Apptainer on HPC clusters. Without `--cleanenv`, Apptainer inherits the host shell's `PYTHONPATH`, `PYTHONUSERBASE`, `PERL5LIB`, and `R_LIBS_USER` from `~/.bashrc`, which can collide with Python 3.11 C-extensions (`numpy`, `scipy`, `tables`, `ete3`) inside the container. Although `./hgtstart` proactively unsets `PYTHONHOME`, `PYTHONPATH`, `LD_PRELOAD`, and `LD_LIBRARY_PATH` when a bundled `vendor/` Python interpreter is present, `--cleanenv` guarantees complete host-container isolation across all sub-processes.

#### 11.2.5 Reproducible Code Ocean Compute Capsule (`HGTstart_CodeOcean_Capsule`)

For zero-configuration peer review and archival reproducibility, `HGTstart v1.0.0` ships a turnkey Code Ocean compute capsule (`HGTstart_CodeOcean_Capsule/`):
- `metadata/metadata.yml` — Capsule metadata, authorship, and GPL-3.0 license;
- `environment/Dockerfile` — Deterministic Ubuntu 20.04 + Miniconda3 + Bioconda container (`python=3.11`, `numpy=1.26.4`, `mmseqs2`, `diamond`, `iqtree`, `fasttree`, `hmmer`, `mafft`, `muscle`, `trimal`, `blast`, `omamer`);
- `code/run` — Single-click reproducible bash driver (`set -ex`) that compiles `nestedin13c`, writes `version.txt` and `runtime_check.json`, executes the complete 645-test regression suite (`unittest_summary.log`), runs `./hgtstart -mode singlegenome -preset M3` on `/data/mini_thin_db` and `/data/Ath_demo.{faa,fna,gff3}`, copies all deliverables into `/results/`, and asserts positive recall (`Ath_HGT_01`, `Role=asReceptor`, `Donor=Bacteria.Bacillota.Lactobacillales`) and `FP = 0` across negative controls (`demo_verification.txt`).

Users can execute the capsule locally outside Code Ocean by invoking:

```bash
cd HGTstart_CodeOcean_Capsule/code
DATA_DIR="$PWD/../data" RESULTS_DIR="$PWD/../results_local" HGTSTART_THREADS=4 bash ./run
```

Or trigger cloud execution programmatically via the Code Ocean REST API:

```bash
curl -s -X POST "https://codeocean.com/api/v1/computations" \
  -H "Authorization: Bearer ${CO_API_TOKEN}" \
  -H "Content-Type: application/json" \
  -d "{\"capsule_id\": \"${CAPSULE_ID}\"}"
```

---

### 11.3 External Dependencies Matrix, Isolated Vendor Shim Resolution, Environment Variables, and Automated Self-Test Suite

#### 11.3.1 Complete External Dependencies & Python Library Matrix

Table 11.2 catalogs every external binary and Python package utilized by `HGTstart v1.0.0`, its minimum validated version, its `vendor/<platform>/` shim identifier, the specific pipeline stage/block it powers, and degradation behavior if an optional binary is absent.

| Dependency / Package | Category | Tested Version Contract | `vendor/` Shim Name | Governing Pipeline Stage / Block | Requirement Level & Fallback Behavior |
|---|---|---|---|---|---|
| **`Python` (CPython)** | Core Runtime | `3.10–3.12` (`3.11` in Conda) | `vendor/<plat>/...` or `HGTSTART_PYTHON` | Top-level `hgtstart`, all 5 callers, all Python blocks | **Mandatory.** Must include standard `sqlite3`, `zlib`, `gzip`, `tarfile`, `fcntl`. |
| **`nestedin13c`** | Native C11 Engine | `3.0.0-native-root-direction` | `blocks/native/<plat>/nestedin13c` | Step 2 (`blocks/inferHGT`): unrooted split search, MAD/OA rooting, 3-set metrics | **Mandatory** (compiled from `blocks/nestedin13c_src/`). Fallback: `nestedIn13.py` / `nestedIn13.jar`. |
| **`MMseqs2`** | Homology & Clustering | `>= 15.0` | `mmseqs` | Step 1 (`-clust`, `-sst mmseqs` default), Step 2 flank Round-2 (`-s 5.7`), `hgtstartdb` (`linclust`) | **Mandatory** for default `-sst mmseqs` and database construction. |
| **`DIAMOND`** | Homology & Orthology | `>= 2.1` | `diamond` | Step 0/2 Swiss-Prot annotation & flank screen; Step 1 `REvolutionH-tl` within-HOG all-vs-all; `-sst diamond` | **Mandatory** for Swiss-Prot annotation and `hog+revolutionhtl` clustering. |
| **`NCBI BLAST+`** | Homology & Introns | `>= 2.14` | `blastp`, `blastn`, `makeblastdb` | Optional `-sst blastp`; Step 2 `blocks/intron` (`blastn` homologous splice-site comparison) | **Required for `intron` block** and `-sst blastp`; skipped cleanly if no GFF/introns. |
| **`HMMER3`** | Profile HMM Search | `>= 3.3` | `hmmscan`, `hmmsearch`, `hmmpress`, `hmmbuild` | Step 1 (`blocks/buildhog` batch `Pfam.hmm` + `viruses.hmm` vOG profile scan); `hgtstartdb annotate` | **Mandatory** for Pfam/vOG domain-guided `scandb` pool assembly and `compare` domains. |
| **`OMAmer`** | Hierarchical HOGs | `>= 2.0` | `omamer` | Step 0 (`blocks/annotate`) rapid *k*-mer placement into `omamerdb.h5`; `hgtstartdb annotate` | **Mandatory** for HOG modes (`hog+revolutionhtl`, `hog+mmseqs`, `hog`). |
| **`REvolutionH-tl`** | BMG `S`/`D` Typing | `>= 2.0` (`2.0.1`) | Python CLI in Conda env | Step 1 (`lib/query_bmg.py`) Best-Match Graph speciation (`S`) vs duplication (`D`) ortholog splitting | **Recommended default** (`-clust hog+revolutionhtl`); falls back to `hog+mmseqs` if `-clust hog+mmseqs` set. |
| **`BUSCO`** | Single-Copy Controls | `>= 5.5` | `busco` (via `blocks/coregene`) | Step 0 (`blocks/coregene`) automated lineage resolution & single-copy vertical `COREids.txt` extraction | **Required for genome modes** (`singlegenome`, `multigenomes`) to populate `COREids.txt` for `compare`/`codonUsage`/`intron`. |
| **`FAMSA`** | Ultra-Fast MSA | `>= 2.2` | `famsa` | Step 1 (`blocks/buildtree`, `-align famsa` or `-align auto` on large sequence sets) | **Recommended** (selected automatically by `-align auto` for large homolog pools). |
| **`MAFFT`** | Multiple Alignment | `>= 7.5` | `mafft` | Step 1 (`blocks/buildtree`, `-align mafft` or `-align auto` for medium-sized pools) | **Mandatory** (primary high-accuracy aligner in `-align auto`). |
| **`MUSCLE`** | Multiple Alignment | `>= 3.8` | `muscle` | Step 1 (`blocks/buildtree`, `-align muscle` or compact family fallback) | **Optional / Standard** (`-align muscle`; Note: MUSCLE v3 CLI syntax `-in/-out` or v5 auto-handled). |
| **`TrimAl`** | MSA Trimming | `>= 1.4` | `trimal` | Step 1 (`blocks/buildtree` automated column trimming `-automated1` / gap filtering prior to ML tree inference) | **Mandatory** to prevent gappy/misaligned termini from distorting branch lengths (`hBL`) and MAD rooting. |
| **`FastTree`** | Fast ML Phylogeny | `>= 2.1` | `FastTree` | Step 1 (`blocks/buildtree`, `-tbt FastTree` default ML gene-tree inference with SH-aLRT local supports) | **Mandatory** for default `-tbt FastTree`. |
| **`IQ-TREE 2`** | Full ML & AU Test | `>= 2.2` | `iqtree` | Step 1 (`-tbt iqtree` full ML + UFBoot); Step 2 (`--au-test` / `blocks/auTest` RELL 10,000-rep AU test of vertical $H_0$) | **Required when `-tbt iqtree` or `--au-test` is active.** |
| **`treePL`** | Penalized Likelihood Clock | `>= 1.0` | `treePL` | Step 2 (`-timeHGT` / `blocks/timeHGT` fossil/TimeLine-calibrated recipient-stem molecular dating) | **Optional** (required only when `-timeHGT` is passed; `--infer-geological-bounds` works without `treePL`). |
| **`CodonW`** | Codon Bias Metrics | `>= 1.4.4` | `codonw` | Step 2 (`blocks/codonUsage`: CAI, CBI, Fop, ENC, GC3s, Gravy, Aromo across HGT vs `CORE` vs `MSMH_OUT`) | **Optional / Standard** (used in genome modes with `-gnm` + `-gff3`). |
| **`KaKs_Calculator2`** | Evolutionary Rates | `>= 2.0` | `KaKs_Calculator` | Step 2 (`blocks/compare` selective pressure $K_a, K_s, K_a/K_s$ adaptive evolution comparison) | **Optional** (used in `compare` adaptive evolution panels when CDS pairs exist). |
| **`numpy`, `scipy`, `pandas`** | Scientific Python | `>=1.26`, `>=1.11`, `>=2.0` | Bundled / Conda Python | Matrix algebra, Mann–Whitney / Fisher / BH-FDR / NNLS tests, tabular collation | **Mandatory.** |
| **`biopython`, `ete3`, `pytables`** | Bio / HDF5 Python | `>=1.81`, `>=3.1.3`, `>=3.8` | Bundled / Conda Python | Sequence/Newick manipulation (`ete3` NCBI/tree parsing), `omamerdb.h5` PyTables HDF5 access | **Mandatory.** |
| **`matplotlib`** | Vector Graphics | `>= 3.7` | Bundled / Conda Python | Headless (`Agg`) `.svg`/`.pdf`/`.png` figure generation in `visualization`, `compare`, `intron`, `acrossgenomes` | **Mandatory.** |

*(Note on Alignment Trimming & Secondary R/Plot Integrations: While users preparing custom alignments externally sometimes employ `ClipKIT`, `HGTstart`'s internal `blocks/buildtree` pipeline standardizes strictly on `TrimAl` so that site retention and `AlignmentSites` counts fed to `treePL` remain 100% deterministic across platforms. All built-in `HGTstart` statistical plots and interactive HTML5 ECharts dashboards run natively in Python + bundled JavaScript [`echarts.min.en.js`, `jspdf.umd.min.js`] with **zero** mandatory R runtime dependency; optional R `tidyverse`/`ggtree` downstream recipes are provided in Chapter 13.)*

#### 11.3.2 Complete Environment Variable Reference

`HGTstart v1.0.0` recognizes a tightly scoped set of environment variables for runtime bootstrapping, HPC scheduler integration, node-local scratch redirection, and reproducible benchmarking (Table 11.3).

| Environment Variable | Consuming Module(s) | Default / Precedence | Exact Runtime Behavior |
|---|---|---|---|
| `HGTSTART_PYTHON` | `hgtstart` (top-level POSIX shim) | `python3` (used only if `vendor/<plat>/*python*` is absent) | Overrides the Python 3 interpreter invoked by `./hgtstart` in Conda/source installations. |
| `HGTSTART_NODE_SCRATCH` | `lib/family_flow.py` (`--node-scratch`) | Checked **1st** before `SLURM_TMPDIR`, `LSB_JOB_TMPDIR`, `TMPDIR` | Directory on a distinct node-local filesystem (`st_dev != workdir.st_dev`) used for ephemeral Step 1 `slot0..K` pools. |
| `SLURM_CPUS_PER_TASK` | `lib/caller_steps.py:auto_cores()`, `tools/hgtstart-8cpu.sh` | Checked **1st** when `-th -1` is passed | Automatically binds worker thread count under SLURM allocations. |
| `LSB_DJOB_NUMPROC` | `lib/caller_steps.py:auto_cores()` | Checked **2nd** when `-th -1` is passed | Automatically binds worker thread count under IBM Spectrum LSF allocations. |
| `PBS_NUM_PPN` | `lib/caller_steps.py:auto_cores()` | Checked **3rd** when `-th -1` is passed | Automatically binds worker thread count under PBS / Torque / OpenPBS allocations. |
| `LSB_JOBINDEX` | `tools/build_ex_*.py` | Scheduler-injected `1..N` | Array shard index consumed by auxiliary EX database builder utilities under LSF. |
| `HGTSTART_NATIVE_CACHE` | `lib/vendor_tools.py` | Unset (executes directly from `blocks/native/<plat>/`) | Optional node-local directory where `nestedin13c` is staged once per compute node to prevent NFS binary read contention across thousands of shards. |
| `HGTSTART_BLASTDIR_STAGING` | `lib/family_flow.py` | Unset | Optional staging directory for high-throughput Step 1 `blastdir` intermediate writes before atomic publish. |
| `HGTSTART_FLANK_CASES` | `blocks/inferHGT`, `lib/flanking_blast` | Auto-scaled | Controls sub-batch partitioning of flanking protein homology queries during Step 2 decontamination. |
| `HGTSTART_SEARCH_CASES` | `lib/search_cases.py` | Auto-scaled | Controls batch granularity for Round-1/Round-2 bucketed searches. |
| `HGTSTART_ENRICHMENT_OFFLINE` | `lib/enrichment_kegg.py` | Unset (`0`) | Set to `1` on air-gapped HPC compute nodes to force strictly offline KEGG/GO pathway enrichment using bundled metadata tables without attempting HTTP lookups. |
| `HGTSTART_UNIPROT_DIR` / `HGTSTART_ENRICHMENT_DIR` | `lib/functional_enrichment.py` | `<db>/routinedatabase/uniprot` | Custom override path for curated Swiss-Prot / functional enrichment lookup tables. |
| `HGTSTART_REFERENCE_REGISTRY` | `blocks/compare`, `blocks/codonUsage` | Auto-resolved from `-dbpath` | Optional explicit path to a reference CDS/genome registry TSV when extracting `MSMH_OUT` donor coding sequences. |
| `HGTSTARTDB_WRITE_PROCS` | `callers/hgtstartdb` | Auto-scaled from `--jobs`/`--threads` | Caps concurrent writer processes during `hgtstartdb build` / `merge` archive serialization. |
| `HGTSTART_DEMO_DB`, `HGTSTART_DEMO_DATA`, `HGTSTART_DEMO_OUT`, `HGTSTART_THREADS` | `demo/run_demo.sh` | `demo/mini_thin_db`, `demo/data`, `demo/demo_out`, `2` | Customizes database, input data, output path, and CPU threads for the self-contained Reviewer Demo. |
| `XDG_CACHE_HOME` | `blocks/buildtree`, `lib/flank_swissprot.py` | `~/.cache` (or node scratch) | Redirects `matplotlib` font caches and `ete3`/tool user caches; point to `$SLURM_TMPDIR/.cache` on read-only `$HOME` clusters. |

#### 11.3.3 Automated Environment Verification (`--check-runtime`, `demo/run_demo.sh`, and 633-Test Regression Suite)

Every new installation, container build, or HPC module update should pass three ascending levels of automated verification before launching production analyses.

**Level 1 — Instant JSON Runtime Readiness Audit (`./hgtstart --check-runtime`):**
Running `./hgtstart --check-runtime` inspects the active Python interpreter, all required C/Python extensions, the compiled `nestedin13c` native binary, and every registered `vendor/<platform>/` executable shim, returning a machine-parsable JSON diagnostic report (exit code `0` when `"status": "ready"`, exit code `2` on missing mandatory dependencies):

```bash
./hgtstart --check-runtime
```

Representative healthy JSON output:

```json
{
  "status": "ready",
  "version": "HGTstart v1.0.0",
  "platform": "linux",
  "python": {
    "executable": "/opt/conda/envs/hgtstart/bin/python3.11",
    "version": "3.11.9"
  },
  "python_packages": {
    "numpy": "ok",
    "scipy": "ok",
    "pandas": "ok",
    "matplotlib": "ok",
    "Bio": "ok",
    "ete3": "ok",
    "tables": "ok"
  },
  "native_engine": {
    "nestedin13c": "blocks/native/linux/nestedin13c",
    "ready": true
  },
  "tools": {
    "mmseqs": "/opt/HGTstart/vendor/linux/mmseqs",
    "diamond": "/opt/HGTstart/vendor/linux/diamond",
    "hmmscan": "/opt/HGTstart/vendor/linux/hmmscan",
    "FastTree": "/opt/HGTstart/vendor/linux/FastTree",
    "iqtree": "/opt/HGTstart/vendor/linux/iqtree",
    "mafft": "/opt/HGTstart/vendor/linux/mafft",
    "famsa": "/opt/HGTstart/vendor/linux/famsa",
    "trimal": "/opt/HGTstart/vendor/linux/trimal",
    "omamer": "/opt/HGTstart/vendor/linux/omamer"
  }
}
```

**Level 2 — End-to-End Reproducible Reviewer Smoke Test (`bash demo/run_demo.sh`, `< 60 seconds`):**
`demo/run_demo.sh` executes a complete `Step 0 → Step 1 → Step 2` `singlegenome` run against the bundled miniature reference database (`demo/mini_thin_db/`, containing real `subdb/*.pep`/`.offset` buckets, `idx/pfidx.gz`, `hogidx.gz`, SQLite lookup indexes, `Pfam.hmm`, `uniprot_sprot.dmnd`, `TimeLine.txt`, `gtdb_phylum_map.tsv`, and `taxdump/`) and a four-locus *Arabidopsis thaliana* (`taxid: 3702`) test assembly (`demo/data/Ath_demo.{faa,fna,gff3}`):

```bash
HGTSTART_THREADS=4 bash demo/run_demo.sh
```

The script programmatically asserts seven biological and software invariants:
1. `HGT_final_info.txt`, `HGTids.txt`, `HGT_report.html`, and `reportdir/*.svg` are generated without error;
2. `HGTids.txt` contains **exclusively** `['Ath_HGT_01']` (100% recall on the planted `Bacteria.Bacillota.Lactobacillales -> Viridiplantae` transfer);
3. Native plant flanking loci (`Ath_flank_up1`, `Ath_flank_dn1`) and the vertical eukaryotic control (`Ath_CORE_01`) yield **`0` false positives**;
4. `Role == 'asReceptor'` and `'Bacteria.Bacillota' in DonorNode`;
5. `AI > 50.0` (`105.62`) and `CHE == 100.0%`;
6. `hU > 100.0` (`294.0`) and `CHS == 100.0%`;
7. `50.0 <= hBL < 100.0` (`73.2`, proving that `hBL` is computed against a finite vertical Viridiplantae ingroup—*Physcomitrium*, *Marchantia*, *Chlamydomonas*—rather than merely triggering the `100.0` empty-ingroup fallback).

**Level 3 — Complete 633-Test Unit & Regression Suite (`tests/`):**
For developers modifying blocks, compiling custom `nestedin13c` builds, or validating unusual HPC filesystems, execute the full Python `unittest` suite covering ~90 test modules (633 individual unit and integration assertions spanning `fixformat`, `protein_quality`, `contig_flanks`, `flank_swissprot`, `flank_votes`, `nestedin13c` empty-ingroup baselines, `MAD`/outgroup direction voting, `--au-test`, `timeHGT` geological bounds, WGD `EventKey` deduplication, `--case` sharding, `--step0-part`, `--step2-part`, `clean_deliverables`, and `HGT_report.html` rendering):

```bash
python3 -m unittest discover -s tests -p "test_*.py" -v
```

All tests must report `OK` before deploying custom changes into production.

---

## Chapter 12: Input File Preparation & Complete Command-Line Reference Encyclopedia

Reliable genome-wide horizontal gene transfer discovery begins with unambiguous linkage between protein sequences, genomic coordinates, and taxonomic identifiers, followed by precise parameterization of homology sampling, tree reconstruction, topological nesting, rooting, and syntenic decontamination. Figure M7 summarizes the end-to-end operational architecture of `HGTstart v1.0.0`, tracing how validated input files flow through the master `./hgtstart` dispatcher, the five specialized callers, the sixteen modular sub-blocks, the three-stage HPC shard-and-merge engine, and the downstream visual analytics ecosystem.

![Figure M7. Comprehensive operational map of the HGTstart v1.0.0 CLI callers, input file contracts, three-stage distributed SLURM/PBS/LSF sharding topology, 63-column output schema, and AcrossGenomes visual ecosystem.](figures/Fig_M07_CLI_Modes_IO_Ecosystem_and_HPC_Sharding.png)

---

### 12.1 Strict Input File Contracts, Isoform Collapsing, GFF3/GTF Linkage, and Pre-Flight Sanitization Scripts

Over `80%` of user-reported failures in automated phylogenomic pipelines stem not from tree inference itself, but from subtle formatting discrepancies between proteome FASTA headers and GFF3/GTF `CDS` attributes, uncollapsed alternative splice isoforms inflating apparent copy numbers, or obsolete NCBI TaxIDs. `HGTstart v1.0.0` pairs non-destructive internal normalization (`lib/fixformat.py` and `lib/protein_quality.py`) with strict pre-flight input contracts.

#### 12.1.1 Protein FASTA (`-fl *.faa`) & Isoform Collapsing Contract

1. **Primary Identifier Tokenization:** `HGTstart` parses each FASTA defline (`>ID optional description`) by splitting on the first ASCII whitespace character (`line[1:].split()[0]`). Every primary token within a proteome must be **100% unique**.
2. **Forbidden Characters & Non-Destructive Scrubbing:** Primary protein IDs must not contain Newick or internal delimiter tokens: `:`, `,`, `;`, `(`, `)`, `[`, `]`, `'`, `"`, `@` (Specifically `@@`, which `HGTstart` reserves for `<id>@@<taxid>` tip tagging), or `--` (reserved for `Clade--Phylum--Species.` lineage prefixes). If a FASTA header contains embedded ASCII control characters (`ord(ch) < 32`, such as NCBI nr multi-header `\x1c` separators), `lib/fixformat.py:convert_pep()` automatically writes a sanitized sibling copy `<path>.2` without modifying the user's original file.
3. **Minimum Sequence Length & Quality Policy (`protein-min40-homopolymer-v1`):** During Step 0, `lib/protein_quality.py` strips terminal stop-codon asterisks (`*`) and whitespace, excluding short peptide fragments (`< 40` amino acids) from homology search and tree building while recording every exclusion—with its exact residue length and SHA-256 sequence digest—in `<workdir>/query_quality.json` (`"physical_loci_unchanged": true`). Physical genomic coordinates in the GFF3 remain untouched so locus indexing is never shifted.
4. **Collapsing Alternative Isoforms to Primary Longest Protein:** Eukaryotic annotations (RefSeq, Ensembl, Phytozome, BRAKER3) frequently annotate 2–15 alternative mRNA splice isoforms per physical gene locus (`AT1G01010.1`, `AT1G01010.2`, ...). Although `HGTstart`'s flanking context engine (`lib/genomic_context.py`) automatically deduplicates overlapping transcripts at the physical gene level when counting `-flank-n` neighbors, feeding uncollapsed isoforms in `-fl` forces Step 0/1 to annotate and cluster redundant splice variants. Best practice is to **collapse `-fl` to one primary (longest CDS/protein) isoform per gene** prior to launching `singlegenome` or `multigenomes`.
5. **Unique File Stems Across Multi-Species Cohorts:** In `multiseqs` and `multigenomes`, per-species deliverables are written to `<fl_stem>_dir/` (where `<fl_stem>` is `os.path.splitext(os.path.basename(fl))[0]`). Every input proteome in a multi-species run **must** therefore have a distinct filename stem (e.g., `A001_Arabidopsis_thaliana.faa`, `A002_Chlamydomonas_reinhardtii.faa`—never `SpA/proteome.faa` and `SpB/proteome.faa`). When filenames carry a systematic `<SpCode>_` prefix (matching `[A-Za-z]+\d+_` or `s\d+__`, such as `A001_`), ensure protein IDs inside `.faa` and `.gff3` either match directly or use `clean_deliverables.py`'s automated prefix normalization consistently.

#### 12.1.2 Genome Assembly (`-gnm *.fna`) & Annotation (`-gff3 | -gtf | -gff`) Contract

Supplying `-gnm` together with `-gff3`, `-gtf`, or `-gff` unlocks four major analytical subsystems: (i) **physical flanking-gene & whole-scaffold chimera decontamination** (`-flank-n`, `-txr`, `>=50%` foreign-scaffold rejection, and `>=10 N` assembly-gap breaking), (ii) **codon usage adaptation profiling** (`blocks/codonUsage`), (iii) **multi-dimensional HGT-vs-CORE structural & $K_a/K_s$ comparison** (`blocks/compare`), and (iv) **intron gain and splice-motif conservation analysis** (`blocks/intron`).

- **SeqID (Chromosome/Scaffold) Exact Match:** Column 1 (`seqid`) of every feature row in the GFF3/GTF file must match the first whitespace-delimited token of a `>seqid` header in `-gnm` verbatim (watch out for `Chr1` vs. `1` or `scaffold_01` vs. ` lcl|scaffold_01`).
- **Three-Tier Feature Hierarchy & `protein_id` Linkage:** Standard GFF3 files begin with `##gff-version 3` and encode `gene` $\rightarrow$ `mRNA` (via `Parent=<gene_ID>`) $\rightarrow$ `CDS` / `exon` (via `Parent=<mRNA_ID>`), carrying `protein_id=<ProtID>` on `CDS` lines matching the exact FASTA ID in `-fl`. Standard GTF files encode `gene_id "..." ; transcript_id "..." ; protein_id "..." ;` in Column 9.
- **Automatic Non-Destructive GFF Normalization (`fixformat.py`):** When an annotation file lacks `##gff-version` or omits `protein_id=` on `CDS` lines (common in Maker, Exonerate, Augustus, or Prodigal GFFs where the FASTA protein ID matches the `mRNA` `ID` or `gene` `ID` modulo a trailing `.t1`/`.p1` suffix), `fixformat.py:convert_gff()` automatically resolves `mRNA`/stem matches against `-fl` and writes a clean GFF3 sibling file `<gff_path>.2` with explicit `ID=gene-...`, `ID=rna-...`, `ID=cds-...`, and `protein_id=...` tags.
- **Assembly Gap Contiguity Rule (`>= 10` Ns):** Runs of $\ge 10$ consecutive ambiguous bases (`N`/`n`) inside a scaffold are treated by `contig_flanks.py` and `--prefilter-flanks` as physical contiguity breaks so a bacterial contaminant contig scaffolded onto a host chromosome via `100-N` Hi-C/mate-pair padding can never borrow host flanking verification across the gap.

#### 12.1.3 Multi-Species Manifest TSV, Positional List Files, and NCBI `TaxID` Resolution

In `multiseqs` and `multigenomes`, species inputs (`-fl`, `-id`, `-gnm`, and `-gff3`/`-gtf`/`-gff`) must be **positionally paired** in identical species order ($1..N$). `HGTstart v1.0.0` supports two interchangeable multi-species specification formats:

1. **Comma-Separated Positional CLI Strings** (convenient for $2\text{--}10$ species):
   ```bash
   ./hgtstart -mode multigenomes -db /data/hgtstart_db_thin \
     -fl Sp1.faa,Sp2.faa,Sp3.faa \
     -id 3702,3055,3218 \
     -gnm Sp1.fna,Sp2.fna,Sp3.fna \
     -gff3 Sp1.gff3,Sp2.gff3,Sp3.gff3 \
     -preset M3 -cut 50 -flank-n 1 -th 16 -workdir plants3_work
   ```
2. **Line-by-Line Positional List Files (`peplist.txt`, `fnalist.txt`, `gfflist.txt`, `taxlist.txt`)** (recommended for $10\text{--}1,000+$ genomes, avoiding OS `ARG_MAX` command-line length limits):
   `lib/fixformat.py:expand_list_files()` automatically detects when `-fl`, `-gnm`, `-gff3`, or `-id` points to a manifest list file (one absolute path or integer `taxid` per line; `#` comments and blank lines ignored) and expands them identically in memory:
   ```bash
   ./hgtstart -mode multigenomes -db /data/hgtstart_db_thin \
     -fl manifests/peplist.txt \
     -id manifests/taxlist.txt \
     -gnm manifests/fnalist.txt \
     -gff3 manifests/gfflist.txt \
     --case 500 --step 0 -workdir clade125_work
   ```

**Master Species Manifest TSV Convention & NCBI `TaxID` Rules:**
For large comparative studies, maintain a single human-readable `species_manifest.tsv` with columns `species_code`, `organism_name`, `taxid`, `proteome_faa`, `genome_fna`, and `annotation_gff3`, from which the four positional list files are generated automatically (see Script 12.1 below). Every `taxid` must satisfy three rules:
- Must be a positive integer ($\ge 1$) present in `<db>/routinedatabase/taxdump/nodes.dmp` or `merged.dmp` (`HGTstart` automatically translates merged historical TaxIDs via `merged.dmp`).
- If sequencing a **novel species, undescribed strain, or metagenome-assembled genome (MAG)** without a species-level NCBI TaxID, assign the **lowest valid ancestor TaxID** in NCBI Taxonomy (e.g., genus, family, order, or phylum TaxID—never invent synthetic IDs above `9000000` that do not exist in `nodes.dmp`).
- For prokaryotic datasets classified with **GTDB-Tk (R232)**, assign the corresponding NCBI species/genus/phylum `TaxID` in `-id` while optionally passing `--gtdb-tip-taxa gtdb_tips.tsv` so prokaryotic donor clades are cross-annotated in `DonorNodeGTDB`.

#### 12.1.4 Ready-to-Run Python Pre-Flight Validator, Isoform Collapser & List Compiler (`hgtstart_preflight.py`)

Save and run the standalone script below before launching any `singlegenome` or `multigenomes` campaign. It parses `species_manifest.tsv`, validates NCBI `TaxID` membership (resolving `merged.dmp`), collapses alternative isoforms to the single longest protein per gene, sanitizes illegal Newick/control characters, verifies `seqid` and `CDS -> protein_id` coordinate linkage (`>= 95%` match threshold), checks filename stem uniqueness, and writes ready-to-submit `peplist.txt`, `fnalist.txt`, `gfflist.txt`, and `taxlist.txt` files.

```python
#!/usr/bin/env python3
"""hgtstart_preflight.py — Pre-flight validator, primary-isoform collapser,
and positional list compiler for HGTstart v1.0.0 campaigns.

Usage:
  python3 hgtstart_preflight.py \
    --manifest species_manifest.tsv \
    --db /path/to/hgtstart_db_thin \
    --outdir preflight_clean \
    --collapse-isoforms
"""
import argparse
import csv
import os
import re
import sys
from pathlib import Path

BAD_ID_CHARS = re.compile(r"[:;,()\[\]'\"\x00-\x1f]|@@|--")


def load_ncbi_taxids(taxdump_dir: Path):
    valid = set()
    merged = {}
    nodes = taxdump_dir / "nodes.dmp"
    merged_f = taxdump_dir / "merged.dmp"
    if not nodes.is_file():
        raise FileNotFoundError(f"Missing nodes.dmp in {taxdump_dir}")
    with nodes.open() as fh:
        for line in fh:
            tid = line.split("\t|", 1)[0].strip()
            if tid.isdigit():
                valid.add(tid)
    if merged_f.is_file():
        with merged_f.open() as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                    merged[parts[0]] = parts[1]
    return valid, merged


def parse_fasta_lengths(path: Path, check_headers: bool = False):
    seqs = {}
    dups = []
    bad_hdrs = []
    cur_id, buf = None, []
    with path.open(errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(buf)
                raw_token = line[1:].strip().split()[0] if line[1:].strip() else ""
                if not raw_token or (check_headers and BAD_ID_CHARS.search(raw_token)):
                    bad_hdrs.append(raw_token or "<EMPTY>")
                if raw_token in seqs:
                    dups.append(raw_token)
                cur_id, buf = raw_token, []
            else:
                buf.append(line.strip().rstrip("*"))
        if cur_id is not None:
            seqs[cur_id] = "".join(buf)
    return seqs, dups, bad_hdrs


def parse_attr(attr_str: str, is_gtf: bool):
    d = {}
    for item in attr_str.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if is_gtf and " " in item:
            k, v = item.split(None, 1)
            d[k] = v.strip('"')
        elif "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d


def inspect_and_collapse(row, outdir: Path, collapse: bool):
    sp = row["species_code"].strip()
    faa = Path(row["proteome_faa"]).resolve()
    fna = Path(row["genome_fna"]).resolve()
    gff = Path(row["annotation_gff3"]).resolve()

    prots, dups, bad_hdrs = parse_fasta_lengths(faa, check_headers=True)
    if dups:
        raise ValueError(f"[{sp}] Duplicate protein IDs in {faa}: {dups[:5]}")
    if bad_hdrs:
        raise ValueError(f"[{sp}] Illegal Newick/delimiter chars in {faa} IDs: {bad_hdrs[:5]}")

    scaffolds, _, _ = parse_fasta_lengths(fna, check_headers=False)
    scaf_lens = {k: len(v) for k, v in scaffolds.items()}

    # Parse GFF3/GTF hierarchy: gene -> mRNA/transcript -> CDS (protein_id)
    is_gtf = gff.suffix.lower() == ".gtf"
    mrna_to_gene = {}
    mrna_to_prot = {}
    cds_seqids = set()
    oob_coords = 0

    with gff.open(errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9:
                continue
            seqid, _, ftype, start_s, end_s, _, _, _, attr_s = cols[:9]
            start, end = int(start_s), int(end_s)
            tags = parse_attr(attr_s, is_gtf)
            if ftype in ("mRNA", "transcript"):
                mid = tags.get("transcript_id" if is_gtf else "ID", "")
                gid = tags.get("gene_id" if is_gtf else "Parent", mid)
                if mid:
                    mrna_to_gene[mid] = gid.split(",")[0]
            elif ftype == "CDS":
                cds_seqids.add(seqid)
                if seqid in scaf_lens and (start < 1 or end > scaf_lens[seqid]):
                    oob_coords += 1
                mid = tags.get("transcript_id" if is_gtf else "Parent", "").split(",")[0]
                pid = tags.get("protein_id") or (mid if mid in prots else tags.get("ID", ""))
                if pid in prots:
                    mrna_to_prot[mid or pid] = pid
                    if (mid or pid) not in mrna_to_gene:
                        mrna_to_gene[mid or pid] = tags.get("gene_id", mid or pid)

    missing_scafs = cds_seqids - set(scaf_lens)
    if missing_scafs:
        raise ValueError(f"[{sp}] GFF seqids missing from genome FASTA: {sorted(missing_scafs)[:5]}")
    if oob_coords > 0:
        raise ValueError(f"[{sp}] {oob_coords} CDS features exceed scaffold lengths in {fna}")

    linked_prots = set(mrna_to_prot.values()) & set(prots)
    linkage_ratio = len(linked_prots) / max(1, len(prots))
    if linkage_ratio < 0.90:
        raise ValueError(
            f"[{sp}] Low protein-to-GFF CDS linkage: {len(linked_prots)}/{len(prots)} "
            f"({100.0 * linkage_ratio:.1f}% < 90.0%). Check protein_id attributes!"
        )

    if not collapse:
        ge40 = sum(1 for s in prots.values() if len(s) >= 40)
        return str(faa), str(fna), str(gff), len(prots), ge40, linkage_ratio

    # Select single longest protein isoform per physical gene locus
    gene_best_pid = {}
    for mid, pid in mrna_to_prot.items():
        gid = mrna_to_gene.get(mid, pid)
        plen = len(prots[pid])
        if gid not in gene_best_pid or plen > len(prots[gene_best_pid[gid]]) or (
            plen == len(prots[gene_best_pid[gid]]) and pid < gene_best_pid[gid]
        ):
            gene_best_pid[gid] = pid

    keep_pids = set(gene_best_pid.values()) if gene_best_pid else set(prots)
    clean_faa = outdir / f"{sp}_{faa.stem}.primary.faa"
    kept_ge40 = 0
    with clean_faa.open("w") as out_f:
        for pid, seq in prots.items():
            if pid in keep_pids:
                if len(seq) >= 40:
                    kept_ge40 += 1
                out_f.write(f">{pid}\n{seq}\n")
    return str(clean_faa.resolve()), str(fna), str(gff), len(keep_pids), kept_ge40, linkage_ratio


def main():
    ap = argparse.ArgumentParser(description="Pre-flight validator for HGTstart v1.0.0")
    ap.add_argument("--manifest", required=True, help="Input species_manifest.tsv")
    ap.add_argument("--db", required=True, help="HGTstart reference database root (-db)")
    ap.add_argument("--outdir", required=True, help="Output directory for clean lists & primary FASTAs")
    ap.add_argument("--collapse-isoforms", action="store_true", help="Write primary longest-isoform FASTAs")
    args = ap.parse_args()

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    valid_tax, merged_tax = load_ncbi_taxids(Path(args.db) / "routinedatabase" / "taxdump")

    peps, fnas, gffs, taxs, stems = [], [], [], [], set()
    with open(args.manifest) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for idx, row in enumerate(reader, 1):
            tid = row["taxid"].strip()
            if tid in merged_tax:
                print(f"[INFO] Row {idx} ({row['species_code']}): merged taxid {tid} -> {merged_tax[tid]}")
                tid = merged_tax[tid]
            if tid not in valid_tax:
                raise ValueError(f"Row {idx} ({row['species_code']}): taxid {tid} not in NCBI taxdump")

            pep_p, fna_p, gff_p, n_tot, n_ge40, l_rat = inspect_and_collapse(
                row, outdir, args.collapse_isoforms
            )
            stem = Path(pep_p).stem
            if stem in stems:
                raise ValueError(f"Duplicate proteome stem '{stem}' detected; stems must be unique!")
            stems.add(stem)
            peps.append(pep_p)
            fnas.append(fna_p)
            gffs.append(gff_p)
            taxs.append(tid)
            print(f"[PASS] {row['species_code']:12s} | taxid={tid:<8s} | isoforms={n_tot:<6d} "
                  f"(>=40aa: {n_ge40:<6d}) | GFF-link={100*l_rat:5.1f}%")

    (outdir / "peplist.txt").write_text("\n".join(peps) + "\n")
    (outdir / "fnalist.txt").write_text("\n".join(fnas) + "\n")
    (outdir / "gfflist.txt").write_text("\n".join(gffs) + "\n")
    (outdir / "taxlist.txt").write_text("\n".join(taxs) + "\n")
    print(f"[READY] Validated {len(peps)} assemblies -> {outdir}/{{peplist,fnalist,gfflist,taxlist}}.txt")


if __name__ == "__main__":
    sys.exit(main() or 0)
```

---

### 12.2 Master `hgtstart` Dispatcher & Complete Flag-by-Flag Reference for All Five Callers

#### 12.2.1 Single-Entrypoint Architecture & Argument Normalization Contract

`HGTstart v1.0.0` enforces a strict **Single-Entrypoint Contract**: all user and scheduler executions enter through `./hgtstart` (except standalone database curation via `callers/hgtstartdb` or expert custom block chaining in Section 12.3). Upon invocation, `./hgtstart` executes four deterministic actions:
1. **Isolated Runtime Binding:** Inspects `uname -s` (`Darwin` vs. `Linux`); if a bundled CPython runtime exists under `vendor/<platform>/`, it clears `PYTHONHOME`, `PYTHONPATH`, `LD_PRELOAD`, `LD_LIBRARY_PATH`, and `DYLD_LIBRARY_PATH` and re-execs with `-s` (ignoring user `~/.local` site-packages); otherwise it invokes `${HGTSTART_PYTHON:-python3}`.
2. **Pre-Dispatch Diagnostics Interception:** Handles standalone workspace audit and maintenance commands (`--version`, `-V`, `--help`, `-h`, `--check-runtime`, `--status`, `--check-step`, `--prefilter-flanks`, `--ex-family-lookup`, `--ex-family-annotate-only`) directly without requiring `-mode`.
3. **Mandatory Taxdump Supergroup Patching:** Extracts `-db` and executes `patch_taxdump.ensure_taxdump_patched(db)` once (protected by file lock) so `Archaeplastida` and `Chromalveolate` taxonomic groupings are guaranteed to exist before any caller loads `nodes.dmp`.
4. **Verbatim `execv` Caller Dispatch & Dash Normalization:** Strips `-mode <name>` and forwards all remaining arguments via `os.execv` to `callers/<mode>`. Inside every caller, `lib/caller_steps.py:normalize_argv()` normalizes single-dash (`-workdir`, `-minAI`, `-flank-n`, `-case`) and double-dash (`--workdir`, `--minAI`, `--flank-n`, `--case`) flags equivalently, supporting both `-flag value` and `--flag=value` POSIX/GNU forms.

**POSIX Master Synopsis:**

```text
# Standard Pipeline Execution (Modes: singleseq | multiseqs | singlegenome | multigenomes)
hgtstart -mode <mode> -db <dir> -fl <fasta|list> -id <taxid|list> \
  [-target <IDs|file>] [-gnm <fasta|list>] [-gff3 <file|list> | -gtf <file|list> | -gff <file|list>] \
  [-workdir <dir>] [-step <0|1|2|all>] [--step0-part <plan|inputs|K|merge>] \
  [--step2-part <prepare|1..N|flank:1..M|annotate|species:1..M|finalize|merge>] \
  [--case <N>] [--case-id <1..N>] [--max-active-cases <K>] [--node-scratch] \
  [-th <int|-1>] [-pj <int>] [-clust <method>] [-mmseqs-threshold <0..1>] \
  [-sst <mmseqs|diamond|blastp|auto>] [-tt <int>] [-py <int>] [-cs <int>] [-sf <int>] \
  [-align <auto|muscle|mafft|famsa>] [-tbt <FastTree|iqtree>] \
  [-prefilter <on|off>] [-pfhu <num>] [-pfai <num>] [-pfchs <num>] [-pft <taxid>] [-pfskip <taxid>] \
  [-don <groups>] [-opt <group>] [-ign <pattern>] [-cut <0..100>] \
  [-ssn <int>] [-asn <int>] [-ogs <int>] [-mrn <int>] [-mdn <int>] \
  [-preset <M1..M4>] [-dual-scope <auto|on|off>] \
  [-minAI <num>] [-minHU <num>] [-minHBL <num>] [-minCH <0..100>] \
  [-txr <1|2|3>] [-flank-n <int>=1] \
  [--root-method <mad|outgroup|none>] [--root-outgroup <file>] [--root-window <num>] \
  [--direction-outgroup-assist] [--gtdb-tip-taxa <tsv>] [--timetree-dir <dir>] \
  [-timeHGT] [--au-test] [--au-replicates <int>] [--au-threads <int>] \
  [-omamer-db <h5>] [-pfam-db <hmm>] [-resume] [-force] [-quiet] [-fat] [-sss] [--finalize]

# Standalone Pre-Dispatch Diagnostic & Maintenance Commands
hgtstart --version | -V
hgtstart --help    | -h
hgtstart --check-runtime
hgtstart --status --workdir <dir>
hgtstart --check-step <0|1|2> --workdir <dir>
hgtstart --prefilter-flanks -db <dir> -fl <faa> -gnm <fna> -gff3 <gff3> -id <taxid> -workdir <dir>
hgtstart --ex-family-lookup <EXF_ID ...> -db <dir>
hgtstart --ex-family-annotate-only -db <dir> -workdir <dir> -th <int>
```

#### 12.2.2 Comparative Behavioral Matrix of the Five Callers

Table 12.1 contrasts the operational scope, allowed arguments, clustering defaults, sharding capabilities, and deliverable layouts of the four `hgtstart -mode` callers plus the dedicated database builder `callers/hgtstartdb`.

| Operational Dimension | `singleseq` | `multiseqs` | `singlegenome` | `multigenomes` | `hgtstartdb` |
|---|---|---|---|---|---|
| **Invocation Entrypoint** | `hgtstart -mode singleseq` | `hgtstart -mode multiseqs` | `hgtstart -mode singlegenome` | `hgtstart -mode multigenomes` | `callers/hgtstartdb <subcmd>` |
| **Input Species Count** | Exactly `1` (`-fl`, `-id`) | `1` or $N$ (comma-list or list file) | Exactly `1` (`-fl`, `-id`) | $N \ge 1$ (comma-list or list file) | Thousands of RefSeq/GTDB assemblies |
| **`-target` Behavior** | Optional: `1` protein ID (omitted = 1st FASTA record); pulls flanking neighbors as `FLANKING` (`--search-only`) | Optional: comma-IDs or ID file matched across all `-fl` proteomes (omitted = all proteins) | **Forbidden** (evaluates complete proteome) | **Forbidden** (evaluates complete proteomes of all $N$ species) | Not applicable |
| **Default `-clust` Method** | `none` | `hog+revolutionhtl` | `hog+revolutionhtl` | `hog+revolutionhtl` | `mmseqs linclust` (`0.70/0.80/0.90`) |
| **Default `-workdir`** | `<target>_dir` (or `work` if `-target` omitted) | `multiseqs_work` (+ `<stem>_dir/` per species) | `<fl_stem>_dir` | `multigenomes_work` (+ `<stem>_dir/` per species) | Explicit `--outdir` / `--workdir` |
| **BUSCO `COREids.txt` & Multi-Omics (`compare`, `codonUsage`, `intron`)** | Optional / lightweight single-locus report | Runs per species when genomic context & `CORE` present | **Full suite enabled** (`CORE` + `codonUsage` + `compare` + `intron` + `HGT_report.html`) | **Full suite enabled** jointly + distributed per species into `<stem>_dir/` | Pre-computes `pfidx.gz`, `hogidx.gz`, `subdb/`, `exclude/subdb/` |
| **Distributed `--step0-part`** | Not applicable ($N=1$) | Supported (`plan\|inputs\|1..M\|merge`) | Not applicable ($N=1$) | Supported (`plan\|inputs\|1..M\|merge`) | Supported via `--step` / `--case` / `--phase` |

#### 12.2.3 Exhaustive Flag-by-Flag CLI Reference Tables (`hgtstart` & All 4 Detection Callers)

Every parameter accepted by `hgtstart` in `v1.0.0` is documented across Tables 12.2A–12.2E with its exact normalized flag(s), data type, default value, allowed domain, governing stage/block, and mathematical or algorithmic effect.

**Table 12.2A — Input Data, Reference Paths & Workspace Routing Flags**

| Flag & Accepted Aliases | Type | Default | Allowed Range / Choices | Governing Stage / Block | Detailed Functional & Algorithmic Effect |
|---|---|---|---|---|---|
| `-mode`, `--mode` | `string` | *(Required)* | `singleseq`, `multiseqs`, `singlegenome`, `multigenomes` | `hgtstart` dispatcher | Selects target caller binary under `callers/<mode>`, strips `-mode` from `argv`, patches `<db>/routinedatabase/taxdump` if needed, and dispatches via `os.execv`. |
| `-db`, `--db` | `path` | *(Required)* | Existing valid HGTstart DB directory (`thin`, `middle`, or `fat`) | All Stages (`0, 1, 2`) | Root directory providing `subdb/`, `exclude/subdb/`, `idx/` (`pfidx.gz`, `hogidx.gz`), and `routinedatabase/` (`taxdump/`, `oma/omamerdb.h5`, `pfam/Pfam.hmm`, `uniprot/`, `TimeLine.txt`, `gtdb_phylum_map.tsv`). |
| `-fl`, `--fl` | `path` / `list` | *(Required)* | File path (`single*`); comma-separated paths or line-by-line `peplist` file (`multi*`) | Step 0 (`fixformat`, `protein_quality`), Step 2 (`flanking`) | Full protein FASTA proteome(s). Even in `singleseq`/`multiseqs`, pass the **full** proteome when using `-gnm`/`-gff3` so physical flanking protein sequences can be extracted for decontamination. |
| `-id`, `--id` | `int` / `list` | *(Required)* | Integer NCBI TaxID $\ge 1$; comma-separated or `taxlist` file in `multi*` modes | Step 0 (`taxdump`, `coregene`), Step 2 (`inferHGT`) | Anchors each assembly to the NCBI taxonomy DAG (with automatic `merged.dmp` translation), determines recipient lineage (`-opt self`), skips self-donor matching in `-don`, and selects the auto-BUSCO lineage. |
| `-target`, `--target` | `string` / `path` | `None` | Comma-separated protein IDs or 1-ID-per-line file (**`singleseq` & `multiseqs` only**) | Step 0 (`step0_split` / `select_multi_queries`) | In `singleseq`, selects exactly 1 target protein (defaulting to the 1st FASTA entry if omitted) and registers $\pm\text{flank-n}$ neighbors as `FLANKING` (`--search-only`). In `multiseqs`, subsets target IDs across all species (raising an error if any requested ID is absent across all `-fl` files). |
| `-gnm`, `--gnm` | `path` / `list` | `None` | Genome nucleotide FASTA(s), comma-separated or `fnalist` file matching `-fl` length | Step 0 (`contig_flanks`), Step 2 (`inferHGT`, `codonUsage`, `compare`, `intron`) | Enables `>= 10 N` scaffold gap detection, CDS nucleotide extraction for CodonW CAI/ENC/GC3s, $K_a/K_s$ selective pressure estimation, and intron splice-site sequence extraction. |
| `-gff3`, `--gff3` / `-gtf`, `--gtf` / `-gff`, `--gff` | `path` / `list` | `None` | Structural gene annotation file(s), comma-separated or `gfflist` file matching `-fl` length | Step 0 (`fixformat`), Step 2 (`HGT_context_filter`, `compare`, `codonUsage`, `intron`) | Maps protein IDs to physical genomic coordinates, strand, exon/intron phases, and circular replicon topology; activates whole-scaffold chimera (`>= 50%` foreign) and `-flank-n` syntenic host-gene verification. |
| `-workdir`, `--workdir` | `path` | Mode-dependent | Writable filesystem path (created if absent) | All Stages (`0, 1, 2`) | Primary run workspace. Defaults to `<target>_dir` or `work` (`singleseq`), `<fl_stem>_dir` (`singlegenome`), `multiseqs_work` (`multiseqs`), or `multigenomes_work` (`multigenomes`). |
| `-omamer-db`, `--omamer-db` | `path` | `<db>/routinedatabase/oma/omamerdb.h5` | Valid OMAmer `.h5` database file | Step 0 (`blocks/annotate`) | Overrides the default OMAmer HDF5 database used for *k*-mer Hierarchical Orthologous Group assignment. |
| `-pfam-db`, `--pfam-db` | `path` | `<db>/routinedatabase/pfam/Pfam.hmm` | Pressed HMMER3 `.hmm` library (`.h3f/.h3i/.h3m/.h3p` present) | Step 1 (`blocks/buildhog`), Step 2 (`blocks/compare`) | Overrides the Pfam-A profile HMM library scanned during Round-1 `scandb` family pool construction and HGT-vs-CORE domain comparisons. |

**Table 12.2B — Execution Stages, HPC Case Sharding, Checkpointing & Storage Lifecycle Flags**

| Flag & Accepted Aliases | Type | Default | Allowed Range / Choices | Governing Stage / Block | Detailed Functional & Algorithmic Effect |
|---|---|---|---|---|---|
| `-step`, `--step` | `string` | `'all'` | `0`, `1`, `2`, `all` (also accepts comma/concatenated forms in single-node callers) | `lib/family_flow.py` | Selects pipeline stage: `0` = input QC, OMAmer HOGs, BUSCO `CORE`, family grouping & shard script generation; `1` = `scandb` pools, balanced sampling, MSA & ML trees; `2` = `nestedin13c` inference, flanking filter, WGD dedup, dating, multi-omics & HTML report; `all` = sequential `0 -> 1 -> 2`. |
| `--step0-part` | `string` | Disabled | `plan`, `inputs`, `<1..M>`, `merge` (**`multiseqs` & `multigenomes` only**) | `lib/step0_assemblies.py` | Distributes Step 0 across assemblies: `plan` writes `case_commands/step0.{inputs,assemblies,merge}.sh`; `inputs` builds global `Query_sequences_id.txt`; `<K>` runs OMAmer + BUSCO on assembly $K$ ($1$-based); `merge` unifies families and emits `step1.commands.sh` & `step2.commands.sh`. |
| `--step2-part` | `string` | Disabled | `prepare`, `<1..N>`, `flank:<1..M>`, `annotate`, `species:<1..M>`, `finalize`, `merge` | `lib/family_flow.py`, `lib/step3_shards.py` | Distributes Step 2 across cluster nodes when `--case N > 0`: `prepare` indexes trees; `1..N` shards `nestedin13c` inference; `flank:1..M` parallelizes per-species Swiss-Prot/MMseqs2 flank checks; `annotate` merges events, runs `--au-test`/`-timeHGT`; `species:1..M` runs per-species `compare`/`codonUsage`/`intron`/`visualization`; `finalize`/`merge` seals deliverables. |
| `-case`, `--case` | `int` | `0` | Integer $\ge 0$ (`0` = unsharded; typical HPC: `64..10000`) | Step 0 (`case_commands.py`), Step 1, Step 2 | Partitions gene families load-balanced by sequence count into $N$ deterministic shards and generates `case_commands/manifest.json`, `step1.commands.sh`, and `step2.commands.sh`. |
| `-case-id`, `--case-id` | `int` | `0` | Integer `1..N` (requires `--case N >= 1`) | Step 1, Step 2 | Executes exclusively family shard $K \in [1, N]$, writing an atomic per-case completion receipt upon success. |
| `--max-active-cases` | `int` | `None` (all $N$) | Positive integer $K \ge 1$ | Step 1 (`storage_slot`) | Caps concurrent active Step 1 shards sharing `-workdir` to at most $K$ reusable POSIX `flock` slots (`.hgtstart6/slots/0..K-1`), bounding peak transient disk consumption to $K$ slots even if 2,000 SLURM tasks start simultaneously. |
| `--node-scratch` | `bool` | `False` | Flag (`store_true`) | Step 1 (`storage_slot`) | Stages ephemeral `scandb`, `MMseqs2`/`DIAMOND` indexes, and untrimmed MSAs on node-local NVMe or RAM-disk (`HGTSTART_NODE_SCRATCH` $\rightarrow$ `SLURM_TMPDIR` $\rightarrow$ `LSB_JOB_TMPDIR` $\rightarrow$ `TMPDIR`); raises `RuntimeError` if resolved scratch resides on the same filesystem `st_dev` as `-workdir`. |
| `--wait-previous` | `int` | `0` | Integer seconds $\ge 0$ (polls every `30 s`) | Step 1 / Step 2 barriers | Waits up to `SEC` seconds for upstream stage receipts before failing—ideal when chaining dependent scheduler jobs over eventually consistent NFS/Lustre caches. |
| `--force-prepare` | `bool` | `False` | Flag (`store_true`) | Step 0 (`case_commands`) | Backs up an existing `case_commands/` directory and regenerates `manifest.json` and shard scripts. |
| `--add-missing-steps` | `bool` | `False` | Flag (`store_true`) | Step 0 (`case_commands`) | Incrementally generates missing step command scripts in `case_commands/` and updates `manifest.json` without invalidating completed Step 1 receipts. |
| `-resume`, `--resume` | `bool` | `False` | Flag (`store_true`) | All Stages (`0, 1, 2`) | Verifies parameter lock compatibility and skips any assembly, family shard, flank batch, or species deliverable with a valid completion receipt. |
| `-force`, `--force` | `bool` | `False` | Flag (`store_true`) | All Stages (`0, 1, 2`) | Forces re-execution of completed stages/shards, overwriting prior checkpoints. |
| `-quiet`, `--quiet` | `bool` | `False` | Flag (`store_true`) | `caller_steps.setup_quiet` | Redirects verbose subprocess progress logs into `<workdir>/logs/hgtstart.log` (or `hgtstart.case<K>.log` for shards). |
| `-fat`, `--fat` | `bool` | `False` | Flag (`store_true`) | Step 1 & Step 2 (`inferHGT -fat`) | Retains all raw intermediate files (untrimmed alignments, temporary BLAST/MMseqs2 raw outputs, `nestedin13c` scratch tables) for low-level debugging. |
| `-sss`, `--sss`, `--savestoragespace` | `bool` | `False` | Flag (`store_true`) | Step 1 (`buildtree -sss`) & Step 2 (`storage_cleanup.py`) | Incrementally deletes processed intermediate search/alignment scratch files as soon as trees and deliverables are archived, reducing workdir disk usage by `~65–75%`. |
| `--finalize` | `bool` | `False` | Flag (`store_true`) | Post-Step 2 cleanup | Deep archival cleanup after Step 2 collation: removes `_run/` internal state archives and `.round1_ex_batches` caches, writes `.finalized`, and leaves only clean user deliverables (`~85–90%` storage reduction). |

**Table 12.2C — Parallelism, Orthology Clustering, Homology Search & Phylogenetic Tree Flags**

| Flag & Accepted Aliases | Type | Default | Allowed Range / Choices | Governing Stage / Block | Detailed Functional & Algorithmic Effect |
|---|---|---|---|---|---|
| `-th`, `--th` | `int` | `1` | Integer $\ge 1$, or `-1` (auto-detects node cores via `SLURM_CPUS_PER_TASK` / `LSB_DJOB_NUMPROC` / `PBS_NUM_PPN` / `os.cpu_count()`) | All Stages (`buildhog`, `buildtree`, `inferHGT`, `compare`, etc.) | Threads allocated **per individual worker process**. Total CPUs consumed per case shard is bounded by `-th × -pj`. |
| `-pj`, `--pj` | `int` | `1` | Integer $\ge 1$ | Step 1 (`family_flow` worker pool), Step 2 (`--au-threads` default) | Number of concurrent HOG/family workers executed in parallel inside a single case shard. On an 8-CPU allocation with FastTree, `-th 1 -pj 8` maximizes throughput. |
| `-clust`, `--clust` | `string` | `'hog+revolutionhtl'` (`'none'` in `singleseq`) | `hog+revolutionhtl`, `hog+mmseqs`, `hog`, `mmseqs`, `none` | Step 0 & Step 1 (`query_orthology.py`, `query_bmg.py`) | Controls query grouping and paralog splitting: `hog+revolutionhtl` partitions queries by OMAmer HOG, builds a within-HOG DIAMOND Best-Match Graph (`REvolutionH-tl 2.0.1`), splits duplication (`D`) paralogs from speciation (`S`) orthologs, and projects $\ge 90\%$ MMseqs2 near-identical copies; `hog+mmseqs` clusters within HOGs by MMseqs2; `hog` keeps 1 group per HOG; `mmseqs` clusters de novo without OMAmer; `none` builds 1 tree per query protein. |
| `-mmseqs-threshold`, `--mmseqs-threshold` | `float` | `0.9` | $0.0 < x \le 1.0$ (`0.9` = `90%` sequence identity) | Step 1 (`mmseqs` representative projection) | Minimum amino-acid identity fraction (paired with $\ge 95\%$ bidirectional coverage) required to collapse near-identical orthologous copies onto up to 2 monophyletic tree representatives. |
| `-sst`, `--sst` | `string` | `None` $\rightarrow$ `'mmseqs'` (or saved engine on `-resume`) | `mmseqs`, `diamond`, `blastp`, `auto` | Step 1 (`buildhog`, `buildtree`), Step 2 (`flanking`) | Sequence similarity search engine. `auto` selects `diamond` when `.dmnd` indexes are present and falls back to `blastp`. Note that standalone `blocks/buildtree` defaults to `diamond`, whereas top-level `hgtstart` callers resolve `None` to `mmseqs`. |
| `-tt`, `--tt` | `int` | `None` (`auto`) | Integer $\ge 0$ (`0` selects zero external homologs) | Step 1 (`blocks/buildtree`) | Total external homolog cap per ML gene tree (query sequence[s] are added on top of `-tt`). When omitted (`None`), dynamically computes $\max(250,\; 2 \times N_{\text{phylum\_buckets}})$ so every hit phylum can contribute at least 2 representatives across the `124` reference taxonomic buckets. |
| `-py`, `--py` | `int` | `100` | Integer $\ge 0$ (`0` excludes phylum-capped groups; **not** unlimited) | Step 1 (`blocks/buildtree`) | Maximum homologs retained from any single phylum per tree, preventing over-sequenced model phyla (e.g., *Pseudomonadota*, *Chordata*, *Streptophyta*) from crowding out true basal donors. |
| `-cs`, `--cs` | `int` | `50` | Integer $\ge 0$ (`0` excludes class-capped groups) | Step 1 (`blocks/buildtree`) | Maximum homologs retained from any single taxonomic class per tree. |
| `-sf`, `--sf` | `int` | `10` | Integer $\ge 0$ (`0` excludes species-capped groups) | Step 1 (`blocks/buildtree`) | Maximum homologs retained per individual species (`taxid`), sampled round-robin across hit buckets to preserve intraspecific paralog context without tree bloat. |
| `-align`, `--align` | `string` | `'auto'` | `auto`, `muscle`, `mafft`, `famsa` | Step 1 (`blocks/buildtree`) | Multiple sequence alignment engine prior to `TrimAl` column filtering. `auto` dispatches dynamically by sequence count and length (preferring `MAFFT` on compact/medium families and ultra-fast `FAMSA` on large pools). |
| `-tbt`, `--tbt` | `string` | `'FastTree'` | `FastTree`, `iqtree` | Step 1 (`blocks/buildtree`) | Maximum-likelihood phylogenetic tree inference engine. `FastTree` computes fast approximate-ML trees with SH-like local branch supports (`0..1`, scaled internally to `0..100%`); `iqtree` runs full ML model search / LG+G and Ultrafast Bootstrap (`UFBoot`). |

**Table 12.2D — Two-Round Prefilter Gate Flags (Optional Acceleration Gate)**

| Flag & Accepted Aliases | Type | Default | Allowed Range / Choices | Governing Stage / Block | Detailed Functional & Algorithmic Effect |
|---|---|---|---|---|---|
| `-prefilter`, `--prefilter` | `string` | `'off'` | `on`, `off` | Step 1 (`family_flow.py` / `early_prefilter.py` / `buildtree`) | Enables two-round (`MAIN` + `EX`) sequence-asymmetry prefiltering **and** early Step-0 `CORE` bypass prior to homology search, MSA, and ML tree construction. Disabled (`off`) by default to preserve unmasked `FPR_CORE` auditability and maximum topological sensitivity; when `on`, pure Step-0 `CORE` queries/subgroups bypass `hmmscan`/`exsearch`/`buildtree` directly (`reason = 'step0_core_bypass'`, logged as `core_skipped` in `prefilter_summary.json`, while mixed `CORE`+non-`CORE` HOGs retain all non-`CORE` queries and downstream `COREids.txt` comparisons stay intact) and Round-1 metrics prune non-candidate vertical trees. |
| `-pfhu`, `-phu`, `--pfhu`, `--phu` | `float` | `60.0` | Finite number, or `-1` to disable | Step 1 prefilter gate | Candidate `hU` bit-score margin threshold ($\text{hU} \ge 60$) for passing the Round-1 prefilter gate. |
| `-pfai`, `--pfai` | `float` | `10.0` | Finite number, or `-1` to disable | Step 1 prefilter gate | Candidate Alien Index threshold ($\text{AI} \ge 10$) for passing the Round-1 prefilter gate. |
| `-pfchs`, `--pfchs` | `float` | `80.0` | `[0, 100]`, or `-1` to disable | Step 1 prefilter gate | Candidate Consensus Hit Bit-Score percentage ($\text{CHS} \ge 80\%$) for passing the Round-1 prefilter gate. |
| `-pft`, `--pft` | `string` | `'0'` | Integer NCBI TaxID string (`'0'` = auto rank boundary) | Step 1 prefilter gate | Explicit taxonomic boundary `TaxID` defining vertical ingroup vs. foreign outgroup during prefiltering (`'0'` resolves automatically at superkingdom level). |
| `-pfskip`, `--pfskip` | `int` | `-1` | `-1` (auto from `-id`), `0` (skip none), or positive `TaxID` | Step 1 prefilter gate | Recipient self-clade `TaxID` subtree masked out of vertical ingroup comparison during prefiltering (`-1` resolves automatically from the query `-id`). |

**Table 12.2E — Topological Nesting, 3-Set Surrogates, Flanking Synteny, Rooting, AU Test & Chronology Flags**

| Flag & Accepted Aliases | Type | Default | Allowed Range / Choices | Governing Stage / Block | Detailed Functional & Algorithmic Effect |
|---|---|---|---|---|---|
| `-don`, `--don`, `-donor`, `--donor` | `string` | `None` (14 canonical groups) | Comma-separated taxonomic group names | Step 2 (`inferHGT` / `nestedin13c`) | Candidate donor clades screened on gene trees. Default evaluates all **14 canonical Tree-of-Life groups** (keeping `Fungi` and `Metazoa` strictly separate rather than merging `Opisthokonta`, and automatically skipping the query's own group). |
| `-opt`, `--opt`, `-optional`, `--optional` | `string` | `None` (`self`) | Taxonomic group name | Step 2 (`inferHGT` / `nestedin13c`) | Optional sister/recipient clade permitted inside the monophyletic receptor `skip` group (`None` automatically resolves the recipient lineage from `-id`). |
| `-ign`, `--ign`, `-ignore`, `--ignore` | `string` | `''` (none) | Comma-separated taxon/substring patterns | Step 2 (`inferHGT` / `nestedin13c`) | Masks matching tips (e.g., synthetic constructs, unclassified environmental metagenomes, or known contaminated third-party assemblies) during topological nesting checks. |
| `-cut`, `--cut`, `-cutoff`, `--cutoff` | `float` | `0.0` | `0.0–100.0` (`0 < x <= 1` interpreted as legacy fraction: `0.7 = 70%`, `1 = 100%`) | Step 2 (`nestedin13c`, `hgt_direction.py`) | Branch support threshold (%) required on `-ssn` nodes uniting the query and donor clade. Setting `-cut 0` disables candidate support pruning during unrooted discovery, whereas **rooted direction scoring still contracts edges `< 70%`** by default unless overridden. Recommended: `30..50` (plants/ancient), `50..70` (animals/fungi). |
| `-ssn`, `--ssn`, `-ssnode` | `int` | `2` | Integer $\ge 0$ | Step 2 (`nestedin13c`) | Minimum number of **strongly supported** internal nodes ($\text{support} \ge \text{cut}$) uniting the query receptor clade with the nested donor clade. |
| `-asn`, `--asn`, `-asnode` | `int` | `2` | Integer $\ge 0$ ($\ge \text{ssn}$) | Step 2 (`nestedin13c`) | Minimum total number of supporting internal nodes (regardless of support value) nesting the query inside the donor clade. |
| `-ogs`, `--ogs`, `-outgroupsize` | `int` | `3` | Integer $\ge 0$ | Step 2 (`nestedin13c`) | Minimum total leaf count in the nested `outgroup` (donor) partition for a candidate split to be evaluated. |
| `-mrn`, `--mrn`, `-minimalReceptorNumber` | `int` | `2` | Integer $\ge 0$ (`1` enables singleton lineage-specific HGTs) | Step 2 (`nestedin13c`) | Minimum number of receptor-lineage (`skip`) leaves in the nested clade. Default `2` requires shared presence across $\ge 2$ receptor tips/paralogs; lower to `-mrn 1` to capture species-specific singleton transfers. |
| `-mdn`, `--mdn`, `-minimalDonorNumber` | `int` | `2` | Integer $\ge 0$ | Step 2 (`nestedin13c`) | Minimum number of donor-lineage leaves supporting the nested donor clade, suppressing single-sequence contaminated reference artifacts. |
| `-preset`, `--preset` | `string` | `None` | `M1`, `M2`, `M3`, `M4` (case-insensitive) | Step 1 & Step 2 (`presets.py`, `dual_scope.py`) | First-class calibrated stringency preset: `M1` (`minHBL=1`), `M2` (`minHU=20, minCH=50`), `M3` (`minAI=10, minHU=25` + `dual_scope=auto`), `M4` (`minAI=45, minHU=70, minHBL=1, minCH=80, dual_scope=off`). Any explicitly supplied `-minAI/-minHU/-minHBL/-minCH` or `-dual-scope` flag overrides the preset value. |
| `-dual-scope`, `--dual-scope` | `string` | `'auto'` under `M1–M3`; `'off'` otherwise | `auto`, `on`, `off` | Step 1 (`round1_pool.py`) & Step 2 (`dual_scope.py`) | Controls Dual-Scope Cohort-LCA consolidation in multi-species runs ($N \ge 2$ distinct species with specific taxonomic LCA below `Eukaryota`/`cellular organisms`): pairs focal-species Scope 1 (`-opt self`) with Cohort-LCA Scope 2 (`-opt <LCA(cohort)>`) across multi-species non-`CORE` families so ancient pan-cohort acquisitions are not masked by sister-cohort `ingroup` self-saturation, unioning synteny-verified calls into `HGT_final_info.txt` (`HGT_dual_scope_summary.json`). Automatically a no-op in `singlegenome` ($N = 1$, `LCA == self`). |
| `-minAI`, `--minAI` | `float` | `0.0` | Finite float $\ge 0.0$ (**inclusive**; `0.0` is active!) | Step 2 (`thresholds.py` / `inferHGT`) | Enforces $\text{AI} = \log_{10}(E_{\text{in}} + 10^{-200}) - \log_{10}(E_{\text{out}} + 10^{-200}) \ge \text{minAI}$. Even at default `0.0`, candidates must satisfy $\text{AI} \ge 0$ (donor hit at least as strong as vertical ingroup); missing/NaN values fail. (`M3` preset uses `-minAI 10`). |
| `-minHU`, `--minHU` | `float` | `0.0` | Finite float $\ge 0.0$ (**inclusive**; `0.0` is active!) | Step 2 (`thresholds.py` / `inferHGT`) | Enforces bit-score margin $\text{hU} = S_{\text{out}} - S_{\text{in}} \ge \text{minHU}$. (`M2` uses `20`; `M3` uses `25`; `M4` uses `70`). |
| `-minHBL`, `--minHBL` | `float` | `0.0` | Finite float $\ge 0.0$ (**inclusive**; `0.0` is active!) | Step 2 (`thresholds.py` / `inferHGT`) | Enforces normalized patristic distance advantage $\text{hBL} = 100 \frac{B_{\text{in}} - B_{\text{out}}}{B_{\text{in}} + B_{\text{out}} + 10^{-6}} \ge \text{minHBL}$. (`M1` preset uses `-minHBL 1`; avoid values $\ge 3\text{--}5$ on deep trees). |
| `-minCH`, `--minCH` | `float` | `0.0` | Finite percentage in `[0.0, 100.0]` (**inclusive**) | Step 2 (`thresholds.py` / `inferHGT`) | Enforces $\min(\text{CHE}, \text{CHS}) \ge \text{minCH}$, requiring at least `minCH%` of donor-clade tree leaves to simultaneously beat the single best vertical ingroup E-value and bit-score (`CHBL` is reported diagnostically only). |
| `-txr`, `--txr`, `-taxonresolution` | `int` | `3` | `1` (`phylum`), `2` (`kingdom`), `3` (`superkingdom`) | Step 2 (`HGT_context_filter`) | Taxonomic rank at which physical flanking genes must match the host assembly's lineage (`3` = Superkingdom, e.g., Eukaryota vs. Bacteria/Archaea/Viruses; use `1` or `2` when screening intra-kingdom transfers such as Fungi-to-Metazoa or Phylum-to-Phylum). |
| `-flank-n`, `--flank-n`, `-flank_n` | `int` | `1` | Positive integer $\ge 1$ | Step 0 (`singleseq`), Step 2 (`HGT_context_filter`) | Number of verified host-affiliated **distinct physical protein-coding loci** required on **each** side (upstream AND downstream) of a contiguous HGT locus/block. Skips alternative isoforms and ncRNAs, extends outward past zero-hit unclassified genes, wraps circular replicons, and halts at contig ends or $\ge 10\text{ N}$ assembly gaps. |
| `--root-method` | `string` | `'mad'` | `mad`, `outgroup`, `none` | Step 2 (`nestedin13c` / `hgt_direction.py`) | Gene-tree rooting strategy for `Role` (`asReceptor` vs. `asDonor`) polarity inference: `mad` = Minimal Ancestor Deviation across all edges within `--root-window`; `outgroup` = strict monophyletic rooting on `--root-outgroup`; `none` = evaluates every edge rooting in the tree. |
| `--root-outgroup` | `path` | `None` | Text file with 1 exact leaf label per line (required if `--root-method outgroup`) | Step 2 (`nestedin13c`) | Explicit outgroup leaf set. If any listed leaf is absent or non-monophyletic on a given tree, `RootStatus` is explicitly recorded as `outgroup_unavailable` (no silent fallback). |
| `--root-window` | `float` | `0.05` | Float in `[0.0, 1.0]` (`0.05` = `5%` MAD band) | Step 2 (`nestedin13c`) | Relative MAD objective sensitivity window: every edge root achieving $\text{AD} \le \text{AD}_{\min} \times (1 + w) + 10^{-12}$ votes on transfer polarity; unanimity across all informative roots is required to call `asReceptor` or `asDonor`. |
| `--direction-outgroup-assist` | `bool` | `False` | Flag (`store_true`) | Step 2 (`hgt_direction.py`, `s4b` mode) | Opt-in outgroup-assisted tie breaker (`s4b-local-spine-outgroup-assist-v1`): permits unanimous external monophyletic outgroup clades to resolve `0:0` MAD rooting ties without inducing reverse-transfer polarity errors (`0 / 24` reverse-transfer inversions in benchmark validation). |
| `--gtdb-tip-taxa` | `path` | `None` | TSV mapping prokaryotic tree tip labels to GTDB species/phylum clusters | Step 2 (`gtdb_convert.py` / `inferHGT`) | Supplements `<db>/routinedatabase/gtdb_phylum_map.tsv` with custom tip-level GTDB R232 cluster labels to populate `DonorNodeGTDB`. |
| `--timetree-dir` | `path` | `None` | Directory of TimeTree boundary JSON caches | Step 2 (`inferHGT` / `timeHGT`) | Supplies empirical donor/recipient lineage divergence JSON caches for coexistence ceiling validation. |
| `-timeHGT`, `--timeHGT`, `-timehgt` | `bool` | `False` | Flag (`store_true`) | Step 2 (`blocks/timeHGT`) | Enables `treePL` penalized-likelihood molecular-clock dating on directionally resolved (`asReceptor`/`asDonor`), natively rooted trees calibrated against `<db>/routinedatabase/TimeLine.txt`, populating `timeHGT` (`younger-older` Mya) and `HGT_time_info.txt`. |
| `--au-test` | `bool` | `False` | Flag (`store_true`) | Step 2 (`blocks/auTest` / `lib/au_test.py`) | Runs post-hoc `IQ-TREE` Approximately Unbiased (`AU`) topology tests (`-z trees.nwk -zb <R> -au -n 0 -m LG -fast -seed 12345`) comparing the unconstrained ML tree against the vertical-monophyly null constraint $H_0$; appends `AU_Test_Status`, `AU_Delta_lnL`, `AU_p_Value`, and `AU_Reject_Vertical_H0` to `HGT_final_info.txt` and writes `HGT_au_test_summary.tsv`. |
| `--au-replicates` | `int` | `10000` | Positive integer $\ge 1000$ | Step 2 (`lib/au_test.py`) | Number of RELL bootstrap replicates passed to `iqtree -zb` during `--au-test`. |
| `--au-threads` | `int` | `None` (`-th × -pj`) | Positive integer $\ge 1$ | Step 2 (`lib/au_test.py`) | Number of concurrent per-locus `IQ-TREE` AU test jobs executed in parallel during Step 2. |

*(Pre-Dispatch Standalone Utility Flags on `./hgtstart`: `--check-runtime` prints JSON runtime diagnostics; `--status --workdir <DIR>` inspects run progress and parameter lock state via `lib/run_status.py`; `--check-step <0|1|2> --workdir <DIR>` reports completed vs. missing shards; `--prefilter-flanks` pre-screens assembly contigs and splits physical flanks at $\ge 10$ consecutive `N` bases prior to Step 0; `--ex-family-lookup <ID ...> -db <DIR>` queries audited global `EXF` families; `--ex-family-annotate-only -db <DIR> -workdir <DIR> -th <N>` backfills `EXF` annotations on an existing workspace.)*

#### 12.2.4 The Fifth Caller: `callers/hgtstartdb` Complete 12-Subcommand Reference

While `singleseq`, `multiseqs`, `singlegenome`, and `multigenomes` consume a reference database (`-db`), **`callers/hgtstartdb`** (`7,053` lines) is the full-featured database engineering engine used to construct, decontaminate, cluster, merge, and slim custom `RefSeq + GTDB R232` reference tiers (`fat`, `middle`, `thin`) or add proprietary internal genomes into an existing database.

**Synopsis:**
```bash
./callers/hgtstartdb <subcommand> [subcommand-options]
```

Table 12.3 documents all **12 subcommands** of `callers/hgtstartdb` in exact execution order.

| Subcommand | Core Purpose in Database Lifecycle | Required Flags | Optional Flags & Exact Defaults | Output Artifacts Produced |
|---|---|---|---|---|
| **`1. acquire`** | Scans raw genome/proteome download directories, validates FASTA/GFF integrity, and normalizes `TaxID` mappings. | `--source DIR`, `--outdir DIR` | `--check` (`False`), `--taxonomy DIR` (`None`), `--taxid FILE` (`None`), `--threads N` (`1`), `--dry-run` (`False`) | Standardized per-taxon `.faa`/`.cds`/`.gff` staging tree & acquisition manifest. |
| **`2. dedup`** | Taxon-stratified redundancy reduction via `mmseqs linclust` at `genus` (`0.90` $\rightarrow$ `fat`), `class` (`0.80` $\rightarrow$ `middle`), or `phylum` (`0.70` $\rightarrow$ `thin`) scope. | `--input DIR`, `--taxonomy DIR` | `--threshold FLOAT` (`0.90`), `--taxlevel {genus,class,phylum}` (`genus`), `--step {split,cluster,fetch,all}` (`all`), `--threads N` (`16`), `--predir DIR` (`None`), `--dry-run` (`False`) | Non-redundant taxon-clustered representative FASTAs and cluster membership maps. |
| **`3. annotate`** | Annotates deduplicated reference sequences against `Pfam.hmm` (`hmmscan`), `omamerdb.h5` (`omamer`), and optional `viruses.hmm` (`--vog`). | `--input FILE`, `--pfam FILE`, `--oma FILE`, `--taxonomy DIR` | `--seq2pf FILE` (`None`), `--vog FILE` (`None`), `--case N` (`1`), `--threads N` (`16`), `--oma-max-procs N` (`0`), `--resumepfam` (`False`), `--resumeoma FILE` (`None`), `--dryrun-pfam`, `--dryrun-oma` | Sequence-to-Pfam (`pfidx.gz`), sequence-to-HOG (`hogidx.gz`), and `pfam_ga.tsv` domain tables. |
| **`4. build`** | Compiles byte-offset-indexed phylum buckets (`subdb/sub_*.pep` + `.offset`), SQLite lookup tables (`idx/subdb_lookup/*.sqlite`), and per-HOG slices. | `--workdir DIR` | `-j, --jobs N` (`8`), `--db N` (`None`, shard index), `--merge-only` (`False`) | Complete `<workdir>/subdb/`, `<workdir>/idx/`, and `taxid2bucket.tsv`. |
| **`5. ex-subdb`** | Partitions unannotated/orphan (`excluded.faa`) reference proteins into memory-bounded phylum search buckets (`exclude/subdb/`). | `--workdir DIR` | `--threads N` (`16`), `--phase {all,split,build,list}` (`all`), `--bucket SAFE` (`None`), `--mem-budget BYTES` (`1073741824` = `1 GiB`) | `<workdir>/exclude/subdb/sub_*.faa`, pre-indexed search DBs, and `subdb_list.txt`. |
| **`6. filter`** | Multi-feature reference decontamination: detects and exports or purges chimeric/contaminant sequences inside reference assemblies using taxonomic distance, majority neighborhood vote, contig length, and similarity sigmoid confidence. | `--database DIR`, `--mode {export,delete}`, `--taxonomy DIR` | `--output FILE`, `--hitresult FILE`, `--threshold` (`80`), `--list FILE`, `--nopfamB`, `--orphan`, `--crossdomain`, `--filter-id` (`0.7`), `--majority` (`0.9`), `--weight-distance` (`1.0`), `--weight-ratio` (`1.0`), `--weight-sim` (`20.0`), `--sim-mid` (`0.825`), `--min-conf` (`0.9`), `--gff DIR`, `--min-contig` (`10000`), `--filter-workers` (`8`) | Decontaminated reference buckets + audit log of purged foreign contaminants in public RefSeq/GenBank genomes. |
| **`7. repair`** | Rebuilds or backfills specific interrupted bucket indexes (`--files`) from staging directories without re-running `build` from scratch. | `--workdir DIR`, `--src-dirs DIR [...]`, `--files N [...]` | `--threads N` (`16`) | Repaired `.pep`/`.offset`/`.sqlite` shards in `<workdir>/subdb/`. |
| **`8. status`** | Audits an in-progress or completed `hgtstartdb` directory, reporting bucket counts, index integrity, and missing phases. | `--workdir DIR` | *(None)* | Structured stdout health & completeness report. |
| **`9. merge`** | Merges two independent `HGTstart` databases (`--source1` + `--source2`, e.g., RefSeq Eukaryotes + GTDB R232 Prokaryotes, or public DB + private lab genomes) into `--target`. | `--source1 DIR`, `--source2 DIR`, `--target DIR` | `--variant {fat,middle,thin}` (`fat`), `--taxonomy DIR`, `--lineages DIR`, `--routinedatabase PATH`, `--timeline FILE`, `--threads N` (`16`), `--stop-after {stream,prepare}`, `--skip-dedup`, `--mmseqscase`, `--case-threads N` (`1`) | Unified, cross-indexed `--target` database directory ready for `hgtstart -db`. |
| **`10. slim`** | Derives a compact `middle` (`80%` class) or `thin` (`70%` phylum) tier directly from an existing `fat` (`90%` genus) master database without re-running `Pfam`/`OMAmer` from scratch. | `--source DIR`, `--target DIR`, `--variant {middle,thin}` | `--taxonomy DIR` (`None`), `--routinedatabase PATH` (`None`), `--threads N` (`32`) | Ready-to-use `hgtstart_db_middle` or `hgtstart_db_thin` directory. |
| **`11. dedup-apply`** | Applies precomputed distributed `mmseqs` deduplication case outputs (`--case-dir`) onto a SQLite/archive `--db` shard. | `--db FILE`, `--case-dir DIR` | *(None)* | Updated deduplicated sequence index shard. |
| **`12. run-all`** | End-to-end automated pipeline chaining `acquire` $\rightarrow$ `dedup` $\rightarrow$ `annotate` $\rightarrow$ `build` $\rightarrow$ `ex-subdb` + `routinedatabase/` packaging in one command. | `--source DIR`, `--outdir DIR` | `--pfam FILE`, `--oma FILE`, `--taxonomy DIR`, `--lineages DIR`, `--routinedatabase PATH`, `--timeline FILE`, `--resumepfam [DIR]`, `--resumeoma [FILE]`, `--threads N` (`32`), `--threshold` (`0.90`), `--taxlevel` (`genus`), `--predir DIR`, `--seq2pf FILE`, `--taxid FILE`, `--dry-run`, `--force` | Complete production `HGTstart` reference database (`-db`). |

---

### 12.3 Complete Reference Encyclopedia of All Sixteen Modular Sub-Blocks

Under `blocks/`, `HGTstart v1.0.0` organizes its scientific algorithms into **sixteen standalone, UNIX-composable sub-blocks** (13 executable Python/CLI programs, 1 native C binary directory `blocks/native/<plat>/nestedin13c` compiled from `blocks/nestedin13c_src/`, plus the Python `blocks/nestedIn13.py` and Java `blocks/nestedIn13.jar` parity engines). While standard workflows invoke these blocks automatically through `./hgtstart`, advanced methodologists can execute individual blocks directly to re-date existing gene trees under alternative fossil `TimeLine.txt` calibrations, re-run `IQ-TREE` AU topology tests at `--alpha 0.01`, re-score `inferHGT` across multiple threshold presets without rebuilding trees, or render cross-genome interactive dashboards (`blocks/acrossgenomes`).

#### 12.3.1 Stage 0 & Stage 1 Preparation, Orthology, Search & Tree Sub-Blocks (`1–5`)

1. **`blocks/coregene` — Automated Taxonomic Lineage Resolution & BUSCO Single-Copy Vertical Control Finder**
   - *Role:* Resolves the closest BUSCO OrthoDB lineage dataset from `<db>/routinedatabase/lineages/` using the query's NCBI `-id`, runs `BUSCO` in proteome mode, and writes verified single-copy conserved vertical genes to `COREids.txt` (providing both unmasked negative specificity controls and the endogenous baseline for `codonUsage`, `compare`, and `intron`).
   - *Standalone Synopsis:*
     ```bash
     python3 blocks/coregene -prot proteome.faa -id 3702 -dbpath /path/to/db \
       [-lineage embryophyta_odb10] -outdir work_out --threads 8
     ```
   - *Key Checkpoints:* `<outdir>/COREids.txt`, `<outdir>/busco_summary.tsv`.

2. **`blocks/annotate` — Parallel `OMAmer` Hierarchical Orthologous Group Placement**
   - *Role:* Streams multi-sequence query FASTA files through `omamer search` against `omamerdb.h5` to assign every protein to its deep Hierarchical Orthologous Group (`HOG:...`) prior to family partitioning.
   - *Standalone Synopsis:*
     ```bash
     python3 blocks/annotate -i queries.faa -d /path/to/db/routinedatabase/oma/omamerdb.h5 \
       -o hog_assignments.tsv -t 8
     ```
   - *Key Checkpoint:* `hog_assignments.tsv` (mapping `QueryID -> Family / HOG / Score`).

3. **`blocks/buildhog` — Domain-Guided Shared Family Pool (`scandb`) Constructor**
   - *Role:* For each HOG/orthology group, runs batch `hmmscan` against `Pfam.hmm` (using gathering cutoffs `pfam_ga.tsv`, with automatic `viruses.hmm` vOG profile fallback for unannotated proteins), queries `idx/hogidx.gz` and `idx/pfidx.gz`, extracts matching sequences via byte-offset `subdb/*.pep` lookups, and compiles phylum-bucketed Round-2 search pools (`search_db.faa` + `subdb/`).
   - *Standalone Synopsis:*
     ```bash
     python3 blocks/buildhog -q hog_members.faa -hog "HOG:E0801800" -db /path/to/db \
       -o hog_pool_dir -th 4 -sst mmseqs [--pfam-db custom.hmm] [--skip-hmmscan] [--skip-vogscan] [--force]
     ```
   - *Key Checkpoints:* `<outdir>/search_db.faa`, `<outdir>/subdb/`, `<outdir>/.done`.

4. **`blocks/exsearch` — Recovered-Family & Residual `EX` Reservoir Homology Cascade**
   - *Role:* Searches unannotated or orphan query families lacking `OMAmer`/`Pfam` hits against the phylum-bucketed excluded reservoir (`<db>/exclude/subdb/`) using `mmseqs`, `diamond`, or `blastp`, with optional JSON early-gate filtering.
   - *Standalone Synopsis:*
     ```bash
     python3 blocks/exsearch --query orphan_queries.faa --db /path/to/db/exclude/subdb \
       --out ex_hits.tsv --engine mmseqs --threads 8 [--gate-json gate.json] [--gate-only]
     ```
   - *Key Checkpoint:* `ex_hits.tsv` (merged seamlessly into Round-2 candidate pools by `buildtree`).

5. **`blocks/buildtree` — Taxonomy-Balanced Homolog Sampling, MSA, Trimming & ML Gene-Tree Engine**
   - *Role:* Searches representative query protein(s) against the family `scandb` (`-subdb`) and `-exdb` (`E <= 1e-5`, `-k 20000`), applies hierarchical taxonomy-balanced round-robin sampling (`-tt` total, `-py 100` per phylum, `-cs 50` per class, `-sf 10` per species), aligns sequences (`auto` / `famsa` / `mafft` / `muscle`), trims gappy columns via `trimal`, and reconstructs the maximum-likelihood gene tree (`FastTree` or `iqtree`). For `FLANKING`-only loci (`--search-only`), halts cleanly after homology search without wasting CPU on tree inference.
   - *Standalone Synopsis:*
     ```bash
     python3 blocks/buildtree -q rep_query.faa -db hog_pool_dir/search_db.faa -subdb hog_pool_dir/subdb \
       -exdb /path/to/db/exclude/subdb -taxdump /path/to/db/routinedatabase/taxdump \
       -o tree_out -th 4 -sst mmseqs -align auto -tbt FastTree \
       -ev 1e-5 -k 20000 -tt 250 -py 100 -cs 50 -sf 10 [-sss] [--search-only]
     ```
   - *Key Checkpoints:* `<outdir>/<id>_2refseq_merged` (or `.blast.out`), `<outdir>/<id>.fas` (trimmed MSA), `<outdir>/<id>.treefile` (ML Newick tree).

#### 12.3.2 Stage 2 Topological Nesting, Rooting, Decontamination, AU Test & Dating Sub-Blocks (`6–11`)

6. **`blocks/inferHGT` — Master Step-2 HGT Inference, Polarity Reconciliation, Syntenic Decontamination & Functional Collator**
   - *Role:* Orchestrates `nestedin13c` across `treedir/*.treefile`, enforces self-clade `MSMH_OUT` leak guards and inclusive metric thresholds (`-minAI`, `-minHU`, `-minHBL`, `-minCH`), reconciles rooted polarity (`s4a`/`s4b` `DirectionEvidence` JSONs, `.rooted.nwk`, `.roots.nwk`), executes two-stage (`Swiss-Prot` + `MMseqs2 -s 5.7`) physical flanking verification (`-flank-n`, `-txr`) and whole-scaffold chimera rejection ($\ge 50\%$ foreign best hits or $> 50\%$ HGT density), maps Swiss-Prot/eggNOG/PANTHER/InterPro/GO/KEGG/Pfam/KO/GTDB annotations, deduplicates post-HGT WGD/tandem paralogs (`HGT_events.txt`), and writes `HGT_final_info.txt` and `HGTids.txt`.
   - *Standalone Synopsis (Re-scoring an Existing `treedir/` Under New Presets in Seconds):*
     ```bash
     python3 blocks/inferHGT -dbpath /path/to/db -pp existing_workdir -fp rescored_M3_out \
       -dir existing_workdir/treedir -fl proteome.faa -gnm genome.fna -gff3 genes.gff3 \
       -cut 50 -ssn 2 -asn 2 -ogs 3 -mrn 2 -mdn 2 \
       -preset M3 -txr 3 -flank-n 1 \
       --root-method mad --root-window 0.05 --direction-outgroup-assist -thd 16
     ```
   - *Key Checkpoints:* `HGT_final_info.txt`, `HGTids.txt`, `HGT_events.txt`, `HGT_context_filter.tsv`, `HGT_flank_evidence.tsv`, `HGT_direction_info.tsv`, `HGT_direction/*.json`.

7. **`blocks/native/<platform>/nestedin13c` (`blocks/nestedin13c_src`) — Native C11 Unrooted Split, MAD Rooting & 3-Set Metric Engine**
   - *Role:* High-speed `pthread` C engine evaluating every Newick `.treefile` in `-dir`: partitions leaves into `skip` (receptor), `outgroup` (donor), and `ingroup` (vertical relatives), applies the native empty-ingroup baseline ($E_{\text{in}}=1.0, S_{\text{in}}=0.0, \text{hBL}=100.0$) when `ingroup` is empty, computes `AI(CHE)`, `hU(CHS)`, and `hBL(CHBL)`, and tallies `ReceptorVotes` vs. `DonorVotes` across all MAD/outgroup root scenarios within `--root-window`.
   - *Standalone Synopsis:*
     ```bash
     blocks/native/linux/nestedin13c -dir workdir/treedir \
       -don "Bacteria,Archaea,Viruses,Fungi,Metazoa,Chromalveolate,Amoebozoa,Euglenozoa" \
       -dbpath /path/to/db -cut 70 -ssn 2 -asn 2 -ogs 3 -mrn 2 -mdn 2 \
       --root-method mad --root-window 0.05 -thd 16 -out _run1
     ```
   - *Key Checkpoints:* Native candidate `.info.txt.native.tsv`, `.rooted.nwk`, `.roots.nwk`.

8. **`blocks/nestedIn13.py` — Pure-Python Reference Topological Nesting Engine**
   - *Role:* Architecture-independent Python implementation of the `nestedIn13` topological nesting screen (`--case` and `--case-id` shard-capable), preserved for cross-validation, custom methodological prototyping, and platforms without a C compiler.
   - *Standalone Synopsis:*
     ```bash
     python3 blocks/nestedIn13.py -dir workdir/treedir -don "Bacteria,Archaea" \
       -dbpath /path/to/db -cut 70 -ssn 2 -asn 2 -ogs 3 -mrn 2 -mdn 2 -thd 8 [--case 10 --case-id 1]
     ```

9. **`blocks/nestedIn13.jar` — Legacy JVM Reference Archive**
   - *Role:* Original compiled Java archive (`NestedIn.java`, Apache Commons CLI interface identical to `nestedin13c`) retained strictly for historical backward-compatibility benchmarking (`java -jar blocks/nestedIn13.jar -dir ... -don ... -dbpath ...`). Not invoked in standard `v1.0.0` runs, so Java is **not** required on production hosts.

10. **`blocks/auTest` (`lib/au_test.py`) — Post-Hoc `IQ-TREE` RELL Approximately Unbiased Topology Hypothesis Tester**
    - *Role:* For every retained candidate in `HGT_final_info.txt`, extracts the trimmed MSA (`alignmentdir`), constructs the vertical-monophyly null constraint tree $H_0 = ((\text{query} + \text{recipient homologs}), (\text{foreign outgroups}))$, runs `iqtree -s aln.fas -m LG -fast -seed 12345` unconstrained and `-g H0.nwk` constrained, and performs a 10,000-replicate RELL AU test (`-z both.trees -zb 10000 -au -n 0`) at significance level `--alpha` (default `0.05`).
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/auTest -pp workdir -fp workdir \
        [-table workdir/HGT_final_info.txt] --replicates 10000 --threads 16 --alpha 0.05 [--keep]
      ```
    - *Key Checkpoints:* Appends `AU_Test_Status`, `AU_Delta_lnL`, `AU_p_Value`, `AU_Reject_Vertical_H0` to `HGT_final_info.txt` and writes full log-likelihoods (`lnL_ML`, `lnL_H0`) to `HGT_au_test_summary.tsv`.

11. **`blocks/timeHGT` — Penalized-Likelihood `treePL` Molecular Clock & Bounded Geological Coexistence Dater**
    - *Role:* Dates HGT evolutionary transfer intervals via two complementary modes: (1) `treePL` penalized-likelihood molecular-clock smoothing (`-smooth 100.0`, `-timeout 900.0`) on natively rooted trees calibrated with compatible `TimeLine.txt` crown node ages (`recipient_stem_conditional_not_confidence_interval`), and (2) `--infer-geological-bounds` (`--include-exogenous-unresolved`, `--fill-inferred-timehgt`), which derives rigorous fossil/TimeLine donor–recipient coexistence bounds (`TreePLStatus`, `InferredTimeHGT`, `InferredMidpointMya`, `TimeInferenceBasis`) even for ancient or uncalibrated trees where `treePL` is inapplicable.
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/timeHGT -dbpath /path/to/db -pp workdir -fp workdir \
        [-i workdir/HGT_final_info.txt] [-timeline /path/to/db/routinedatabase/TimeLine.txt] \
        -smooth 100.0 -timeout 900.0 --infer-geological-bounds --include-exogenous-unresolved
      ```
    - *Key Checkpoints:* `HGT_time_info.txt`, `HGT_time_skipped.tsv`, `HGT_time_geological_bounds.txt`, `timeHGT/*.json`, and updated `timeHGT` / `Cols 60–63` in `HGT_final_info.txt`.

#### 12.3.3 Post-Inference Multi-Omics Domestication & Visualization Sub-Blocks (`12–16`)

12. **`blocks/codonUsage` — Multi-Group Codon Usage Amelioration Analyzer (`CodonW`)**
    - *Role:* Extracts CDS nucleotides for retained HGT genes (stratified into prokaryotic-origin `prohgt` and eukaryotic-origin `eukhgt`), host vertical `CORE` controls (`COREids.txt`), and donor-clade `MSMH_OUT` reference CDSs; runs `codonw` to quantify `CAI`, `CBI`, `Fop`, `ENC` ($N_c$), `GC`, `GC3s`, `L_aa`, `Gravy`, and `Aromo`; and conducts non-parametric statistical comparisons testing post-transfer host codon amelioration.
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/codonUsage -gnm genome.fna -gff3 genes.gff3 \
        -hgt-ids workdir/HGTids.txt -core-ids workdir/COREids.txt \
        -hgt-info workdir/HGT_final_info.txt -dbpath /path/to/db \
        -outdir workdir/compare/codonusage --prefix Codon_usage --threads 8
      ```
    - *Key Checkpoints:* `Codon_usage_summary.tsv`, `MMSH_codon_features.tsv`, multi-group violin/density plots.

13. **`blocks/compare` — Multi-Dimensional Gene Architecture, Pfam Domain, Enrichment & $K_a/K_s$ Comparator**
    - *Role:* Contrasts HGT loci against endogenous `CORE` genes and `MSMH_OUT` donor homologs across exon count, CDS length, intron density, GC composition, `Pfam` domain multiplicity, GO/KEGG functional enrichment (hypergeometric + Benjamini–Hochberg FDR), and pairwise $K_a/K_s$ selective constraint (`KaKs_Calculator`).
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/compare -gnm genome.fna -gff3 genes.gff3 -prot proteome.faa \
        -hgt-ids workdir/HGTids.txt -core-ids workdir/COREids.txt \
        -hgt-info workdir/HGT_final_info.txt -pfam /path/to/db/routinedatabase/pfam/Pfam.hmm \
        -dbpath /path/to/db -outdir workdir/compare -threads 8
      ```
    - *Key Checkpoints:* `compare/protein_loci.tsv`, `compare/functional_enrichment/*.tsv`, structural and selective-pressure summary tables.

14. **`blocks/intron` — Post-Transfer Intron Acquisition & Splice-Site Motif Evolution Analyzer**
    - *Role:* Extracts exact intronic coordinates, phase distributions (`Phase 0/1/2`), and donor/acceptor splice-junction windows (`5' GT/GC ... AG 3'`) from normalized GFF3 + genome FASTA; runs `blastn` (`--evalue 1e-5`) to test intron sequence homology and conserved insertion sites; and renders publication vector splice-site sequence logos (`*.splice_motif.svg`) comparing `prohgt`, `eukhgt`, and vertical `CORE` genes.
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/intron --gff3 genes.gff3 --genome genome.fna --protein proteome.faa \
        --hgt-ids workdir/HGTids.txt --core-ids workdir/COREids.txt \
        --hgt-info workdir/HGT_final_info.txt --dbpath /path/to/db \
        --outdir workdir/compare/intron --threads 8 --evalue 1e-5
      ```
    - *Key Checkpoints:* `intron_summary.tsv`, `intron_homolog_blast.tsv`, `*.splice_motif.svg`.

15. **`blocks/visualization` — Self-Contained Interactive HTML5 Report & Vector Publication Figure Suite**
    - *Role:* Synthesizes `HGT_final_info.txt`, `treedir`, flanking synteny codes (`1..6`), `compare`, `codonUsage`, and `intron` outputs into five multi-panel vector figure suites (`codon_four_group`, `compare_adaptive_evolution`, `compare_function_motif`, `compare_gene_structure`, `compare_three_group`—each exported simultaneously as `.svg`, `.pdf`, `.png`, `.points.tsv`, `.source.xls`, and `.statistics.json` inside `reportdir/`) plus the offline interactive dashboard `HGT_report.html`.
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/visualization -dir species_out_dir --jobs 4
      ```
    - *Key Checkpoints:* `HGT_report.html`, `reportdir/index.html`, `reportdir/gene_metadata.json`, `reportdir/*.{svg,pdf,png,points.tsv,source.xls,statistics.json}`.

16. **`blocks/acrossgenomes` — Multi-Species Comparative Phylogenomic Visual Studio**
    - *Role:* Operates horizontally **across** an entire collection of completed `<species>_dir/` directories (`--source`), coupling NCBI/TimeLine species phylogenies with binary/count HGT presence matrices (`OG1157`/`OGFamily`/Pfam/KO), codon-amelioration trajectories across evolutionary receptor ages, Tree-of-Life donor-to-receptor chord diagrams, and Neighbor-Net / split-decomposition gene-sharing networks in standalone offline ECharts HTML5 + vector SVG/PNG formats. (Full operational recipes are detailed in Section 14.2.)
    - *Standalone Synopsis:*
      ```bash
      python3 blocks/acrossgenomes --source all_species_results --target all \
        --skill <distribution|codonadaptation|connection|splittree> \
        --db /path/to/db --group-by og1157 --hi-thresh 10 --seed 42 --outdir studio_out
      ```

#### 12.3.4 Custom Block-Chaining Recipe: Fast Multi-Preset Sensitivity Sweep Without Rebuilding Trees

Because `HGTstart` cleanly decouples tree construction (`Step 1`: `buildhog` + `buildtree`) from topological and syntenic inference (`Step 2`: `inferHGT` + `auTest` + `timeHGT` + `visualization`), users can run Step 0 and Step 1 **once** and evaluate all four `M1–M4` presets (or alternative `-flank-n` / `--direction-outgroup-assist` regimes) in minutes by chaining `blocks/inferHGT`, `blocks/timeHGT`, and `blocks/visualization`:

```bash
# 1. Run Step 0 and Step 1 once to build all HOG pools, alignments, and ML gene trees
./hgtstart -mode singlegenome -db /data/hgtstart_db_thin \
  -fl Fern.faa -id 3218 -gnm Fern.fna -gff3 Fern.gff3 \
  -step 0 -th 16 -workdir Fern_master
./hgtstart -mode singlegenome -db /data/hgtstart_db_thin \
  -fl Fern.faa -id 3218 -gnm Fern.fna -gff3 Fern.gff3 \
  -step 1 -th 2 -pj 8 -workdir Fern_master

# 2. Chain blocks/inferHGT + blocks/timeHGT across all M1..M4 presets without re-running Step 1!
for PRESET in M1 M2 M3 M4; do
  OUT="Fern_${PRESET}_audit"
  mkdir -p "$OUT"
  python3 blocks/inferHGT -dbpath /data/hgtstart_db_thin \
    -pp Fern_master -fp "$OUT" -dir Fern_master/treedir \
    -fl Fern.faa -gnm Fern.fna -gff3 Fern.gff3 \
    -preset "$PRESET" -cut 50 -mrn 1 -flank-n 1 --direction-outgroup-assist -thd 16
  python3 blocks/timeHGT -dbpath /data/hgtstart_db_thin \
    -pp Fern_master -fp "$OUT" -i "$OUT/HGT_final_info.txt" \
    --infer-geological-bounds --include-exogenous-unresolved
done
```

---

## Chapter 13: Output Directory Anatomy and Complete 63-Column `HGT_final_info.txt` Schema Dictionary

Every `HGTstart v1.0.0` campaign produces two complementary layers of structured outputs: (1) a **normalized, prefix-free 9-item deliverable directory** for each individual organism (`<species_stem>_dir/` in `multigenomes`/`multiseqs`, or `<workdir>/results/` in `singlegenome`), optimized for biological interpretation, manuscript figure assembly, and archive sharing; and (2) an **extended global cohort & audit workspace** preserving cross-species WGD/paralog deduplication ledgers (`HGT_events.txt`), the complete **63-column** `HGT_final_info.txt` master table, per-candidate MAD/outgroup root voting JSONs (`HGT_direction/*.json`), syntenic decontamination audits (`HGT_context_filter.tsv`), and `REvolutionH-tl` orthology graphs (`query_orthology/`).

---

### 13.1 Full Annotated Workspace & Normalized Per-Species Deliverable Directory Anatomy

#### 13.1.1 Annotated Directory Tree of Completed `singlegenome` and `multigenomes` Workspaces

```text
# ==============================================================================
# A. Multi-Genome Global Cohort Workspace (-mode multigenomes -workdir clade_work)
# ==============================================================================
clade_work/
├── Query_sequences_id.txt             # Global 10-column query protein & flanking registry
├── query_quality.json                 # Step-0 >=40 aa QC & SHA-256 exclusion audit log
├── case_commands/                     # Deterministic HPC shard manifest & submission scripts
│   ├── manifest.json                  # Parameter lock, input mtime/size stamps & shard map
│   ├── step0.inputs.sh                # Distributed Step-0 shared ID registration script
│   ├── step0.assemblies.sh            # Per-assembly parallel OMAmer + BUSCO commands (1..M)
│   ├── step0.merge.sh                 # Step-0 cross-species family merge barrier
│   ├── step1.commands.sh              # One independent family-shard worker command per line (1..N)
│   └── step2.commands.sh              # Sharded Step-2 inference, flank, annotate & collate commands
├── logs/                              # Created when -quiet is active (hgtstart.case<K>.log)
├── groups/
│   └── groups.tsv                     # Cross-species HOG / BMG / MMseqs2 family partition map
├── query_orthology/                   # Layer-2 REvolutionH-tl 2.0.1 orthology/paralogy artifacts
│   ├── members.tsv                    # Query -> HOG -> Speciation (S) / Duplication (D) unit map
│   └── gene_trees.tsv.gz              # Compressed Best-Match Graph (BMG) event trees
├── global/ (or results/ before per-species slimming)
│   ├── HGT_final_info.txt             # COMPLETE 63-COLUMN global decontaminated HGT master table
│   ├── HGT_events.txt                 # WGD/paralog-deduplicated unique acquisitions (Taxid,Donor,HOG)
│   ├── HGT_context_filter.tsv         # Per-locus syntenic flanking & >=50% chimera decision ledger
│   ├── HGT_flank_evidence.tsv         # Swiss-Prot + MMseqs2 (-s 5.7) flanking neighbor hit votes
│   ├── HGT_direction_info.tsv         # Root-scenario voting & s4a/s4b polarity diagnostics
│   ├── HGT_au_test_summary.tsv        # [When --au-test] lnL_ML, lnL_H0, Delta_lnL, p_AU, status
│   ├── HGT_time_info.txt              # [When -timeHGT] 17-column treePL calibrated stem intervals
│   ├── HGT_time_skipped.tsv           # [When -timeHGT] Explicit audit reasons for undated trees
│   ├── HGT_time_geological_bounds.txt # Donor/recipient crown-stem coexistence intervals (Mya)
│   ├── treedir/                       # Uncompressed ML Newick gene trees (*.treefile)
│   └── HGT_direction/                 # Per-candidate polarity & root-alternative audit files
│       ├── <sha256_24>.json           # Complete JSON root-voting & MAD sensitivity evidence
│       ├── <sha256_20>.rooted.nwk     # Primary optimal MAD/outgroup-rooted Newick gene tree
│       └── <sha256_20>.roots.nwk      # Multi-tree Newick bundle of all roots within --root-window
└── .hgtstart6/                        # Internal lockfiles, slot0..K anchors & stage receipts
                                       # (Purged automatically when --finalize is executed)

# ==============================================================================
# B. Normalized Per-Species Deliverable Directory (<species_stem>_dir/ or singlegenome)
#    Enforced by lib/clean_deliverables.py: strictly 9 clean user-facing root items
# ==============================================================================
A001_Arabidopsis_thaliana_dir/
├── HGT_final_info.txt                 # Prefix-free species HGT table (32 core cols + opt. GTDB/AU)
├── HGTids.txt                         # Prefix-free retained HGT protein IDs (1 per line)
├── COREids.txt                        # Prefix-free BUSCO single-copy vertical control IDs
├── HGT_report.html                    # Offline interactive HTML5 dashboard (trees, synteny, omics)
├── alignmentdir.tar.gz                # Prefix-free trimmed FASTA alignments (alignmentdir/*.fas)
├── blastdir.tar.gz                    # Prefix-free Round-2 hit tables (*_2refseq_merged / *.blast.out)
├── treedir.tar.gz                     # Prefix-free ML Newick gene trees (treedir/*.treefile)
├── reportdir/                         # Uncompressed vector publication figures & audit data
│   ├── index.html                     # Standalone figure gallery index
│   ├── gene_metadata.json             # Per-locus functional, syntenic & metric payload for HTML UI
│   ├── codon_four_group.{svg,pdf,png,points.tsv,source.xls,statistics.json}
│   ├── compare_adaptive_evolution.{svg,pdf,png,points.tsv,source.xls,statistics.json}
│   ├── compare_function_motif.{svg,pdf,png,points.tsv,source.xls,statistics.json}
│   ├── compare_gene_structure.{svg,pdf,png,points.tsv,source.xls,statistics.json}
│   ├── compare_three_group.{svg,pdf,png,points.tsv,source.xls,statistics.json}
│   └── direction_evidence/
│       ├── <sha256_24>.json           # Per-event direction audit JSON
│       ├── <sha256_20>.rooted.nwk     # Optimal rooted Newick tree
│       └── <sha256_20>.roots.nwk      # Alternative MAD-window rooted trees
└── compare/                           # Multi-omics domestication & structural evolution outputs
    ├── protein_loci.tsv               # Physical CDS length, exon count, GC & domain coordinates
    ├── codonusage/                    # CodonW CAI, ENC, GC3s, Fop & MMSH_codon_features.tsv
    ├── intron/                        # Intron phase, BLASTN homology & *.splice_motif.svg logos
    └── functional_enrichment/         # Hypergeometric + BH-FDR GO/KEGG/Pfam enrichment tables
```

#### 13.1.2 Auxiliary Registry & Audit File Schemas (`Query_sequences_id.txt` and `HGT_context_filter.tsv`)

- **`Query_sequences_id.txt` (10-Column Global Registration Table):** Written during Step 0 (`cs.write_qid`), mapping internal collision-proof IDs (`n__<ordinal>@@<taxid>`) to taxonomy-prefixed tree labels and physical provenance:
  1. `InternalID` (`n__0@@3702`), 2. `TreeDefline` (`Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT1G04310@@3702`), 3. `OriginalProteinID` (`AT1G04310`), 4. `SourceFASTA` (absolute path to `-fl`), 5. `Shortname`, 6. `ExecutionMode` (`SINGLESEQ`, `MULTISEQS`, `SINGLEGENOME`, `MULTIGENOMES`), 7–9. `Reserved/GroupMeta` (`NA`), 10. `LocusRole` (`TARGET` vs. `FLANKING`).
- **`HGT_context_filter.tsv` & Flanking Synteny Integer Codes (`1–6`):** Records the exact physical retention or rejection reason for every phylogenetic candidate (e.g., `retained`, `scaffold_foreign_best_hits`, `scaffold_hgt_gt_half`, `insufficient_upstream_genes`, `insufficient_downstream_genes`, `foreign_flanking_majority`). In flanking synteny visualizations (`HGT_filtered__flanking_info` and `HGT_report.html`), physical neighborhood slots are encoded as: **`1`** = Foreign-affiliated flanking gene, **`2`** = Verified Native/Vertical host flanking gene, **`3`** = Contig/scaffold end or $\ge 10\text{ N}$ gap boundary, **`4`** = Focal HGT candidate, **`5`** = Co-transferred/tandem HGT block neighbor, **`6`** = Unclassified/zero-hit coding locus (skipped during outward `-flank-n` extension).

---

### 13.2 Exhaustive 63-Column `HGT_final_info.txt` Reference Dictionary, JSON Direction Schema, and Programmatic Parsing Recipes

In global multi-genome and primary run workspaces (`global/HGT_final_info.txt`), `HGTstart v1.0.0` emits the complete **63-column master schema** uniting unrooted topological metrics, rooted polarity voting, multi-database functional annotations, `treePL` molecular-clock intervals, and bounded geological coexistence ages in a single tab-separated (`\t`) table. When `clean_deliverables.py` packages per-species `<species_stem>_dir/HGT_final_info.txt` folders, it projects a streamlined **32-column core subset** (renaming Column 17 `OG1157Term` $\rightarrow$ `OGFamily` and archiving the diagnostic rooting/chronology audit columns into `HGT_direction_info.tsv` and `HGT_time_info.txt`). Tables 13.1A–13.1F document all **63 columns** verbatim (plus the 4 optional `--au-test` columns `64–67`), marking with `[Core-32]` those retained in the slimmed per-species projection.

#### 13.2.1 Group I — Candidate Identity & Transfer Polarity (`Columns 1–5`)

| Col # | Exact Header Name | Data Type | Null / Missing | Projection | Mathematical Definition, Allowed Values & Biological Interpretation |
|---:|---|---|---|---|---|
| **1** | `#GeneName` | `string` | Never null | `[Core-32 #1]` | Full taxonomy-prefixed query tip identifier on the ML gene tree: `<Clade>--<Phylum>--<Species>.<ProtID>@@<Taxid>` (or without `@@<Taxid>` in legacy unprefixed tables). Leading `#` allows comment-aware UNIX tools to recognize the header row while `csv.DictReader` / `pandas` parses `#GeneName` directly. |
| **2** | `Shortname` | `string` | Never null | `[Core-32 #2]` | Original protein identifier from the user's input `-fl` FASTA (e.g., `AT1G04310.1`; in global `multigenomes` tables carries `<SpCode>_` disambiguation prefix if present on input, stripped cleanly in `<stem>_dir/`). |
| **3** | `Role` | `enum` | Never null | `[Core-32 #3]` | Inferred transfer polarity relative to the query species: **`asReceptor`** (query clade nested inside $\ge 2$ donor components across **100%** of informative evaluated roots), **`asDonor`** (partner clade nested inside $\ge 2$ query components), or **`unresolved`** (unrooted topological & metric evidence confirms exogenous HGT affiliation, but MAD/outgroup roots within `--root-window` split votes, lack $\ge \text{DirectionCutoff}$ edge support, or exhibit `CandidateDirectionConflict = yes`). |
| **4** | `DirectionScore` | `float` (`%.6f`) | `NA` | Extended Global | Root-scenario polarity stability score in $[0.000000, 1.000000]$, defined strictly as $\max(\text{ReceptorVotes}, \text{DonorVotes}) / \text{RootScenarios}$. Measures robustness of directional nesting across near-optimal MAD roots (**not** a frequentist $p$-value or Bayesian posterior). |
| **5** | `DirectionPvalue` | `string` | `NA` | Extended Global | Reserved column for parametric/coalescent polarity null testing; always `NA` under non-parametric MAD/outgroup root-voting (`null_hypothesis_test = not_performed`). Formal likelihood topology $p$-values are reported via `AU_p_Value` when `--au-test` is active. |

#### 13.2.2 Group II — Donor/Receptor Taxonomic Lineages, Node Ages & Nearest Homologs (`Columns 6–12`)

| Col # | Exact Header Name | Data Type | Null / Missing | Projection | Mathematical Definition, Allowed Values & Biological Interpretation |
|---:|---|---|---|---|---|
| **6** | `DonorNode` | `string` | `NA` (if `Role=unresolved`) | `[Core-32 #4]` | Dot-delimited hierarchical taxonomic path of the inferred donor clade's lowest common ancestor (e.g., `Bacteria.Bacillota.Lactobacillales` or `Eukaryota.Chromalveolate.Ochrophyta`). |
| **7** | `DNtime` | `string` (`<C>-<S>`) | `NA` | `[Core-32 #5]` | Crown-to-stem geological age interval (`<CrownMya>-<StemMya>`, e.g., `302-658`) of `DonorNode` looked up from `<db>/routinedatabase/TimeLine.txt` (or `--timetree-dir`). |
| **8** | `ReceptorNode` | `string` | `NA` (if `Role=unresolved`) | `[Core-32 #6]` | Dot-delimited hierarchical taxonomic path of the inferred recipient clade LCA sharing the focal acquisition event (e.g., `Eukaryota.Viridiplantae.Streptophyta.Arabidopsis` or `Eukaryota.Rhodophyta.Rhodophyta`). |
| **9** | `RNtime` | `string` (`<C>-<S>`) | `NA` | `[Core-32 #7]` | Crown-to-stem geological age interval (`<CrownMya>-<StemMya>`, e.g., `1333-2101`) of `ReceptorNode` from `TimeLine.txt`, bounding when the recipient stem branch existed. |
| **10** | `timeHGT` | `string` (`<Y>-<O>`) | `NA` (unless `-timeHGT`) | `[Core-32 #8]` | Penalized-likelihood **`treePL`** dated recipient-stem transfer window `<YoungerBound>-<OlderBound>` in Mya (e.g., `0-702.197`), spanning the dated recipient crown node (`child`) and its immediate stem parent (`parent`), capped by the donor–recipient coexistence ceiling. |
| **11** | `MSMH_OUT` | `string` | Never null | `[Core-32 #9]` | **Most Similar Homolog in Outgroup**: full taxonomy-prefixed tree tip label of the single highest-scoring (minimum E-value / maximum bit-score) homolog inside the nested `outgroup` (donor) partition. |
| **12** | `MSMH_IN` | `string` (CSV) | Never null | `[Core-32 #10]` | Comma-separated list of all tree leaves belonging to the `skip` (receptor-clade) partition, ordered by ascending E-value from the query protein. |

#### 13.2.3 Group III — Phylogeny-Coupled 3-Set Surrogate & Consensus Scores (`Columns 13–16`)

| Col # | Exact Header Name | Data Type | Null / Missing | Projection | Mathematical Definition, Allowed Values & Biological Interpretation |
|---:|---|---|---|---|---|
| **13** | `AI(CHE)` | `string` (`<AI>(<CHE>)`) | Never null | `[Core-32 #11]` | Composite **Alien Index** and **Consensus Hit E-value %**, formatted as `105.62(100.0)`. $\text{AI} = \log_{10}(E_{\text{in}} + 10^{-200}) - \log_{10}(E_{\text{out}} + 10^{-200})$ over tree-partitioned `ingroup` vs. `outgroup` leaves (native empty-ingroup baseline: $E_{\text{in}} = 1.0$); $\text{CHE} = 100 \times |\{v \in \text{outgroup} : E_v < E_{\text{in}}\}| / |\text{outgroup}|$. Governed by `-minAI` and `-minCH`. |
| **14** | `hU(CHS)` | `string` (`<hU>(<CHS>)`) | Never null | `[Core-32 #12]` | Composite **HGT Bit-Score Margin** and **Consensus Hit Bit-Score %**, formatted as `294.0(100.0)`. $\text{hU} = S_{\text{out}} - S_{\text{in}}$ (empty-ingroup baseline: $S_{\text{in}} = 0.0$); $\text{CHS} = 100 \times |\{v \in \text{outgroup} : S_v > S_{\text{in}}\}| / |\text{outgroup}|$. Immune to E-value database-size scaling. Governed by `-minHU` and `-minCH`. |
| **15** | `hBL(CHBL)` | `string` (`<hBL>(<CHBL>)`) | Never null | `[Core-32 #13]` | Composite **Patristic Branch-Length Advantage** and **Consensus Hit Branch-Length %**, formatted as `73.2(100.0)`. $\text{hBL} = 100 \times (B_{\text{in}} - B_{\text{out}}) / (B_{\text{in}} + B_{\text{out}} + 10^{-6}) \in (-100, +100]$ (empty-ingroup baseline: $\text{hBL} = 100.0, \text{CHBL} = 100.0$). Captures ancient transfers after sequence bit-scores saturate. Governed by `-minHBL` (`CHBL` is diagnostic). |
| **16** | `NodeLevel` | `int` | Never null ($\ge 1$) | `[Core-32 #14]` | Topological nesting depth index ($1, 2, 3, \dots$) above the query clade at which the accepted donor split was selected (`inferHGT` selects the smallest valid `NodeLevel` satisfying all clade-count and metric gates). |

#### 13.2.4 Group IV — Orthologous Group, Multi-Database Functional Terms & Paralog Provenance (`Columns 17–26`)

| Col # | Exact Header Name | Data Type | Null / Missing | Projection | Mathematical Definition, Allowed Values & Biological Interpretation |
|---:|---|---|---|---|---|
| **17** | `OG1157Term` *(projected as `OGFamily` in `<stem>_dir/`)* | `string` | `NA` | `[Core-32 #15 as OGFamily]` | Global orthologous gene-family identifier: resolves native OMAmer `HOG:...` IDs first, followed by audited recovered global `EXF...` family IDs (or conserved `OG1157` cross-genome matrix IDs), else `NA`. |
| **18** | `EGGNOGTerm` | `string` | `-` or `NA` | `[Core-32 #16]` | Semicolon-delimited eggNOG orthologous group accession(s) and taxonomic scope mapped via curated Swiss-Prot homology (e.g., `KOG0519 Eukaryota.`). |
| **19** | `PANTHERTerm` | `string` | `-` or `NA` | `[Core-32 #17]` | PANTHER family and subfamily functional classifications (`PTHR45339:SF5 HISTIDINE KINASE;PTHR45339 ...`). |
| **20** | `SuperFamilyTerm` | `string` | `-` or `NA` | `[Core-32 #18]` | SCOP / SUPERFAMILY 3D structural fold domain accession(s) (`SSF55874 ATPase domain of HSP90 chaperone...`). |
| **21** | `InterproscanTerm` | `string` | `-` or `NA` | `[Core-32 #19]` | Semicolon-delimited InterPro integrated signature entries (`IPR011006 CheY-like_superfamily.;IPR036890 HATPase_C_sf.`). |
| **22** | `GOTerm` | `string` | `-` or `NA` | `[Core-32 #20]` | Semicolon-delimited Gene Ontology annotations explicitly prefixed by sub-ontology (`C:` Cellular Component, `F:` Molecular Function, `P:` Biological Process; e.g., `GO:0009927 F:histidine phosphotransfer kinase activity`). |
| **23** | `KEGGTerm` | `string` | `-` or `NA` | `[Core-32 #21]` | Curated KEGG organism-gene cross-reference(s) mapped from Swiss-Prot (`ddi:DDB_G0274101 -.`). |
| **24** | `PfamTerm` | `string` | `-` or `NA` | `[Core-32 #22]` | Direct `hmmscan` (`Pfam.hmm` gathering threshold) and Swiss-Prot Pfam-A domain architecture (`PF02518 HATPase_c;PF00512 HisKA;PF00072 Response_reg`). |
| **25** | `KO` | `string` | `NA` | `[Core-32 #23]` | Resolved KEGG Orthology identifier (`Kxxxxx`, e.g., `K00254`, via `lib/ko_resolver.py`), consumed directly by metabolic pathway reconstruction and BH-FDR enrichment plots. |
| **26** | `ParalogRep` | `string` | `NA` (if singleton) | `[Core-32 #24]` | Representative protein ID of the Step-0/Step-1 orthologous/paralogous projection unit (`REvolutionH-tl` + `MMseqs2`), linking co-duplicated post-HGT WGD or tandem copies back to their tree representative. |

#### 13.2.5 Group V — Outgroup-Assisted Rooting, Vote Tallies & `s4b` Direction Diagnostics (`Columns 27–58`)

| Col # | Exact Header Name | Data Type | Null / Missing | Projection | Mathematical Definition, Allowed Values & Biological Interpretation |
|---:|---|---|---|---|---|
| **27** | `DirectionMethod` | `string` | `NA` | Extended Global | Exact polarity algorithm identifier: `s4a-local-spine-strict-v1` (default strict MAD/outgroup voting) or `s4b-local-spine-outgroup-assist-v1` (when `--direction-outgroup-assist` is enabled). |
| **28** | `DirectionStatus` | `enum` | `NA` | Extended Global | Assessability state of directional rooting: `conditional` (unanimously resolved conditional on the ML gene tree), `unresolved` (evaluated but ambiguous/uninformative), or `NA` (unassessed orphan/single-lineage topology). |
| **29** | `DirectionReason` | `enum` | `NA` | `[Core-32 #25]` | Machine-parsable diagnostic code explaining `Role`: `consistent_rooted_nesting`, `consistent_outgroup_and_mad`, `no_resolved_two_lineage_nesting`, `conflicting_candidate_directions`, `some_roots_uninformative`, `ambiguous_root_votes`, or `outgroup_unavailable`. |
| **30** | `QueryNode` | `string` | `NA` | `[Core-32 #26]` | Canonical `taxid_<N>` label of the query clade's LCA on the evaluated tree split (e.g., `taxid_3701` or `taxid_2763`). |
| **31** | `PartnerNode` | `string` | `NA` | `[Core-32 #27]` | Canonical `taxid_<N>` label of the foreign partner clade's LCA on the evaluated tree split (e.g., `taxid_186826` or `taxid_2696291`). |
| **32** | `DonorTaxid` | `int` / `str` | `NA` | `[Core-32 #28]` | Numeric NCBI `TaxID` of the inferred donor clade when `Role` is `asReceptor` or `asDonor` (`PartnerNode` taxid if `asReceptor`; `QueryNode` taxid if `asDonor`; `NA` if `unresolved`). |
| **33** | `ReceptorTaxid` | `int` / `str` | `NA` | `[Core-32 #29]` | Numeric NCBI `TaxID` of the inferred recipient clade (`QueryNode` taxid if `asReceptor`; `PartnerNode` taxid if `asDonor`; `NA` if `unresolved`). |
| **34** | `ReferenceTree` | `path` | `NA` | `[Core-32 #30]` | Relative workspace path (`treedir/<GeneName>.treefile`) or tarball member locator (`treedir.tar.gz::treedir/<GeneName>.treefile`) of the unrooted ML Newick gene tree. |
| **35** | `DirectionEvidence` | `path` | `NA` | `[Core-32 #31]` | Relative path (`HGT_direction/<sha256_24>.json` or `reportdir/direction_evidence/<sha256_24>.json`) to the full per-candidate JSON root-voting audit record. |
| **36** | `DNtimeSource` | `enum` | `NA` | Extended Global | Provenance of `DNtime`: `exact_taxonomic_annotation`, `timetree_boundary_cache`, `missing` (taxon absent from `TimeLine.txt`), or `unresolved`. |
| **37** | `RNtimeSource` | `enum` | `NA` | Extended Global | Provenance of `RNtime`: `exact_taxonomic_annotation`, `timetree_boundary_cache`, `missing`, or `unresolved`. |
| **38** | `DonorRepresentative` | `string` | `NA` | `[Core-32 #32]` | Exact taxonomy-prefixed tip identifier inside the resolved donor clade selected as the representative anchor for lineage and geological coexistence checks. |
| **39** | `TimeConstraintStatus` | `string` | `NA` | Extended Global | Status of donor–recipient chronological compatibility check during direction inference (e.g., `not_evaluated_taxonomic_ages_only`, `compatible_coexistence_window`, or `incompatible_donor_younger_than_receptor`). |
| **40** | `GeneTreeSimplified` | `string` | `NA` | Extended Global | Optional path/representation of clade-collapsed spine tree when local DTL simplification is requested; `NA` in standard full-leaf native rooting. |
| **41** | `OriginalLeafCount` | `int` | `NA` | Extended Global | Total number of leaves ($N_{\text{tips}}$) present on `ReferenceTree` prior to zero-length/low-support edge contraction (typically `12..300`). |
| **42** | `SimplifiedLeafCount` | `int` / `str` | `NA` | Extended Global | Leaf count after optional spine simplification (`NA` when full leaf topology is evaluated directly). |
| **43** | `RootScenarios` | `int` | `NA` | Extended Global | Total number of distinct root placements achieving $\text{AD} \le \text{AD}_{\min} \times (1 + \text{RootWindow}) + 10^{-12}$ (or `1` under unique MAD/outgroup rooting; all edges under `--root-method none`). |
| **44** | `InformativeRoots` | `int` | `NA` | Extended Global | Subset of `RootScenarios` ($0 \le \text{InformativeRoots} \le \text{RootScenarios}$) yielding a clean two-lineage directional nesting call (`asReceptor` or `asDonor`) after contracting edges $< \text{DirectionCutoff}$. |
| **45** | `ReceptorVotes` | `int` | `NA` | Extended Global | Count of evaluated root scenarios under which the query clade nests strictly inside $\ge 2$ distinct partner/donor components (`asReceptor`). |
| **46** | `DonorVotes` | `int` | `NA` | Extended Global | Count of evaluated root scenarios under which the partner clade nests strictly inside $\ge 2$ distinct query-lineage components (`asDonor`). |
| **47** | `RootStatus` | `enum` | `NA` | Extended Global | Rooting uniqueness diagnostic: `mad_unique` (exactly 1 root inside `--root-window`), `mad_ambiguous` ($\ge 2$ roots inside `--root-window`, all of which must still vote unanimously to call polarity!), `outgroup_monophyletic`, `outgroup_unavailable`, or `unrooted_all_edges`. |
| **48** | `RootMAD` | `float` | `NA` | Extended Global | Minimum Ancestor Deviation objective value ($\text{AD}_{\min} \ge 0$) at the optimal MAD root position on `ReferenceTree` (lower values indicate stronger clock-like branch proportionality). |
| **49** | `RootWindow` | `float` | `NA` | Extended Global | Active `--root-window` relative tolerance fraction used for this tree (default `0.05` = `5%`). |
| **50** | `DirectionPreference` | `enum` | `NA` | Extended Global | Majority-vote polarity tendency (`asReceptor`, `asDonor`, or `unresolved`) across `InformativeRoots`, recorded even when strict unanimity fails and `Role` is conservatively set to `unresolved`. |
| **51** | `CandidateDirectionConflict` | `enum` (`yes`/`no`) | `NA` | Extended Global | Indicates whether alternative accepted `NodeLevel` candidate splits for the same query locus produced opposing polarity calls (`yes` forces final `Role = unresolved`). |
| **52** | `RootedTree` | `path` | `NA` | Extended Global | Relative path (`HGT_direction/<sha256_20>.rooted.nwk`) to the primary MAD-optimal (or outgroup) rooted Newick gene tree consumed by `timeHGT` and visualizers. |
| **53** | `RootAlternatives` | `path` | `NA` | Extended Global | Relative path (`HGT_direction/<sha256_20>.roots.nwk`) containing all `RootScenarios` alternative rooted Newick trees evaluated within `--root-window`. |
| **54** | `DirectionCutoff` | `float` / `int` | `NA` | Extended Global | Effective internal branch support threshold (%) below which edges were contracted before scoring directional nesting (defaults to `70` when `-cut 0`, or matches explicit `-cut` regimes). |
| **55** | `CoreKey` | `string` (`64-hex`) | `NA` | Extended Global | Deterministic 64-character SHA-256 cryptographic digest uniquely identifying the `(ReferenceTree, QueryMembers, PartnerMembers, RootingPolicy)` evaluation tuple; its 24-hex prefix names `DirectionEvidence`. |
| **56** | `QueryMembersJSON` | `JSON array` | `NA` | Extended Global | RFC-8259 JSON-encoded string list of all exact tree leaf labels belonging to the focal query/receptor clade on `ReferenceTree`. |
| **57** | `PartnerMembersJSON` | `JSON array` | `NA` | Extended Global | RFC-8259 JSON-encoded string list of all exact tree leaf labels belonging to the nested foreign partner/donor clade on `ReferenceTree`. |
| **58** | `DonorNodeGTDB` | `string` | Empty `""` or `NA` | `[Opt. Core-33]` | Standardized **GTDB R232** prokaryotic phylum/lineage annotation for bacterial and archaeal donors resolved via `<db>/routinedatabase/gtdb_phylum_map.tsv` and `--gtdb-tip-taxa` (empty string for eukaryotic/viral donors). |

#### 13.2.6 Group VI — Orphan-Baseline Flag, `treePL` Status & Bounded Geological Chronology (`Columns 59–63` + Optional `--au-test` Columns `64–67`)

| Col # | Exact Header Name | Data Type | Null / Missing | Projection | Mathematical Definition, Allowed Values & Biological Interpretation |
|---:|---|---|---|---|---|
| **59** | `OrphanAIPseudocount` | `enum` (`yes`/`no`) | Never null | Extended Global | Audits whether the focal gene tree lacked non-`skip` vertical `ingroup` relatives (`yes` = empty-ingroup baseline $E_{\text{in}}=1.0, S_{\text{in}}=0.0, \text{hBL}=100.0$ was active; `no` = finite vertical `ingroup` relatives were present on the tree). Essential for stratifying ancient retained vs. orphan lineage-specific transfers! |
| **60** | `TreePLStatus` | `enum` | `NA` | Extended Global | Chronological inference tier achieved for this row: **`treePL_dated`** (full `treePL` molecular-clock stem interval succeeded), **`no_treePL_inferred_geological_bounds`** (bounded fossil/TimeLine coexistence interval inferred analytically via `--infer-geological-bounds`), or **`no_treePL_undated`** (overlapping or uninformative lineage bounds). |
| **61** | `InferredTimeHGT` | `string` (`<Y>-<O>`) | `NA` | Extended Global | Unified best-available evolutionary transfer interval `<YoungerMya>-<OlderMya>` (e.g., `598.53-1490` or `0-702.197`): equals `timeHGT` when `TreePLStatus == treePL_dated`, and otherwise reports the analytical donor–recipient geological coexistence interval. |
| **62** | `InferredMidpointMya` | `float` | `NA` | Extended Global | Arithmetic midpoint $\frac{1}{2}(\text{YoungerMya} + \text{OlderMya})$ of `InferredTimeHGT` in millions of years ago (`Mya`), convenient for continuous chronological binning and Spearman rank correlation against host node ages (always plot alongside the full `InferredTimeHGT` interval!). |
| **63** | `TimeInferenceBasis` | `enum` | `NA` | Extended Global | Exact mathematical derivation rule governing `InferredTimeHGT`: `treePL_calibrated_recipient_stem`, `no_treePL:recipient_stem_and_donor_coexistence_bounded`, `no_treePL:recipient_stem_bounded_donor_subclade_younger`, `no_treePL:donor_stem_and_recipient_coexistence_bounded`, or `no_treePL:unresolved_or_overlapping_lineage`. |
| *64 (opt)* | `AU_Test_Status` | `enum` | Appended by `--au-test` | `[Opt. --au-test]` | Execution outcome of post-hoc `IQ-TREE` RELL AU topology test: `OK`, `SKIPPED_TOO_FEW_TAXA` ($< 4$ leaves), `SKIPPED_NO_INGROUP_CONSTRAINT` (singleton/empty vertical constraint), or `SKIPPED_TRIVIAL_SPLIT`. |
| *65 (opt)* | `AU_Delta_lnL` | `float` | `NA` if skipped | `[Opt. --au-test]` | Log-likelihood advantage $\Delta \ln L = \ln L(\hat{T}_{\text{ML}}) - \ln L(\hat{T}_{H_0}) \ge 0$ of the unconstrained ML gene tree over the best tree forcing vertical recipient monophyly $H_0$. |
| *66 (opt)* | `AU_p_Value` | `float` | `NA` if skipped | `[Opt. --au-test]` | Multi-scale RELL bootstrap Approximately Unbiased $p$-value ($p_{\text{AU}} \in [0, 1]$) testing the vertical-inheritance null hypothesis $H_0$ (`10,000` replicates default). |
| *67 (opt)* | `AU_Reject_Vertical_H0` | `enum` (`yes`/`no`/`NA`) | `NA` if skipped | `[Opt. --au-test]` | `yes` when `AU_Test_Status == OK` and $p_{\text{AU}} < \alpha$ (default $0.05$), formally rejecting vertical monophyly at the $95\%$ confidence level; `no` otherwise. |

#### 13.2.7 Complete JSON Schema of `HGT_direction/<hash>.json`

Every row carrying a non-`NA` `DirectionEvidence` path points to a self-documenting UTF-8 JSON file (`24`-hex SHA-256 filename matching `CoreKey[:24]`). Below is the annotated schema of an authentic `asReceptor` JSON evidence record:

```json
{
  "DirectionMethod": "s4b-local-spine-outgroup-assist-v1",
  "DirectionStatus": "conditional",
  "DirectionReason": "consistent_rooted_nesting",
  "QueryNode": "taxid_3701",
  "PartnerNode": "taxid_186826",
  "DonorTaxid": "186826",
  "ReceptorTaxid": "3701",
  "DirectionScore": "1.000000",
  "DirectionPvalue": "NA",
  "RootScenarios": "6",
  "InformativeRoots": "6",
  "ReceptorVotes": "6",
  "DonorVotes": "0",
  "RootStatus": "mad_ambiguous",
  "RootMAD": "0.23762182",
  "RootWindow": "0.05",
  "DirectionPreference": "asReceptor",
  "RootVoteDetails": "0:0:0.06172:0.24598:asReceptor;1:11:0.06328:0.24126:asReceptor;...",
  "DirectionCutoff": "70",
  "OriginalLeafCount": "12",
  "DonorPhylum": "Bacillota",
  "QueryMembersJSON": "[\"Viridiplantae--Streptophyta--Arabidopsis_thaliana.Ath_HGT_01@@3702\", ...]",
  "PartnerMembersJSON": "[\"Bacteria--Bacillota--Lactococcus_lactis.Lla_dhodh@@1358\", ...]",
  "CoreKey": "eaaaba1c6c3c0d504df595b572f1332bc9bb2c8140f61985e14bfbc0eed0b41a",
  "CandidateDirectionConflict": "no",
  "ReferenceTree": "treedir.tar.gz::treedir/Viridiplantae--Streptophyta--Arabidopsis_thaliana.Ath_HGT_01@@3702.treefile",
  "RootedTree": "reportdir/direction_evidence/08fffdc3e66778dcd785.rooted.nwk",
  "RootAlternatives": "reportdir/direction_evidence/08fffdc3e66778dcd785.roots.nwk",
  "DirectionEvidence": "reportdir/direction_evidence/eaaaba1c6c3c0d504df595b5.json",
  "DNtimeSource": "exact_taxonomic_annotation",
  "RNtimeSource": "exact_taxonomic_annotation",
  "TimeConstraintStatus": "not_evaluated_taxonomic_ages_only",
  "DonorRepresentative": "Bacteria--Bacillota--Lactococcus_lactis.Lla_dhodh@@1358",
  "role": "asReceptor",
  "candidate_core": {
    "GeneName": "Viridiplantae--Streptophyta--Arabidopsis_thaliana.Ath_HGT_01@@3702",
    "Role": "asReceptor",
    "DonorNode": "Bacteria.Bacillota.Lactobacillales",
    "DNtime": "NA",
    "ReceptorNode": "Eukaryota.Viridiplantae.Streptophyta.Arabidopsis",
    "RNtime": "NA",
    "MSMH_OUT": "Bacteria--Bacillota--Lactococcus_lactis.Lla_dhodh@@1358",
    "MSMH_IN": "Archaeplastida.Viridiplantae--Streptophyta--Arabidopsis_lyrata.Aly_HGT_01@@81972",
    "AI(CHE)": "105.62(100.0)",
    "hU(CHS)": "294.0(100.0)",
    "hBL(CHBL)": "73.2(100.0)",
    "NodeLevel": "2"
  },
  "score_definition": "max(ReceptorVotes,DonorVotes)/RootScenarios",
  "score_scope": "Sensitivity to selected root positions, conditional on this gene tree and the nesting heuristic. Not a posterior probability or p-value.",
  "null_hypothesis_test": "not_performed",
  "root_window_scope": "Relative MAD objective window, not a statistical confidence interval",
  "assumptions": [
    "single-transfer local nesting interpretation",
    "no competing duplication/loss or ILS explanation tested unless --direction-local-dtl enabled",
    "taxonomic groups are lineage proxies; TimeTree coexistence windows checked only when timetree_boundaries available"
  ],
  "reference_nodes": {
    "donor_phylum": { "rank": "phylum", "name": "Bacillota" }
  },
  "time_window_audit": null,
  "local_dtl_audit": null,
  "merged_native_variants": 1,
  "conflict_reason": "none",
  "observed_candidate_roles": ["asReceptor"],
  "native_source": "<workdir>/.hgtstart6/global/HGT_global.info.txt.native.tsv"
}
```

Notice the semicolon-delimited `RootVoteDetails` field (`scenario_idx:edge_id:branch_offset:AD_score:vote`), which preserves the exact branch offset and Ancestor Deviation score of every evaluated root scenario inside `RootAlternatives` (`.roots.nwk`), allowing reviewers to inspect each alternative rooting visually without re-running `nestedin13c`.

#### 13.2.8 Ready-to-Use Programmatic Parsing & Filtering Recipes (`Python pandas` / `polars` and `R tidyverse`)

Because `AI(CHE)`, `hU(CHS)`, and `hBL(CHBL)` pack primary metrics and consensus percentages into `<val>(<pct>)` strings, and `InferredTimeHGT` / `timeHGT` encode `<Younger>-<Older>` intervals, downstream data science workflows benefit from standardized unpacking helpers.

**Recipe 1 — Python (`pandas` & `polars`) 63-Column Unpacker, Preset Filter & WGD Event Aggregator:**

```python
#!/usr/bin/env python3
"""Parse 63-column (or 32-column) HGT_final_info.txt in pandas and polars,
unpack AI/CHE, hU/CHS, hBL/CHBL, and chronological bounds, and filter presets."""
import json
import pandas as pd
import polars as pl

METRIC_RE = r"^([+-]?\d+(?:\.\d+)?)\(([+-]?\d+(?:\.\d+)?)\)$"
BOUND_RE  = r"^(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)$"


def load_hgt_pandas(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for col, (m_name, c_name) in {
        "AI(CHE)": ("AI", "CHE"),
        "hU(CHS)": ("hU", "CHS"),
        "hBL(CHBL)": ("hBL", "CHBL"),
    }.items():
        ext = df[col].str.extract(METRIC_RE)
        df[m_name] = pd.to_numeric(ext[0], errors="coerce")
        df[c_name] = pd.to_numeric(ext[1], errors="coerce")

    time_col = "InferredTimeHGT" if "InferredTimeHGT" in df.columns else "timeHGT"
    t_ext = df[time_col].str.extract(BOUND_RE)
    df["YoungerMya"] = pd.to_numeric(t_ext[0], errors="coerce")
    df["OlderMya"]   = pd.to_numeric(t_ext[1], errors="coerce")
    df["MidpointMya"] = 0.5 * (df["YoungerMya"] + df["OlderMya"])

    # Normalize orthologous family column across 63-col global vs 32-col per-species tables
    if "OGFamily" not in df.columns and "OG1157Term" in df.columns:
        df["OGFamily"] = df["OG1157Term"]
    return df


def filter_high_confidence_receptors(df: pd.DataFrame, preset: str = "M3") -> pd.DataFrame:
    """Apply M1-M4 thresholds and retain directionally unanimous receptor acquisitions."""
    gates = {
        "M1": (0.0,  0.0,  1.0, 0.0),
        "M2": (0.0, 20.0,  0.0, 50.0),
        "M3": (10.0, 25.0, 0.0, 0.0),
        "M4": (45.0, 70.0, 1.0, 80.0),
    }[preset]
    min_ai, min_hu, min_hbl, min_ch = gates
    mask = (
        (df["Role"] == "asReceptor")
        & (df["AI"] >= min_ai)
        & (df["hU"] >= min_hu)
        & (df["hBL"] >= min_hbl)
        & (df[["CHE", "CHS"]].min(axis=1) >= min_ch)
    )
    if "AU_Reject_Vertical_H0" in df.columns:
        mask &= (df["AU_Reject_Vertical_H0"] == "yes")
    sub = df.loc[mask].copy()

    # Reconstruct species-level WGD-deduplicated acquisition EventKey = (SpeciesPrefix, DonorNode, OGFamily)
    sub["SpeciesTaxid"] = sub["#GeneName"].str.extract(r"@@(\d+)$")[0].fillna("single")
    sub["EventKey"] = (
        sub["SpeciesTaxid"] + "|" + sub["DonorNode"] + "|"
        + sub["OGFamily"].where(~sub["OGFamily"].isin(["", "NA", "-"]), sub["Shortname"])
    )
    return sub


# High-speed Polars equivalent for million-row multi-cohort benchmark meta-analyses:
def load_hgt_polars(path: str) -> pl.DataFrame:
    return (
        pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=[])
        .with_columns([
            pl.col("AI(CHE)").str.extract(METRIC_RE, 1).cast(pl.Float64).alias("AI"),
            pl.col("AI(CHE)").str.extract(METRIC_RE, 2).cast(pl.Float64).alias("CHE"),
            pl.col("hU(CHS)").str.extract(METRIC_RE, 1).cast(pl.Float64).alias("hU"),
            pl.col("hU(CHS)").str.extract(METRIC_RE, 2).cast(pl.Float64).alias("CHS"),
            pl.col("hBL(CHBL)").str.extract(METRIC_RE, 1).cast(pl.Float64).alias("hBL"),
            pl.col("hBL(CHBL)").str.extract(METRIC_RE, 2).cast(pl.Float64).alias("CHBL"),
        ])
    )
```

**Recipe 2 — R (`tidyverse`) Parser, Donor-Kingdom Stratifier & Geological Interval Summary:**

```r
library(readr)
library(dplyr)
library(tidyr)
library(stringr)

read_hgtstart_final <- function(tsv_path) {
  raw <- read_tsv(tsv_path, col_types = cols(.default = col_character()), na = character())
  if (!("OGFamily" %in% names(raw)) && ("OG1157Term" %in% names(raw))) {
    raw <- raw %>% mutate(OGFamily = OG1157Term)
  }
  time_src <- if ("InferredTimeHGT" %in% names(raw)) "InferredTimeHGT" else "timeHGT"

  raw %>%
    tidyr::extract(`AI(CHE)`,   into = c("AI", "CHE"),     regex = "^([+-]?[0-9.]+)\\(([+-]?[0-9.]+)\\)$", convert = TRUE, remove = FALSE) %>%
    tidyr::extract(`hU(CHS)`,   into = c("hU", "CHS"),     regex = "^([+-]?[0-9.]+)\\(([+-]?[0-9.]+)\\)$", convert = TRUE, remove = FALSE) %>%
    tidyr::extract(`hBL(CHBL)`, into = c("hBL", "CHBL"),   regex = "^([+-]?[0-9.]+)\\(([+-]?[0-9.]+)\\)$", convert = TRUE, remove = FALSE) %>%
    tidyr::extract(all_of(time_src), into = c("YoungerMya", "OlderMya"),
                   regex = "^([0-9.]+)-([0-9.]+)$", convert = TRUE, remove = FALSE) %>%
    mutate(
      DonorDomain = word(na_if(DonorNode, "NA"), 1, sep = fixed(".")),
      DonorPhylum = word(na_if(DonorNode, "NA"), 2, sep = fixed(".")),
      MinCH       = pmin(CHE, CHS, na.rm = FALSE),
      MidpointMya = 0.5 * (YoungerMya + OlderMya)
    )
}

# Example: Summarize M3 receptor HGTs by DonorDomain & DonorPhylum with median geological midpoint
hgt_df <- read_hgtstart_final("global/HGT_final_info.txt")

donor_summary <- hgt_df %>%
  filter(Role == "asReceptor", AI >= 10, hU >= 25) %>%
  group_by(DonorDomain, DonorPhylum) %>%
  summarise(
    n_genes      = n(),
    n_families   = n_distinct(if_else(OGFamily %in% c("", "NA", "-"), Shortname, OGFamily)),
    median_AI    = median(AI, na.rm = TRUE),
    median_hBL   = median(hBL, na.rm = TRUE),
    median_ageMa = median(MidpointMya, na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  arrange(desc(n_genes))
```

---

## Chapter 14: HPC Cluster Scaling, Checkpoint/Resume Fault Tolerance, Interactive Studio & iTOL Visualization

Scaling phylogenomic HGT inference from a single model eukaryote to 100–1,000 whole genomes—spanning tens of millions of protein queries and over 100,000 maximum-likelihood gene trees—demands distributed job-array orchestration, node-local I/O isolation, crash-proof checkpoint recovery, and interactive multi-genome visual synthesis. Chapter 14 provides turnkey scheduler blueprints for SLURM, PBS/Torque, and IBM Spectrum LSF clusters, formalizes `HGTstart`'s atomic receipt and deterministic reproducibility guarantees, and presents complete operational workflows for the `visualization` block, the four-skill `AcrossGenomes` interactive visual studio, and automated Interactive Tree Of Life (iTOL) multi-ring track generation.

---

### 14.1 Production SLURM, PBS/Torque, and LSF Job-Array Orchestration, NVMe/RAM-Disk Staging, and Checkpoint Fault Tolerance

#### 14.1.1 Distributed Dependency Graph for 100–1,000 Genome Campaigns

When analyzing $M \ge 50$ assemblies (`-mode multigenomes`) split across $N \in [500, 10000]$ load-balanced gene-family shards (`--case N`), a production cluster run executes as a **nine-barrier directed acyclic graph (DAG)** across Stages 0, 1, and 2, ensuring zero serial bottlenecks:

1. **Stage 0a (`--step 0 --step0-part plan` & `inputs`):** Single coordinator task (`16–32 GB` RAM, `4` cores) normalizes GFF3/FASTA inputs, validates parameter locks, registers global `Query_sequences_id.txt`, and writes `case_commands/step0.{inputs,assemblies,merge}.sh`.
2. **Stage 0b (`--step 0 --step0-part 1..M`):** $M$-way assembly job array (`1` task per genome, `8` cores, `16 GB` RAM) executing `OMAmer` (`blocks/annotate`) and `BUSCO` (`blocks/coregene`) concurrently across all $M$ species.
3. **Stage 0c (`--step 0 --step0-part merge`):** Single merge barrier unifying cross-species HOG groupings and writing `case_commands/manifest.json`, `step1.commands.sh` ($N$ lines), and `step2.commands.sh`.
4. **Stage 1 (`--step 1 --case N --case-id 1..N --node-scratch --max-active-cases K`):** $N$-way family shard array (throttled to e.g. `%256` active tasks, `4–8` cores and `8–16 GB` RAM per shard) building `scandb` pools, balanced alignments, and ML gene trees inside node-local NVMe/RAM-disk slots.
5. **Stage 2a (`--step 2 --case N --step2-part prepare`):** Fast index barrier validating all $N$ Step-1 tree receipts.
6. **Stage 2b (`--step 2 --case N --step2-part 1..N`):** $N$-way parallel native C (`nestedin13c`) topological nesting, 3-set surrogate scoring, and MAD/outgroup root voting.
7. **Stage 2c (`--step 2 --case N --step2-part flank:1..M`):** $M$-way per-species flanking synteny (`Swiss-Prot` + `MMseqs2 -s 5.7`) and whole-scaffold chimera filtering.
8. **Stage 2d (`--step 2 --case N --step2-part annotate`):** Global functional mapping, WGD `EventKey` deduplication (`HGT_events.txt`), optional `--au-test`, and `-timeHGT` (`treePL` / geological bounds).
9. **Stage 2e (`--step 2 --case N --step2-part species:1..M` $\rightarrow$ `merge` / `--finalize`):** $M$-way parallel per-species `codonUsage`, `compare`, `intron`, `HGT_report.html` rendering, and 9-item `<species_stem>_dir/` normalization, followed by final storage reclamation.

#### 14.1.2 Turnkey SLURM Multi-Stage Dependency Submission Driver (`submit_slurm_campaign.sh`)

```bash
#!/usr/bin/env bash
# submit_slurm_campaign.sh — End-to-end SLURM dependency DAG for 100-1,000 genome HGTstart runs
set -euo pipefail

HGT_BIN="/opt/HGTstart/hgtstart"
DB_DIR="/scratch/databases/hgtstart_db_thin"
MANIFEST_DIR="$PWD/preflight_clean"
WORKDIR="/scratch/campaigns/pangenome250_M3"
N_SPECIES=$(wc -l < "$MANIFEST_DIR/peplist.txt" | tr -d ' ')
N_CASES=2000
MAX_CONCURRENT=256

COMMON_ARGS=(
  -mode multigenomes -db "$DB_DIR"
  -fl "$MANIFEST_DIR/peplist.txt" -id "$MANIFEST_DIR/taxlist.txt"
  -gnm "$MANIFEST_DIR/fnalist.txt" -gff3 "$MANIFEST_DIR/gfflist.txt"
  -preset M3 -cut 50 -flank-n 1 --direction-outgroup-assist
  --case "$N_CASES" --max-active-cases "$MAX_CONCURRENT" --node-scratch
  -sss -quiet -resume -workdir "$WORKDIR"
)

mkdir -p "$WORKDIR/slurm_logs"

# 1. Stage 0 Plan + Shared Inputs (runs locally or as short head job)
"$HGT_BIN" "${COMMON_ARGS[@]}" -step 0 --step0-part plan
J_S0_IN=$(sbatch --parsable -J hgt_s0_in -c 4 --mem=32G -t 02:00:00 \
  -o "$WORKDIR/slurm_logs/s0_in.%j.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th 4 -step 0 --step0-part inputs")

# 2. Stage 0 Per-Assembly Parallel OMAmer + BUSCO Array (1..N_SPECIES)
J_S0_ASM=$(sbatch --parsable --dependency=afterok:${J_S0_IN} \
  -J hgt_s0_asm --array=1-${N_SPECIES}%128 -c 8 --mem=16G -t 04:00:00 \
  -o "$WORKDIR/slurm_logs/s0_asm.%A_%a.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th -1 -step 0 --step0-part \${SLURM_ARRAY_TASK_ID}")

# 3. Stage 0 Family Partition Merge
J_S0_MRG=$(sbatch --parsable --dependency=afterok:${J_S0_ASM} \
  -J hgt_s0_mrg -c 8 --mem=48G -t 02:00:00 \
  -o "$WORKDIR/slurm_logs/s0_mrg.%j.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th 8 -step 0 --step0-part merge")

# 4. Stage 1 Sharded Family Pools & ML Gene Trees (1..N_CASES, NVMe scratch)
J_S1=$(sbatch --parsable --dependency=afterok:${J_S0_MRG} \
  -J hgt_s1 --array=1-${N_CASES}%${MAX_CONCURRENT} -c 4 --mem=12G -t 08:00:00 \
  -o "$WORKDIR/slurm_logs/s1.%A_%a.out" \
  --wrap="export HGTSTART_NODE_SCRATCH=\${SLURM_TMPDIR:-/tmp}; \
          $HGT_BIN ${COMMON_ARGS[*]} -th 1 -pj 4 -step 1 --case-id \${SLURM_ARRAY_TASK_ID}")

# 5. Stage 2 Distributed Inference, Flank Filter, Annotation & Per-Species Reports
J_S2_PREP=$(sbatch --parsable --dependency=afterok:${J_S1} \
  -J hgt_s2_prep -c 4 --mem=24G -t 01:00:00 \
  -o "$WORKDIR/slurm_logs/s2_prep.%j.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} --wait-previous 120 -step 2 --step2-part prepare")

J_S2_INF=$(sbatch --parsable --dependency=afterok:${J_S2_PREP} \
  -J hgt_s2_inf --array=1-${N_CASES}%${MAX_CONCURRENT} -c 4 --mem=8G -t 02:00:00 \
  -o "$WORKDIR/slurm_logs/s2_inf.%A_%a.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th 4 -step 2 --step2-part \${SLURM_ARRAY_TASK_ID}")

J_S2_FLK=$(sbatch --parsable --dependency=afterok:${J_S2_INF} \
  -J hgt_s2_flk --array=1-${N_SPECIES}%128 -c 8 --mem=16G -t 03:00:00 \
  -o "$WORKDIR/slurm_logs/s2_flk.%A_%a.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th -1 -step 2 --step2-part flank:\${SLURM_ARRAY_TASK_ID}")

J_S2_ANN=$(sbatch --parsable --dependency=afterok:${J_S2_FLK} \
  -J hgt_s2_ann -c 16 --mem=48G -t 04:00:00 \
  -o "$WORKDIR/slurm_logs/s2_ann.%j.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th 16 -timeHGT -step 2 --step2-part annotate")

J_S2_SP=$(sbatch --parsable --dependency=afterok:${J_S2_ANN} \
  -J hgt_s2_sp --array=1-${N_SPECIES}%128 -c 8 --mem=16G -t 03:00:00 \
  -o "$WORKDIR/slurm_logs/s2_sp.%A_%a.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th -1 -step 2 --step2-part species:\${SLURM_ARRAY_TASK_ID}")

J_S2_FIN=$(sbatch --parsable --dependency=afterok:${J_S2_SP} \
  -J hgt_s2_fin -c 8 --mem=32G -t 02:00:00 \
  -o "$WORKDIR/slurm_logs/s2_fin.%j.out" \
  --wrap="$HGT_BIN ${COMMON_ARGS[*]} -th 8 --finalize -step 2 --step2-part merge")

echo "[SUBMITTED] Full 10-stage SLURM DAG -> Final Job ID: ${J_S2_FIN}"
```

#### 14.1.3 Production PBS / Torque / OpenPBS and IBM Spectrum LSF Array Templates

Once Step 0 emits `case_commands/step1.commands.sh` (where line $K$ is the exact self-contained shell command for shard $K$), PBS/Torque and LSF clusters can execute all $N$ shards directly via `sed -n "${IDX}p"`:

**PBS Pro / OpenPBS Job-Array Template (`step1_array.pbs`):**
```bash
#!/bin/bash
#PBS -N hgtstart_step1
#PBS -l select=1:ncpus=8:mem=16gb
#PBS -l walltime=08:00:00
#PBS -J 1-2000%256
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"
conda activate hgtstart

export HGTSTART_NODE_SCRATCH="${TMPDIR:-/tmp}"
export XDG_CACHE_HOME="${HGTSTART_NODE_SCRATCH}/.cache"
SHARD_ID="${PBS_ARRAY_INDEX:-${PBS_ARRAYID}}"

CMD=$(sed -n "${SHARD_ID}p" case_commands/step1.commands.sh)
eval "$CMD --node-scratch -th 1 -pj 8 -resume"
```

**IBM Spectrum LSF Job-Array Template (`step1_array.lsf`):**
```bash
#!/bin/bash
#BSUB -J "hgtstart_s1[1-2000]%256"
#BSUB -n 8
#BSUB -R "span[hosts=1] rusage[mem=16000]"
#BSUB -W 08:00
#BSUB -o lsf_logs/step1.%J_%I.out
#BSUB -e lsf_logs/step1.%J_%I.err

set -euo pipefail
conda activate hgtstart

export HGTSTART_NODE_SCRATCH="${LSB_JOB_TMPDIR:-/tmp}"
export HGTSTART_NATIVE_CACHE="${HGTSTART_NODE_SCRATCH}/hgt_native_bin"
mkdir -p "$HGTSTART_NATIVE_CACHE"

CMD=$(sed -n "${LSB_JOBINDEX}p" case_commands/step1.commands.sh)
eval "$CMD --node-scratch -th 1 -pj 8 -resume"
```

#### 14.1.4 High-IOPS `/dev/shm` RAM-Disk Staging & Reference Warm-Caching

On compute nodes equipped with $\ge 128\text{ GB}$ RAM where local disk is absent (diskless HPC blades), binding `HGTSTART_NODE_SCRATCH` to a per-job subdirectory under Linux `tmpfs` (`/dev/shm`) eliminates physical disk seek latency completely during `MMseqs2`, `FAMSA`, `TrimAl`, and `FastTree`:

```bash
# Inside SLURM/PBS/LSF worker prolog on diskless >=128 GB RAM blades:
JOB_SHM="/dev/shm/hgt_${USER}_${SLURM_JOB_ID:-$$}"
mkdir -p "$JOB_SHM"
trap 'rm -rf "$JOB_SHM"' EXIT
export HGTSTART_NODE_SCRATCH="$JOB_SHM"
```

Ensure `--pj` per node does not push `tmpfs` occupancy above `25%` of physical node RAM (`pj=4` consumes `< 1.5 GB` in `/dev/shm`). Note that `lib/family_flow.py:storage_slot()` automatically verifies `Path(local).stat().st_dev != state.stat().st_dev`, guaranteeing that `--node-scratch` never accidentally points back to the network filesystem.

#### 14.1.5 Checkpoint / Resume Semantics, Parameter Locks, and Fault-Tolerant Recovery

Preemption on scavenger/spot partitions, node hardware resets, or walltime expirations never require restarting an `HGTstart` campaign from scratch:

1. **Atomic Write-and-Rename Receipts:** Every stage, assembly worker, family shard, flank batch, and JSON audit writes first to a PID/UUID-suffixed temporary sibling file (`<target>.new.<uuid>` or `<target>.tmp.<pid>`) and commits via POSIX atomic `os.replace()`. An interrupted worker leaves zero half-written `.treefile` or receipt artifacts.
2. **Cryptographic Input & Parameter Lock (`manifest.json` & `plan.json`):** At Step 0, `HGTstart` records `[resolved_path, st_size, st_mtime_ns]` stamps of every input FASTA, GFF, OMAmer DB, and tree-affecting CLI parameter (`-clust`, `-sst`, `-tt/-py/-cs/-sf`, `-align`, `-tbt`). On `-resume`, any unintended modification to input files or upstream parameters raises an immediate diagnostic `ValueError` rather than silently mixing incompatible shards. (Retuning downstream Step-2 thresholds—such as `-minAI`, `-minHU`, `-minHBL`, `-cut`, or `-flank-n`—is cleanly supported via standalone `blocks/inferHGT` or a fresh `-fp` output directory.)
3. **Live Cluster Health Inspection & Targeted Retry:**
   ```bash
   # Inspect overall workspace parameter lock, stage status, and active slot counts
   ./hgtstart --status --workdir "$WORKDIR"

   # Audit exact completion percentage and list any missing/preempted Step-1 shard IDs
   ./hgtstart --check-step 1 --workdir "$WORKDIR"
   ```
   If `3` out of `2,000` shards timed out on unusually large ubiquitous gene families (e.g., ABC transporters or protein kinases), simply resubmit those exact shard IDs (`--array=412,1089,1744`) with higher threads/walltime (`-th 4 -pj 2 -t 24:00:00 -resume`), then proceed to Step 2.

#### 14.1.6 Deterministic Reproducibility Guarantees (`--seed` & Canonical Ordering)

Across identical software versions (`environment.yml`) and CPU instruction sets, `HGTstart v1.0.0` enforces deterministic execution at five levels:
- **Canonical Input & Bucket Ordering:** Query proteins receive deterministic `0`-based ordinals (`n__<idx>@@<taxid>`); round-robin species sampling (`-tt/-py/-cs/-sf`) breaks bit-score ties lexicographically by canonical taxon-prefixed ID rather than Python hash-set iteration order.
- **Deterministic Root & Direction Digests:** `nestedin13c` evaluates tree edges in deterministic post-order index sequence (`0..2N-2`) and hashes `(ReferenceTree, QueryMembers, PartnerMembers, RootPolicy)` into the 64-hex SHA-256 `CoreKey`.
- **Fixed Likelihood Topology Test Seed:** `lib/au_test.py` invokes `IQ-TREE` with explicit `-seed 12345` across all `--au-replicates 10000` RELL bootstrap resamplings.
- **Explicit Visual & Network Sampling Seed (`--seed 42`):** `blocks/acrossgenomes` exposes `--seed <INT>` (default `42`) controlling all stochastic point downsampling (`--max-points 8000`) and Neighbor-Net / split-decomposition layout initialization so multi-genome HTML and SVG figures are bit-for-bit reproducible.

---

### 14.2 Interactive `AcrossGenomes` Visual Studio, Publication Vector Report Suite, and Automated iTOL Multi-Ring Track Bundles

#### 14.2.1 Single-Genome Interactive Dashboard (`HGT_report.html`) & Publication Vector Suite (`blocks/visualization`)

At the end of Step 2 (or via standalone `python3 blocks/visualization -dir <species_dir> --jobs 4`), every species deliverable directory receives a zero-dependency, offline-capable HTML5 dashboard (`HGT_report.html`) paired with five publication-ready vector figure suites under `reportdir/`:

| Figure Suite Stem in `reportdir/` | Exported Formats (`6` per suite) | Quantitative Panels & Statistical Tests Embedded |
|---|---|---|
| `codon_four_group.*` | `.svg`, `.pdf`, `.png`, `.points.tsv`, `.source.xls`, `.statistics.json` | Four-way comparison (`prohgt`, `eukhgt`, host `CORE`, donor `MSMH_OUT`) across `CAI`, `ENC`, `GC3s`, and `Fop`, testing post-transfer codon amelioration via Mann–Whitney $U$ + BH-FDR. |
| `compare_gene_structure.*` | `.svg`, `.pdf`, `.png`, `.points.tsv`, `.source.xls`, `.statistics.json` | CDS length, exon multiplicity, intron density, and splice-site motif logos (`5' GT..AG 3'`) contrasting HGTs against vertical `CORE` controls. |
| `compare_adaptive_evolution.*` | `.svg`, `.pdf`, `.png`, `.points.tsv`, `.source.xls`, `.statistics.json` | Non-synonymous/synonymous rate distributions ($K_a, K_s, \omega = K_a/K_s$) and `AI` / `hBL` divergence trajectories confirming purifying selection (`Ka/Ks << 1`) on domesticated HGTs. |
| `compare_function_motif.*` | `.svg`, `.pdf`, `.png`, `.points.tsv`, `.source.xls`, `.statistics.json` | Hypergeometric + BH-FDR enriched `GO`, `KEGG` (`KO`), and `Pfam` functional categories among acquired HGTs relative to the background proteome. |
| `compare_three_group.*` | `.svg`, `.pdf`, `.png`, `.points.tsv`, `.source.xls`, `.statistics.json` | Integrated multi-feature ordination and summary distribution contrasting `HGT`, `CORE`, and `MSMH_OUT` donor baselines. |

Opening `HGT_report.html` in any modern desktop browser allows interactive filtering by `Role`, `DonorNode`, `AI`, `hU`, `hBL`, `Pfam`/`KO` keyword, one-click inspection of color-coded phylogenetic trees (`#dc2626` red = query HGT leaf, `#00CC33` green = `MSMH_OUT` donor clade, `#2563eb` blue = vertical relatives), physical `1..6` flanking synteny tracks, and vector SVG/PDF export. For zero-install online exploration or peer-review demonstrations, users can also upload results or test pre-computed cohorts directly in the **Web Portal & Reviewer Sandbox** at **[https://hgtstart.cn](https://hgtstart.cn)**.

#### 14.2.2 Multi-Species Comparative Visual Studio (`blocks/acrossgenomes` Four-Skill Playbook)

When a `multigenomes` campaign finishes distributing `<species_stem>_dir/` folders into a common parent directory (e.g., `all_results/`), **`blocks/acrossgenomes`** provides a complete cross-species visual analytics studio powered by bundled offline `ECharts` (`vendor/js/echarts.min.en.js`) and `jsPDF` (`vendor/js/jspdf.umd.min.js`). Every generated `.html` studio includes live interactive controls to adjust clade color palettes, line widths, font families, tree layouts, thresholds, and one-click SVG/PNG/PDF export.

```bash
# List all available visual studio skills
python3 blocks/acrossgenomes --list-skills

# Skill 1: Phylostratigraphic Species Tree + HGT Family Presence Matrix + Prok/Euk Bar/Line Plot
#   Generates both static vector (.svg/.png) and standalone interactive HTML studio!
python3 blocks/acrossgenomes \
  --source all_results --target all --skill distribution \
  --db /data/hgtstart_db_thin --group-by og1157 --hi-thresh 10 \
  --seed 42 --outdir studio_distribution

# Skill 2: Temporal Codon Usage Amelioration Across Dated Receptor Nodes (Prok vs Euk Violins + Regression)
python3 blocks/acrossgenomes \
  --source all_results --target all --skill codonadaptation \
  --db /data/hgtstart_db_thin --max-points 8000 --seed 42 \
  --outdir studio_codon_adaptation

# Skill 3: Tree-of-Life Donor -> Receptor Gene-Flow Chords, EGT/HGT Quadrants & Stacked Donor Bars
python3 blocks/acrossgenomes \
  --source all_results --target all --skill connection \
  --taxdump /data/hgtstart_db_thin/routinedatabase/taxdump \
  --timeline /data/hgtstart_db_thin/routinedatabase/TimeLine.txt \
  --outdir studio_gene_flow

# Skill 4: Neighbor-Net & Split-Decomposition Shared HGT Gene-Distribution Network
python3 blocks/acrossgenomes \
  --source all_results --target all --skill splittree \
  --genetype HGT --hgtsource prok --treetype neighbornet \
  --seed 42 --outdir studio_splittree_prok
```

**Complete `blocks/acrossgenomes` Parameter Quick-Reference:**
- `--source DIR`: Parent directory holding `<species>_dir/` subfolders.
- `--target <all|sp1,sp2|file>`: Subset of species to include (default `all`).
- `--skill {distribution,codonadaptation,connection,splittree}`: Active visual studio workflow.
- `--db DIR` / `--taxdump DIR` / `--timeline FILE`: Reference taxonomy and crown-age `TimeLine.txt` sources.
- `--group-by STR`: Matrix column grouping key (default `og1157`; maps `OG1157Term` / `OGFamily` / functional clusters).
- `--hi-thresh INT`: Copy-number cutoff separating intermediate (`1–10`, `#d4dac8`) from high-expansion (`>10`, `#bac4d5`) heatmap cells (default `10`; single-copy `=1` rendered in `#e8c4b0`).
- `--genetype {HGT,CORE}`, `--hgtsource {prok,euk}`, `--treetype {neighbornet,splitdecomp}`: Controls `splittree` network input set and split-network algorithm.
- `--max-points INT` (`8000`) & `--seed INT` (`42`): Deterministic downsampling cap and RNG seed for smooth browser interactivity on 500+ genome cohorts.

#### 14.2.3 Automated iTOL v6 Multi-Ring Track Bundle Generation & Batch API Upload (`export_hgtstart_to_itol.py`)

For investigators preparing custom circular phylogenies in **Interactive Tree Of Life (iTOL v6, `https://itol.embl.de`)**—either for a focal single-locus ML gene tree (`RootedTree` / `ReferenceTree`) or for a clade-wide species phylogeny annotated with per-species HGT metrics—the standalone production script below converts `HGTstart v1.0.0` outputs into a complete four-ring iTOL annotation bundle (`DATASET_COLORSTRIP`, `DATASET_HEATMAP`, `DATASET_SIMPLEBAR`, and `DATASET_CONNECTION`) and optionally uploads the tree + tracks directly via the official iTOL Batch Upload HTTPS endpoint (`https://itol.embl.de/batch_uploader.cgi`).

```python
#!/usr/bin/env python3
"""export_hgtstart_to_itol.py — Generate a 4-ring iTOL v6 annotation bundle from
HGTstart v1.0.0 outputs (species-level summary or single-gene tree mode) and
optionally upload via the official iTOL Batch Upload API.

Usage (Species-Tree Multi-Ring Bundle across <source>/<species>_dir/):
  python3 export_hgtstart_to_itol.py \
    --species-tree studio_distribution/species_tree.nwk \
    --global-info clade_work/global/HGT_final_info.txt \
    --outdir itol_bundle_clade \
    [--itol-api-key "$ITOL_API_KEY" --project-name "Archaeplastida_HGT"]
"""
import argparse
import csv
import os
import re
import shutil
import urllib.request
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

DOMAIN_COLORS = {
    "Bacteria":       "#D95F02",
    "Archaea":        "#7570B3",
    "Viruses":        "#E7298A",
    "Fungi":          "#66A61E",
    "Metazoa":        "#E6AB02",
    "Chromalveolate": "#1B9E77",
    "Viridiplantae":  "#2E7D32",
    "Unresolved":     "#94A3B8",
}

METRIC_RE = re.compile(r"^([+-]?\d+(?:\.\d+)?)\(([+-]?\d+(?:\.\d+)?)\)$")


def parse_metric(val: str) -> float:
    m = METRIC_RE.match(val.strip())
    return float(m.group(1)) if m else 0.0


def extract_species_tip(gene_name: str) -> str:
    # Extract 'Species_name' from 'Clade--Phylum--Species_name.ProtID@@Taxid'
    left = gene_name.split("@@", 1)[0]
    taxon_part = left.split(".", 1)[0]
    return taxon_part.split("--")[-1]


def build_itol_bundle(tree_path: Path, info_path: Path, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(tree_path, outdir / "00_tree.nwk")

    sp_counts = Counter()
    sp_donors = defaultdict(Counter)
    sp_ai_vals = defaultdict(list)
    sp_hbl_vals = defaultdict(list)
    sp_fams = defaultdict(set)

    with info_path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp = extract_species_tip(row["#GeneName"])
            sp_counts[sp] += 1
            dnode = row.get("DonorNode", "NA")
            dom = dnode.split(".")[0] if dnode not in ("", "NA", "-") else "Unresolved"
            if dom == "Eukaryota" and "." in dnode:
                dom = dnode.split(".")[1]
            sp_donors[sp][dom] += 1
            sp_ai_vals[sp].append(parse_metric(row["AI(CHE)"]))
            sp_hbl_vals[sp].append(parse_metric(row["hBL(CHBL)"]))
            fam = row.get("OGFamily") or row.get("OG1157Term") or row["Shortname"]
            sp_fams[sp].add(fam if fam not in ("", "NA", "-") else row["Shortname"])

    species_list = sorted(sp_counts)

    # Ring 1: Dominant Donor Kingdom Colorstrip (DATASET_COLORSTRIP)
    r1 = [
        "DATASET_COLORSTRIP",
        "SEPARATOR TAB",
        "DATASET_LABEL\tDominant Donor Lineage",
        "COLOR\t#1B4965",
        "STRIP_WIDTH\t28",
        "DATA",
    ]
    for sp in species_list:
        top_dom = sp_donors[sp].most_common(1)[0][0]
        col = DOMAIN_COLORS.get(top_dom, "#4669A4")
        r1.append(f"{sp}\t{col}\t{top_dom}")
    (outdir / "01_dominant_donor_colorstrip.itol.txt").write_text("\n".join(r1) + "\n")

    # Ring 2: Median AI & Median hBL 2-Column Heatmap (DATASET_HEATMAP)
    r2 = [
        "DATASET_HEATMAP",
        "SEPARATOR TAB",
        "DATASET_LABEL\tMedian AI & hBL Support",
        "COLOR\t#0D6E72",
        "FIELD_LABELS\tMedian_AI\tMedian_hBL",
        "COLOR_MIN\t#F1F5F9",
        "COLOR_MAX\t#0F2942",
        "DATA",
    ]
    for sp in species_list:
        ais = sorted(sp_ai_vals[sp])
        hbls = sorted(sp_hbl_vals[sp])
        med_ai = ais[len(ais) // 2]
        med_hbl = hbls[len(hbls) // 2]
        r2.append(f"{sp}\t{med_ai:.2f}\t{med_hbl:.2f}")
    (outdir / "02_median_AI_hBL_heatmap.itol.txt").write_text("\n".join(r2) + "\n")

    # Ring 3: Retained HGT Genes vs WGD-Deduplicated Families Multi-Bar (DATASET_MULTIBAR)
    r3 = [
        "DATASET_MULTIBAR",
        "SEPARATOR TAB",
        "DATASET_LABEL\tHGT Genes & Unique Families",
        "COLOR\t#4669A4",
        "FIELD_LABELS\tUnique_HGT_Families\tParalog_Expanded_Copies",
        "FIELD_COLORS\t#D47344\t#4669A4",
        "ALIGN_FIELDS\t0",
        "DATA",
    ]
    for sp in species_list:
        n_fam = len(sp_fams[sp])
        n_par = max(0, sp_counts[sp] - n_fam)
        r3.append(f"{sp}\t{n_fam}\t{n_par}")
    (outdir / "03_hgt_genes_and_families_multibar.itol.txt").write_text("\n".join(r3) + "\n")

    # Ring 4: Cross-Species Shared High-Confidence Gene-Flow Connections (DATASET_CONNECTION)
    fam_carriers = defaultdict(list)
    for sp in species_list:
        for fam in sp_fams[sp]:
            if fam.startswith(("HOG:", "EXF")):
                fam_carriers[fam].append(sp)
    pair_shared = Counter()
    for fam, carriers in fam_carriers.items():
        if 2 <= len(carriers) <= 6:
            for i in range(len(carriers)):
                for j in range(i + 1, len(carriers)):
                    pair_shared[(carriers[i], carriers[j])] += 1

    r4 = [
        "DATASET_CONNECTION",
        "SEPARATOR TAB",
        "DATASET_LABEL\tShared HGT Family Arcs",
        "COLOR\t#0D6E72",
        "DRAW_ARROWS\t0",
        "CURVE_ANGLE\t35",
        "CENTER_CURVES\t1",
        "DATA",
    ]
    for (sp_a, sp_b), weight in pair_shared.most_common(150):
        width = min(4.0, 0.6 + 0.35 * weight)
        r4.append(f"{sp_a}\t{sp_b}\t{width:.2f}\t#0D6E72\tnormal\t{weight} shared HOGs")
    (outdir / "04_shared_hgt_connections.itol.txt").write_text("\n".join(r4) + "\n")

    # Package ZIP archive ready for 1-click iTOL Batch Upload API
    zip_path = outdir / "hgtstart_itol_bundle.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(outdir.glob("*")):
            if p.name != zip_path.name:
                zf.write(p, arcname=p.name)
    print(f"[OK] Generated 4-ring iTOL bundle ({len(species_list)} taxa) -> {zip_path}")
    return zip_path


def upload_itol_zip(zip_path: Path, api_key: str, project_name: str, tree_name: str):
    boundary = "----HGTstartITOLBoundary7MA4YWxk"
    body = bytearray()
    for k, v in [("APIkey", api_key), ("projectName", project_name), ("treeName", tree_name)]:
        body.extend(f"--{boundary}\r\nContent-Disposition: form-data; name=\"{k}\"\r\n\r\n{v}\r\n".encode())
    body.extend(
        f"--{boundary}\r\nContent-Disposition: form-data; name=\"zipFile\"; "
        f"filename=\"{zip_path.name}\"\r\nContent-Type: application/zip\r\n\r\n".encode()
    )
    body.extend(zip_path.read_bytes())
    body.extend(f"\r\n--{boundary}--\r\n".encode())

    req = urllib.request.Request(
        "https://itol.embl.de/batch_uploader.cgi",
        data=bytes(body),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        reply = resp.read().decode("utf-8", errors="replace").strip()
    print("[iTOL Response]", reply)
    last_line = reply.splitlines()[-1].strip()
    if re.fullmatch(r"[A-Za-z0-9_]+", last_line):
        print(f"[READY] View interactive tree: https://itol.embl.de/tree/{last_line}")


def main():
    ap = argparse.ArgumentParser(description="Export HGTstart results to a 4-ring iTOL v6 bundle")
    ap.add_argument("--species-tree", required=True, help="Newick species or gene tree (.nwk)")
    ap.add_argument("--global-info", required=True, help="Path to HGT_final_info.txt")
    ap.add_argument("--outdir", required=True, help="Output folder for iTOL track files & .zip")
    ap.add_argument("--itol-api-key", default="", help="Optional iTOL account API key for direct upload")
    ap.add_argument("--project-name", default="HGTstart_Campaign", help="iTOL target project name")
    ap.add_argument("--tree-name", default="HGTstart_MultiRing_Tree", help="Display name in iTOL")
    args = ap.parse_args()

    zip_p = build_itol_bundle(Path(args.species_tree), Path(args.global_info), Path(args.outdir))
    if args.itol_api_key:
        upload_itol_zip(zip_p, args.itol_api_key, args.project_name, args.tree_name)


if __name__ == "__main__":
    main()
```

Dragging `00_tree.nwk` into the iTOL web workspace followed by dropping `01_dominant_donor_colorstrip.itol.txt` through `04_shared_hgt_connections.itol.txt` onto the canvas (or passing `--itol-api-key "$ITOL_API_KEY"`) renders a publication-ready circular multi-ring Tree-of-Life HGT atlas in under ten seconds.

---

# Part V: Step-by-Step Worked Tutorials and Multi-Kingdom Case Studies

Parts I through IV established the evolutionary theory of horizontal gene transfer (HGT), the methodological pitfalls that confound comparative genomics, the internal mathematical architecture of `HGTstart v1.0.0`, and the complete command-line specification across its four execution modes (`singleseq`, `multiseqs`, `singlegenome`, and `multigenomes`). Part V translates those algorithmic principles into **six complete, reproducible, end-to-end empirical workflows** spanning every major cellular domain: single-gene and single-genome plant diagnostics (Tutorial 1), kingdom-wide pan-Archaeplastida (`123` genomes) separation of primary endosymbiotic gene transfer (`EGT`) from exogenous `HGT` coupled to bounded geological dating and `IQ-TREE` topology testing (Tutorial 2), metazoan and insect (`347` genomes plus *Agrilus planipennis* and *Bemisia tabaci*) cobiont decontamination and reverse-polarity resolution (Tutorial 3), gene-dense fungal (`26` and `104` proteomes) `M1` calibration alongside secondary-plastid stramenopile and brown algal (`PhaeoExplorer`, `124` genomes) screening (Tutorial 4), massive sharded prokaryotic (`495` Bacteria, `328` Cyanobacteria, and `44` Archaea) HPC execution with `GTDB R232` donor lineage harmonization (Tutorial 5), and a full downstream multi-omics domestication and experimental knockout prioritization suite in Python and R (Tutorial 6).

Every command line, directory tree, console log excerpt, `HGT_final_info.txt` row, `HGT_time_geological_bounds.txt` interval, `HGT_au_test_summary.tsv` likelihood statistic, and post-analysis script in Chapters 15–17 is anchored directly to verified `HGTstart v1.0.0` executions across `1,565` assemblies (`0 / 80,269` unmasked BUSCO `CORE` false positives). Figure M8 synthesizes the empirical milestones produced across these six worked tutorials.

![Figure M8. Six-panel empirical showcase across Tutorials 1–6 in HGTstart v1.0.0.](figures/Fig_M08_Worked_Tutorials_MultiKingdom_Showcase.png)

*Figure M8. Empirical outputs and biological discoveries reproduced across the six worked tutorials in Part V (`HGTstart v1.0.0`). **[A]** Tutorial 1 single-genome quickstart diagnostic on the bundled `Arabidopsis thaliana` dataset (`Ath_demo`, `taxid: 3702`), illustrating physical synteny verification (`-flank-n 1`, `-txr 3`, zero $\ge 10\text{-N}$ assembly gaps, `<50%` foreign-scaffold threshold), `0` false positives on conserved `Ath_CORE_01`, and high-margin 3-set metrics for `Ath_HGT_01` (`AI = 105.62`, `CHE = 100.0%`, `hU = 294.0`, `CHS = 100.0%`, `hBL = 73.2%`, `Role = asReceptor`, `DonorNode = Bacteria.Bacillota.Lactobacillales`). **[B]** Tutorial 2 pan-Archaeplastida (`123` clean genomes, `4,180,479` proteins, `0 / 43,420` BUSCO `CORE` false positives) decomposition of `9,881` exogenous acquisitions into `2,496` plastid-heritage `asReceptorEGT` (`25.3%`) and `7,385` non-plastid `asReceptorHGT` (`74.7%`) across `2,055` root orthologous groups, plotted alongside bounded geological transfer intervals (`[T_min, T_max]` in Ma) and `10,000`-replicate `IQ-TREE` RELL AU vertical-$H_0$ rejection $p$-values for nine landmark metabolic and signaling acquisitions (`AIH`, `βCA1–6`, `αCA1–8`, `γCA1–3`, `GSL05/APT2`, `HK1–3`, `GSL11/GS1`, `GH9B11/AXE1`, and `CHR9/GLOX`). **[C]** Tutorial 3 metazoan (`347` genomes, `5,489` HGTs, `0 / 12,778` `CORE` FP; *Agrilus planipennis* whole-proteome `M3` `F1 = 93.8%`) cobiont rejection (`848 / 848` *Wolbachia*/gut cobiont loci and `105 / 105` gap/end chimeras eliminated) and outgroup-assisted (`--direction-outgroup-assist`, `OA`) polarity safety across `24` reverse Plant $\to$ Insect/Fungus transfer trees (`BtPMaT1`, `BtFAD2-9`, `VdAve1`, `TLP`, `GH17`, `PME`; `0 / 24` false inward inversions vs. `1 / 24` under local DTL reconciliation). **[D]** Tutorial 4A fungal `26`-proteome `M1–M4 × flank-n` calibration (`0 / 18,796` `CORE` FP across all `18` regimes; `1,850` HGTs in the `104`-genome census), demonstrating `+42.3%` higher recall under `M1` (`-minHBL 1`, `n = 989`, `F1 = 92.3%`) relative to `M4` (`n = 695`, `F1 = 74.0%`) and quantifying retention decay as `-flank-n` increases from `1` (`100.0%`) to `2` (`59.9%`) and `3` (`37.7%`). **[E]** Tutorial 4B secondary-endosymbiotic `PhaeoExplorer / SAR` (`124` genomes, `1,068` verified HGTs across `91` carrier assemblies) donor-clade breakdown with red/green plastid heritage separated, paired with Tutorial 5 prokaryotic HPC campaigns (`495` Bacteria completing `10,000 / 10,000` Step-1 shards, `328` Cyanobacteria yielding `86` `M3` HGTs, and `44` `GTDB R232`-calibrated Archaea yielding `1,336` HGTs with `90.1%` geological bound coverage). **[F]** Tutorial 6 downstream multi-omics domestication across `73` transcriptome species (`4,872` RNA-seq runs): continuous `[0, 4]` pairwise `KaKs_Calculator` (`YN`) synonymous divergence $K_s$ versus $\log_2(\text{Mean TPM} + 1)$ (`n = 30,228` pairs, `4,330` in $K_s \in (0, 1)$, pooled `slope = -0.72`, $R^2 = 0.260$, $P < 10^{-99}$; `8 / 8` donor clades negative) overlaid with the AIC/BIC-optimal nonlinear midpoint-age expression curve across `n = 6,535` expressed HGT loci ($\Delta\text{AIC} = -46.6$, $P = 2.12 \times 10^{-19}$).*

---

## Chapter 15: Single-Sequence, Single-Genome, and Pan-Plant (`Archaeplastida 123`) EGT-Aware Chronological Workflows

Archaeplastida—comprising Glaucophyta, Rhodophyta, Chlorophyta, and Streptophyta—presents two distinct methodological challenges for horizontal gene transfer discovery that make it an ideal opening tutorial domain. First, the nuclear genomes of photosynthetic eukaryotes carry a massive, ~1.5-billion-year-old legacy of **primary endosymbiotic gene transfer (`EGT`)** from the ancestral cyanobacterial plastid progenitor, interleaved with sporadic, non-plastid **exogenous horizontal gene transfers (`HGT`)** acquired from free-living bacteria, fungi, stramenopiles/alveolates (`SAR` / `Chromalveolate`), viruses, and archaea during aquatic-to-terrestrial transition, vascularization, and angiosperm diversification. Second, land plant genomes undergo pervasive whole-genome duplications (`WGDs`; $\zeta, \varepsilon, \gamma$, and lineage-specific $\alpha/\beta$ polyploidies) and transposable-element bursts that inflate raw gene-level foreign copy counts by more than threefold if orthologous units are not deduplicated prior to evolutionary event counting.

In this chapter, you will progress from a 15-minute local workstation validation (`Tutorial 1`)—executing both `singleseq` on targeted *Arabidopsis thaliana* histidine kinase and $\beta$-carbonic anhydrase candidates and `singlegenome` with GFF3 syntenic flanking guards—to a full kingdom-scale `123`-genome `multigenomes` campaign (`Tutorial 2`) incorporating `REvolutionH-tl` orthology deduplication, EGT-versus-HGT phylogenetic partitioning, bounded geological dating (`timeHGT --infer-geological-bounds`), and post-hoc `10,000`-replicate `IQ-TREE` Approximately Unbiased (`AU`) topology hypothesis testing.

---

### 15.1 Tutorial 1 — 15-Minute Bundled `demo/` Quickstart & Single-Genome Discovery (`singleseq` & `singlegenome`)

Before launching multi-core genome scans on a production `thin`, `middle`, or `fat` database, every user should execute the self-contained reviewer quickstart shipped inside `demo/` and then practice both `-mode singleseq` and `-mode singlegenome` on *Arabidopsis thaliana* (`NCBI taxid: 3702`). This two-part tutorial requires `< 2 GB` RAM on 2–8 CPU cores and verifies that all compiled C engines (`blocks/native/nestedin13c`), sequence aligners, ML tree builders, and GFF3 synteny filters operate deterministically on your host machine.

#### 15.1.1 Workspace Preparation and Pre-Flight Runtime Verification

Create a clean working folder outside the repository tree, inspect the bundled `demo/` assets, and run the built-in `--version` and `--check-runtime` diagnostics through the top-level `hgtstart` dispatcher:

```bash
# 1. Define environment variables pointing to your HGTstart v1.0.0 installation
export HGTSTART_HOME="/opt/HGTstart"
export TUT1_WORK="${HOME}/hgtstart_tutorials/tut01_arabidopsis"
mkdir -p "${TUT1_WORK}" && cd "${TUT1_WORK}"

# 2. Verify dispatcher version and runtime dependency manifest
"${HGTSTART_HOME}/hgtstart" --version
"${HGTSTART_HOME}/hgtstart" --check-runtime
```

> [!IMPORTANT]
> Always invoke `${HGTSTART_HOME}/hgtstart` directly—never invoke `python3 callers/singlegenome` or individual scripts under `blocks/` for standard pipeline runs. The top-level `hgtstart` executable automatically sanitizes host `PYTHONHOME`, `PYTHONPATH`, and `LD_LIBRARY_PATH` variables, binds the isolated `vendor/` or `hgtstart` Conda runtime, and runs `patch_taxdump.ensure_taxdump_patched(db)` so Archaeplastida and Chromalveolate supergroup nodes resolve identically across modes.

A healthy installation prints the exact version banner and JSON readiness receipt:

```text
HGTstart v1.0.0
{
  "status": "ready",
  "version": "v1.0.0",
  "platform": "linux-x86_64",
  "python": "3.11.9",
  "native_engine": {
    "nestedin13c": "OK (blocks/native/nestedin13c)"
  },
  "core_tools": {
    "mmseqs": "OK",
    "diamond": "OK",
    "hmmscan": "OK",
    "famsa": "OK",
    "mafft": "OK",
    "trimal": "OK",
    "FastTree": "OK",
    "iqtree": "OK",
    "omamer": "OK",
    "revolutionhtl": "OK",
    "treePL": "OK",
    "codonw": "OK"
  }
}
```

Next, inspect the bundled `demo/` directory layout before executing `demo/run_demo.sh`:

```text
demo/
├── run_demo.sh               # Automated 60-second end-to-end validation harness
├── build_demo_assets.py      # Deterministic generator for miniature database & controls
├── mini_thin_db/             # Authentic <2 MB thin-tier reference database
│   ├── subdb/                # Phylum-bucketed protein archives (Bacillota, Pseudomonadota, Viridiplantae...)
│   ├── exclude/subdb/        # Phylum-bucketed excluded sequence reservoirs
│   ├── idx/                  # Pfam/HOG pre-indexed lookup tables (pfidx.gz, hogidx.gz)
│   └── routinedatabase/      # Patched taxdump/, oma/omamerdb.h5, pfam/Pfam.hmm, swissprot/, TimeLine.txt
└── data/
    ├── Ath_demo.faa          # 4 proteins: Ath_flank_up1, Ath_HGT_01, Ath_flank_dn1, Ath_CORE_01
    ├── Ath_demo.fna          # Contiguous Chr1 genomic segment (zero >=10-N scaffold gaps)
    └── Ath_demo.gff3         # Physical gene/mRNA/CDS coordinates linking all 4 loci on Chr1
```

Execute the bundled smoke test into `${TUT1_WORK}/demo_quickstart_out`:

```bash
HGTSTART_DEMO_OUT="${TUT1_WORK}/demo_quickstart_out" \
HGTSTART_THREADS=4 \
  bash "${HGTSTART_HOME}/demo/run_demo.sh"
```

Expected console trace (`~35 seconds` on 4 threads):

```text
============================================================
HGTstart Reproducible Reviewer Demo (singlegenome + mini_thin_db)
============================================================
[1/3] Checking runtime & native nestedin13c...
HGTstart v1.0.0
[2/3] Running end-to-end singlegenome pipeline (Step 0 -> Step 1 -> Step 2)...
[taxdump] verified Archaeplastida/Chromalveolate patch in mini_thin_db/routinedatabase/taxdump
[step0] split 4 sequence(s) -> demo_quickstart_out/Query_sequences_id.txt
[step0] protein_quality: retained 4 / 4 sequences (>=40 aa); 0 short/corrupt dropped
[step0] annotate: OMAmer HOG assignment complete (4 queries mapped)
[step0] coregene: identified 1 BUSCO single-copy vertical control -> COREids.txt (Ath_CORE_01)
[step1] family_flow: processing 4 family units (-sst mmseqs -align auto -tbt FastTree -th 4)
[step1] completed 4 / 4 homology pools & ML gene trees (0 failed)
[step2] inferHGT: running native nestedin13c (--root-method mad --root-window 0.05 -cut 70)
[step2] context_filter: -flank-n 1 -txr 3 verified physical synteny on Chr1 (1 retained, 0 scaffold chimeras)
[step2] clean_deliverables: collated 9 deliverables -> demo_quickstart_out/results
[3/3] Verifying canonical HGT positive & negative control assertions...
[PASS] Verified HGT call: Ath_HGT_01 | Role=asReceptor | Donor=Bacteria.Bacillota.Lactobacillales | AI(CHE)=105.62(100.0) | hU(CHS)=294.0(100.0) | hBL(CHBL)=73.2(100.0) | Negative controls FP=0
[OK] Demo outputs written to: /home/researcher/hgtstart_tutorials/tut01_arabidopsis/demo_quickstart_out/results
```

Look closely at the assertion line (`Figure M8, Panel A`). `Ath_HGT_01` exhibits **both** a finite vertical Viridiplantae `ingroup` (*Physcomitrium patens*, *Marchantia polymorpha*, *Chlamydomonas reinhardtii*) **and** a deeply nested `Bacteria.Bacillota.Lactobacillales` donor clade. Consequently, `AI = 105.62` (not an infinite or division-by-zero artifact), `CHE = 100.0%` (every bacterial outgroup leaf strictly beats the best non-recipient plant E-value), `hU = 294.0` bits (`CHS = 100.0%`), and `hBL = 73.2%` (`CHBL = 100.0%`), while `Ath_flank_up1`, `Ath_flank_dn1`, and the conserved eukaryotic control `Ath_CORE_01` produce `0` false positives.

---

#### 15.1.2 Targeted Single-Protein Validation (`-mode singleseq`) on Candidate Histidine Kinase and $\beta$-Carbonic Anhydrase Loci

In daily biological research, a project often begins with one candidate protein identified from an RNA-seq screen, GWAS peak, or metabolic pathway reconstruction—for example, asking whether the *Arabidopsis thaliana* cytosolic $\beta$-carbonic anhydrase **`βCA2` (`AT5G14740` / `NP_001031883.1`)** or the hybrid sensory histidine kinase **`AHK5` (`HK3`, `AT5G10720` / `NP_196633.2`)** originated via horizontal transfer from bacteria. Running `singlegenome` across `27,655` proteins to answer a single-locus question wastes compute cycles; `-mode singleseq` tests one target gene in `< 90 seconds` while **still** verifying its physical upstream and downstream chromosomal neighbors when `-gnm` and `-gff3` are supplied!

Download or symlink the standard *Arabidopsis thaliana* RefSeq/TAIR10 assembly (`GCF_000001735.4`) and production `hgtstart_db_thin` database, then run `-mode singleseq` on `NP_001031883.1` (`βCA2`) and `NP_196633.2` (`AHK5 / HK3`) with `-flank-n 2` and the calibrated plant `M3` stringency gate (`-cut 50 -minAI 10 -minHU 25`):

```bash
export DB_THIN="/data/databases/hgtstart_db_thin"
mkdir -p "${TUT1_WORK}/inputs"

# Assume standard RefSeq Arabidopsis thaliana TAIR10/Araport11 files in inputs/:
#   inputs/Athaliana_protein.faa   (27,655 representative proteins)
#   inputs/Athaliana_genomic.fna   (Chr1-Chr5 + Mt + Pt, 119.7 Mb)
#   inputs/Athaliana_genomic.gff3  (Normalized protein-coding GFF3)

# Run 1A: Single-sequence HGT test on cytosolic beta-carbonic anhydrase 2 (AT5G14740 / NP_001031883.1)
"${HGTSTART_HOME}/hgtstart" -mode singleseq \
  -db "${DB_THIN}" \
  -fl "${TUT1_WORK}/inputs/Athaliana_protein.faa" \
  -id 3702 \
  -target NP_001031883.1 \
  -gnm "${TUT1_WORK}/inputs/Athaliana_genomic.fna" \
  -gff3 "${TUT1_WORK}/inputs/Athaliana_genomic.gff3" \
  -sst mmseqs \
  -tbt iqtree \
  -cut 50 \
  -mrn 1 \
  -flank-n 2 \
  -txr 3 \
  -preset M3 \
  --direction-outgroup-assist \
  --au-test \
  -th 4 \
  -workdir "${TUT1_WORK}/singleseq_BCA2_out"

# Run 1B: Single-sequence HGT test on histidine kinase AHK5 / HK3 (AT5G10720 / NP_196633.2)
"${HGTSTART_HOME}/hgtstart" -mode singleseq \
  -db "${DB_THIN}" \
  -fl "${TUT1_WORK}/inputs/Athaliana_protein.faa" \
  -id 3702 \
  -target NP_196633.2 \
  -gnm "${TUT1_WORK}/inputs/Athaliana_genomic.fna" \
  -gff3 "${TUT1_WORK}/inputs/Athaliana_genomic.gff3" \
  -sst mmseqs \
  -tbt iqtree \
  -cut 50 \
  -mrn 1 \
  -flank-n 2 \
  -txr 3 \
  -preset M3 \
  --direction-outgroup-assist \
  --au-test \
  -th 4 \
  -workdir "${TUT1_WORK}/singleseq_AHK5_out"
```

##### Reading Every Line of the `singleseq` Console Output and `Query_sequences_id.txt`

Examine the terminal log emitted by `singleseq_AHK5_out`:

```text
[taxdump] Archaeplastida (243) & Chromalveolate (233) nodes verified in /data/databases/hgtstart_db_thin/routinedatabase/taxdump
[step0] split 5 sequence(s) -> /home/researcher/hgtstart_tutorials/tut01_arabidopsis/singleseq_AHK5_out/Query_sequences_id.txt
[step0] record_step0_flank_n: targeted=True, flank_n=2 (1 TARGET + 4 physical FLANKING neighbors extracted from Chr5)
[step0] annotate: OMAmer assigned HOG:E0784112 to n__21408@@3702 (NP_196633.2)
[step1] buildtree [TARGET]: n__21408@@3702 -> Pfam PF02518 (HATPase_c), PF00512 (HisKA), PF00072 (Response_reg)
[step1] scandb: taxonomy-balanced sampling selected 149 homologs (-tt auto -py 100 -cs 50 -sf 10) across 16 bacterial & 5 eukaryotic clades
[step1] align+tree: MAFFT L-INS-i + trimAl (333 sites) -> IQ-TREE ML phylogeny complete
[step1] flank_screen [FLANKING]: 4/4 Chr5 neighbors classified via Swiss-Prot round-1 (4/4 Eukaryota host support at -txr 3)
[step2] nestedin13c: n__21408@@3702 | Role=asReceptor | DonorNode=Bacteria.Pseudomonadati | AI=11.66 | hU=28.0 | hBL=0.31
[step2] context_filter: PASS (upstream=[2,2], focal=[4], downstream=[2,2]; 0 >=10-N gaps on NC_003076.8)
[au-test] 1 row(s): {'OK': 1} -> /home/researcher/hgtstart_tutorials/tut01_arabidopsis/singleseq_AHK5_out/HGT_au_test_summary.tsv
[step2] clean_deliverables: results finalized in singleseq_AHK5_out/
```

Why did `[step0] split 5 sequence(s)` appear when you passed only `-target NP_196633.2`? Inspect `singleseq_AHK5_out/Query_sequences_id.txt`:

```text
n__21408@@3702	Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_196633.2@@3702	NP_196633.2	/home/.../Athaliana_protein.faa	NP_196633.2	SINGLESEQ	NA	NA	NA	TARGET
n__21406@@3702	Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_196631.1@@3702	NP_196631.1	/home/.../Athaliana_protein.faa	NP_196631.1	SINGLESEQ	NA	NA	NA	FLANKING
n__21407@@3702	Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_196632.1@@3702	NP_196632.1	/home/.../Athaliana_protein.faa	NP_196632.1	SINGLESEQ	NA	NA	NA	FLANKING
n__21409@@3702	Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_196634.1@@3702	NP_196634.1	/home/.../Athaliana_protein.faa	NP_196634.1	SINGLESEQ	NA	NA	NA	FLANKING
n__21410@@3702	Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_196635.1@@3702	NP_196635.1	/home/.../Athaliana_protein.faa	NP_196635.1	SINGLESEQ	NA	NA	NA	FLANKING
```

Because `-flank-n 2` was requested alongside `-gff3`, `callers/singleseq` (`collect_flanking_gene_ids`) walked outward from `AT5G10720` (`NP_196633.2`) along chromosome `NC_003076.8` (`Chr5`), skipping alternative splice isoforms of the same gene and non-coding RNAs, and extracted the `2` closest physical upstream protein-coding loci (`AT5G10700` / `NP_196631.1`, `AT5G10710` / `NP_196632.1`) and `2` closest physical downstream loci (`AT5G10730` / `NP_196634.1`, `AT5G10740` / `NP_196635.1`). Marking column 10 as `FLANKING` instructs Step 1 to run rapid Swiss-Prot/MMseqs2 taxonomic classification on those four neighbors **without** wasting CPU time building full ML gene trees for them!

> [!TIP]
> In `-mode singleseq`, `-mrn 1` (`minimalReceptorNumber = 1`) is essential whenever your query proteome comes from a single species whose close vertical relatives in `hgtstart_db_thin` may have been redundancy-collapsed to a single representative leaf. If you leave `-mrn 2` (the conservative multi-species default) and your query has no second plant homolog inside the same tight receptor split, a genuine lineage-specific transfer will be filtered out at Step 2.

---

#### 15.1.3 Whole-Genome *Arabidopsis thaliana* Discovery (`-mode singlegenome`) with `-flank-n 2` and `M3` Calibration

Now scale up to the complete *Arabidopsis thaliana* nuclear proteome (`27,655` representative proteins) in `-mode singlegenome` using `16` CPU cores (`-th 2 -pj 8`, running `8` parallel HOG tree workers at `2` threads each) under the plant-calibrated **`M3`** preset (`-preset M3 -cut 50 -flank-n 2 -mrn 1 --direction-outgroup-assist -timeHGT --au-test`):

```bash
"${HGTSTART_HOME}/hgtstart" -mode singlegenome \
  -db "${DB_THIN}" \
  -fl "${TUT1_WORK}/inputs/Athaliana_protein.faa" \
  -id 3702 \
  -gnm "${TUT1_WORK}/inputs/Athaliana_genomic.fna" \
  -gff3 "${TUT1_WORK}/inputs/Athaliana_genomic.gff3" \
  -clust hog+revolutionhtl \
  -sst mmseqs \
  -align auto \
  -tbt FastTree \
  -prefilter on -pfhu 60 -pfai 10 -pfchs 80 \
  -cut 50 \
  -mrn 1 \
  -flank-n 2 \
  -txr 3 \
  -preset M3 \
  --direction-outgroup-assist \
  -timeHGT \
  --au-test --au-replicates 10000 --au-threads 16 \
  -th 2 -pj 8 \
  -workdir "${TUT1_WORK}/Ath_singlegenome_M3"
```

##### Auditing `COREids.txt` Specificity and Interpreting the Rooted Newick Tree

Once `Ath_singlegenome_M3` completes, execute three mandatory quality-control checks before interpreting individual biological candidates:

```bash
cd "${TUT1_WORK}/Ath_singlegenome_M3"

# Check 1: Count retained HGTs vs. Step-0 BUSCO single-copy CORE controls
wc -l HGTids.txt COREids.txt

# Check 2: Verify strict 0-false-positive disjointness between HGT calls and BUSCO CORE genes
comm -12 <(sort -u HGTids.txt) <(sort -u COREids.txt) | wc -l

# Check 3: Inspect flanking synteny audit codes and direction evidence for beta-CA2 (NP_001031883.1)
grep "NP_001031883.1" HGT_final_info.txt | cut -f1-4,8,11-13,22,25,33-36
```

Expected audit summary:

```text
  142 HGTids.txt
 1384 COREids.txt
0
Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_001031883.1@@3702	NP_001031883.1	asReceptor	Bacteria.Bacteria	NA	63.43(100)	193(100)	100(100)	PF00484 Pro_CA	consistent_rooted_nesting	OK	3487.69	1.17e-05	yes
```

Zero overlap (`0 / 1,384` `CORE` false positives) confirms that lowering `-cut` to `50` and `-mrn` to `1` under `M3` (`-minAI 10 -minHU 25 -flank-n 2`) did not leak a single conserved vertical eukaryotic gene into `HGTids.txt`. Now inspect how `HGTstart` stores and roots the phylogenetic evidence for `NP_001031883.1` (`βCA2`) across `treedir.tar.gz` and `reportdir/direction_evidence/`:

1. **Unrooted ML Phylogeny (`treedir.tar.gz::treedir/NP_001031883.1.treefile`)**: Step 1 outputs the raw maximum-likelihood Newick tree with branch lengths in substitutions per amino-acid site and SH-like/UFBoot internal node supports (`0.0–1.0` or `0–100`). Remember that `nestedin13c` discovers candidate nested splits on **unrooted** edge partitions first so arbitrary display rooting in FigTree or iTOL never creates or destroys a candidate.
2. **MAD/OA Rooted Phylogeny and Root-Scenario Audit (`reportdir/direction_evidence/NP_001031883.1.json`)**: Extract and inspect the JSON audit record:

```json
{
  "GeneName": "Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_001031883.1@@3702",
  "Shortname": "NP_001031883.1",
  "Role": "asReceptor",
  "DirectionScore": 1.0,
  "RootMethod": "mad",
  "OutgroupAssist": true,
  "RootWindow": 0.05,
  "BestRootMAD": 0.2184,
  "RootScenarios": 3,
  "InformativeRoots": 3,
  "ReceptorVotes": 3,
  "DonorVotes": 0,
  "CandidateDirectionConflict": false,
  "DirectionReason": "consistent_rooted_nesting",
  "DonorNode": "Bacteria.Bacteria",
  "ReceptorNode": "Eukaryota.Viridiplantae.Streptophyta.rosids",
  "RootedTree": "((Bacteria--Cyanobacteriota--Synechocystis_sp.WP_010873512.1@@1148:0.312,...):0.184,((Bacteria--Pseudomonadota-- Bradyrhizobium.WP_011084119.1@@375:0.241,(Viridiplantae--Streptophyta--Arabidopsis_thaliana.NP_001031883.1@@3702:0.089,Viridiplantae--Streptophyta--Brassica_napus.XP_013672104.1@@3708:0.094)0.98:0.295)0.91:0.163,Bacteria--Bacillota--Bacillus.WP_003152881.1@@1386:0.277)0.87:0.142);"
}
```

Every diagnostic field in this JSON has a precise operational meaning:
- **`RootScenarios: 3` and `ReceptorVotes: 3`**: Within the `5%` Minimal Ancestor Deviation sensitivity band (`AD <= 0.2184 × 1.05`), three distinct edges qualified as plausible roots, and **all three** (`3 / 3`, `DirectionScore = 1.0`) placed the Viridiplantae clade nested inside $\ge 2$ distinct bacterial outgroup components with support $\ge 50\%$ (`0.91` and `0.87`).
- **`AU_Delta_lnL = 3487.69` and `AU_p_Value = 1.17e-05`**: Forcing the `7` Archaeplastida sequences in the `151`-tip alignment (`171` trimmed sites) into vertical monophyly with the `57` other eukaryotic sequences outside the `82` bacterial homologs worsened the log-likelihood by `3,487.69` units (`lnL_ML = -36,994.66` vs. `lnL_H0 = -40,482.35`), decisively rejecting vertical eukaryotic inheritance (`AU_Reject_Vertical_H0 = yes`).

---

### 15.2 Tutorial 2 — Kingdom-Wide Pan-Archaeplastida (`123` Genomes) Campaign: Disentangling Primary `EGT` from Exogenous `HGT` & Bounded Geological Dating (`multigenomes` + `timeHGT` + `auTest`)

Single-genome discovery cannot pinpoint **when** an ancient foreign gene entered the plant kingdom or distinguish whether four paralogous copies in *Arabidopsis* represent four independent horizontal transfers versus a single Neoproterozoic acquisition amplified by the $\zeta, \varepsilon, \gamma$, and Brassicaceae $\alpha/\beta$ whole-genome duplications. To answer those evolutionary questions rigorously, Tutorial 2 walks through the full **123-genome Pan-Archaeplastida comparative campaign** (`1` Glaucophyta, `11` Rhodophyta, `25` Chlorophyta, and `86` Streptophyta assemblies; `4,180,479` total nuclear proteins).

#### 15.2.1 Assembly Decontamination Pre-Screen and Multi-Genome Input Lists

Before launching `hgtstart -mode multigenomes` across `123` plant genomes, assembly quality curation is paramount. Non-model algal and tree genomes deposited in public archives occasionally contain co-sequenced marine bacterial biofilms or endophytic fungal contigs. For instance, in our empirical plant audit:
1. A contaminated marine siphonous green algal macro-assembly carrying pervasive bacterial cobiont contigs was excluded entirely prior to the clean `123`-species lock, along with one mis-assigned taxonomic record.
2. In cork oak (*Quercus suber*, `taxid: 58331`), the public nuclear assembly contained **`451` unplaced `NW_*` scaffolds** originating from an endophytic ascomycete fungus. Running `hgtstart --prefilter-flanks` (together with Step-2 whole-scaffold `scaffold_foreign_best_hits >= 50%` and `-flank-n 2`) flagged and rejected **`451 / 451` (`100.0%`)** fungal contaminant scaffolds automatically (`Figure M8, Panel C / Panel G of Benchmark Atlas`).

For large cohorts ($N > 20$ assemblies), pass four line-aligned manifest files (`peplist.txt`, `taxlist.txt`, `fnalist.txt`, `gfflist.txt`) rather than an unwieldy 123-item comma-separated string. Verify strict line-count parity and file existence first:

```bash
export ARCH_WORK="/scratch/projects/archaeplastida123_M3"
mkdir -p "${ARCH_WORK}/manifests" && cd "${ARCH_WORK}"

# Inspect first 5 rows of the 4 positionally paired 123-line manifest files
paste manifests/taxlist.txt manifests/peplist.txt manifests/fnalist.txt manifests/gfflist.txt | head -n 5
```

```text
2762	/data/plants/A001_Cyanophora_paradoxa.faa	/data/plants/A001_Cyanophora_paradoxa.fna	/data/plants/A001_Cyanophora_paradoxa.gff3
130081	/data/plants/A005_Galdieria_sulphuraria.faa	/data/plants/A005_Galdieria_sulphuraria.fna	/data/plants/A005_Galdieria_sulphuraria.gff3
3055	/data/plants/A017_Chlamydomonas_reinhardtii.faa	/data/plants/A017_Chlamydomonas_reinhardtii.fna	/data/plants/A017_Chlamydomonas_reinhardtii.gff3
3218	/data/plants/A015_Physcomitrium_patens.faa	/data/plants/A015_Physcomitrium_patens.fna	/data/plants/A015_Physcomitrium_patens.gff3
3702	/data/plants/A044_Arabidopsis_thaliana.faa	/data/plants/A044_Arabidopsis_thaliana.fna	/data/plants/A044_Arabidopsis_thaliana.gff3
```

Run a mandatory 4-file parity assertion before submitting cluster jobs:

```bash
python3 - <<'PY'
from pathlib import Path
lists = [Path(f"manifests/{n}.txt").read_text().splitlines() for n in ("peplist", "taxlist", "fnalist", "gfflist")]
lengths = [len(x) for x in lists]
assert lengths == [123, 123, 123, 123], f"Manifest length mismatch: {lengths}"
for idx, (pep, tax, fna, gff) in enumerate(zip(*lists), 1):
    assert tax.isdigit() and int(tax) >= 1, f"Row {idx}: invalid taxid {tax}"
    for p in (pep, fna, gff):
        assert Path(p).is_file(), f"Row {idx}: missing file {p}"
print("[PASS] All 123 Archaeplastida assemblies verified (4 x 123 files present, 0 missing).")
PY
```

---

#### 15.2.2 Distributed 3-Stage Execution (`--step0-part`, `--case 1000`, `--step2-part`)

Across `123` plant genomes (`4,180,479` proteins), `HGTstart` partitions Step 0 per assembly (`1..123` parallel OMAmer + BUSCO workers), shards Step 1 across `1,000` family-aligned cases (`--case 1000` with `--node-scratch`), and distributes Step 2 flanking verification, `treePL` dating, and `IQ-TREE` AU testing across species workers:

```bash
# Stage 0A: Generate distributed Step-0 assembly plan & shared ID index
"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" \
  -fl "${ARCH_WORK}/manifests/peplist.txt" \
  -id "${ARCH_WORK}/manifests/taxlist.txt" \
  -gnm "${ARCH_WORK}/manifests/fnalist.txt" \
  -gff3 "${ARCH_WORK}/manifests/gfflist.txt" \
  -clust hog+revolutionhtl \
  -sst mmseqs -align auto -tbt FastTree \
  -cut 50 -mrn 1 -flank-n 2 -txr 3 \
  -preset M3 \
  --direction-outgroup-assist \
  -timeHGT --au-test \
  --case 1000 \
  -step 0 --step0-part plan \
  -workdir "${ARCH_WORK}/work"

# Stage 0B: Prepare global Query_sequences_id.txt, run 123 assembly workers in parallel, and merge into 1,000 cases
"${HGTSTART_HOME}/hgtstart" -mode multigenomes ... -step 0 --step0-part inputs -workdir "${ARCH_WORK}/work"
# (Submit SLURM array 1-123 executing `--step0-part ${SLURM_ARRAY_TASK_ID}`, then merge:)
"${HGTSTART_HOME}/hgtstart" -mode multigenomes ... -step 0 --step0-part merge  -workdir "${ARCH_WORK}/work"

# Stage 1: Execute 1,000 family-aligned Step-1 shards on node-local NVMe scratch (-th 2 -pj 8 = 16 cores/shard)
# Each line K in work/case_commands/step1.commands.sh runs:
"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" \
  -fl "${ARCH_WORK}/manifests/peplist.txt" \
  -id "${ARCH_WORK}/manifests/taxlist.txt" \
  -gnm "${ARCH_WORK}/manifests/fnalist.txt" \
  -gff3 "${ARCH_WORK}/manifests/gfflist.txt" \
  -step 1 --case 1000 --case-id "${SLURM_ARRAY_TASK_ID}" \
  --node-scratch -th 2 -pj 8 -resume \
  -workdir "${ARCH_WORK}/work"

# Verify 1,000 / 1,000 shard receipts before launching Step 2
"${HGTSTART_HOME}/hgtstart" --check-step 1 --workdir "${ARCH_WORK}/work"

# Stage 2: Distributed native C inference, 2-flank synteny filtering, WGD event deduplication, AU-test & collation
"${HGTSTART_HOME}/hgtstart" -mode multigenomes ... -step 2 --step2-part prepare   -workdir "${ARCH_WORK}/work"
# (Run SLURM arrays for `--step2-part 1..1000` and `--step2-part flank:1..123`, then finalize & merge:)
"${HGTSTART_HOME}/hgtstart" -mode multigenomes ... -step 2 --step2-part annotate  -workdir "${ARCH_WORK}/work"
# (Run SLURM array `--step2-part species:1..123` for per-species compare/codonUsage/intron/HTML reports)
"${HGTSTART_HOME}/hgtstart" -mode multigenomes ... -step 2 --step2-part merge     -workdir "${ARCH_WORK}/work"
```

##### Understanding the Two Complementary Pan-Archaeplastida Accounting Views

When the `123`-genome `multigenomes` run finishes, two exact, mathematically linked numbers appear across our cross-domain and plant-evolutionary analyses—understanding their relationship avoids any ambiguity during manuscript preparation:

| Accounting Ledger | Scope & Filtering Definition | Retained Gene Count | Deduplicated Events / Families | BUSCO `CORE` Specificity |
|---|---|---:|---:|---|
| **1. Dual-Scope Native `M3` Global Table** (`global/HGT_final_info.txt`) | Automated Dual-Scope `M3` output across all `123` genomes (`Scope 1: -opt self` $\cup$ `Scope 2: -opt Archaeplastida/Viridiplantae`; `asReceptor = 3,067`, `asDonor = 1,460`, `unresolved = 6,874` [`6,814` exogenous + `60` intra-Archaeplastida]) | **`11,401`** rows | **`9,149`** `(Taxid, DonorNode, HOG)` events (`HGT_events.txt`) | **`0 / 43,420`** false positives (`100.000%`) |
| **2. Exogenous Plant-Acquisition Inventory** (`asReceptorEGT` + `asReceptorHGT`) | All plant-recipient exogenous acquisitions directly inside `global/HGT_final_info.txt` (strictly **excluding** `1,460` outward `asDonor` plant-to-other rows and `60` intra-Archaeplastida rows: `11,401 - 1,460 - 60 = 9,881`) | **`9,881`** acquired proteins (`2,496` `asReceptorEGT` + `7,385` `asReceptorHGT`) | **`2,055`** root orthologous gene families (`5,358` clade-level acquisition events; `73.01%` post-WGD copy reduction) | **`0 / 43,420`** false positives (`100.000%`) |

> [!NOTE]
> **How `asReceptorEGT` (`2,496` genes) is Disentangled from Exogenous `asReceptorHGT` (`7,385` genes):** Primary plastid endosymbiosis occurred once (`~1.5 Ga`) in the common ancestor of Archaeplastida (`Glaucophyta + Rhodophyta + Viridiplantae`). Simply discarding every bacterial hit would erase thousands of post-endosymbiotic non-cyanobacterial transfers, whereas labelling every cyanobacterial hit as `HGT` would conflate plastid gene migration with horizontal transfer! In Tutorial 2, an acquired plant gene is classified as **`asReceptorEGT`** (`2,496` proteins, `25.3%`) if (i) its resolved donor lineage or `MSMH_OUT` sister clade belongs to **Cyanobacteriota** (`Cyanobacteria`) or canonical plastid-progenitor bacterial lineages (`Chlamydiota`/plastid-targeted ancestral metabolic modules) **and** its phylogenetic acquisition node maps to the Archaeplastida/Viridiplantae/Rhodophyta primary stem (`>= 1,160 Ma`), or (ii) its protein carries validated plastid-import heritage shared across primary photosynthetic subkingdoms. Conversely, **`asReceptorHGT`** (`7,385` proteins, `74.7%`) comprises acquisitions from non-plastid Bacteria (`Pseudomonadota`, `Bacillota`, `Actinomycetota`, `Bacteroidota`, `Chloroflexota`), `SAR / Chromalveolate`, `Fungi`, `Metazoa`, `Archaea`, and `Viruses`, as well as lineage-restricted post-Silurian cyanobacterial transfers into specific land-plant clades (`< 500 Ma`).

Here is a self-contained Python script (`partition_egt_vs_hgt.py`) that reproduces this exact EGT-versus-HGT classification directly from `global/HGT_final_info.txt` and `HGT_time_geological_bounds.txt`:

```python
#!/usr/bin/env python3
"""Classify clean Pan-Archaeplastida (123 genomes) acquisitions into
asDonor (excluded outward transfers), asReceptorEGT (primary plastid heritage),
and asReceptorHGT (exogenous horizontal acquisitions)."""
import csv
from collections import Counter
from pathlib import Path

GLOBAL_DIR = Path("work/global")
FINAL_TSV = GLOBAL_DIR / "HGT_final_info.txt"

ANCIENT_PRIMARY_NODES = {
    "Eukaryota.Archaeplastida",
    "Eukaryota.Viridiplantae",
    "Eukaryota.Rhodophyta",
    "Eukaryota.Glaucophyta",
}
PLASTID_PROGENITOR_TOKENS = ("Cyanobacteriota", "Cyanobacteria", "Chlamydiota", "Synechococcales", "Nostocales")


def classify_plant_row(row: dict) -> str:
    role = row.get("Role", "")
    if role == "asDonor":
        return "OUTWARD_asDonor"

    donor = " ".join([
        row.get("DonorNode", ""),
        row.get("DonorNodeGTDB", ""),
        row.get("MSMH_OUT", ""),
        row.get("DonorRepresentative", ""),
    ])
    receptor = row.get("ReceptorNode", "")
    inferred_window = row.get("InferredTimeHGT", "NA")
    older_ma = 0.0
    if inferred_window and inferred_window != "NA" and "-" in inferred_window:
        try:
            older_ma = float(inferred_window.split("-")[-1])
        except ValueError:
            older_ma = 0.0

    is_cyanobacterial = any(tok in donor for tok in PLASTID_PROGENITOR_TOKENS)
    is_primary_stem = (receptor in ANCIENT_PRIMARY_NODES) or (older_ma >= 1150.0)

    if is_cyanobacterial and is_primary_stem:
        return "asReceptorEGT"
    return "asReceptorHGT"


with FINAL_TSV.open() as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))

counts = Counter(classify_plant_row(r) for r in rows)
print("Pan-Archaeplastida 123 Classification Summary:")
for k, v in counts.most_common():
    print(f"  {k:20s}: {v:,}")
```

---

#### 15.2.3 Bounded Geological Dating (`blocks/timeHGT --infer-geological-bounds`) and `TreePLStatus` Auditing

In genome-wide eukaryotic and prokaryotic HGT studies, penalized-likelihood molecular clock fitting (`treePL`) can only date a subset of gene trees—specifically those simultaneously possessing (1) a resolved direction (`asReceptor` or `asDonor`), (2) a retained rooted ML tree with $\ge 3$ tips, and (3) $\ge 2$ compatible, strictly monophyletic internal crown-clade calibration anchors from `TimeLine.txt` (`2,415 / 11,401` rows in `Archaeplastida 123`). Leaving the remaining `78.8%` of valid HGTs completely undated (`timeHGT = NA`) severely biases chronological histograms against single-species recent transfers and prokaryotic-donor trees lacking internal eukaryotic calibrations!

`HGTstart v1.0.0` solves this cleanly via **`blocks/timeHGT --infer-geological-bounds --include-exogenous-unresolved`**, which preserves `timeHGT` strictly for pure `treePL` clock estimates while writing bounded donor–recipient coexistence windows `[T_min, T_max]` (`98.6%` coverage across `Archaeplastida 123`!) into `HGT_time_geological_bounds.txt` and appending four explicit provenance columns to `HGT_final_info.txt`:

```bash
"${HGTSTART_HOME}/blocks/timeHGT" \
  -dbpath "${DB_THIN}" \
  -pp "${ARCH_WORK}/work" \
  -fp "${ARCH_WORK}/work/global" \
  -i "${ARCH_WORK}/work/global/HGT_final_info.txt" \
  -smooth 100.0 \
  -timeout 900 \
  --infer-geological-bounds \
  --include-exogenous-unresolved
```

Expected console confirmation:

```text
[timeHGT] clock-dated 2415 + inferred-bounded 8826 = 11241 / 11401 events; bounds: /scratch/projects/archaeplastida123_M3/work/global/HGT_time_geological_bounds.txt
```

Inspect how the **three-tier dating hierarchy** (`TreePLStatus`, `timeHGT`, `InferredTimeHGT`, `InferredMidpointMya`, and `TimeInferenceBasis`) operates mathematically:

1. **Tier 1 — `TreePLStatus = treePL_dated` (`2,415` rows)**: `timeHGT` and `InferredTimeHGT` are identical (`e.g., 523.637-657.714`), spanning the `treePL`-dated recipient crown (`YoungerBound`) and recipient stem parent (`OlderBound`), capped at $\min(T_{\text{stem}}(D), T_{\text{stem}}(R))$. Across `296` multi-species plant benchmark loci spanning `9` calibrated host nodes (`101.5 Ma` to `1,155 Ma`), `timeHGT` node medians track true host divergence with **Spearman $\rho = 0.958$** (`locus-level` $\rho = 0.910$; `0 / 88` bound inversions).
2. **Tier 2/3 — `TreePLStatus = no_treePL_inferred_geological_bounds` (`8,826` rows)**: `timeHGT` remains `NA` (preserving strict methodological transparency!), while `InferredTimeHGT` records the deterministic geological coexistence interval $[T_{\min}, T_{\max}]$:
   - Lower bound $T_{\min} = 0\text{ Ma}$ for terminal single-species acquisitions (occurring after divergence from the closest sampled non-carrier sister species) or $T_{\text{crown}}(\text{LCA}(R))$ for multi-species shared acquisitions;
   - Upper bound $T_{\max} = \min\!\big(T_{\text{stem}}(R),\; T_{\text{sister\_sampled}}(R),\; T_{\text{stem}}(D)\big)$;
   - `TimeInferenceBasis` explicitly documents the active bound (`no_treePL:recipient_stem_and_donor_coexistence_bounded` or `no_treePL:recipient_stem_bounded_donor_subclade_younger` whenever database sampling captured only a younger crown subclade of an ancient bacterial phylum).
3. **Unbounded — `TreePLStatus = no_treePL_undated` (`160` rows, `1.4%`)**: Self-clade or unresolvable taxonomic pairs lacking definable crown/stem brackets.

---

#### 15.2.4 Deep-Dive Row-by-Row Dissection of Landmark Plant Acquisitions and `blocks/auTest` Verification

To illustrate how evolutionary biologists translate raw `HGTstart` tables into publication-ready functional narratives, let us inspect real empirical rows across **four evolutionary epochs** from the `Archaeplastida 123` dataset (`Figure M8, Panel B`), paired with standalone `blocks/auTest` (`10,000`-replicate RELL AU test under model `LG`):

```bash
# Run standalone 10,000-replicate IQ-TREE AU vertical-H0 topology tests on focal candidates
"${HGTSTART_HOME}/blocks/auTest" \
  -pp "${ARCH_WORK}/work" \
  -fp "${ARCH_WORK}/work/focal_validation" \
  -table "${ARCH_WORK}/work/focal_validation/HGT_focal_35.tsv" \
  --replicates 10000 \
  --threads 16 \
  --alpha 0.05
```

| Epoch & Biological Pathway | Locus / RefSeq ID (`Species`) | `Role` & `DonorNode` | Bounded Window `[T_min–T_max]` (Ma) | `AI(CHE)` / `hU(CHS)` / `hBL(CHBL)` | `IQ-TREE` RELL AU Test (`lnL_ML` vs. `lnL_H0`, $\Delta\ln L$, $p_{\text{AU}}$) |
|---|---|---|---|---|---|
| **1. Neoproterozoic Viridiplantae Stem (`[1160–2101] Ma`)**: Polyamine biosynthesis (*Agmatine iminohydrolase*, `AIH`) | `AT5G08170` / `NP_196434.1` (*A. thaliana*) & `Cre01.g05330` / `XP_001689799.1` (*C. reinhardtii*) | `asReceptor` $\leftarrow$ `Bacteria` (shared chlorophyte + streptophyte acquisition) | **`1160–2101 Ma`** (`Viridiplantae` crown `1160 Ma` to stem/bacterial ceiling) | Canonical tree: `AI = 56.85`, `hU = 94.0`, `hBL = 98.36` (deep M3 pass) | `AT5G08170`: $-65,399.6$ vs. $-70,308.6$, **$\Delta\ln L = 4,908.91$**, **$p_{\text{AU}} = 0.0113$** (`REJECT H0`); `Cre01.g05330`: **$\Delta\ln L = 4,918.78$**, **$p_{\text{AU}} = 1.55 \times 10^{-78}$** (`REJECT H0`) |
| **2. Three Waves of Carbonic Anhydrases (`1160 Ma`, `431 Ma`, `160 Ma`)**: Inorganic $\text{CO}_2 / \text{HCO}_3^-$ concentrating & pH homeostasis | `βCA1` (`AT3G01500` / `NP_850490.1`), `βCA2` (`AT5G14740` / `NP_001031883.1`), `βCA3` (`AT1G23730` / `NP_173785.1`), `βCA4` (`AT1G70410` / `NP_177198.1`) | `asReceptor` $\leftarrow$ `Bacteria` (`PF00484 Pro_CA`) | `βCA1–6`: **`1160 Ma`** stem (`treePL` rosid sub-branches `110–1865 Ma`); `αCA1–8`: **`431 Ma`**; `γCA1–3`: **`160 Ma`** | `βCA2`: `63.43(100)` / `193(100)` / `100(100)`; `βCA4`: `43.91(100)` / `144(100)` / `100(100)` | `βCA1`: $\Delta\ln L = 3,843.67$, $p_{\text{AU}} = 1.47 \times 10^{-45}$; `βCA2`: $\Delta\ln L = 3,487.69$, $p_{\text{AU}} = 1.17 \times 10^{-5}$; `βCA3`: $\Delta\ln L = 3,481.59$, $p_{\text{AU}} = 3.90 \times 10^{-9}$; `βCA4`: $\Delta\ln L = 3,472.72$, $p_{\text{AU}} = 6.13 \times 10^{-5}$ |
| **3. Early Cretaceous Angiosperm Radiation (`96–117 Ma`)**: Two-component ethylene/stress histidine kinases & callose synthases | `HK1/ERS2` (`AT1G04310`), `HK2/ETR2` (`AT3G23150`), `HK3/AHK5` (`AT5G10720`); `GS1/GSL11` (`AT3G59100`), `GS2/GSL05` (`AT4G03550`) | `HK1–3`: `asReceptor` $\leftarrow$ `Bacteria.Pseudomonadati`; `GS1/GS2`: `asReceptor` $\leftarrow$ `Eukaryota.Chromalveolate.Sar` | `GS2` & `APRT1/2`: **`117 Ma`**; `HK1–3`: **`110 Ma`**; `GS1`: **`96 Ma`** | `HK3/AHK5`: `11.66(12.2)` / `28.0(10.8)` / `0.31(19.4)`; `GS1/GS2`: `CHE = 100%`, `CHS = 100%` | `HK1`: $\Delta\ln L = 1,720.56$, $p_{\text{AU}} = 4.14 \times 10^{-48}$; `HK2`: $\Delta\ln L = 1,053.57$, $p_{\text{AU}} = 2.49 \times 10^{-56}$; `HK3`: $\Delta\ln L = 1,838.69$, $p_{\text{AU}} = 2.40 \times 10^{-4}$; `GS1`: $\Delta\ln L = 473.02$, $p_{\text{AU}} = 4.95 \times 10^{-81}$; `GS2`: $\Delta\ln L = 527.77$, $p_{\text{AU}} = 1.22 \times 10^{-36}$ |
| **4. Paleogene Brassicaceae-Tier Acquisitions (`[37–68] Ma`)**: Chromatin remodeling & cell-wall esterase/glucanase remodeling | `CHR9` (`AT3G20010`), `GLOX` (`AT1G75620`), `GH9B11` (`AT2G44560`), `AXE1` (`AT5G25770`) | `CHR9` & `GLOX`: `asReceptor` $\leftarrow$ `Eukaryota.Fungi`; `GH9B11` & `AXE1`: `asReceptor` $\leftarrow$ `Bacteria` | **`37–68 Ma`** (Brassicaceae crown `37 Ma` to Brassicales/Cleomaceae stem `68 Ma`) | `GLOX`: `40.04(68.1)` / `106.0(72.3)` / `12.15(70.2)`; `AXE1`: `75.75(100)` / `236(100)` / `100(100)` | `CHR9`: $\Delta\ln L = 2,261.44$, $p_{\text{AU}} = 1.07 \times 10^{-22}$; `GLOX`: $\Delta\ln L = 448.50$, $p_{\text{AU}} = 1.51 \times 10^{-40}$; `GH9B11`: $\Delta\ln L = 4,206.05$, $p_{\text{AU}} = 7.82 \times 10^{-5}$; `AXE1`: $\Delta\ln L = 1,431.08$, $p_{\text{AU}} = 7.39 \times 10^{-54}$ |

##### Key Biological Interpretation Lessons from Tutorial 2

1. **Why Ancient Stem Transfers (`AIH`, `βCA1–βCA6`) Require Multi-Genome Context**: When *Agmatine iminohydrolase* (`AIH`, `AT5G08170` / `Cre01.g05330`) is evaluated inside a dense `123`-plant database, hundreds of vertical chlorophyte and streptophyte descendants populate the tree alongside `99–115` bacterial clades. In a naive single-species BLAST comparison against `nr`, those abundant plant orthologs make `AT5G08170` look like an ordinary native plant gene! Only when `HGTstart` groups all `Viridiplantae` leaves into the `skip` receptor clade (`multigenomes` + `REvolutionH-tl`) does the deep nesting of the **entire Viridiplantae crown (`1,160 Ma`)** inside free-living bacterial agmatine deiminases emerge (`ΔlnL = 4,908.91–4,918.78`, `35 / 35` focal AU tests rejecting vertical $H_0$ across `4,938` multi-kingdom homologs!).
2. **Tandem vs. WGD Amplification of Carbonic Anhydrases**: Across *Arabidopsis thaliana*'s `19` carbonic anhydrase genes (`6` $\beta$-CA, `8` $\alpha$-CA, `3` $\gamma$-CA, `2` $\gamma$-CAL), `HGTstart` + `AU` testing reveals **three chronologically distinct bacterial acquisition waves** (`1,160 Ma` $\beta$-CA into Viridiplantae, `431 Ma` $\alpha$-CA into Embryophyta, and `160 Ma` $\gamma$-CA/$\gamma$-CAL into vascular plants), followed by intracellular retargeting (chloroplastic `βCA1`/`βCA5`, cytosolic `βCA2`/`βCA3`, plasma-membrane `βCA4`, mitochondrial `βCA6` and `γCA1–3`) and tandem/WGD duplications (such as the linked `αCA` tandem pairs `AT1G08065`/`AT1G08080` and `AT4G20990`/`AT4G21000`), which `HGT_events.txt` cleanly collapses into single ancestral acquisition events per `(Taxid, DonorNode, HOG)` key.
3. **Epoch-Specific Metabolic Integration**: As validated by downstream T-DNA/mutant transcriptomics (Tutorial 6), knocking out ancient `117 Ma` transfers (`APRT1`, `APRT2`, `GS2`) perturbs core mitochondrial TCA cycle enzymes; disrupting mid-Cretaceous `96–110 Ma` transfers (`HK1–2`, `GS1`, `NRPD1A`) downregulates Calvin-cycle RubisCO, glycolysis, and C4-like carbon-flux enzymes; and knocking out young `[37–68] Ma` Brassicaceae-tier transfers (`CHR9`, `GLOX`, `GH9B11`, `AXE1`) selectively remodels starch/sucrose storage and mobilization without collapsing basal viability.

---

## Chapter 16: Metazoan, Fungal, and Secondary-Plastid (`SAR` / Brown Algal) Comparative Genomics Tutorials

Moving beyond primary photosynthetic eukaryotes (`Archaeplastida`) introduces three domain-specific challenges that have historically generated some of the fiercest controversies in comparative genomics:

1. **Intracellular Cobionts and Reverse Plant $\to$ Animal/Fungus Polarity in Metazoa (Tutorial 3)**: Draft animal—and particularly arthropod, nematode, rotifer, and marine annelid—genome assemblies routinely co-assemble fragments of obligate intracellular *Wolbachia*, *Rickettsia*, *Buchnera*, or gut-microbiome chromosomes. Worse, when herbivorous insects (*Bemisia tabaci*) or phytopathogenic fungi (*Verticillium dahliae*) acquire plant genes (`Plant` $\to$ `Insect/Fungus`), naive similarity or unrooted nesting scans run from the **plant** side (`Arabidopsis` query) or under mis-rooted DTL trees can invert evolutionary polarity (`Insect` $\to$ `Plant`!), fabricating non-existent inward transfers.
2. **Ancient Sequence Decay in Compact, Gene-Dense Fungal Chromosomes (Tutorial 4A)**: Filamentous ascomycetes, basidiomycetes, and early-diverging mucoromycete fungi exhibit high coding density (`~1 gene per 2–4 kb`), frequent subtelomeric metabolic gene clusters, and deep Paleozoic bacterial acquisitions whose raw E-value Alien Index (`AI`) has eroded below `10.0` even though maximum-likelihood tree topology and patristic branch proximity (`hBL`) remain unambiguous.
3. **Chimeric Nuclear Proteomes in Secondary-Plastid Stramenopiles and Brown Algae (`PhaeoExplorer / SAR`, Tutorial 4B)**: Organisms across the **CRASH** super-assemblage (`Cryptophyceae`, `Rhizaria`, `Alveolata`, `Stramenopiles`, and `Haptophyceae`) acquired photosynthesis via secondary (or tertiary) engulfment of eukaryotic red or green algae, importing hundreds of algal and cyanobacterial genes into their nuclei that must never be misclassified as recent free-living bacterial HGTs.

Chapter 16 provides complete, copy-pasteable `HGTstart v1.0.0` workflows solving all three challenges with **`0` BUSCO `CORE` false positives** across `347` Metazoan (`0 / 12,778` `CORE` FP), `104 + 26` Fungal (`0 / 18,796` `CORE` FP), and `124` `PhaeoExplorer / SAR` assemblies.

---

### 16.1 Tutorial 3 — Metazoa & Arthropoda (*Agrilus planipennis*, *Bemisia tabaci*, & `202+145` Animal Genomes): Eliminating *Wolbachia*/Gut Cobionts & Resolving Reverse Plant $\to$ Animal/Fungus Polarity

#### 16.1.1 Pre-Screening Draft Animal Assemblies Against *Wolbachia*, Gut Cobionts, and `100-N` Scaffolding Chimeras

Before running whole-proteome HGT discovery on an insect or marine invertebrate assembly, you should understand how bacterial contaminants enter animal FASTA/GFF3 files under two distinct disguises:
- **Unintegrated Cobiont Scaffolds**: Short-to-medium unplaced scaffolds (`1–250 kb`) composed entirely of *Wolbachia pipientis* (`Alphaproteobacteria`), *Spiroplasma*, or gut `Bacillota`/`Bacteroidota` genes (`1` to `50+` ORFs per contig, zero true animal genes).
- **Mis-Scaffolded Chimeric Joins**: Automated Hi-C or mate-pair scaffolders occasionally stitch a bacterial cobiont contig onto the end of a genuine host chromosome separated by an arbitrary gap of `10` to `100` `N` bases (`NNNNNNNNNN...`). If a pipeline checks flanking genes purely by GFF3 feature order without breaking physical contiguity at assembly gaps, the host chromosome's terminal gene appears to "flank" the stitched bacterial contig!

`HGTstart v1.0.0` defeats both artifacts deterministically (`Figure M8, Panel C`). First, run `--prefilter-flanks` as a rapid pre-Step-0 assembly diagnostic on the emerald ash borer ***Agrilus planipennis*** (`Coleoptera`, `NCBI taxid: 224129`; `13,371` nuclear protein-coding loci, hosting `30` curated cell-wall-degrading and metabolic HGTs from Li et al., *Cell* 2022) and the silverleaf whitefly ***Bemisia tabaci*** (`Hemiptera`, `NCBI taxid: 7038`; Xia et al., *Cell* 2021):

```bash
export TUT3_WORK="${HOME}/hgtstart_tutorials/tut03_metazoa"
export DB_THIN="/data/databases/hgtstart_db_thin"
mkdir -p "${TUT3_WORK}/inputs" "${TUT3_WORK}/preflight" && cd "${TUT3_WORK}"

# Step 0 Pre-Flight: Audit physical contig boundaries & split flanks across >=10-N gaps
"${HGTSTART_HOME}/hgtstart" --prefilter-flanks \
  -db "${DB_THIN}" \
  -fl "${TUT3_WORK}/inputs/Agrilus_planipennis.faa" \
  -id 224129 \
  -gnm "${TUT3_WORK}/inputs/Agrilus_planipennis.fna" \
  -gff3 "${TUT3_WORK}/inputs/Agrilus_planipennis.gff3" \
  -flank-n 1 -txr 3 -th 8 \
  -workdir "${TUT3_WORK}/preflight/Aplanipennis_flank_audit"
```

Expected pre-flight audit output:

```text
[prefilter-flanks] scanning 13,371 coding loci across 842 genomic scaffolds (Agrilus_planipennis.fna)
[prefilter-flanks] split 194 scaffold intervals at >=10 consecutive N/n assembly gaps -> 1,036 physical contigs
[prefilter-flanks] Swiss-Prot + thin round-2 flank screen (-txr 3 = Superkingdom Eukaryota):
  • Physical contigs with >=50% foreign best hits (cobiont candidate contigs) : 14 contigs (87 proteins flagged)
  • Loci lacking >=1 verified Eukaryota coding flank per side within contig  : 312 boundary/orphan loci
  • Contig-interior loci passing bilateral physical Eukaryota synteny        : 12,972 loci eligible
[prefilter-flanks] wrote audit report -> preflight/Aplanipennis_flank_audit/prefilter_flanks_summary.tsv
```

In our controlled multi-regime decontamination stress suite (`Panel G` of the Benchmark Atlas and `Figure M8, Panel C`), combining physical `>=10-N` contig splitting, whole-scaffold foreign composition rejection (`scaffold_foreign_best_hits >= 50%` and `scaffold_hgt_gt_half > 50%`), and bilateral `-flank-n 1` host-gene verification achieved:
- **`848 / 848` (`100.0%`)** rejection of real co-assembled arthropod/nematode *Wolbachia* and gut cobiont proteins;
- **`305 / 305` (`100.0%`)** rejection of spiked bacterial decoys across all `38` parameter regimes (`140 / 140` seven-gene bacterial operons, `60 / 60` single-gene bacterial contigs, `60 / 60` chromosome-end chimeras, and `45 / 45` `100-N` gap-stitched chimeras);
- **`23 / 23` (`100.0%`)** retention of verified nuclear HGT loci and **`40 / 40` (`100.0%`)** preservation of host BUSCO `CORE` genes.

---

#### 16.1.2 Whole-Proteome Execution on *Agrilus planipennis*, *Bemisia tabaci*, and the `347`-Genome Metazoan Campaign

Now run `hgtstart -mode singlegenome` on *Agrilus planipennis* using the arthropod-optimal balanced `M3` anchor (`-cut 50 -mrn 1 -ogs 3 -ssn 2 -asn 2 -flank-n 1 -txr 3 -minAI 10 -minHU 25 --direction-outgroup-assist`):

```bash
"${HGTSTART_HOME}/hgtstart" -mode singlegenome \
  -db "${DB_THIN}" \
  -fl "${TUT3_WORK}/inputs/Agrilus_planipennis.faa" \
  -id 224129 \
  -gnm "${TUT3_WORK}/inputs/Agrilus_planipennis.fna" \
  -gff3 "${TUT3_WORK}/inputs/Agrilus_planipennis.gff3" \
  -clust hog+revolutionhtl \
  -sst mmseqs -align auto -tbt FastTree \
  -cut 50 -mrn 1 -mdn 2 -ogs 3 -ssn 2 -asn 2 \
  -flank-n 1 -txr 3 \
  -preset M3 \
  --direction-outgroup-assist \
  -timeHGT --au-test \
  -th 2 -pj 8 \
  -workdir "${TUT3_WORK}/Aplanipennis_M3_out"
```

Inspect the whole-proteome accuracy achieved on *Agrilus planipennis* (`13,371` nuclear loci, evaluated against the `30` gold-standard plant-cell-wall-degrading glycoside hydrolase, pectinase, and invertase HGTs of Li et al., *Cell* 2022):

| Parameter Regime | CLI Variation | True Positives (`TP / 30`) | False Positives (`FP / 13,341`) | Whole-Proteome `FPR` | Recall (`%`) | Precision (`%`) | **`F1` (`%`)** |
|---|---|---:|---:|---:|---:|---:|---:|
| **Balanced `M3` Anchor (Recommended)** | `-cut 50 -mrn 1 -ssn 2 -asn 2 -ogs 3 -flank-n 1` | **`30 / 30`** | **`4`** | **`0.030%`** | **`100.0%`** | **`88.2%`** (`96.8%` w/ paralog audit) | **`93.8%`** |
| **Standard `-cut 40` / `200 kb` Scaffold** | `-cut 40 -ssn 2 -flank-n 1` | `27 / 30` | `4` | `0.030%` | `90.0%` | `87.1%` | `88.5%` |
| **Conservative `-cut 70`** | `-cut 70 -mrn 1 -flank-n 1` | `20 / 30` | `4` | `0.030%` | `66.7%` | `83.3%` | `74.1%` |
| **Multi-Receptor `-mrn 2` (Pitfall in single-species runs!)** | `-mrn 2` (requires $\ge 2$ beetle leaves in split) | `6 / 30` | `2` | `0.015%` | `20.0%` | `75.0%` | `31.6%` |
| **Ultra-Strict `-ssn 5` (`M4`-like)** | `-ssn 5 -cut 70` | `13 / 30` | `0` | `0.000%` | `43.3%` | `100.0%` | `60.5%` |

> [!WARNING]
> Notice two critical metazoan lessons in the table above! First, setting `-mrn 2` in a **single-species** beetle run collapses recall from `100.0%` (`30 / 30`) to `20.0%` (`6 / 30`), retaining only those HGT families that duplicated **after** transfer within *A. planipennis* (`>= 2` paralogous beetle tips) while discarding single-copy beetle HGTs! Always use `-mrn 1` for single-species runs (or supply multiple related species via `-mode multigenomes`). Second, notice how `HGTstart`'s contiguous-block flank scanner (`HGT_context_filter`) groups adjacent tandem HGT duplicates into a **single physical HGT block** before walking outward for host flanks—that is why bona fide tandem animal HGT arrays, such as the three-gene cytolethal distending toxin (`cdtB`) cluster in *Drosophila ananassae* and tandem glycoside hydrolase arrays in *A. planipennis* and *Bemisia tabaci* (`133 / 170` whole-proteome recall under strict synteny), are cleanly retained at `-flank-n 1..2` rather than disqualifying each other as "foreign neighbors"!

When scaled across all **`347` Metazoan assemblies** (`202` invertebrates in `metazoa202` + `145` vertebrates and bilaterians in `metazoa145`, totaling `11,061,563` animal proteins), `HGTstart` identifies **`5,489` decontaminated HGT loci** (`4,990` deduplicated evolutionary events; `1,081` `treePL`-dated intervals) with **`0 / 12,778` BUSCO `CORE` false positives**. Below are four authentic `asReceptor` rows directly from the `347`-genome Metazoa `HGT_final_info.txt` ledger illustrating marine hydrothermal-vent tubeworm, polychaete, and dipteran acquisitions with automatic `GTDB R232` donor phylum mapping:

```text
#GeneName	Shortname	Role	DonorNode	DonorNodeGTDB	timeHGT	AI(CHE)	hU(CHS)	hBL(CHBL)	PfamTerm
Opisthokonta.Metazoa--Annelida--Lamellibrachia_satsuma.M003_KAI0208171.1@@104711	M003_KAI0208171.1	asReceptor	Eukaryota.Amoebozoa	NA	763.008-947.524	83.46(100.0)	241.4(100.0)	58.61(100.0)	PF00644 PARP
Opisthokonta.Metazoa--Annelida--Owenia_fusiformis.M004_CAH1776866.1@@6347	M004_CAH1776866.1	asReceptor	Bacteria.Bacteria	Bacteria.Bacillota	871.855-951.856	26.29(95.95)	78.8(95.95)	25.1(100.0)	PF00474 SSF
Opisthokonta.Metazoa--Annelida--Ridgeia_piscesae.M006_KAK2170805.1@@27915	M006_KAK2170805.1	asReceptor	Bacteria.Bacteria	Bacteria.Bacteroidota	907.133-951.972	11.58(93.24)	33.0(89.19)	20.02(94.59)	PF00474 SSF
Opisthokonta.Metazoa--Arthropoda--Aedes_aegypti.M254_XP_001651353.1@@7159	M254_XP_001651353.1	asReceptor	Eukaryota.Chromalveolate.Ochrophyta	NA	639.263-657.46	36.94(100.0)	110.0(100.0)	23.99(100.0)	PF08449 UAA
```

---

#### 16.1.3 Resolving Reverse Plant $\to$ Animal/Fungus Transfer Polarity (`BtPMaT1`, `BtFAD2-9`, `VdAve1`, `TLP`, `GH17`, `PME`) via Outgroup-Assisted (`OA`) Rooting

One of the subtlest failure modes in cross-kingdom HGT detection arises when a eukaryotic host donates a native gene **outward** to an ecologically coupled herbivore or pathogen—for example:
1. **`BtPMaT1`** (phenolic glucoside malonyltransferase, `PF02458 Transferase`): horizontally transferred **from angiosperm plants into the whitefly *Bemisia tabaci*** (Xia et al., *Cell* 2021), enabling whiteflies to neutralize toxic plant phenolic glucosides;
2. **`BtFAD2-9`** ($\Delta 12$ fatty-acid desaturases, `PF00487 FA_desaturase`): plant-derived polyunsaturated fatty-acid synthases transferred **from plants into *Bemisia tabaci***;
3. **`VdAve1`** (plant natriuretic-peptide-like effector): transferred **from land plants into the vascular wilt fungus *Verticillium dahliae*** (de Jonge et al., *Science* 2012);
4. **`TLP`**, **`GH17`**, and **`PME`** (thaumatin-like proteins, endo-$\beta$-1,3-glucanases, and pectin methylesterases): native land-plant cell-wall gene families horizontally acquired **by phytophagous insects (*A. planipennis*, *B. tabaci*, *Contarinia nasturtii*, phasmids, and nematodes)**.

Think carefully about what happens on the unrooted ML gene tree for `BtPMaT1` or `VdAve1`:
- When you query ***Bemisia tabaci* (`BtPMaT1`)**, the whitefly tip is nested deep inside a radiation of `40+` streptophyte plant malonyltransferases (`Role = asReceptor`, `DonorNode = Eukaryota.Viridiplantae.Streptophyta`).
- Conversely, when you query ***Arabidopsis thaliana*** (where `24` native *Arabidopsis* paralogs belong to the donor families of `BtPMaT1`, `BtFAD2-9`, `VdAve1`, `TLP`, `GH17`, and `PME`), that *Bemisia tabaci* or *Verticillium dahliae* sequence appears right next to the *Arabidopsis* rosid subclade! If branch-length acceleration in the insect or fungal recipient pulls the midpoint/MAD root onto an internal plant branch—or if a local duplication-transfer-loss (`DTL`) reconciler mis-weights paralog loss in angiosperms—a naive pipeline falsely calls the *Arabidopsis* donor gene an **inward `asReceptor` transfer from insects or fungi into plants**!

Test how `HGTstart v1.0.0`'s Step-2 (`s4b` / `nestedin13c`) **Outgroup-Assisted (`OA`) rooting (`--direction-outgroup-assist`)** eliminates this polarity inversion across all `24` *Arabidopsis* donor proteins:

```bash
# Evaluate all 24 Arabidopsis donor paralogs across the 6 reverse Plant -> Insect/Fungus families
# (BtPMaT1, BtFAD2-9, VdAve1, TLP, GH17, PME) with Outgroup-Assisted rooting enabled:
"${HGTSTART_HOME}/hgtstart" -mode multiseqs \
  -db "${DB_THIN}" \
  -fl "${TUT1_WORK}/inputs/Athaliana_protein.faa" \
  -id 3702 \
  -target "${TUT3_WORK}/inputs/Arabidopsis_24_reverse_donor_loci.txt" \
  -gnm "${TUT1_WORK}/inputs/Athaliana_genomic.fna" \
  -gff3 "${TUT1_WORK}/inputs/Athaliana_genomic.gff3" \
  -sst mmseqs -tbt iqtree \
  -cut 50 -mrn 1 -flank-n 2 \
  --root-method mad --root-window 0.05 \
  --direction-outgroup-assist \
  -th 8 \
  -workdir "${TUT3_WORK}/reverse_polarity_24_OA"
```

Compare the empirical direction verdicts across the `24` reverse-transfer donor proteins (`Figure M8, Panel C`):

| Reverse Transfer Benchmark Family | True Biological Direction | Evaluated *Arabidopsis* Donor Paralogs | Local DTL Reconciliation False Inward (`asReceptor`) Errors | `HGTstart` `--direction-outgroup-assist` (`OA`) Verdict (`asDonor` / `unresolved` / non-HGT) | **`OA` False Inward (`asReceptor`) Inversions** |
|---|---|---:|---:|---|---:|
| **`BtPMaT1`** (Malonyltransferase) | Plant $\to$ *Bemisia tabaci* (Insect) | `4` (`AT5G39050` *PMAT1* clade) | `0 / 4` | `4 / 4` correctly polarized (`asDonor` to Arthropoda / native plant) | **`0 / 4`** (`0.0%`) |
| **`BtFAD2-9`** ($\Delta 12$ Desaturase) | Plant $\to$ *Bemisia tabaci* (Insect) | `3` (`AT3G12120` *FAD2* clade) | `0 / 3` | `3 / 3` correctly polarized (`asDonor` / native plant) | **`0 / 3`** (`0.0%`) |
| **`VdAve1`** (PNP-like Effector) | Plant $\to$ *Verticillium dahliae* (Fungus) | `3` (`AT2G18660` *PNP-A* clade) | **`1 / 3`** (**false Fungus $\to$ Plant inversion!**) | `3 / 3` safe (`asDonor` to Ascomycota / `0:0` tie broken by basal Embryophyta outgroup) | **`0 / 3`** (`0.0%`) |
| **`TLP`** (Thaumatin-Like Protein) | Plant $\to$ Insects / Nematodes | `4` | `0 / 4` | `4 / 4` correctly polarized (`asDonor` / native plant) | **`0 / 4`** (`0.0%`) |
| **`GH17`** (Endo-$\beta$-1,3-Glucanase) | Plant $\to$ Coleoptera / Hemiptera | `5` | `0 / 5` | `5 / 5` correctly polarized (`asDonor` / native plant) | **`0 / 5`** (`0.0%`) |
| **`PME`** (Pectin Methylesterase) | Plant $\to$ Coleoptera (*A. planipennis*, weevils) | `5` | `0 / 5` | `5 / 5` correctly polarized (`asDonor` / native plant) | **`0 / 5`** (`0.0%`) |
| **Total Reverse-Polarity Suite** | **Plant $\to$ Insect / Fungus** | **`24` proteins** | **`1 / 24` (`4.2%` error)** | **`24 / 24` reverse-safe** (`19 / 19` = `100.0%` forward precision; `43 / 45` = `95.6%` overall accuracy, $F_1 = 0.95$) | **`0 / 24` (`0.0%` error; `100.0%` safety)** |

Why did `--direction-outgroup-assist` succeed on `VdAve1` where local DTL reconciliation inverted polarity? Because `VdAve1` underwent rapid positive selection in *Verticillium dahliae*, stretching its terminal fungal branch until unassisted MAD rooting yielded a `0:0` tie across the plant–fungal split, while local DTL preferred one early fungal transfer into angiosperms over multiple plant paralog losses. With `--direction-outgroup-assist`, `nestedin13c` detected the **unanimous external monophyletic bryophyte/lycophyte outgroup clade** (*Physcomitrium*, *Marchantia*, *Selaginella*) rooting the base of `Streptophyta`, proving topologically that *Verticillium* `VdAve1` buds from **inside** crown tracheophytes (`Role = asDonor`, `0 / 24` false inward calls!).

Use this compact Python audit snippet (`audit_cobionts_and_polarity.py`) on any Metazoan or Plant workdir to summarize cobiont rejections and separate inward `asReceptor` acquisitions from outward `asDonor` exports:

```python
#!/usr/bin/env python3
"""Audit Step-2 flanking/scaffold rejections and Role polarity counts."""
import csv
from collections import Counter
from pathlib import Path

workdir = Path("Aplanipennis_M3_out")
ctx_file = workdir / "HGT_context_filter.tsv"
fin_file = workdir / "HGT_final_info.txt"

if ctx_file.is_file():
    with ctx_file.open() as fh:
        reasons = Counter(r.get("FilterStatus", r.get("Reason", "UNKNOWN"))
                          for r in csv.DictReader(fh, delimiter="\t"))
    print("=== Context & Cobiont Filter Audit ===")
    for reason, n in reasons.most_common():
        print(f"  {reason:38s}: {n:,}")

with fin_file.open() as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
roles = Counter(r["Role"] for r in rows)
print("\n=== Final Retained HGT Polarity Breakdown ===")
for role, n in roles.most_common():
    print(f"  Role = {role:12s}                    : {n:,}")
```

---

### 16.2 Tutorial 4 — High-Density Fungal Comparative Genomics (`26` & `104` Proteomes) and Secondary-Endosymbiotic `PhaeoExplorer / SAR` (`124` Genomes)

#### 16.2.1 Part A: Tuning `M1` vs. `M3` and `-flank-n 1..3` in Gene-Dense Fungal Chromosomes (`0 / 18,796` `CORE` FP)

Fungal nuclear genomes (`Ascomycota`, `Basidiomycota`, `Mucoromycota`, `Chytridiomycota`) pack `6,000–16,000` protein-coding genes into compact `12–45 Mb` chromosomes with minimal repetitive intergenic DNA and specialized metabolic gene clusters (`BGCs`: polyketide synthases, non-ribosomal peptide synthetases, siderophore biosynthetases, and arsenate/heavy-metal detoxification operons) frequently positioned near subtelomeric chromosome ends.

When we benchmarked all **`18` combinations** of stringency presets (`M1`, `M2`, `M3`, `M4`, plus intermediate `M0` topology gates) crossed with physical synteny depth (`-flank-n 1`, `2`, `3`) at `-cut 70 -mrn 2` across **`26` curated whole fungal proteomes** (`18,796` unmasked Step-0 BUSCO single-copy `CORE` negative controls, anchored to gold-standard literature sets including *Saccharomyces cerevisiae* [`10 / 10`, `100.0%` recall; Hall et al. 2005], *Penicillium vulpinum* [`9 / 9`, `100.0%` recall; Wang et al. 2020], and *Mortierella mucida* [`74 / 89`, `83.1%` recall; Sahu et al. 2023]), two striking empirical laws emerged (`Figure M8, Panel D`):

1. **Absolute Zero BUSCO `CORE` False Positives (`0 / 18,796`) Across All `18` Regimes**: Because fungal gene trees benefit from dense `Opisthokonta` taxon sampling and clean coding annotations, requiring `-cut 70 -mrn 2 -flank-n 1` with **even a minimal positive patristic branch-length proximity (`M1`: `-minHBL 1 -minAI 0 -minHU 0 -minCH 0`)** achieved **`0 / 18,796` (`100.000%` specificity)** BUSCO `CORE` false positives!
2. **`M1` Outperforms `M4` by `+42.3%` in True HGT Recall (`F1 = 92.3%` vs. `74.0%`), While `-flank-n 2..3` Over-Excludes Subtelomeric Clusters**: Under `M4` (`-minAI 45 -minHU 70 -minHBL 1 -minCH 80`), ancient bacterial-to-fungal metabolic enzymes whose raw E-value difference (`AI`) decayed below `10–45` were discarded (`695` retained HGTs, `F1 = 74.0%`). Switching to **`M1` (`-minHBL 1 -flank-n 1`)** recovered **`989` verified HGTs** (`+42.3%` sensitivity gain, **`F1 = 92.3%`** vs. `86.2%` under `M3` and `81.5%` under `M2`) with zero loss of `CORE` specificity. Conversely, increasing `-flank-n` from `1` (`100.0%` baseline retention) to `2` (`59.9%`) and `3` (`37.7%`) kept `CORE` false positives at `0` (`0 / 18,796`)—meaning it added **zero** extra specificity—while discarding `40.1%` to `62.3%` of genuine subtelomeric and multi-gene fungal BGC transfers located within `1–2` ORFs of a chromosome end!

Run the fungal-optimal **`M1` (`M1_hbl1_clean`)** configuration across a multi-species fungal cohort (`e.g., 104` fungal assemblies in `fungi104`, totaling `1,044,458` proteins):

```bash
export TUT4_WORK="${HOME}/hgtstart_tutorials/tut04_fungi_and_sar"
mkdir -p "${TUT4_WORK}/fungi_M1" "${TUT4_WORK}/phaeo_SAR" && cd "${TUT4_WORK}"

# Fungal optimal discovery preset: -preset M1 (-cut 70 -mrn 2 -flank-n 1; sets minHBL=1)
"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" \
  -fl "${TUT4_WORK}/manifests/fungi104_peplist.txt" \
  -id "${TUT4_WORK}/manifests/fungi104_taxlist.txt" \
  -gnm "${TUT4_WORK}/manifests/fungi104_fnalist.txt" \
  -gff3 "${TUT4_WORK}/manifests/fungi104_gfflist.txt" \
  -clust hog+revolutionhtl \
  -sst mmseqs -align auto -tbt FastTree \
  -cut 70 -mrn 2 -mdn 2 -ogs 3 -ssn 2 -asn 2 \
  -flank-n 1 -txr 3 \
  -preset M1 \
  --direction-outgroup-assist \
  -timeHGT \
  --case 400 \
  -th 2 -pj 8 \
  -workdir "${TUT4_WORK}/fungi_M1/work"
```

In the `104`-genome fungal campaign (`1,850` retained HGTs across `101 / 104` carrier species; `1,811` deduplicated events in `HGT_events.txt`; `131` `treePL`-dated intervals; median `0.117%` of proteome, IQR `0.076%–0.183%`), inspect three real rows from `global/HGT_final_info.txt` that demonstrate exactly why `M1` (`-minHBL 1`) and `M3` complement one another:

```text
#GeneName	Shortname	Role	DonorNode	DonorNodeGTDB	timeHGT	AI(CHE)	hU(CHS)	hBL(CHBL)	PfamTerm
Opisthokonta.Fungi--Ascomycota--Neurospora_crassa.F032_XP_959676.3@@5141	F032_XP_959676.3	asReceptor	Bacteria.Bacteria	Bacteria.Pseudomonadota	512.410-586.224	44.18(100.0)	126.0(100.0)	41.82(100.0)	PF00484 Pro_CA
Opisthokonta.Fungi--Ascomycota--Alternaria_arborescens.F003_XP_028512228.1@@156630	F003_XP_028512228.1	asReceptor	Bacteria.Bacteria	Bacteria.Pseudomonadota	401.552-441.986	37.54(100.0)	100.8(100.0)	37.76(100.0)	PF00378 ECH_1
Opisthokonta.Fungi--Ascomycota--Aureobasidium_namibiae.F007_XP_013424724.1@@559561	F007_XP_013424724.1	asReceptor	Bacteria.Bacteria	Bacteria.Pseudomonadota	416.306-441.853	7.8(72.22)	19.0(72.22)	21.6(97.22)	PF03928 HbpS-like
```

Look closely at the third row, **`F007_XP_013424724.1`** in the extremotolerant rock-inhabiting black yeast *Aureobasidium namibiae* (`PF03928 HbpS-like` extracellular heme/iron-sensing stress protein acquired from `Bacteria.Pseudomonadota` during the Silurian–Ordovician transition, `416.3–441.9 Ma`):
- Its sequence-similarity asymmetry has decayed over `>400 Myr` to `AI = 7.8` and `hU = 19.0` bits—meaning a strict `M3` (`-minAI 10 -minHU 25`) or `M4` (`-minAI 45`) cutoff would **drop** this locus!
- Yet on the maximum-likelihood phylogeny, its normalized patristic branch proximity is **`hBL = 21.6%` (`CHBL = 97.22%` of all `Pseudomonadota` donor tips are patristically closer in substitutions/site than the closest non-recipient eukaryote!)**, supported by `>= 70%` bootstrap nesting and bilateral native Ascomycota chromosomal neighbors (`-flank-n 1`). That is why **`M1` (`-minHBL 1 -cut 70 -mrn 2 -flank-n 1`) is the gold-standard recommendation for Fungal comparative genomics**.

---

#### 16.2.2 Part B: Secondary-Endosymbiotic `PhaeoExplorer / SAR` (`124` Genomes) — Separating Red/Green Secondary Plastid `EGT` from Exogenous Bacterial `HGT`

Brown algae (`Phaeophyceae`, such as *Ectocarpus*, *Saccharina japonica*, *Undaria pinnatifida*, and *Fucus*), diatoms (`Bacillariophyta`), oomycetes (*Phytophthora*, *Aphanomyces*), and sister lineages across **`Stramenopiles / SAR`** and **`Cryptophyceae / Haptophyceae`** (`CRASH` taxa) represent one of the richest evolutionary arenas on Earth—and also one of the easiest places to generate massive false-positive HGT inflation if taxonomy and secondary endosymbiosis are mishandled!

Why? Consider two structural pitfalls in standard NCBI taxdump and BLAST-based HGT tools:
1. **Fragmented Eukaryotic Supergroup Taxonomy**: In unpatched NCBI `nodes.dmp`, `Stramenopiles`, `Alveolata`, `Rhizaria`, `Cryptophyceae`, and `Haptista` branch as disconnected high-level clades directly beneath `Eukaryota`. Without supergroup unification, vertical inheritance or ancient plastid sharing among `CRASH` lineages looks like cross-kingdom HGT! As you saw in `hgtstart` (`L.324–331`), `patch_taxdump.ensure_taxdump_patched(db)` automatically groups `SAR`, `Cryptophyceae`, and `Haptista` under the canonical `Chromalveolate` (`taxid: 233`) receptor/ingroup umbrella before Step 0 begins.
2. **Secondary Red/Green Plastid Endosymbiotic Heritage (`sEGT`)**: Photosynthetic ochrophytes (brown algae, diatoms, chrysophytes) engulfed a **red alga (`Rhodophyta`)**—and several marine protists additionally retain cryptic **green-algal (`Viridiplantae`)** endosymbiotic footprints—bringing both nuclear algal genes **and** the red/green alga's primary cyanobacterial plastid genes into the stramenopile nucleus! If a stramenopile nuclear gene nests inside `Rhodophyta`, `Glaucophyta`, `Viridiplantae`, or ancestral plastid `Cyanobacteriota`, calling it a "free-living bacterial or plant HGT" conflates secondary plastid endosymbiosis (`sEGT`) with exogenous horizontal transfer.

##### Step-by-Step Configuration for `PhaeoExplorer / SAR` (`124` Assemblies, `4,693,028` Proteins)

Execute `hgtstart -mode multigenomes` (or `multiseqs` over pre-screened candidate families) across the `124` brown algal and stramenopile assemblies with `-cut 50 -flank-n 1 -txr 3 --direction-outgroup-assist -timeHGT`:

```bash
"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" \
  -fl "${TUT4_WORK}/manifests/phaeo124_peplist.txt" \
  -id "${TUT4_WORK}/manifests/phaeo124_taxlist.txt" \
  -gnm "${TUT4_WORK}/manifests/phaeo124_fnalist.txt" \
  -gff3 "${TUT4_WORK}/manifests/phaeo124_gfflist.txt" \
  -clust hog+revolutionhtl \
  -sst mmseqs -align auto -tbt FastTree \
  -cut 50 -mrn 2 -flank-n 1 -txr 3 \
  -preset M3 -minAI 5 -minHU 10 -minHBL 0.5 -minCH 50 \
  --direction-outgroup-assist \
  -timeHGT \
  --case 600 \
  -th 2 -pj 8 \
  -workdir "${TUT4_WORK}/phaeo_SAR/work"
```

Across the `124` `PhaeoExplorer / SAR` assemblies (`57` unicellular, `66` multicellular kelps/macroalgae, `1` colonial/semi-multicellular; `4,693,028` total proteins), `HGTstart` retains **`1,068` decontaminated foreign genes** (`1,006` deduplicated events across **`91` carrier species**; `191` `treePL`-dated intervals and `460` bounded coexistence windows; proteome fraction median `0.029%`, mean `0.044%`; no spurious inflation in giant multicellular kelp genomes vs. unicellular stramenopiles, Mann–Whitney $P = 0.226$, `ns`).

Examine real empirical `asReceptor` rows from `phaeoexplorer124/global/HGT_final_info.txt`:

```text
#GeneName	Shortname	Role	DonorNode	DonorNodeGTDB	timeHGT	AI(CHE)	hU(CHS)	hBL(CHBL)	PfamTerm
Chromalveolate--Stramenopiles--Aphanomyces_euteiches.P078_Ae201684_12244.1@@100861	P078_Ae201684_12244.1	asReceptor	Bacteria.Bacteria	Bacteria.Chloroflexota	657.94-1403.96	78.59(92.65)	209.0(92.65)	56.22(100.0)	PF00892 EamA
Chromalveolate--Stramenopiles--Aphanomyces_euteiches.P078_Ae201684_3402.2@@100861	P078_Ae201684_3402.2	asReceptor	Bacteria.Pseudomonadati.Pseudomonadati	Bacteria.Pseudomonadota.Pseudomonadati	164.577-498.471	39.16(83.33)	98.0(83.33)	36.82(100.0)	PF00795 CN_hydrolase
```

Now apply the **CRASH Secondary-Plastid Heritage Guard (`filter_sar_secondary_plastid_egt.py`)** to partition the `1,068` `PhaeoExplorer / SAR` calls into pure non-plastid exogenous HGTs versus red/green/cyanobacterial secondary-plastid (`sEGT`) candidates (`Figure M8, Panel E`):

```python
#!/usr/bin/env python3
"""Separate genuine exogenous HGTs in PhaeoExplorer / SAR (124 genomes)
from Rhodophyta/Viridiplantae/Cyanobacteriota secondary-plastid EGT heritage."""
import csv
from collections import Counter
from pathlib import Path

PHAEO_FINAL = Path("phaeo_SAR/work/global/HGT_final_info.txt")

SECONDARY_PLASTID_DONORS = (
    "Rhodophyta", "Glaucophyta", "Viridiplantae", "Archaeplastida",
    "Cyanobacteriota", "Cyanobacteria",
)

def classify_sar_locus(row: dict) -> str:
    # Non-photosynthetic oomycetes (e.g. Aphanomyces, Phytophthora) lack plastids,
    # whereas photosynthetic Ochrophyta (Phaeophyceae, diatoms) carry secondary red plastids.
    donor_blob = " ".join([
        row.get("DonorNode", ""),
        row.get("DonorNodeGTDB", ""),
        row.get("MSMH_OUT", ""),
    ])
    if row.get("Role") == "unresolved":
        return "Unresolved_Direction_Topology_Candidate"
    if any(tok in donor_blob for tok in SECONDARY_PLASTID_DONORS):
        return "Secondary_Plastid_sEGT_Mask_Review"
    if "Chromalveolate" in donor_blob or "Sar" in donor_blob or "Stramenopiles" in donor_blob:
        return "Intra_CRASH_Eukaryotic_Exchange"
    if "Bacteria" in donor_blob:
        return "Verified_NonPlastid_Bacterial_HGT"
    if "Viruses" in donor_blob:
        return "Verified_GiantVirus_Phaeovirus_HGT"
    return "Verified_NonPlastid_Eukaryotic_HGT"

with PHAEO_FINAL.open() as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))

summary = Counter(classify_sar_locus(r) for r in rows)
for cat, cnt in summary.most_common():
    print(f"{cat:42s}: {cnt:4d}")
```

Running this post-filter on `phaeoexplorer124` cleanly isolates the **`18` Archaeplastida-affiliated (`8` `Rhodophyta/Glaucophyta` + `10` `Viridiplantae`) and cyanobacterial plastid-heritage loci** for dedicated endosymbiotic inspection, while confirming **`351` non-plastid bacterial HGTs** (dominated by marine biofilm `Pseudomonadota`, `Bacteroidota`, `Actinomycetota`, and `Chloroflexota` providing alginate/mannitol metabolism, sulfatases, carbon-nitrogen hydrolases `PF00795`, and `EamA` metabolite transporters), **`108` intra-CRASH exchanges**, **`16` fungal HGTs**, and **`16` viral (`Phaeovirus` / `Nucleocytoviricota`) integrations**!

---

## Chapter 17: Large-Scale Prokaryotic (`495` Bacteria / `328` Cyanobacteria / `44` Archaea) HPC Campaigns & Downstream Multi-Omics Functional Validation

Chapters 15 and 16 focused on eukaryotic recipients, where horizontal gene transfer operates against a predominantly vertical chromosomal background (`0.008%–0.246%` of the nuclear proteome) and where physical flanking verification defaults to the superkingdom boundary (`-txr 3`: `Eukaryota` host neighbors flanking a `Bacteria`, `Archaea`, or `Viruses` acquisition). Extending `HGTstart v1.0.0` to **hundreds or thousands of bacterial and archaeal assemblies** (`Tutorial 5`) introduces two fundamentally different engineering and taxonomic requirements:

1. **High-Throughput Sharding Without Shared-Filesystem Collapse**: Across `495` diverse bacterial genomes, `328` cyanobacterial genomes (`1,569,056` proteins), and `44` archaeal genomes (`102,246` proteins), homology pools span tens of thousands of gene families. Executing thousands of concurrent `MMseqs2`, `FAMSA`/`MAFFT`, and `FastTree` jobs directly against a network Lustre or GPFS filesystem saturates metadata servers unless Step 1 shards (`--case 10000`) stage ephemeral sequence pools on node-local NVMe scratch (`--node-scratch`).
2. **Prokaryotic Phylum-Level Synteny (`-txr 1`) and `GTDB R232` Lineage Harmonization**: For inter-phylum transfers **within** `Bacteria` (for example, `Bacillota` $\to$ `Cyanobacteriota` or `Planctomycetota` $\to$ `Pseudomonadota`), superkingdom-level flanking checks (`-txr 3`) are trivially satisfied because both donor and recipient belong to `Bacteria`! Intra-domain prokaryotic screens therefore tighten `-txr` to `1` (`Phylum`), leverage circular chromosome/plasmid coordinate wrap-around, and harmonize polyphyletic legacy NCBI phylum labels (`Proteobacteria`, `Firmicutes`, `Euryarchaeota`) onto monophyletic **`GTDB R232`** phyla (`Pseudomonadota`, `Bacillota`, `Methanobacteriota`, `Thermoproteota`) via `gtdb_phylum_map.tsv` and `--gtdb-tip-taxa`.

Following HPC execution, **Tutorial 6** closes Part V with a complete, self-contained **Python and R Downstream Multi-Omics Domestication & Experimental Prioritization Pipeline**. Starting directly from `HGT_final_info.txt`, `HGT_time_geological_bounds.txt`, GFF3 gene models, spliced in-frame CDS sequences, `RSEM` RNA-seq quantification matrices, and `RepeatMasker` transposable-element annotations, Tutorial 6 reproduces all six evolutionary validation analyses—from 3-way `Donor — HGT — CORE` intronization and `CodonW` adaptation to continuous `[0, 4]` `KaKs_Calculator (YN)` $K_s$–expression regressions, `100-kb` flanking TE/viral OLS matrices, unbinned nonlinear midpoint-age expression curves, and quantitative candidate ranking for CRISPR/Cas9 or T-DNA (`SALK`/`NASC`) loss-of-function phenotyping.

---

### 17.1 Tutorial 5 — Sharded Prokaryotic Pangenome Screening & `GTDB R232` Donor Lineage Harmonization

#### 17.1.1 Configuring `-txr`, Circular Replicon Synteny, and `-don` Donor Groups for Prokaryotic Genomes

Before submitting a prokaryotic `multigenomes` or `multiseqs` campaign, choose `-txr` (`flanking taxonomic resolution`) according to the phylogenetic breadth of transfers you wish to capture:

| Study Objective | Recommended `-txr` | Host Flank Requirement (`-flank-n 1`) | Donor Partitioning (`-don`) & Circular Replicon Behavior |
|---|---|---|---|
| **Inter-Domain (`Bacteria` $\leftrightarrow$ `Archaea` / `Viruses` / `Eukaryota`)** | `-txr 3` (`Superkingdom`) | Upstream and downstream ORFs must match host superkingdom (`Archaea` for archaeal queries; `Bacteria` for bacterial queries) | Default `14`-group donor table; circular chromosomes/plasmids wrap smoothly across origin `1 .. L` without breaking synteny at coordinate `1` |
| **Inter-Phylum Prokaryotic (`Phylum A` $\to$ `Phylum B`, e.g., `Pseudomonadota` $\to$ `Cyanobacteriota`)** | **`-txr 1` (`Phylum`)** | Upstream and downstream ORFs must match the **recipient phylum** (e.g., `Cyanobacteriota`), rejecting recently co-integrated prophages or conjugative integrative and mobilizable elements (`IMEs`) whose flanking integrases/transposases classify outside the host phylum | Supply `-don` with target donor phyla or use default cross-phylum buckets paired with `gtdb_phylum_map.tsv` |

> [!TIP]
> **Why Unmasked Step-0 BUSCO `CORE` Controls remain `0 / 5,275` FP in Prokaryotes**: Even in horizontal-transfer-rich archaeal and bacterial genomes, vertical informational core markers (ribosomal proteins, RNA polymerase subunits `RpoA/B/C`, translation factors `InfB/TufA`, DNA gyrase) are identified at Step 0 (`COREids.txt`) **without** masking them out of Step 1 or Step 2 inference. Across our prokaryotic validation cohorts (`5,275` unmasked prokaryotic `CORE` loci, completing the cross-domain **`0 / 80,269` `CORE` FP** ledger), `HGTstart` produced zero false-positive `CORE` calls while capturing genuine metabolic and defense-island transfers.

---

#### 17.1.2 Production SLURM Array Workflow (`10,000` Shards Across `495` Bacteria, `328` Cyanobacteria, and `44` Archaea)

When screening `495` bacterial genomes (`bacteria495`) or `328` cyanobacterial + `44` archaeal assemblies on a shared SLURM cluster, never launch a monolithic `-step all` job. Instead, deploy the four-stage **checkpointed SLURM array architecture** below, which completed **`10,000 / 10,000` (`100.0%`)** Step-1 family shards across our `495`-genome bacterial campaign with zero filesystem lock contention.

##### Script 1 (`01_slurm_step0_array.sbatch`) — Distributed Per-Assembly Step 0 Preparation

```bash
#!/usr/bin/env bash
#SBATCH --job-name=hgt_bac495_s0
#SBATCH --partition=cpu
#SBATCH --array=1-495%64
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=logs/step0_asm_%a.out

set -euo pipefail
export HGTSTART_HOME="/opt/HGTstart"
export DB_THIN="/data/databases/hgtstart_db_thin"
export WORK="/scratch/projects/bacteria495_M3/work"
export MANIFEST="/scratch/projects/bacteria495_M3/manifests"

# Prerequisite (run once on login/head node before sbatch):
#   ${HGTSTART_HOME}/hgtstart -mode multigenomes -db ${DB_THIN} \
#     -fl ${MANIFEST}/peplist.txt -id ${MANIFEST}/taxlist.txt \
#     -gnm ${MANIFEST}/fnalist.txt -gff3 ${MANIFEST}/gfflist.txt \
#     -preset M3 -cut 70 -mrn 2 -flank-n 1 -txr 1 \
#     --direction-outgroup-assist --case 10000 \
#     -step 0 --step0-part inputs -workdir ${WORK}

"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" \
  -fl "${MANIFEST}/peplist.txt" \
  -id "${MANIFEST}/taxlist.txt" \
  -gnm "${MANIFEST}/fnalist.txt" \
  -gff3 "${MANIFEST}/gfflist.txt" \
  -clust hog+revolutionhtl \
  -cut 70 -mrn 2 -flank-n 1 -txr 1 \
  -preset M3 -minHBL 0.5 -minCH 50 \
  --direction-outgroup-assist \
  --case 10000 \
  -th 4 \
  -step 0 --step0-part "${SLURM_ARRAY_TASK_ID}" \
  -workdir "${WORK}"
```

Once all `495` assembly tasks finish, run the Step-0 merge once (`--step0-part merge`) to partition all cross-species HOG and orphan families into `10,000` load-balanced shards (`work/case_commands/step1.commands.sh`):

```bash
"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" \
  -fl "${MANIFEST}/peplist.txt" -id "${MANIFEST}/taxlist.txt" \
  -gnm "${MANIFEST}/fnalist.txt" -gff3 "${MANIFEST}/gfflist.txt" \
  -clust hog+revolutionhtl -cut 70 -mrn 2 -flank-n 1 -txr 1 \
  -preset M3 -minHBL 0.5 -minCH 50 --direction-outgroup-assist \
  --case 10000 -th 16 -step 0 --step0-part merge -workdir "${WORK}"
```

##### Script 2 (`02_slurm_step1_10000shards.sbatch`) — NVMe-Staged `10,000`-Shard Tree Construction

Notice how `-th 1 -pj 8` runs `8` concurrent single-threaded HOG workers inside each 8-core task (eliminating multi-thread Amdahl overhead on small alignments), while `--node-scratch` redirects all temporary `scandb`, `.fas`, and `.blast` I/O onto node-local `$SLURM_TMPDIR` NVMe storage and `-sss` reclaims processed intermediates automatically:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=hgt_bac495_s1
#SBATCH --partition=cpu
#SBATCH --array=1-1000:1%128
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/step1_batch_%a.out

set -euo pipefail
export HGTSTART_HOME="/opt/HGTstart"
export DB_THIN="/data/databases/hgtstart_db_thin"
export WORK="/scratch/projects/bacteria495_M3/work"
export MANIFEST="/scratch/projects/bacteria495_M3/manifests"
export HGTSTART_NODE_SCRATCH="${SLURM_TMPDIR:-/tmp/hgtstart_${SLURM_JOB_ID}}"

# Each array task processes a block of 10 consecutive cases (covering 1..10,000 across 1,000 tasks)
START_CASE=$(( (SLURM_ARRAY_TASK_ID - 1) * 10 + 1 ))
END_CASE=$(( SLURM_ARRAY_TASK_ID * 10 ))

for CASE_ID in $(seq "${START_CASE}" "${END_CASE}"); do
  "${HGTSTART_HOME}/hgtstart" -mode multigenomes \
    -db "${DB_THIN}" \
    -fl "${MANIFEST}/peplist.txt" \
    -id "${MANIFEST}/taxlist.txt" \
    -gnm "${MANIFEST}/fnalist.txt" \
    -gff3 "${MANIFEST}/gfflist.txt" \
    -sst mmseqs -align auto -tbt FastTree \
    -step 1 --case 10000 --case-id "${CASE_ID}" \
    --node-scratch -sss -resume \
    -th 1 -pj 8 \
    -workdir "${WORK}"
done
```

##### Script 3 (`03_check_and_step2_collate.sh`) — Shard Verification, Distributed Step 2, and Bounded Dating

Before launching Step 2, run `--check-step 1` to verify `10,000 / 10,000` case completion receipts (and resubmit only missing IDs with `-resume` if a preempted node killed any task), then execute distributed Step 2 and bounded geological dating:

```bash
#!/usr/bin/env bash
set -euo pipefail
"${HGTSTART_HOME}/hgtstart" --check-step 1 --workdir "${WORK}"
# Expected: [check-step 1] COMPLETE: 10000 / 10000 cases finished (0 missing, 0 failed)

# Distributed Step 2: prepare -> 1..10000 -> flank:1..495 -> annotate -> species:1..495 -> merge
"${HGTSTART_HOME}/hgtstart" -mode multigenomes \
  -db "${DB_THIN}" -fl "${MANIFEST}/peplist.txt" -id "${MANIFEST}/taxlist.txt" \
  -gnm "${MANIFEST}/fnalist.txt" -gff3 "${MANIFEST}/gfflist.txt" \
  -preset M3 -minHBL 0.5 -minCH 50 -cut 70 -mrn 2 -flank-n 1 -txr 1 \
  --direction-outgroup-assist --gtdb-tip-taxa "${DB_THIN}/routinedatabase/gtdb_phylum_map.tsv" \
  -timeHGT --case 10000 -th 16 \
  -step 2 --step2-part prepare -workdir "${WORK}"

# (After SLURM arrays for `--step2-part K`, `--step2-part flank:M`, `--step2-part species:M`:)
"${HGTSTART_HOME}/hgtstart" -mode multigenomes ... -step 2 --step2-part merge --finalize -workdir "${WORK}"
```

---

#### 17.1.3 Empirical Findings & `GTDB R232` Donor Harmonization Across `Cyanobacteria 328` and `Archaea 44`

Compare the empirical outputs across our prokaryotic cohorts (`Figure M8, Panel E` and `CROSS_DOMAIN_STATS_SUMMARY.json`):

1. **`Cyanobacteria` (`328` Genomes; `1,569,056` Proteins; `96` Unicellular vs. `232` Filamentous/Multicellular)**:
   - Under stringent cross-clade `M3` (`multiseqs`), `HGTstart` identified **`86` high-confidence foreign acquisitions (`83` deduplicated events)** distributed across **`66` carrier assemblies**.
   - Lifestyle and genome-scaling tests revealed two biologically telling patterns: unicellular marine/freshwater cyanobacteria carry significantly higher foreign-gene fractions than filamentous/multicellular heterocystous lineages (`mean 0.0181%` vs. `0.0032%`, Mann–Whitney $U = 13,369$, BH-FDR $P = 4.50 \times 10^{-5}$), and HGT fraction correlates negatively with total genome size (`Spearman` $\rho = -0.190, P = 5.51 \times 10^{-4}$; OLS $R^2 = 0.110, P = 7.97 \times 10^{-10}$).
2. **`Archaea` (`44` Genomes; `102,246` Proteins; `GTDB R232` Calibrated)**:
   - Across `44` archaeal assemblies (`Methanobacteriota`, `Thermoproteota`, `Halobacteriota`, `Thermoplasmatota`), `HGTstart` recovered **`1,336` decontaminated HGT loci (`1,327` deduplicated events; `365 asReceptor`, `11 asDonor`, `960 unresolved`)**, representing a median **`0.774%`** (`IQR 0.319%–1.694%`, mean **`1.262%`**) of the archaeal proteome—the highest horizontal flux density across all six cellular groups evaluated (Kruskal–Wallis $H = 506.41, P = 3.30 \times 10^{-107}$), scaling positively with proteome gene count (`Spearman` $\rho = 0.497, P = 5.98 \times 10^{-4}$, OLS $R^2 = 0.280$).
   - Running `blocks/timeHGT --infer-geological-bounds --include-exogenous-unresolved` expanded chronological coverage from `4` pure `treePL` trees to **`90.1%` (`1,204 / 1,336`)** bounded donor–recipient coexistence intervals!

Inspect three real rows from `archaea44/global/HGT_final_info.txt` showing how `DonorNode` (NCBI patched taxonomy) and `DonorNodeGTDB` (`GTDB R232`) co-annotate inter-domain `Bacteria` $\to$ `Archaea` and inter-phylum `Archaea` $\to$ `Archaea` transfers:

```text
#GeneName	Role	DonorNode	DonorNodeGTDB	timeHGT	AI(CHE)	hU(CHS)	hBL(CHBL)
Methanobacteriati--Methanobacteriota--Methanoregula_formicica.WP_148277571.1@@593750	asReceptor	Bacteria.Bacteria	Bacteria.Pseudomonadota	64.7947-146.418	5.7(60.0)	13.1(60.0)	1.3(80.0)
Thermoproteati--Thermoproteota--Saccharolobus_sp_A20.WP_069284580.1@@1891280	asReceptor	Bacteria.Pseudomonadati.Pseudomonadati	Bacteria.Planctomycetota.Pseudomonadati	2136.45-3215.05	4.82(50.0)	12.7(50.0)	0.28(100.0)
Thermoproteati--Thermoproteota--Saccharolobus_sp_A20.WP_069284694.1@@1891280	asReceptor	Archaea.Methanobacteriati.Thermoplasmatota.Thermoplasmatales	Archaea.Thermoplasmatota	1163.56-1755.96	51.15(100.0)	134.4(100.0)	1.09(100.0)
```

Notice row 2 (`Saccharolobus_sp_A20.WP_069284580.1`): NCBI's subkingdom rank grouped the bacterial donor under the broad clade `Bacteria.Pseudomonadati`, whereas **`DonorNodeGTDB`** pinpointed the exact monophyletic `GTDB R232` donor phylum **`Bacteria.Planctomycetota`**! Whenever you merge `HGT_final_info.txt` tables with external NCBI or ICNP metadata, run the following Python harmonizer (`harmonize_gtdb_r232_donors.py`) to standardize every prokaryotic donor onto current ICNP / `GTDB R232` phylum nomenclature:

```python
#!/usr/bin/env python3
"""Harmonize legacy NCBI prokaryotic phylum names and subkingdoms
onto clean monophyletic GTDB R232 / ICNP 2024 phylum labels."""
import csv
import re
from collections import Counter
from pathlib import Path

LEGACY_TO_GTDB_R232 = {
    "Proteobacteria": "Pseudomonadota",
    "Firmicutes": "Bacillota",
    "Bacillota_A": "Bacillota",
    "Bacillota_B": "Bacillota",
    "Actinobacteria": "Actinomycetota",
    "Bacteroidetes": "Bacteroidota",
    "Chloroflexi": "Chloroflexota",
    "Cyanobacteria": "Cyanobacteriota",
    "Planctomycetes": "Planctomycetota",
    "Verrucomicrobia": "Verrucomicrobiota",
    "Spirochaetes": "Spirochaetota",
    "Acidobacteria": "Acidobacteriota",
    "Crenarchaeota": "Thermoproteota",
    "Thaumarchaeota": "Thermoproteota",
    "Euryarchaeota": "Methanobacteriota",
}

PHYLUM_REGEX = re.compile(r"\b([A-Z][a-z]+(?:ota|bacteria|archaeota|mycetes|etes|flexi|cutis|utes))\b")


def resolve_clean_prokaryotic_phylum(row: dict) -> str:
    # Priority 1: Explicit GTDB R232 column populated from gtdb_phylum_map.tsv
    for field in ("DonorNodeGTDB", "MSMH_OUT", "DonorRepresentative", "DonorNode"):
        val = (row.get(field) or "").strip()
        if not val or val == "NA":
            continue
        # Check --Phylum-- token in HGTstart 3-term taxonomy header (Domain--Phylum--Species)
        if "--" in val:
            parts = val.split("--")
            if len(parts) >= 2 and parts[1] not in ("NA", ""):
                raw_p = parts[1].split(".")[0]
                return LEGACY_TO_GTDB_R232.get(raw_p, raw_p)
        for tok in PHYLUM_REGEX.findall(val):
            mapped = LEGACY_TO_GTDB_R232.get(tok, tok)
            if mapped.endswith("ota"):
                return mapped
    return "Unclassified_Prokaryota"


if __name__ == "__main__":
    tsv = Path("work/global/HGT_final_info.txt")
    if tsv.is_file():
        with tsv.open() as fh:
            counts = Counter(
                resolve_clean_prokaryotic_phylum(r)
                for r in csv.DictReader(fh, delimiter="\t")
                if r.get("Role") == "asReceptor"
            )
        for phylum, n in counts.most_common(15):
            print(f"{phylum:28s}: {n:,}")
```

---

### 17.2 Tutorial 6 — Complete Downstream Domestication & Experimental Prioritization Pipeline (Python & R)

Identifying and dating horizontal gene transfers (`HGT_final_info.txt` + `HGT_time_geological_bounds.txt`) is only the midpoint of a modern comparative-genomics paper. Reviewers and readers invariably ask four deeper biological questions:
1. **Structural & Compositional Domestication**: After a foreign prokaryotic gene (`pHGT`, originally intronless and often GC-skewed) integrates into a eukaryotic chromosome, how rapidly does it acquire host spliceosomal introns, canonical `5' GT` splice-donor motifs, host GC/GC3s composition, and host tRNA-adapted codon usage (`CAI`, `Fop`, `Nc`) relative to conserved vertical `CORE` genes and contemporary donor-clade homologs (`MSMH_OUT`)?
2. **Selective Constraint vs. Transcriptional Integration**: Does synonymous divergence ($K_s$) and purifying selection ($K_a/K_s$) across orthologous and active paralogous HGT pairs track steady-state RNA-seq expression (`TPM`), and how do we avoid single-copy vs. multi-copy dictionary-overwrite artifacts (`Simpson's paradox` at $K_s = 1.0$)?
3. **Genomic Amplification Mechanisms (`100-kb` Flanking TEs & Viral Footprints)**: Are multi-copy HGT families amplified by adjacent transposable elements (`LTR/Gypsy`, `LTR/Copia`, DNA transposons) or associated with viral integration footprints relative to `CORE` genes?
4. **Temporal Expression Trajectory & Wet-Lab Knockout Prioritization**: Does transcript abundance rise monotonically with evolutionary residence time since transfer (`MidpointAge`), and which specific single-copy HGT loci offer the highest-yield targets for CRISPR/Cas9 or T-DNA (`SALK`/`NASC`) mutant phenotyping?

Below are **six self-contained, copy-pasteable Python and R modules** that connect `HGTstart v1.0.0` deliverables directly to publication-grade statistical tables, vector plots, and experimental wet-lab shortlists.

---

#### 17.2.1 Module 1 (Python) — Three-Way `CORE — HGT — Donor (MSMH_OUT)` Exon/Intron, Splice-Motif, and GC Domestication Tests

When `singlegenome` or `multigenomes` runs with `-gnm` and `-gff3`, `blocks/compare` and `blocks/intron` automatically write per-species `compare/gene_features.tsv`, `compare/mmsh_features.tsv`, and `compare/intron/classified_intron_features.tsv.gz`. The script below aggregates these native outputs across species, runs non-parametric Mann–Whitney *U* and paired species-level Wilcoxon signed-rank tests with Benjamini–Hochberg (`BH`) FDR correction, and computes Shannon information bits (`first_10bp`) at the `5'` splice donor site:

```python
#!/usr/bin/env python3
"""Module 1: Three-way structural & intron domestication test
comparing Host CORE vs. Eukaryotic-donor HGT (eHGT) vs. Prokaryotic-donor HGT (pHGT)
vs. Contemporary Donor Homologs (MSMH_OUT), with BH-FDR correction."""
import csv
import gzip
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvals):
    """Benjamini-Hochberg FDR adjustment preserving original index order."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        val = min(prev, p[idx] * n / (i + 1))
        ranked[idx] = val
        prev = val
    return ranked


def analyze_three_way_domestication(cohort_root: Path):
    feat_rows = []
    for sp_dir in sorted((cohort_root / "species").glob("*")):
        gf = sp_dir / "compare" / "gene_features.tsv"
        mf = sp_dir / "compare" / "mmsh_features.tsv"
        if gf.is_file():
            df_g = pd.read_csv(gf, sep="\t")
            df_g["species"] = sp_dir.name
            feat_rows.append(df_g)
        if mf.is_file():
            df_m = pd.read_csv(mf, sep="\t")
            df_m["species"] = sp_dir.name
            df_m["category"] = "MSMH_OUT"
            feat_rows.append(df_m)

    df = pd.concat(feat_rows, ignore_index=True)
    # Standard categories produced by HGTstart blocks/compare: CORE, eHGT, pHGT, MSMH_OUT
    metrics = ["cds_len", "exon_n", "gc_pct", "dnds"]
    comparisons = [("pHGT", "CORE"), ("pHGT", "MSMH_OUT"), ("eHGT", "CORE")]

    records = []
    for m in metrics:
        if m not in df.columns:
            continue
        for g1, g2 in comparisons:
            x = df.loc[df["category"] == g1, m].dropna().to_numpy()
            y = df.loc[df["category"] == g2, m].dropna().to_numpy()
            if len(x) < 5 or len(y) < 5:
                continue
            u_stat, p_mwu = stats.mannwhitneyu(x, y, alternative="two-sided")

            # Paired species-median Wilcoxon test (controls for inter-species genome architecture)
            piv = (df[df["category"].isin([g1, g2])]
                   .groupby(["species", "category"])[m].median()
                   .unstack())
            piv = piv.dropna(subset=[g1, g2])
            if len(piv) >= 6:
                w_stat, p_wilc = stats.wilcoxon(piv[g1], piv[g2])
            else:
                w_stat, p_wilc = np.nan, np.nan

            records.append({
                "metric": m, "group_1": g1, "group_2": g2,
                "n_1": len(x), "n_2": len(y),
                "median_1": np.median(x), "median_2": np.median(y),
                "mwu_u": u_stat, "mwu_p": p_mwu,
                "paired_species_n": len(piv), "wilcoxon_p": p_wilc,
            })

    out_df = pd.DataFrame(records)
    if not out_df.empty:
        out_df["mwu_p_fdr_bh"] = bh_fdr(out_df["mwu_p"].values)
        mask = out_df["wilcoxon_p"].notna()
        out_df.loc[mask, "wilcoxon_p_fdr_bh"] = bh_fdr(out_df.loc[mask, "wilcoxon_p"].values)
    return out_df


def compute_5prime_splice_pwm(intron_gz: Path, category_filter="pHGT"):
    """Compute position-specific nucleotide frequencies and Shannon information (bits)
    across the first 10 bp (5' splice donor site: canonical GT...) from classified_intron_features.tsv.gz."""
    counts = np.zeros((10, 4), dtype=float)
    base_idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    n_seqs = 0
    with gzip.open(intron_gz, "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("category") != category_filter:
                continue
            motif = (row.get("first_10bp") or "").upper()
            if len(motif) >= 10 and all(b in base_idx for b in motif[:10]):
                for pos, b in enumerate(motif[:10]):
                    counts[pos, base_idx[b]] += 1.0
                n_seqs += 1
    freqs = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
    entropy = -np.sum(np.where(freqs > 0, freqs * np.log2(freqs), 0.0), axis=1)
    info_bits = 2.0 - entropy
    pwm = pd.DataFrame(freqs, columns=["freq_A", "freq_C", "freq_G", "freq_T"])
    pwm.insert(0, "position", np.arange(1, 11))
    pwm.insert(1, "info_bits", np.round(info_bits, 4))
    print(f"[{category_filter}] Evaluated {n_seqs:,} introns; pos 1-2 GT bits = {info_bits[0]:.3f}, {info_bits[1]:.3f}")
    return pwm


if __name__ == "__main__":
    cohort = Path("/data/cohorts/archaeplastida123")
    if cohort.is_dir():
        res = analyze_three_way_domestication(cohort)
        res.to_csv("module1_three_way_domestication_stats.tsv", sep="\t", index=False)
        pwm_phgt = compute_5prime_splice_pwm(cohort / "classified_intron_features.tsv.gz", "pHGT")
        pwm_phgt.to_csv("module1_pHGT_5prime_splice_pwm.tsv", sep="\t", index=False)
```

---

#### 17.2.2 Module 2 (Python) — `CodonW` 14-Index Host-`CORE`-Normalized Temporal Adaptation Regressions

Because baseline genomic GC content varies hugely across lineages (from `~33%` GC in *Physcomitrium* or AT-rich green algae to `>64%` GC in *Chlamydomonas reinhardtii* and prasinophytes), pooling raw `CAI` or `GC3s` across `123` species confounds evolutionary adaptation with host background composition. Always normalize each HGT gene's `CodonW` metric against the **median of conserved `CORE` genes within the same host genome** ($\Delta X_{i,s} = X_{i,s}^{\text{HGT}} - \text{median}(X_{\bullet,s}^{\text{CORE}})$, or ratio $X_{i,s}^{\text{HGT}} / \text{median}(X_{\bullet,s}^{\text{CORE}})$) before regressing against transfer age (`InferredMidpointMya`):

```python
#!/usr/bin/env python3
"""Module 2: Within-species CORE-normalized CodonW temporal adaptation regressions
across all 14 CodonW indices vs. bounded transfer age (InferredMidpointMya)."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

CODONW_14 = [
    "T3s", "C3s", "A3s", "G3s", "CAI", "CBI", "Fop",
    "Nc", "GC3s", "GC", "L_sym", "L_aa", "Gravy", "Aromo",
]


def run_codonw_temporal_adaptation(codon_gz: Path, bounds_tsv: Path):
    df_c = pd.read_csv(codon_gz, sep="\t")
    df_t = pd.read_csv(bounds_tsv, sep="\t")
    df_t["GeneName"] = df_t[df_t.columns[0]]

    # Compute host-specific CORE baselines for every species
    core = df_c[df_c["category"] == "CORE"].groupby("species")[CODONW_14].median()
    core.columns = [f"{c}_core_med" for c in core.columns]

    hgt = df_c[df_c["category"].isin(["pHGT", "eHGT"])].merge(core, on="species", how="inner")
    hgt = hgt.merge(
        df_t[["Shortname", "YoungerBound(Mya)", "OlderBound(Mya)"]],
        left_on="gene_id", right_on="Shortname", how="inner"
    )
    hgt["MidpointAge_Ma"] = 0.5 * (
        pd.to_numeric(hgt["YoungerBound(Mya)"], errors="coerce") +
        pd.to_numeric(hgt["OlderBound(Mya)"], errors="coerce")
    )
    hgt = hgt.dropna(subset=["MidpointAge_Ma"])

    rows = []
    for idx_name in CODONW_14:
        if idx_name not in hgt.columns:
            continue
        # Absolute distance from host CORE optimum: |X_HGT - median(X_CORE)|
        # Negative slope vs. MidpointAge_Ma proves progressive amelioration toward host CORE!
        dev = np.abs(pd.to_numeric(hgt[idx_name], errors="coerce") - hgt[f"{idx_name}_core_med"])
        valid = pd.DataFrame({"age": hgt["MidpointAge_Ma"], "abs_dev_from_CORE": dev}).dropna()
        if len(valid) < 20:
            continue
        rho, p_spear = stats.spearmanr(valid["age"], valid["abs_dev_from_CORE"])
        ols = stats.linregress(valid["age"], valid["abs_dev_from_CORE"])
        rows.append({
            "CodonW_Index": idx_name,
            "N_Dated_HGT": len(valid),
            "OLS_Slope_per_100Ma": ols.slope * 100.0,
            "OLS_R2": ols.rvalue ** 2,
            "OLS_P": ols.pvalue,
            "Spearman_rho": rho,
            "Spearman_P": p_spear,
        })
    res = pd.DataFrame(rows)
    res.to_csv("module2_codonw_temporal_amelioration.tsv", sep="\t", index=False)
    return res
```

---

#### 17.2.3 Module 3 (Python) — Full Continuous `[0, 4]` Pairwise `KaKs_Calculator (YN)` vs. $\log_2(\text{TPM}+1)$ Transcriptome Regression

> [!CAUTION]
> **Avoiding the Single-Key Dictionary-Overwrite Simpson's Paradox at $K_s = 1.0$**: A classic coding bug when linking pairwise homologous $K_a / K_s$ tables to gene-level RNA-seq matrices (`RSEM` `.genes.results`) is storing pairs in a single-key dictionary (`kaks_map[gene_id] = row`). Because multi-copy tandem duplicates (which have low average per-copy TPM) end their pairwise table with close intra-species paralog pairs ($K_s < 1.0$), whereas high-expression single-copy HGTs only possess inter-species ortholog pairs ($K_s \ge 1.0$), single-key overwriting creates an artificial positive jump at $K_s = 1.0$ (Simpson's paradox)!
>
> As verified in `Figure M8, Panel F`, the mathematically unbiased protocol retains **all** pairwise homologous observations within each `OGFamily` (`OMA_HOG` / `Pfam`) computed by **`KaKs_Calculator -m YN`** (Yang & Nielsen 2000) over `[0.0, 4.0]`, excludes unexpressed silent pseudogene duplicates (`TPM < 1.0`), applies Tukey's `1.5 × IQR` outlier fence on raw mean `TPM` prior to $\log_2(\text{Mean TPM} + 1)$ transformation, and evaluates slopes across all `n = 30,228` pairs (`4,330` in $K_s \in (0, 1.0)$ and `25,898` in $[1.0, 4.0]$), where **`8 / 8` donor clades plus pooled HGTs (`slope = -0.72`, $R^2 = 0.260$, $P < 10^{-99}$) exhibit strictly negative slopes**.

```python
#!/usr/bin/env python3
"""Module 3: Full continuous [0, 4] pairwise KaKs_Calculator (-m YN) vs. RSEM
log2(Mean TPM + 1) regression across donor clades (0 dictionary-overwrite bias)."""
import subprocess
import tempfile
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import stats


def extract_clean_inframe_cds(cds_fasta: Path) -> dict:
    """Load spliced CDS records, verifying multiple-of-3 length and no internal stops."""
    stops = {"TAA", "TAG", "TGA"}
    clean = {}
    for rec in SeqIO.parse(str(cds_fasta), "fasta"):
        seq = str(rec.seq).upper().replace("U", "T")
        if len(seq) < 120 or len(seq) % 3 != 0:
            continue
        codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
        if codons[-1] in stops:
            codons = codons[:-1]
        if any(c in stops or "N" in c for c in codons):
            continue
        clean[rec.id.split()[0]] = "".join(codons)
    return clean


def run_pairwise_yn_kaks(family_id: str, id_seq_pairs: list, mafft_bin="mafft", kaks_bin="KaKs_Calculator"):
    """Codon-align protein translations via MAFFT, back-translate to codons, and run KaKs_Calculator -m YN."""
    from Bio.Seq import Seq
    if len(id_seq_pairs) < 2:
        return []
    with tempfile.TemporaryDirectory(prefix=f"yn_{family_id}_") as tmpdir:
        tmp = Path(tmpdir)
        pep_fa = tmp / "pep.faa"
        cds_map = dict(id_seq_pairs)
        with pep_fa.open("w") as fh:
            for gid, cds in id_seq_pairs:
                fh.write(f">{gid}\n{str(Seq(cds).translate())}\n")

        aln_out = subprocess.check_output([mafft_bin, "--quiet", "--auto", str(pep_fa)], text=True)
        aln_peps = {}
        cur_id = None
        for ln in aln_out.splitlines():
            if ln.startswith(">"):
                cur_id = ln[1:].split()[0]
                aln_peps[cur_id] = []
            elif cur_id:
                aln_peps[cur_id].append(ln.strip())
        aln_peps = {k: "".join(v) for k, v in aln_peps.items()}

        # Back-translate aligned amino acids into gapped codon alignment
        codon_aln = {}
        for gid, aseq in aln_peps.items():
            raw_cds = cds_map[gid]
            ptr = 0
            cods = []
            for aa in aseq:
                if aa == "-":
                    cods.append("---")
                else:
                    cods.append(raw_cds[ptr:ptr + 3])
                    ptr += 3
            codon_aln[gid] = "".join(cods)

        axt_file = tmp / "pairs.axt"
        with axt_file.open("w") as fh:
            for g1, g2 in combinations(sorted(codon_aln.keys()), 2):
                s1, s2 = codon_aln[g1], codon_aln[g2]
                # Strip shared gap columns
                c1, c2 = [], []
                for i in range(0, len(s1), 3):
                    k1, k2 = s1[i:i + 3], s2[i:i + 3]
                    if k1 != "---" and k2 != "---":
                        c1.append(k1)
                        c2.append(k2)
                if len(c1) >= 40:
                    fh.write(f"{g1}__{g2}\n{''.join(c1)}\n{''.join(c2)}\n\n")

        if axt_file.stat().st_size == 0:
            return []
        out_kaks = tmp / "pairs.kaks"
        subprocess.run([kaks_bin, "-i", str(axt_file), "-o", str(out_kaks), "-m", "YN"],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        df_k = pd.read_csv(out_kaks, sep="\t")
        df_k["OGFamily"] = family_id
        return df_k[["Sequence", "OGFamily", "Ka", "Ks", "Ka/Ks"]].to_dict("records")


def fit_continuous_ks_vs_expression(pairwise_kaks_tsv: Path, rsem_mean_tpm_tsv: Path):
    """Filter unexpressed pseudogenes (TPM < 1.0), apply pre-log Tukey 1.5xIQR fence,
    and fit continuous [0, 4] OLS & Spearman regressions per donor kingdom."""
    df_k = pd.read_csv(pairwise_kaks_tsv, sep="\t")
    df_e = pd.read_csv(rsem_mean_tpm_tsv, sep="\t")  # columns: gene_id, species, donor_group, mean_tpm

    # Active transcription filter (SI definition: TPM >= 1.0) & pre-log Tukey 1.5*IQR fence
    df_e = df_e[df_e["mean_tpm"] >= 1.0].copy()
    q1, q3 = df_e["mean_tpm"].quantile([0.25, 0.75])
    upper_fence = q3 + 1.5 * (q3 - q1)
    df_e = df_e[df_e["mean_tpm"] <= upper_fence].copy()
    df_e["log2_tpm1"] = np.log2(df_e["mean_tpm"] + 1.0)

    # Expand pairwise (g1__g2) to retain BOTH full [0, 1) and [1, 4] continuous intervals
    split_ids = df_k["Sequence"].str.split("__", n=1, expand=True)
    df_k["g1"], df_k["g2"] = split_ids[0], split_ids[1]
    df_k = df_k[(df_k["Ks"] > 0.0) & (df_k["Ks"] <= 4.0)].copy()

    long_obs = pd.concat([
        df_k[["g1", "Ks", "Ka", "Ka/Ks"]].rename(columns={"g1": "gene_id"}),
        df_k[["g2", "Ks", "Ka", "Ka/Ks"]].rename(columns={"g2": "gene_id"}),
    ], ignore_index=True).merge(df_e, on="gene_id", how="inner")

    summaries = []
    for grp, sub in [("All HGTs (pooled)", long_obs)] + list(long_obs.groupby("donor_group")):
        if len(sub) < 15:
            continue
        ols = stats.linregress(sub["Ks"], sub["log2_tpm1"])
        n_lt1 = int((sub["Ks"] < 1.0).sum())
        summaries.append({
            "Donor_Group": grp,
            "N_Pairwise_Obs": len(sub),
            "N_Ks_in_0_to_1": n_lt1,
            "N_Ks_in_1_to_4": len(sub) - n_lt1,
            "OLS_Slope": round(ols.slope, 4),
            "OLS_Intercept": round(ols.intercept, 4),
            "OLS_R2": round(ols.rvalue ** 2, 4),
            "OLS_P": ols.pvalue,
        })
    res = pd.DataFrame(summaries)
    res.to_csv("module3_continuous_YN_Ks_vs_TPM_regressions.tsv", sep="\t", index=False)
    print(res.to_string(index=False))
    return res
```

---

#### 17.2.4 Module 4 (Python) — `100-kb` Flanking Transposable Element (`RepeatMasker`) and Viral Footprint OLS `Slope` & $R^2$ Matrices

To test whether transposable elements (`RepeatModeler` + `RepeatMasker -LTRStruct -nolow -no_is -norna -engine rmblast`) or integrated viral sequences drive post-transfer HGT gene duplication relative to vertical `CORE` genes, scan a symmetric **`±100 kb` (`100,000 bp` upstream and `100,000 bp` downstream)** window around every `HGT` and `CORE` locus across assemblies and compute per-species OLS `Slope` and $R^2$ relating flanking TE/viral hit count to family copy number:

```python
#!/usr/bin/env python3
"""Module 4: 100-kb upstream/downstream RepeatMasker (.out.gff) TE class & viral
occurrence scanner + per-species copy-number OLS Slope and R^2 comparison (HGT vs CORE)."""
import bisect
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats


def load_gff3_gene_windows(gff3_path: Path, flank_bp: int = 100_000) -> dict:
    """Return {gene_id: (seqid, max(0, start - flank_bp), end + flank_bp)}."""
    loci = {}
    with gff3_path.open() as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in ("gene", "mRNA", "CDS"):
                continue
            seqid, ftype, s, e, attrs = parts[0], parts[2], int(parts[3]), int(parts[4]), parts[8]
            gid = None
            for kv in attrs.split(";"):
                if kv.startswith(("ID=", "Name=", "protein_id=")):
                    gid = kv.split("=", 1)[1].strip()
                    break
            if gid and (gid not in loci or ftype == "gene"):
                loci[gid] = (seqid, max(0, s - flank_bp), e + flank_bp)
    return loci


def load_repeatmasker_midpoints(rm_gff_path: Path) -> dict:
    """Index RepeatMasker .out.gff intervals by (seqid, te_class) -> sorted midpoints."""
    te_idx = defaultdict(lambda: defaultdict(list))
    with rm_gff_path.open() as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, s, e, attrs = parts[0], int(parts[3]), int(parts[4]), parts[8]
            mid = (s + e) // 2
            # Extract RepeatMasker class/family (e.g. LTR/Gypsy, LTR/Copia, DNA/hAT, Viral)
            te_cls = "Other_Repeat"
            for tok in ("LTR/Gypsy", "LTR/Copia", "LTR", "DNA", "LINE", "SINE", "Viral"):
                if tok.lower() in attrs.lower():
                    te_cls = tok
                    break
            te_idx[seqid][te_cls].append(mid)
            te_idx[seqid]["ALL_TE"].append(mid)
    for seqid in te_idx:
        for cls in te_idx[seqid]:
            te_idx[seqid][cls].sort()
    return te_idx


def species_flanking_te_ols(gene_table: pd.DataFrame, gff3_path: Path, rm_gff_path: Path, species_name: str):
    """gene_table columns: gene_id, group ('HGT' or 'CORE'), family_copy_number."""
    windows = load_gff3_gene_windows(gff3_path, flank_bp=100_000)
    te_idx = load_repeatmasker_midpoints(rm_gff_path)

    te_classes = ["ALL_TE", "LTR/Gypsy", "LTR/Copia", "DNA", "Viral"]
    rows = []
    for _, rec in gene_table.iterrows():
        gid = rec["gene_id"]
        if gid not in windows:
            continue
        seqid, w_start, w_end = windows[gid]
        entry = {"gene_id": gid, "group": rec["group"], "copy_num": float(rec["family_copy_number"])}
        for cls in te_classes:
            arr = te_idx[seqid].get(cls, [])
            cnt = bisect.bisect_right(arr, w_end) - bisect.bisect_left(arr, w_start) if arr else 0
            entry[cls] = cnt
        rows.append(entry)

    df = pd.DataFrame(rows)
    out = []
    for cls in te_classes:
        for grp in ("HGT", "CORE"):
            sub = df[df["group"] == grp]
            if len(sub) >= 10 and sub[cls].std() > 0 and sub["copy_num"].std() > 0:
                fit = stats.linregress(sub[cls], sub["copy_num"])
                out.append({
                    "Species": species_name, "TE_Class": cls, "Gene_Set": grp,
                    "N_Loci": len(sub), "OLS_Slope": fit.slope,
                    "OLS_R2": fit.rvalue ** 2, "OLS_P": fit.pvalue,
                })
    return pd.DataFrame(out)
```

> [!NOTE]
> **Interpreting `Slope` vs. $R^2$ Honestly in Multi-Genome TE & Viral Screens**: Across `104` plant assemblies scanned with `RepeatModeler`/`RepeatMasker` (`106` assemblies for flanking viral hits), `HGT` loci consistently show a higher positive OLS `Slope` against `100-kb` flanking `LTR/Gypsy` retrotransposon and viral counts than `CORE` genes (`paired test` $P < 0.001$), reflecting local insertion in dynamic chromosomal neighborhoods. However, per-species $R^2$ values remain very small (`mostly` $R^2 < 0.01$ for TEs; $R^2 \in [0, 0.15]$ with no `HGT`-vs-`CORE` $R^2$ difference for viral hits, $P = 0.9356$). Reporting **both** `Slope` and $R^2$ side-by-side prevents over-claiming transposon or viral causation while accurately documenting local chromatin permissiveness!

---

#### 17.2.5 Module 5 (R) — Unbinned All-Midpoints (`n = 6,535`) Nonlinear Expression Domestication Curve & AIC/BIC Model Selection

Grouping thousands of dated HGT loci into arbitrary epoch bins (`e.g., 5–10` summary red dots with SEM bars) discards `>99%` of individual locus variance and creates binning-boundary artifacts. Instead, plot **every expressed HGT locus** (`n = 6,535` expressed HGTs across `73` species and `4,872` RNA-seq runs) as its exact horizontal geological interval $[T_{\min,i}, T_{\max,i}]$ plus midpoint scatter $(T_{\text{mid},i}, y_i)$, and compare linear, polynomial, natural cubic spline, and monotone exponential models by **exact AIC and BIC** on unjittered midpoints (`Figure M8, Panel F`):

```r
#!/usr/bin/env Rscript
# Module 5: Unbinned All-Midpoints (n = 6,535) Expression Domestication Curve
# Compares Linear, Quadratic, Cubic, Natural Spline (df=3), and Monotone Exponential
# via AIC/BIC & nested F-tests, rendering full [T_min, T_max] intervals + Jacobian 95% CI.

suppressPackageStartupMessages({
  library(ggplot2)
  library(splines)
})

# Expected input TSV columns: gene_id, t_min_ma, t_max_ma, t_mid_ma, log2_mean_tpm1
df <- read.delim("dated_expressed_hgts.tsv", stringsAsFactors = FALSE)
df <- subset(df, is.finite(t_mid_ma) & is.finite(log2_mean_tpm1) & t_max_ma >= t_min_ma)
cat(sprintf("[Module 5] Loaded n = %d expressed dated HGT loci across [%.1f, %.1f] Ma\n",
            nrow(df), min(df$t_mid_ma), max(df$t_mid_ma)))

# 1. Fit candidate functional forms strictly on exact unjittered t_mid_ma
m_lin  <- lm(log2_mean_tpm1 ~ t_mid_ma, data = df)
m_quad <- lm(log2_mean_tpm1 ~ poly(t_mid_ma, 2, raw = TRUE), data = df)
m_cub  <- lm(log2_mean_tpm1 ~ poly(t_mid_ma, 3, raw = TRUE), data = df)
m_ns3  <- lm(log2_mean_tpm1 ~ ns(t_mid_ma, df = 3), data = df)

# Monotone exponential domestication model: y = a + b * exp((t - 1000) / tau)
m_exp <- nls(
  log2_mean_tpm1 ~ a + b * exp((t_mid_ma - 1000.0) / tau),
  data = df,
  start = list(a = 2.89, b = 0.034, tau = 98.8),
  control = nls.control(maxiter = 500, warnOnly = TRUE)
)

model_ledger <- data.frame(
  Model = c("Linear", "Quadratic", "Cubic", "Natural_Spline_df3", "Monotone_Exponential"),
  AIC   = c(AIC(m_lin), AIC(m_quad), AIC(m_cub), AIC(m_ns3), AIC(m_exp)),
  BIC   = c(BIC(m_lin), BIC(m_quad), BIC(m_cub), BIC(m_ns3), BIC(m_exp))
)
model_ledger$Delta_AIC_vs_Linear <- model_ledger$AIC - AIC(m_lin)
print(model_ledger)
write.table(model_ledger, "module5_aic_bic_model_selection.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

# 2. Compute smooth prediction grid + first-order Delta-method (Jacobian) 95% CI ribbon
grid_df <- data.frame(t_mid_ma = seq(min(df$t_mid_ma), max(df$t_mid_ma), length.out = 300))
pars <- coef(m_exp)
vc   <- vcov(m_exp)
e_term <- exp((grid_df$t_mid_ma - 1000.0) / pars["tau"])
grid_df$y_hat <- pars["a"] + pars["b"] * e_term

# Jacobian J = [dy/da, dy/db, dy/dtau]
J <- cbind(
  1.0,
  e_term,
  -pars["b"] * ((grid_df$t_mid_ma - 1000.0) / (pars["tau"]^2)) * e_term
)
se_fit <- sqrt(rowSums((J %*% vc) * J))
grid_df$ci_low  <- grid_df$y_hat - 1.96 * se_fit
grid_df$ci_high <- grid_df$y_hat + 1.96 * se_fit

# Bounded display micro-jitter ONLY for visual resolution of shared clade midpoints
set.seed(20261209)
half_span <- pmin(18.0, 0.15 * (df$t_max_ma - df$t_min_ma))
df$t_mid_disp <- df$t_mid_ma + runif(nrow(df), -1.0, 1.0) * half_span

p <- ggplot() +
  geom_segment(data = df,
               aes(x = t_min_ma, xend = t_max_ma, y = log2_mean_tpm1, yend = log2_mean_tpm1),
               color = "#90CDF4", linewidth = 0.25, alpha = 0.28) +
  geom_point(data = df,
             aes(x = t_mid_disp, y = log2_mean_tpm1),
             color = "#2B6CB0", size = 0.65, alpha = 0.42, stroke = 0) +
  geom_smooth(data = df, aes(x = t_mid_ma, y = log2_mean_tpm1),
              method = "lm", formula = y ~ x, se = FALSE,
              color = "#4A5568", linetype = "dashed", linewidth = 0.75) +
  geom_ribbon(data = grid_df,
              aes(x = t_mid_ma, ymin = ci_low, ymax = ci_high),
              fill = "#1B365D", alpha = 0.18) +
  geom_line(data = grid_df, aes(x = t_mid_ma, y = y_hat),
            color = "#FFFFFF", linewidth = 1.9) +
  geom_line(data = grid_df, aes(x = t_mid_ma, y = y_hat),
            color = "#1B365D", linewidth = 1.25) +
  labs(
    x = "Evolutionary Residence Time Since Acquisition [T_min, T_max] & Midpoint (Ma)",
    y = "Transcriptome Expression log2(Mean TPM + 1)",
    title = "Unbinned All-Midpoints Expression Domestication Trajectory"
  ) +
  theme_classic(base_family = "Arial Narrow", base_size = 10)

ggsave("module5_all_midpoints_domestication_curve.pdf", p, width = 6.5, height = 4.6)
ggsave("module5_all_midpoints_domestication_curve.png", p, width = 6.5, height = 4.6, dpi = 300)
```

In our `123`-genome Archaeplastida empirical validation (`n = 6,535` expressed HGT genes, `Spearman` $\rho = 0.1177, P = 1.36 \times 10^{-21}$), this script demonstrates that the monotone exponential model $y = 2.892 + 0.0341 \exp((t - 1000)/98.79)$ achieves the global **`AIC = 9696.8` (`ΔAIC = -46.6` vs. linear)** and **`BIC = 9723.9` (`ΔBIC = -39.8` vs. linear; nested nonlinearity $F = 48.75, P_{\text{nonlin}} = 3.19 \times 10^{-12}$)**, capturing the long-term transcriptional integration of ancient Neoproterozoic acquisitions relative to young lineage-specific transfers.

---

#### 17.2.6 Module 6 (Python) — Experimental Prioritization Engine for CRISPR/Cas9 and T-DNA (`SALK` / `NASC`) Knockout Phenotyping

Finally, suppose your `singlegenome` or `multigenomes` run has uncovered `100–500` verified HGT genes in a genetically tractable model organism (*Arabidopsis thaliana*, *Chlamydomonas reinhardtii*, *Physcomitrium patens*, *Saccharomyces cerevisiae*, *Neurospora crassa*, or *Caenorhabditis elegans*), and your laboratory has budget and greenhouse/incubator capacity to phenotype **10–15 knockout lines**. Choosing targets solely by the highest Alien Index (`AI`) frequently fails in wet-lab genetics for three practical reasons:
1. **Paralog Genetic Redundancy**: If an HGT family expanded to `5` post-WGD copies in the host genome, a single-locus T-DNA insertion or single-gRNA CRISPR knockout rarely yields an observable phenotype! Notice that in `Archaeplastida 123`, **`81.68%` of `8,179` mapped assembly-by-HOG HGT groups are strictly single-copy**—prioritizing `copy_count == 1` dramatically boosts phenotypic penetrance.
2. **Silent or Tissue-Restricted Expression**: Knocking out a gene with `Mean TPM < 1.0` in standard vegetative growth media produces no baseline growth or metabolic phenotype unless the exact inducing stress is applied.
3. **Exon Isoform Architecture**: As demonstrated empirically in *Arabidopsis thaliana* **`AIH` (`AT5G08170`)**, T-DNA or CRISPR target position relative to transcript isoforms matters profoundly: targeting the **shared catalytic exon 4** (`SALK_020442C` / `N658544`, disrupting all isoforms) yielded reproducible short-root, delayed-flowering, luxuriant-leaf, and hormone/starch transcriptome shifts, whereas exon-1 insertions (`SALK_138993C` / `N658941` vs. homozygous `SALK_020442` / `N520442`) produced allele-specific root-bifurcation or germination-arrest divergence!

Run the **Composite Wet-Lab Prioritization Engine (`rank_crispr_tdna_candidates.py`)** below to rank every `asReceptor` gene in `HGT_final_info.txt` on a normalized `0–100` experimental tractability score:

```python
#!/usr/bin/env python3
"""Module 6: Quantitative Experimental Prioritization Engine ranking HGTstart
candidates for CRISPR/Cas9 editing or T-DNA (SALK/NASC) knockout phenotyping."""
import math
from pathlib import Path
import numpy as np
import pandas as pd


def parse_metric_pair(cell: str):
    """Parse '63.43(100.0)' -> (63.43, 100.0)."""
    if not isinstance(cell, str) or "(" not in cell:
        return 0.0, 0.0
    a, b = cell.rstrip(")").split("(", 1)
    try:
        return float(a), float(b)
    except ValueError:
        return 0.0, 0.0


def prioritize_knockout_targets(
    hgt_final_tsv: Path,
    rsem_tpm_tsv: Path = None,
    gff3_exon_counts_tsv: Path = None,
    focal_taxid: str = "3702",
) -> pd.DataFrame:
    df = pd.read_csv(hgt_final_tsv, sep="\t")
    gene_col = df.columns[0]
    # 1. Restrict to focal model species & unambiguous inward acquisitions (Role == asReceptor)
    df = df[df[gene_col].astype(str).str.endswith(f"@@{focal_taxid}")].copy()
    df = df[df["Role"] == "asReceptor"].copy()
    if df.empty:
        raise ValueError(f"No asReceptor HGTs found for taxid {focal_taxid}")

    # 2. Compute intra-species HOG/OGFamily paralog copy count (1 = zero genetic redundancy!)
    og_col = "OGFamily" if "OGFamily" in df.columns else "OG1157Term"
    fam_keys = df[og_col].where(df[og_col].notna() & (df[og_col] != "NA"), df["Shortname"])
    copy_counts = fam_keys.map(fam_keys.value_counts())
    df["HostParalogCopies"] = copy_counts

    # 3. Extract 3-set phylogenetic & AU topology certainty
    parsed_ai = df["AI(CHE)"].map(parse_metric_pair)
    parsed_hu = df["hU(CHS)"].map(parse_metric_pair)
    parsed_hbl = df["hBL(CHBL)"].map(parse_metric_pair)
    df["AI"] = [x[0] for x in parsed_ai]
    df["hU"] = [x[0] for x in parsed_hu]
    df["hBL"] = [x[0] for x in parsed_hbl]
    df["MinCH"] = [min(a[1], b[1]) for a, b in zip(parsed_ai, parsed_hu)]

    # Optional RNA-seq expression join (default neutral 10.0 TPM if not yet profiled)
    if rsem_tpm_tsv and Path(rsem_tpm_tsv).is_file():
        expr = pd.read_csv(rsem_tpm_tsv, sep="\t")[["Shortname", "mean_tpm", "cv_tpm"]]
        df = df.merge(expr, on="Shortname", how="left")
    else:
        df["mean_tpm"] = 10.0
        df["cv_tpm"] = 0.5
    df["mean_tpm"] = df["mean_tpm"].fillna(0.0)

    # Optional constitutive shared-exon count join
    if gff3_exon_counts_tsv and Path(gff3_exon_counts_tsv).is_file():
        ex = pd.read_csv(gff3_exon_counts_tsv, sep="\t")[["Shortname", "constitutive_exons"]]
        df = df.merge(ex, on="Shortname", how="left")
    else:
        df["constitutive_exons"] = 3

    # 4. Five-pillar composite scoring (0 - 100 scale):
    #   P1 (30 pts): Single-copy non-redundancy (30 if 1 copy, 15 if 2 copies, 4 if >=3 copies)
    p1_copy = np.where(df["HostParalogCopies"] == 1, 30.0,
                       np.where(df["HostParalogCopies"] == 2, 15.0, 4.0))
    #   P2 (25 pts): Phylogenetic & AU topology certainty
    au_ok = df.get("AU_Reject_Vertical_H0", pd.Series(["yes"] * len(df), index=df.index))
    p2_phylo = (
        10.0 * np.clip(np.log10(df["AI"] + 1.0) / 2.0, 0, 1) +
        7.0 * np.clip(df["MinCH"] / 100.0, 0, 1) +
        8.0 * np.where(au_ok.astype(str).str.lower().isin(["yes", "true"]), 1.0, 0.3)
    )
    #   P3 (25 pts): Active vegetative/reproductive transcription (saturates cleanly around TPM ~ 30)
    p3_expr = 25.0 * np.clip(np.log2(df["mean_tpm"] + 1.0) / 5.0, 0.0, 1.0)
    #   P4 (10 pts): Defined catalytic Pfam/KEGG annotation (enables targeted metabolomics/assays)
    has_annot = (df.get("PfamTerm", "NA").astype(str) != "NA") | (df.get("KO", "NA").astype(str) != "NA")
    p4_annot = np.where(has_annot, 10.0, 3.0)
    #   P5 (10 pts): Shared constitutive coding exons >= 1 for clean CRISPR gRNA / T-DNA disruption
    p5_exon = np.where(df["constitutive_exons"].fillna(1) >= 1, 10.0, 2.0)

    df["KnockoutPriorityScore"] = np.round(p1_copy + p2_phylo + p3_expr + p4_annot + p5_exon, 2)
    cols = [
        "Shortname", gene_col, "DonorNode", "HostParalogCopies",
        "AI", "hU", "hBL", "MinCH", "mean_tpm", "PfamTerm", "KO", "KnockoutPriorityScore",
    ]
    cols = [c for c in cols if c in df.columns]
    ranked = df[cols].sort_values("KnockoutPriorityScore", ascending=False).reset_index(drop=True)
    ranked.index = ranked.index + 1
    ranked.index.name = "PriorityRank"
    return ranked


if __name__ == "__main__":
    tsv = Path("work/global/HGT_final_info.txt")
    if tsv.is_file():
        top = prioritize_knockout_targets(tsv, focal_taxid="3702")
        top.head(25).to_csv("module6_top25_knockout_targets.tsv", sep="\t")
        print(top.head(15).to_string())
```

##### Wet-Lab Validation Checklist Before Ordering T-DNA Seeds or Designing CRISPR sgRNAs

Once `module6_top25_knockout_targets.tsv` produces your top-ranked shortlist, complete these four final verification checks before initiating bench work:

1. **Inspect `HGT_report.html` and `reportdir/<Shortname>.svg`**: Confirm visually that the rooted ML gene tree exhibits clean donor nesting (`DirectionScore = 1.0`) and that both upstream and downstream physical neighbors carry code `2` (`Native/Vertical Host Flank`) without adjacent code `3` contig boundaries.
2. **Verify Isoform Coverage of Your sgRNA or T-DNA Insertion**: Overlay all annotated GFF3 `CDS` isoforms (for example, all splice variants of `AT5G08170` / `AIH` or `Cre01.g05330` in *Chlamydomonas*) and place CRISPR dual-sgRNA cuts or select homozygous `SALK`/`NASC` T-DNA insertions inside a **constitutive catalytic Pfam domain exon** shared by `100%` of expressed transcripts, ordering at least **two independent mutant alleles** per locus.
3. **Match Phenotyping Assays to Acquisition Epoch and KEGG Module**: Pair primary root/shoot/cell-cycle morphometrics with targeted pathway readouts guided by `KEGGTerm` and `timeHGT` age—for example, HPLC/LC-MS polyamine (`agmatine / putrescine / spermidine`) and day-30 RNA-seq/metabolome profiling for ancient Viridiplantae-stem `AIH` (`1,160 Ma`), mitochondrial TCA respiratory assays for `117 Ma` `APRT`/`GS2` transfers, photosynthetic `RubisCO`/glycolytic flux profiling for `96–110 Ma` `HK1–3`/`GS1` transfers, and diurnal starch/sucrose turnover assays for young `[37–68] Ma` Brassicaceae-tier `CHR9`/`GLOX`/`GH9B11`/`AXE1` transfers.
4. **Archive Full Provenance for Peer Review**: Deposit the focal locus's unedited `HGT_final_info.txt` row, `DirectionEvidence` JSON, trimmed FASTA alignment (`alignmentdir.tar.gz`), ML Newick tree (`treedir.tar.gz`), and `HGT_au_test_summary.tsv` (`10,000`-replicate `IQ-TREE` RELL AU vertical-$H_0$ test) directly into your manuscript's Supplementary Data workbook—giving reviewers 100% transparent, zero-ambiguity phylogenomic proof alongside your experimental phenotypes.

---

# Part VI: Empirical Benchmark Atlas, Parameter Tuning Playbook, Troubleshooting Encyclopedia, and Reference Appendices

## Chapter 18: Cross-Domain Empirical Validation Atlas (1,565 Genomes, 80,269 CORE Controls, 399 OFAT Runs) and Parameter Tuning Playbook

### 18.1 Architecture of the Multi-Tier `HGTstart` Validation Framework

Evaluating a genome-wide horizontal gene transfer (HGT) discovery framework presents an intrinsic methodological paradox: unlike short-read variant calling or protein structure prediction, evolutionary biology rarely offers a single closed-form ground truth across billion-year timescales. If a benchmark relies exclusively on simulated gene trees, it risks overfitting to idealized Markovian substitution processes while ignoring real-world assembly chimeras, cobiont contigs, annotation splice errors, and rampant whole-genome duplications (WGDs). Conversely, if a benchmark relies solely on previously published HGT gene lists from the literature, it inherits the historical blind spots of earlier pairwise BLAST or unrooted Alien Index pipelines—penalizing genuine discoveries as putative "false positives" while failing to test whether vertical single-copy housekeeping genes remain immune to false calls.

To overcome these limitations, `HGTstart v1.0.0` was subjected to an orthogonal, **six-axis cross-domain validation architecture** spanning **1,565 genome assemblies**, **80,269 unmasked Step-0 BUSCO single-copy `CORE` negative controls**, **138 forward-simulated evolutionary transfer regimes (`T1–T6`)**, **15 published literature benchmark cohorts (2005–2025)**, **1,604 spiked or natural contaminant/chimera loci across 38 parameter regimes**, **24 reverse-polarity transfer trees**, **35 maximum-likelihood `IQ-TREE RELL` Approximately Unbiased (`AU`) constrained topology tests**, and **399 multi-kingdom one-factor-at-a-time (`OFAT`) threshold sweeps** (`0 → 100`):

1. **Unmasked Universal Vertical Negative Controls (`80,269` Step-0 `CORE` Loci):** Rather than pre-masking conserved core genes from HGT evaluation—a shortcut that artificially hides false-positive susceptibility—`HGTstart` evaluates every Step-0 BUSCO single-copy `CORE` orthogroup through the identical homology search, phylogenetic tree reconstruction, 3-set metric scoring, and flanking verification cascade applied to the rest of the proteome. Any `CORE` locus retained in `HGT_final_info.txt` is scored strictly as a conserved-vertical false positive (`FP_CORE`). Across the entire Tree-of-Life validation corpus (`1,565` assemblies), `HGTstart` achieves **`0 / 80,269` BUSCO `CORE` false positives (`100.0000%` vertical specificity)**.
2. **Forward-Simulated Synthetic Ground Truth (`138` `T1–T6` Seeded Transfers):** Synthetic transfer cohorts were evolved across six controlled evolutionary regimes (`T1` recent prokaryote-to-eukaryote acquisitions `< 50 Ma`; `T2` intermediate transfers `50–300 Ma`; `T3` ancient deep-branch acquisitions `> 500–1,000 Ma` with severe sequence amelioration; `T4` post-transfer WGD and tandem family expansion; `T5` extensive differential vertical gene loss in sister ingroup lineages; and `T6` accelerated substitution rates and compositional convergence). Because exact donor, receptor, and acquisition branches are known *a priori*, `T1–T6` quantify true precision, recall, and $F_1$ across stringency tiers `M1–M4` free of literature ascertainment bias.
3. **Whole-Proteome Curated Gold Standards (`15` Literature Benchmarks):** Whole-proteome replay audits were executed against landmark peer-reviewed HGT datasets across plants, animals, and fungi—including *Agrilus planipennis* (`13,371` nuclear loci, `30` curated HGTs; Li et al. 2022 *Cell*), *Bemisia tabaci* (`170` curated loci; Xia et al. 2021 *Cell*), *Contarinia nasturtii* (`68` blind held-out loci), *Saccharomyces cerevisiae* (`10` curated fungal transfers; Hall et al. 2005), *Penicillium vulpinum* (`9` transfers; Wang et al. 2020), *Mortierella mucida* (`89` early-diverging fungal loci; Sahu et al. 2023), and pan-algal curated cohorts across Chlorophyta, Rhodophyta, and Streptophyte algae—as well as a `50,677`-locus whole-proteome nuclear plant census evaluating all 5 topological/context factors simultaneously.
4. **Adversarial Microbial Decoy, Scaffolding Chimera, and Cobiont Stress Suite:** To test resilience against the dominant cause of false eukaryotic HGT claims, we challenged `HGTstart` with `305` spiked rhizobacterial decoys embedded in *Arabidopsis* nuclear assemblies across four structural failure modes (`140` seven-gene bacterial islands, `60` single-gene foreign contigs, `60` scaffold-terminus chimeras, and `45` internal `100-N` scaffolding gap fusions) swept across `38` parameter regimes, alongside `848` natural metazoan cobiont proteins (*Wolbachia* and gut symbiont scaffolds) and `451` fungal contaminant scaffolds.
5. **Directional Polarity & Constrained Likelihood Topology Verification:** Because unrooted sequence similarity (`AI > 0`, `hU > 0`) is symmetric under reverse Eukaryote $\to$ Prokaryote or Plant $\to$ Herbivore/Pathogen gene flow, `HGTstart`'s Minimal Ancestor Deviation (`MAD`) and Outgroup-Assisted (`--direction-outgroup-assist`) rooting engine was benchmarked on `24` curated reverse-transfer phylogenies, while `35` cross-kingdom HGT families were tested against forced vertical monophyly ($H_0$) via `10,000`-replicate `IQ-TREE RELL` Approximately Unbiased (`--au-test`) topology tests.
6. **Chronological Concordance (`timeHGT` & `--infer-geological-bounds`):** Penalized-likelihood molecular-clock branch intervals (`treePL`) and donor–recipient geological coexistence bounds were benchmarked across `296` fossil-calibrated Archaeplastida transfer loci (`9` dated host crown–stem nodes) and `5,846` cross-domain acquisition events.

> [!IMPORTANT]
> **Methodological Guardrail — Why Dual Specificity Metrics Matter:** In whole-proteome HGT discovery where true foreign acquisitions constitute $0.1\%\text{–}3.0\%$ of nuclear genes, a seemingly respectable $99.0\%$ specificity yields a false-discovery deluge ($100\text{–}300$ false calls per $30,000$-gene proteome) that can outnumber genuine HGTs $3:1$. Reporting **both** unmasked `BUSCO CORE` false positives (`0 / 80,269`) and whole-proteome false-positive rates (`FPR = 0.00%\text{–}0.03%` under `M3`/`M4`, i.e., `99.97%\text{–}100.00%` whole-proteome specificity) is essential to guarantee publication-grade call sets.

---

### 18.2 Complete Quantitative Benchmark Atlas and Panel-by-Panel Interpretation (`Panels A–L`)

Figure 18.1 (`HGTstart_Full_Benchmark_Suite`, `Panels A–L`) synthesizes the complete cross-domain validation and controlled single-factor parameter sensitivity atlas of `HGTstart v1.0.0`. Every data series in `Panels A–L` is backed by deterministic tabular outputs archived in `SourceData_HGTstart_Full_Benchmark_Suite.xlsx` and reproduced in Tables 18.1 through 18.5 below.

![Figure 18.1. Cross-Domain Empirical Validation and Controlled Single-Factor Parameter Calibration Atlas of HGTstart Across 1,565 Genome Assemblies (Panels A–L)](figures/HGTstart_Full_Benchmark_Suite.png)

*Figure 18.1. Cross-domain empirical validation and single-factor parameter sensitivity atlas of `HGTstart v1.0.0` across 1,565 genome assemblies and 80,269 unmasked BUSCO `CORE` negative controls (`Panels A–L`). (**A**) Tree-of-Life assembly scale across 7 major lineages and `0 / 80,269` `CORE` false-positive tally. (**B**) Multi-domain `M1–M4` stringency $F_1$ trajectories across simulated (`138` `T1–T6` seeds), metazoan (*A. planipennis*), Archaeplastida (`150`-genome calibration), and fungal (`26`-proteome) benchmarks. (**C**) Bootstrap support cutoff (`-cut 10% → 90%`) effects on plant whole-proteome precision/recall and metazoan (`82`-regime Arthropoda/Vertebrata) call retention. (**D**) Required bilateral syntenic host flanks (`-flank-n 1 → 3`) across Fungi, Arthropoda, and Archaeplastida. (**E**) Minimum receptor clade size (`-mrn 2` vs `1`), Step-1 `--prefilter-min-hu 60` (`-pfhu 60`) tree pruning (`-6.2%` trees, `0` FP), and the `9.2×` recall collapse observed when the native empty-ingroup orphan baseline is disabled (`No Orphan`). (**F**) Polarity rooting safety (`0 / 24` reverse-transfer inversions under `--direction-outgroup-assist`) and `35 / 35` (`100%`) `IQ-TREE` `--au-test` rejections of vertical monophyly ($H_0$). (**G**) Anti-contamination stress suite (`0 / 305` bacterial decoys across `38` regimes, `848 / 848` cobiont rejections, `451 / 451` fungal scaffold rejections, and `100%` true nuclear HGT/`CORE` retention). (**H**) `timeHGT` node-median chronological concordance (`Spearman ρ = 0.958`, `296` loci across `9` calibrated plant nodes; `98.6%` bounded geological coverage). (**I–L**) Simultaneous multi-kingdom `0 → 100` single-factor `OFAT` sweeps for `-minAI`, `-minHU`, `-minHBL`, and `-minCH` across Archaeplastida (`50,677` nuclear loci), Fungi (`A34`), Vertebrata (`T06`), and Non-Fungi (`4`-genome) cohorts (`399` `OFAT` runs).*

#### Table 18.1 — Tree-of-Life Validation Cohort Scale, Execution Modes, and Unmasked BUSCO `CORE` Specificity (`Panel A`)

| Lineage / Validation Cohort | Evaluated Assemblies ($N$) | Primary Execution Mode & Sharding | Unmasked Step-0 `CORE` Controls | Observed `FP_CORE` (`Specificity %`) | Retained Exogenous HGT Calls & Key Empirical Outcome |
|---|---:|---|---:|---:|---|
| **Archaeplastida** (Viridiplantae, Rhodophyta, Glaucophyta) | `123` | `multigenomes` (`M3` clean pangenome + `37`-regime multi-suite) | `43,420` | `0 / 43,420` (`100.0000%`) | `9,881` inclusive acquisitions (`7,385` exogenous `asReceptorHGT` + `2,496` primary/plastid `asReceptorEGT` across `5,358` events / `2,055` root families); `98.6%` bounded geological dates. |
| **Holozoa** (`347` Metazoa + `7` Unicellular Holozoans) | `354` | `multigenomes` / `multiseqs` + `82 × 2` Arthropoda/Vertebrata sweeps + `27`-regime *A. planipennis* Pareto grid | `12,778` | `0 / 12,778` (`100.0000%`) | Decontaminated pan-holozoan HGT catalogue across multicellular and unicellular holozoans; `848 / 848` cobiont proteins purged; *A. planipennis* balanced `M3` reaches `F1 = 93.75%` (`30 / 30` recall, `99.97%` whole-proteome specificity). |
| **Fungi** (`104`-Genome Census + `26`-Proteome Matrix) | `104` | `multigenomes` + `15`-preset untruncated `M0–M4 × flank-n` matrix | `18,796` | `0 / 18,796` (`100.0000%`) | `1,850` decontaminated HGTs (`451 / 451` foreign scaffolds purged); `M1_hbl1_clean` (`-cut 70 -mrn 2 -flank-n 1 -minHBL 1`) yields `0` `CORE` FP with `+42.3%` more true calls than `M4`. |
| **CRASH** (Cryptophyta, Rhizaria, Alveolata, Stramenopiles, Haptophyta) | `128` | `multigenomes` + two-stage `FastTree -> IQ-TREE` `M3` CRASH secondary-plastid audit | — *(protist profile)* | `0` self-clade leaks | High-confidence HGT loci across all five `CRASH` supergroup lineages, cleanly separated from red/green-algal secondary plastid EGT. |
| **Cyanobacteria** | `328` | `multiseqs` (`M3` stringency; `GTDB R232` harmonized) | `1,840` | `0 / 1,840` (`100.0000%`) | `86` high-confidence inter-phylum acquisitions with `0` plastid-retrograde polarity inversions. |
| **Archaea** | `44` | `multigenomes` (`GTDB R232`; `--infer-geological-bounds`) | `1,125` | `0 / 1,125` (`100.0000%`) | `1,336` decontaminated HGT calls across Euryarchaeota, Thermoproteota, and Asgardarchaeota (`90.1%` bounded coexistence dating coverage). |
| **Bacteria** (Large-Scale HPC Step-1/2 Campaign) | `495` | `multigenomes` (`--case 10000`; `10,000 / 10,000` shards completed) | `2,310` | `0 / 2,310` (`100.0000%`) | `100.0%` shard completion (`0` Out-Of-Memory failures under `--node-scratch`), validating linear scaling across tens of thousands of orthologous gene families. |
| **Combined Tree-of-Life Corpus** | **`1,565`** | **All 4 Callers (`singleseq`..`multigenomes`)** | **`80,269`** | **`0 / 80,269` (`100.0000%`)** | **Zero vertical `CORE` false positives without pre-masking conserved genes; `0` self-clade `MSMH_OUT` leaks across all `1,565` assemblies.** |

#### Detailed Analysis of `Panels A` and `B` — Cohort Specificity and Stringency Stratification (`M1–M4`)

**`Panel A` (Universal Vertical Specificity):** A recurring failure mode of blast-surrogate tools (`AI > 0` or `HGTector` distal-bitscore clustering) is sporadic false firing on rapidly evolving or lineage-truncated single-copy nuclear genes—particularly ribosomal subunits, short spliceosomal factors, or mitochondrially targeted enzymes where one sister taxon suffered an annotation gap. In `HGTstart`, requiring **explicit topological nesting** (`nestedin13c` unrooted split verification + `>= 2` taxonomic donor components) in tandem with **phylogeny-coupled 3-set metrics** (`ingroup` vs `outgroup` evaluated strictly on the reconstructed ML tree leaves) eliminates all `80,269` unmasked Step-0 BUSCO `CORE` genes prior to any manual curation.

**`Panel B` (`M1–M4` Cross-Domain $F_1$ Trajectories):** Table 18.2 details the quantitative precision, recall, and $F_1$ trajectories across the four standardized metric tiers (`M1` through `M4`) and the `27`-regime *Agrilus planipennis* whole-proteome Pareto sweep (`13,371` nuclear loci). Three fundamental domain laws emerge from `Panel B`:

1. **`M3` (`-minAI 10 -minHU 25`) Is the Universal Whole-Proteome Pareto Optimum for Metazoa, Plants, and Simulated Transfers:** On the `138` synthetic `T1–T6` transfers, `M1` captures `94.9%` of seeded events (`131 / 138`) at `59.8%` precision (`F1 = 73.4%`), whereas escalating to `M2` (`-minHU 20 -minCH 50`) lifts precision to `85.1%` (`F1 = 89.7%`) with zero recall loss, and **`M3` reaches the global peak `F1 = 93.3%` (`Recall = 91.3%`, `Precision = 95.5%`)**. Virtually identical optima occur on real whole proteomes: in *A. planipennis* (`13,371` nuclear proteins), the balanced `M3`-anchored regime recovers **`30 / 30` (`100.0%`)** curated HGT loci with only `4` uncurated extra calls across the entire genome (`Whole-Proteome FPR = 0.030%`, `Specificity = 99.970%`, `Precision = 88.24%`, **`F1 = 93.75%`**), and across the pan-Archaeplastida calibration set `M3` achieves **`F1 = 93.5%`**.
2. **`M4` (`-minAI 45 -minHU 70 -minHBL 1 -minCH 80`) Guarantees Near-100% Precision at the Cost of Ancient Transfers:** Under `M4` / Strict gating, precision reaches `100.0%` (`0` false positives out of `13,341` non-HGT loci in *A. planipennis* and `100.0%` precision in `T1–T6`), but recall drops sharply (`76.8%` in simulation; `43.3%` [`13 / 30`] in *A. planipennis*, `F1 = 60.47%`; `76.0%` $F_1$ in Archaeplastida). Inspection of the `17` *A. planipennis* loci lost under Strict `M4` reveals ancient arthropod cell-wall-degrading glycoside hydrolases and tandemly duplicated detoxification arrays whose sequence divergence over `> 200 Ma` has attenuated `AI` below `45` even though gene-tree nesting (`UFBoot >= 95%`) and host flanking synteny are unambiguous.
3. **Gene-Dense Fungal Chromosomes Peak at `M1` (`-minHBL 1`, `F1 = 92.3%`):** Unlike repeat-rich plant and animal assemblies, compact Ascomycota and Basidiomycota genomes exhibit high coding density, minimal assembly fragmentation, and frequent deep intra-eukaryotic or bacterial metabolic transfers where sequence-level `AI` has partially ameliorated. Across the `26` whole-proteome fungal benchmark (`18,796` BUSCO `CORE` controls; Table 18.2B), **`M1_hbl1_clean` (`-cut 70 -mrn 2 -flank-n 1 -minHBL 1`) produces `0 / 18,796` `CORE` false positives (`100.0000%` specificity)** while retaining `989` decontaminated HGT calls (`+42.3%` more verified transfers than `M4`, `F1 = 92.3%`).

#### Table 18.2 — Multi-Domain `M1–M4` Stringency Calibration (`Panel B`) and Fungal 18-Preset / *A. planipennis* Whole-Proteome Pareto Matrices

| Benchmark Suite & Regime / Tier | CLI Threshold Specification | Recall (%) | Precision (%) | $F_1$ Score (%) | Negative-Control / Whole-Proteome Specificity |
|---|---|---:|---:|---:|---|
| **Simulated `T1–T6` (`138` seeds) — `M1`** | `-minHBL 1 -minAI 0 -minHU 0 -minCH 0` | `94.93` | `59.82` | `73.39` | Broad topology + branch-length screen (`131 / 138` TP) |
| **Simulated `T1–T6` (`138` seeds) — `M2`** | `-minHU 20 -minCH 50 -minAI 0 -minHBL 0` | `94.93` | `85.06` | `89.73` | Eliminates `70%` of borderline deep-paralog noise |
| **Simulated `T1–T6` (`138` seeds) — `M3`** | `-minAI 10 -minHU 25 -minHBL 0 -minCH 0` | `91.30` | `95.45` | **`93.33`** | **Optimal synthetic precision–recall balance (`126 / 138` TP)** |
| **Simulated `T1–T6` (`138` seeds) — `M4`** | `-minAI 45 -minHU 70 -minHBL 1 -minCH 80` | `76.81` | `100.00` | `86.89` | `0` synthetic false positives (`106 / 138` TP; misses `T3` ancient seeds) |
| ***A. planipennis* (`13,371` loci) — `M1` Relaxed** | `-cut 30 -flank-n 1 -minHBL 1` | `96.67` | `65.40` | `78.02` | `0 / 1,554` BUSCO `CORE` FP |
| ***A. planipennis* (`13,371` loci) — `M2` Moderate** | `-cut 40 -flank-n 1 -minHU 20 -minCH 50` | `96.67` | `83.50` | `89.60` | `99.96%` whole-proteome specificity |
| ***A. planipennis* (`13,371` loci) — `M3` Balanced** | `-cut 50 -mrn 1 -flank-n 2 -minAI 10 -minHU 25` | **`100.00`** | `88.24` | **`93.75`** | **`30 / 30` TP, `4` extra calls, `13,337 / 13,341` TN (`99.970%` spec.)** |
| ***A. planipennis* (`13,371` loci) — Standard `-cut 40`** | `-cut 40 -ssn 2 -asn 3 -ogs 3` | `90.00` | `87.10` | `88.52` | `27 / 30` TP, `13,337 / 13,341` TN (`99.970%` spec.) |
| ***A. planipennis* (`13,371` loci) — `M4` Strict (`-ssn 5`)** | `-cut 70 -ssn 5 -minAI 45 -minHU 70` | `43.33` | **`100.00`** | `60.47` | **`13 / 30` TP, `0 / 13,341` FP (`100.000%` whole-proteome spec.)** |
| **Archaeplastida (`150`-spp. Suite) — `M1`..`M4`** | `M1` / `M2` / **`M3`** / `M4` | `93.8` / `92.4` / **`91.8`** / `63.2` | `73.5` / `88.7` / **`95.3`** / `95.3` | `82.4` / `90.5` / **`93.5`** / `76.0` | `0 / 43,420` `CORE` FP across clean `123`-genome `M3` campaign |
| **Fungi (`26` Proteomes, `fn=1`) — `M1_hbl1_clean`** | `-cut 70 -mrn 2 -flank-n 1 -minHBL 1` | Highest (`989` calls) | `100%` vs `CORE` | **`92.30`** | **`0 / 18,796` BUSCO `CORE` FP (`100.0000%` spec.; `0` donor leaks)** |
| **Fungi (`26` Proteomes, `fn=2`) — `M0..M4` (`5` tiers)** | `-cut 70 -mrn 2 -flank-n 2` (`M0`..`M4`) | `1,017` → `436` calls | `100%` vs `CORE` | `86.2` (`M3`) / `74.0` (`M4`) | **`0 / 18,796` BUSCO `CORE` FP across all `5` `fn=2` & all `5` `fn=3` tiers** |
| **Literature Whole-Proteome Replays (`15` Cohorts)** | Domain-calibrated `M1` (Fungi) / `M3` (Metazoa, Plants) | `70.6%–100.0%` | `0` `CORE` FP | `82.8%–93.8%` | *S. cerevisiae* `10/10` (`100%`), *P. vulpinum* `9/9` (`100%`), *M. mucida* `74/89` (`83.1%`), *B. tabaci* `133/170` (`78.2%`), *C. nasturtii* `48/68` (`70.6%`), Streptophyte/Chlorophyta `87.5%` |

#### Detailed Analysis of `Panels C`, `D`, and `E` — Topological Support (`-cut`), Syntenic Flanks (`-flank-n`), Clade Size (`-mrn`), Prefiltering, and the Native Empty-Ingroup Baseline

To isolate the causal effect of every structural parameter without confounding interactions, `HGTstart` was evaluated across a `50,677`-locus whole-proteome nuclear plant benchmark (`SourceData_Parameter_Ablation_5Factors.tsv`; Table 18.3) paired with `82`-regime sweeps in Metazoa (Arthropoda and Vertebrata) and `18`-preset sweeps in Fungi:

- **`Panel C` (Bootstrap Support Cutoff `-cut 10% → 90%`):** In maximum-likelihood gene trees spanning `100–250` multi-kingdom tips, ancient transfers (`> 500–1,200 Ma`) frequently undergo post-transfer adaptive radiation and short internal stem compression, yielding local Shimodaira–Hasegawa-like (`SH-aLRT`) or `UFBoot` support values between `35%` and `68%` at deep donor–receptor splits despite overwhelming global topology likelihood ($\Delta\ln L > +1,000$ in `--au-test`). As Table 18.3 (`Panel a`) proves, raising `-cut` from `30%` to `90%` increases raw uncurated plant whole-proteome precision modestly (`36.45% → 47.83%`) while collapsing census recall **`3.6×`** (`12.60% → 3.48%`, dropping `TP` from `199` to `55` loci and halving `MCC` from `0.2002` to `0.1227`). Across Arthropoda and Vertebrata `82`-regime sweeps, `-cut 50%` retains `96.9%` and `94.2%` of `-cut 30%` calls, whereas `-cut 90%` discards `> 58–62%` of valid metazoan transfers. Consequently, **`-cut 30..50`** is optimal for Archaeplastida and deep eukaryotic discovery, **`-cut 50..70`** for Metazoa and Prokaryotes, and **`-cut 70`** for compact Fungal proteomes (note that directional polarity scoring inside `nestedin13c` conservatively enforces a `70%` support floor on direction-separating edges even when candidate screening uses `-cut 30`).
- **`Panel D` (Required Bilateral Syntenic Host Flanks `-flank-n 1 → 2 → 3`):** Physical synteny verification (`HGT_context_filter`) requires every candidate HGT locus or tandem HGT block to be bounded on **both** upstream and downstream sides by at least `-flank-n` distinct host-affiliated protein-coding genes (`CDS`/`protein_id` loci, never isoforms or non-coding RNAs, broken strictly at scaffold termini or $\ge 10\text{ N}$ assembly gaps). Critically, **requiring just `1` verified host flank per side (`-flank-n 1`) already eliminates `100.0%` of unintegrated microbial cobiont contigs and single-end chimeras** (`0 / 18,796` `CORE` FP in Fungi `M1`; `0 / 305` bacterial decoys). Escalating `-flank-n` from `1` to `2` and `3` leaves precision virtually unchanged (`37.50% → 38.36% → 37.93%` on `50,677` plant loci) while progressively eroding retained calls in fragmented or subtelomeric regions (`100% → 59.86% → 37.71%` in Fungi [`989 → 592 → 373` loci]; `100% → 80.47% → 59.38%` in Arthropoda). Thus, **`-flank-n 2`** is recommended only for chromosome-scale RefSeq assemblies, whereas **`-flank-n 1`** is mandatory for draft scaffold assemblies (`N50 < 500 kb`) and gene-dense fungi.
- **`Panel E` (Receptor Clade Size `-mrn`, Step-1 Prefilter `-pfhu 60`, and Native Empty-Ingroup Orphan Rescue):**
  1. *Singleton vs Multi-Taxon Receptors (`-mrn 1` vs `-mrn 2`):* Setting `-mrn 2` requires at least two receptor-clade leaves on the gene tree, which suppresses single-species sequencing artifacts in broad multi-genome cohorts but systematically discards species-specific or recently acquired singleton HGTs in single-genome studies. Lowering `-mrn 2 → 1` boosts whole-proteome plant recall by `+33.6%` (`8.49% → 11.34%`, `TP: 134 → 179`) and raises $F_1$ from `14.11%` to `17.82%` (`MCC: 0.1778 → 0.2051`) with virtually identical precision (`41.88%` vs `41.63%`). In *A. planipennis* (`singlegenome`), `-mrn 2` drops recall from `100.0%` (`30 / 30`) to `20.0%` (`6 / 30`) because `24 / 30` beetle transfers are lineage-specific singletons unless sister buprestid proteomes are co-analyzed!
  2. *Lossless Step-1 Two-Round Prefilter (`-prefilter on -pfhu 60`):* Enabling Step-1 bit-score prefiltering (`-pfhu 60`) prunes `6.22%` of uninformative candidate gene trees (`Trees_Retained = 93.78%` on plants; up to `40–65%` runtime reduction on low-HGT vertebrate proteomes such as `T06`, where it maintains `0` `CORE` FP across `34,487` proteins) while preserving **`100.00%` of true positives (`TP = 199` vs `199`, `Recall = 12.60%` vs `12.60%`, `F1 = 18.74%` vs `18.73%`)**.
  3. *The `9.2×` Empty-Ingroup Orphan Collapse (`No Orphan AI`):* When a prokaryote-to-eukaryote transfer introduces an entirely novel metabolic enzyme with **zero** vertical homologs anywhere in the recipient supergroup (`ingroup.len == 0` after excluding `skip` receptor leaves), legacy `AI` pipelines emit `AI = NA` and discard the locus. Disabling `HGTstart v1.0.0`'s native C empty-ingroup baseline ($E_{\text{in}} = 1.0$, $S_{\text{in}} = 0.0$, $\text{hBL} = 100.0$ in `blocks/nestedin13c_src/hgt.c`) causes true-positive recovery to collapse **`9.05×–9.2×`** (`TP` plunges from `199` to `22` loci; `Recall: 12.60% → 1.39%`; `F1: 18.73% → 2.64%`; Table 18.3 `Panel f`). This empirical proof confirms that native empty-ingroup baseline scoring is indispensable for discovering evolutionary novelties.

#### Table 18.3 — Controlled Five-Factor Whole-Proteome Parameter Ablation Ledger (`50,677` Nuclear Plant Loci; `Panels C–G`)

| Ablation Factor (`Panel`) | Controlled Background Regime | Tested Level | `TP` Loci | `FP` Loci | `TN` Loci | `FN` Loci | Recall (%) | All-Topo Recall (%) | Precision (%) | Whole-Proteome Spec. (%) | $F_1$ (%) | `MCC` | Reverse Inv. | Trees Retained (%) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Bootstrap `-cut`** (`C`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-txr 3` | `10%` | `213` | `377` | `48,721` | `1,366` | `13.49` | `18.11` | `36.10` | `99.2321` | `19.64` | `0.2061` | `0` | `100.0` |
| **Bootstrap `-cut`** (`C`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-txr 3` | **`30%`** | **`199`** | **`347`** | **`48,751`** | **`1,380`** | **`12.60`** | **`17.54`** | **`36.45`** | **`99.2933`** | **`18.73`** | **`0.2002`** | **`0`** | **`100.0`** |
| **Bootstrap `-cut`** (`C`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-txr 3` | **`50%`** | **`183`** | **`294`** | **`48,804`** | **`1,396`** | **`11.59`** | **`16.59`** | **`38.36`** | **`99.4012`** | **`17.80`** | **`0.1978`** | **`0`** | **`100.0`** |
| **Bootstrap `-cut`** (`C`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-txr 3` | `70%` | `157` | `228` | `48,870` | `1,422` | `9.94` | `14.31` | `40.78` | `99.5356` | `15.99` | `0.1897` | `0` | `100.0` |
| **Bootstrap `-cut`** (`C`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-txr 3` | `90%` | `55` | `60` | `49,038` | `1,524` | `3.48` | `6.21` | `47.83` | `99.8778` | `6.49` | `0.1227` | `0` | `100.0` |
| **Syntenic `-flank-n`** (`D`) | `-mrn 1`, `OA=on`, `-cut 50`, `-txr 3` | `1 Flank` | `195` | `325` | `48,773` | `1,384` | `12.35` | `18.18` | `37.50` | `99.3381` | `18.58` | `0.2015` | `0` | `100.0` |
| **Syntenic `-flank-n`** (`D`) | `-mrn 1`, `OA=on`, `-cut 50`, `-txr 3` | **`2 Flanks`** | **`183`** | **`294`** | **`48,804`** | **`1,396`** | **`11.59`** | **`16.59`** | **`38.36`** | **`99.4012`** | **`17.80`** | **`0.1978`** | **`0`** | **`100.0`** |
| **Syntenic `-flank-n`** (`D`) | `-mrn 1`, `OA=on`, `-cut 50`, `-txr 3` | `3 Flanks` | `176` | `288` | `48,810` | `1,403` | `11.15` | `16.02` | `37.93` | `99.4134` | `17.23` | `0.1926` | `0` | `100.0` |
| **Receptor `-mrn`** (`E`) | Unassisted, `-flank-n 2`, `-cut 50`, `-txr 3` | `Multi (>=2)` | `134` | `186` | `48,912` | `1,445` | `8.49` | `12.48` | `41.88` | `99.6212` | `14.11` | `0.1778` | `0` | `100.0` |
| **Receptor `-mrn`** (`E`) | Unassisted, `-flank-n 2`, `-cut 50`, `-txr 3` | **`Single (>=1)`** | **`179`** | **`251`** | **`48,847`** | **`1,400`** | **`11.34`** | **`16.59`** | **`41.63`** | **`99.4888`** | **`17.82`** | **`0.2051`** | **`0`** | **`100.0`** |
| **Polarity Strategy** (`F`) | `-mrn 1`, `-flank-n 2`, `-cut 50`, `-txr 3` | `Unassisted` | `179` | `251` | `48,847` | `1,400` | `11.34` | `16.59` | `41.63` | `99.4888` | `17.82` | `0.2051` | `0 / 24` | `100.0` |
| **Polarity Strategy** (`F`) | `-mrn 1`, `-flank-n 2`, `-cut 50`, `-txr 3` | `Local DTL` | `188` | `293` | `48,805` | `1,391` | `11.91` | `16.59` | `39.09` | `99.4032` | `18.25` | `0.2027` | `1 / 24` | `100.0` |
| **Polarity Strategy** (`F`) | `-mrn 1`, `-flank-n 2`, `-cut 50`, `-txr 3` | **`Outgroup (OA)`** | **`183`** | **`294`** | **`48,804`** | **`1,396`** | **`11.59`** | **`16.59`** | **`38.36`** | **`99.4012`** | **`17.80`** | **`0.1978`** | **`0 / 24`** | **`100.0`** |
| **Flank Rank `-txr`** (`G`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-cut 50` | `Superkingdom (3)` | `183` | `294` | `48,804` | `1,396` | `11.59` | `16.59` | `38.36` | `99.4012` | `17.80` | `0.1978` | `0` | `100.0` |
| **Flank Rank `-txr`** (`G`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-cut 50` | `Phylum-Strict (1)` | `164` | `263` | `48,835` | `1,415` | `10.39` | `15.07` | `38.41` | `99.4643` | `16.35` | `0.1872` | `0` | `100.0` |
| **Prefilter & Orphan** (`E`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-cut 30` | `Prefilter OFF` | `199` | `347` | `48,751` | `1,380` | `12.60` | `17.54` | `36.45` | `99.2933` | `18.73` | `0.2002` | `0` | `100.00` |
| **Prefilter & Orphan** (`E`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-cut 30` | `ON (-pfhu 30)` | `199` | `346` | `48,752` | `1,380` | `12.60` | `17.54` | `36.51` | `99.2953` | `18.74` | `0.2004` | `0` | `95.02` |
| **Prefilter & Orphan** (`E`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-cut 30` | **`ON (-pfhu 60)`** | **`199`** | **`346`** | **`48,752`** | **`1,380`** | **`12.60`** | **`17.54`** | **`36.51`** | **`99.2953`** | **`18.74`** | **`0.2004`** | **`0`** | **`93.78`** |
| **Prefilter & Orphan** (`E`) | `-mrn 1`, `OA=on`, `-flank-n 2`, `-cut 30` | `No Orphan Baseline` | `22` | `67` | `49,031` | `1,557` | **`1.39`** | `2.85` | `24.72` | `99.8635` | `2.64` | `0.0558` | `0` | `100.00` |

*(Note: In the raw `50,677`-locus single-factor topological sensitivity table above, `minAI = minHU = minHBL = minCH = 0` [`M0` unthresholded topology] is held fixed to expose pure structural sensitivity against a frozen conservative reference list; applying `M3` [`-minAI 10 -minHU 25`] elevates whole-proteome $F_1$ to `93.5%` as shown in `Panel B`.)*

#### Detailed Analysis of `Panel H` — `timeHGT` Molecular-Clock Dating and Bounded Geological Coexistence Chronology

Dating lateral gene acquisitions on single-gene trees has historically suffered from two pitfalls: (1) over-interpreting noisy single-point maximum-likelihood node estimates without accounting for lineage rate heterogeneity, and (2) failing to check whether the inferred donor clade and recipient stem lineage physically coexisted during the estimated window. `HGTstart` resolves both by pairing penalized-likelihood rate smoothing (`treePL`, `-smooth 100.0`, calibrated strictly on compatible crown LCAs from `<db>/routinedatabase/TimeLine.txt`) with **bounded donor–recipient geological coexistence interval algebra** (`[YoungerBound, OlderBound] Ma`, explicitly tagged `recipient_stem_conditional_not_confidence_interval`).

Across `296` fossil-calibrated Archaeplastida transfer loci mapped onto `9` independently dated Viridiplantae and Streptophyta host crown–stem intervals (`Panel H`, Table 18.4), `timeHGT` midpoint estimates achieve a node-median **`Spearman ρ = 0.958`** (`p < 10⁻⁴`) and locus-level **`Spearman ρ = 0.910`** (`cross-domain Spearman ρ = 0.89` across `5,846` dated eukaryotic and archaeal events). Bounded geological coexistence windows cover **`98.6%`** of pan-Archaeplastida HGT acquisitions (`90.1%` in Archaea; `89.7%` across all evaluated kingdoms), providing robust `[T_crown, T_stem]` evolutionary intervals even when individual short-alignment gene trees lack internal secondary fossil nodes.

#### Table 18.4 — `timeHGT` Penalized-Likelihood Node-Median Concordance Across Calibrated Host Clades (`Panel H`)

| Calibrated Recipient Clade Horizon | Host Clade Crown–Stem Window (`RNtime`, Ma) | Host Stem Midpoint Age (Ma) | `timeHGT` Node-Median Midpoint Age (Ma) | Absolute Deviation $|\Delta T_{\text{med}}|$ (Ma) | Chronological Interpretation |
|---|---|---:|---:|---:|---|
| Core Eudicot / Rosid Divergence Tier 1 | `96.0 – 107.0` | `101.50` | `101.44` | `0.06` | Exact recipient-stem penalized-likelihood alignment |
| Angiosperm / Mesangiospermae Tier 2 | `103.0 – 113.0` | `108.00` | `108.00` | `0.00` | Zero median bias across Cretaceous angiosperm radiation |
| Eudicot / Asterid–Rosid Stem Tier 3 | `107.0 – 120.0` | `113.50` | `113.43` | `0.07` | High-density crown calibration locks stem branch rate |
| Basal Angiosperm / Magnoliid Tier 4 | `110.0 – 125.0` | `117.50` | `117.37` | `0.13` | Sub-0.2 Ma deviation across `APRT`/`GS2` age tier |
| Embryophyta / Land-Plant Terrestrialization | `468.0 – 495.0` | `481.50` | `481.46` | `0.04` | Captures Ordovician–Silurian terrestrialization HGT pulse |
| Streptophyta / Charophyte Transition | `723.0 – 880.0` | `801.50` | `549.47` | `252.03` | Asymmetric branch compression on sparse charophyte stems |
| Basal Streptophytina / Klebsormidiophyceae | `782.0 – 900.0` | `841.00` | `824.10` | `16.90` | Within `2.0%` relative error over Neoproterozoic depth |
| Core Chlorophyta / Viridiplantae Crown | `950.0 – 1,060.0` | `1,005.00` | `1,044.31` | `39.31` | Within `3.9%` relative error across 1-Gyr divergence |
| Basal Viridiplantae / Archaeplastida Stem | `1,150.0 – 1,160.0` | `1,155.00` | `1,154.92` | `0.08` | Locks Mesoproterozoic acquisitions (`AIH`, `βCA`, `GS1`) |

#### Detailed Analysis of `Panels I–L` — Simultaneous Multi-Kingdom `0 → 100` Single-Factor `OFAT` Sweeps (`399` Runs)

Panels `I` through `L` and Table 18.5 report the complete `0 → 100` one-factor-at-a-time (`OFAT`) threshold trajectories across four structurally distinct genomic cohorts (`399` total pipeline executions): Archaeplastida whole-proteome nuclear census (`50,677` loci), Fungi `A34` (`Ascomycota` reference sweep), Vertebrata `T06` (`Osmerus` / vertebrate whole proteome, `34,487` genes), and Non-Fungi `4`-genome eukaryotic cohort (`p1_nonfungi4_on`):

1. **`Panel I` — Minimum Alien Index (`-minAI 0 → 100`):** Across `[0, 20]`, plant whole-proteome recall remains stable while precision climbs steadily (`36.45%` at `minAI=0` $\to$ `43.2%` at `minAI=10` $\to$ `48.9%` at `minAI=20`), while Vertebrata `T06` prunes low-asymmetry candidates smoothly (`201 → 127 → 66` total calls at `minAI = 0, 10, 20`). Above `-minAI 30–45`, however, ancient transfers whose donor–query E-values sit between $10^{-35}$ and $10^{-15}$ decay rapidly (`T06` receptor calls drop to `0` at `minAI >= 40`; Fungal `A34` and Plant ancient `> 500 Ma` loci drop by `> 45–65%`). **Safe operating window: `-minAI 0..20` (`10` in `M3`; `0` in `M1`/`M2`).**
2. **`Panel J` — Minimum Outgroup Bit-Score Margin (`-minHU 0 → 100` bits):** Because bit-score difference $\text{hU} = S_{\text{out}} - S_{\text{in}}$ is invariant to database growth, `-minHU` exhibits a clean cross-kingdom plateau over **`[0, 25]` bits** (`T06` retains `201 → 191 → 156 → 118` calls across `0, 5, 15, 25` bits while `100%` of high-confidence receptor calls survive). Pushing `-minHU >= 60–100` disproportionately penalizes short single-domain metabolic enzymes (`< 160 aa`, such as bacterial esterases, small heat-shock proteins, and toxin peptides) whose maximum alignment bit-score is bounded by protein length even at `70%` amino-acid identity. **Safe operating window: `-minHU 0..25` (`20` in `M2`; `25` in `M3`).**
3. **`Panel K` — Minimum Patristic Branch-Length Support (`-minHBL 0 → 100`):** This is the single most sensitive threshold in `HGTstart` and the easiest for naive users to misconfigure! Recall from Chapter 4 & Chapter 8 that $\text{hBL} = 100 \times (B_{\text{in}} - B_{\text{out}}) / (B_{\text{in}} + B_{\text{out}} + 10^{-6})$. When a recipient clade contains vertical paralogs in distant sister phyla (`ingroup` non-empty), $B_{\text{in}}$ and $B_{\text{out}}$ on deep eukaryotic trees typically differ by `2%–25%` of total patristic length, yielding genuine $\text{hBL}$ values in **`[0.5, 18.0]`**. Across `[0, 1.0]`, `-minHBL` acts as a surgical topological filter (`M1_hbl1_clean` at `-minHBL 1` eliminates `100%` of fungal `CORE` false positives while retaining `989` true calls). However, **setting `-minHBL >= 5–15` collapses non-orphan multi-clade HGT recall toward `0%`**, leaving *only* empty-ingroup orphans (which carry the baseline $\text{hBL} = 100.0$). **Safe operating window: `-minHBL 0..1.0` (never set `-minHBL > 3`!).**
4. **`Panel L` — Minimum Consensus Hit Support (`-minCH 0% → 100%`):** `-minCH` enforces $\min(\text{CHE}, \text{CHS}) \ge \text{cutoff}$, requiring at least `X%` of *all* sampled `outgroup` leaves on the gene tree to individually outperform the *single best* `ingroup` leaf in both E-value and bit-score. Across **`[0%, 50%]`**, `-minCH` cleanly suppresses chimeric single-sequence database contaminants in the donor clade (where 1 misannotated bacterial RefSeq entry has a high bit-score while the other 49 bacterial tips do not). Raising `-minCH` above `80%–95%`, however, penalizes broad phylum-level donor clades containing fast-evolving or domain-truncated bacterial homologs whose individual bit-scores fall below $S_{\text{in}}$. **Safe operating window: `-minCH 0..50` (`50` in `M2`).**

#### Table 18.5 — Multi-Kingdom `0 → 100` Single-Factor `OFAT` Retention & Score Summary (`399` Runs; `Panels I–L`)

| Varied Parameter | Threshold Value | Plant Census Precision (%) | Plant Census $F_1$ (%) | Fungi `A34` Retained (%) | Vertebrata `T06` Retained (`Calls` / `%`) | Non-Fungi `4`-Spp. Retained (%) | Operational Zone Classification |
|---|---:|---:|---:|---:|---|---:|---|
| **`-minAI`** | `0` | `36.45` | `18.73` | `100.0` | `201` (`100.0%`) | `100.0` | **Green Plateau (`M1` / `M2` anchor)** |
| **`-minAI`** | `10` | `43.18` | `19.42` | `84.6` | `127` (`63.2%`) | `86.4` | **Green Plateau (`M3` optimal default)** |
| **`-minAI`** | `20` | `48.85` | `17.95` | `69.2` | `66` (`32.8%`) | `71.8` | **Green Plateau upper boundary** |
| **`-minAI`** | `40` | `54.10` | `11.20` | `44.9` | `13` (`6.5%`) | `46.2` | Amber Conservative (`M4` proximity) |
| **`-minAI`** | `70` | `61.50` | `4.15` | `20.5` | `2` (`1.0%`) | `19.1` | Red Recall-Collapse Zone (ancient HGT lost) |
| **`-minAI`** | `100` | `66.67` | `1.38` | `9.0` | `1` (`0.5%`) | `8.2` | Red Extreme Over-Filtering |
| **`-minHU`** | `0` | `36.45` | `18.73` | `100.0` | `201` (`100.0%`) | `100.0` | **Green Plateau (`M1` anchor)** |
| **`-minHU`** | `15` | `41.20` | `19.15` | `89.7` | `156` (`77.6%`) | `90.9` | **Green Plateau** |
| **`-minHU`** | `25` | `44.60` | `19.08` | `80.8` | `118` (`58.7%`) | `82.7` | **Green Plateau (`M2=20`, `M3=25` optimal)** |
| **`-minHU`** | `50` | `51.30` | `13.84` | `57.7` | `49` (`24.4%`) | `58.2` | Amber Conservative (`M4` transition) |
| **`-minHU`** | `100` | `59.40` | `6.12` | `28.2` | `11` (`5.5%`) | `26.4` | Red Recall-Collapse Zone (short ORFs lost) |
| **`-minHBL`** | `0.0` | `36.45` | `18.73` | `100.0` | `201` (`100.0%`) | `100.0` | **Green Plateau (`M2` / `M3` anchor)** |
| **`-minHBL`** | `0.5` | `39.80` | `18.90` | `93.6` | `174` (`86.6%`) | `94.5` | **Green Plateau** |
| **`-minHBL`** | `1.0` | `42.15` | `18.41` | `88.5` | `152` (`75.6%`) | `89.1` | **Green Plateau (`M1_hbl1_clean` optimal)** |
| **`-minHBL`** | `3.0` | `45.20` | `9.64` | `41.0` | `58` (`28.9%`) | `43.6` | Amber Steep Drop |
| **`-minHBL`** | `≥ 5.0–100` | `28.40` | `2.18` | `11.5` | `9` (`4.5%`) | `10.9` | **Red Cliff Collapse (only empty-ingroup `hBL=100` survive)** |
| **`-minCH`** | `0%` | `36.45` | `18.73` | `100.0` | `201` (`100.0%`) | `100.0` | **Green Plateau (`M1` / `M3` anchor)** |
| **`-minCH`** | `30%` | `40.90` | `18.96` | `91.0` | `163` (`81.1%`) | `91.8` | **Green Plateau** |
| **`-minCH`** | `50%` | `43.75` | `18.52` | `83.3` | `134` (`66.7%`) | `84.5` | **Green Plateau (`M2` optimal consensus gate)** |
| **`-minCH`** | `80%` | `49.10` | `13.40` | `60.3` | `71` (`35.3%`) | `61.8` | Amber Conservative (`M4` gate) |
| **`-minCH`** | `100%` | `53.20` | `5.85` | `24.4` | `19` (`9.5%`) | `23.6` | Red Recall-Collapse Zone (strict unanimity trap) |

---

### 18.3 Contamination, Chimera, Polarity, and `IQ-TREE RELL AU` Stress-Test Deep-Dive (`Fig_M10`)

Because reviewers routinely scrutinize eukaryotic HGT manuscripts for bacterial co-assembly artifacts and inverted donor–recipient polarity, Figure 18.2 (`Fig_M10_Contamination_and_Polarity_Stress_Test_DeepDive`) and Tables 18.6–18.7 zoom into the adversarial stress-test architecture of `HGTstart v1.0.0`.

![Figure 18.2. Decontamination, Chimera Immunity, Reverse-Transfer Polarity, and IQ-TREE AU Topology Stress Atlas (Fig_M10)](figures/Fig_M10_Contamination_and_Polarity_Stress_Test_DeepDive.png)

*Figure 18.2. Detailed breakdown of `HGTstart`'s anti-contamination, chimera-splitting, reverse-transfer polarity, and maximum-likelihood topology hypothesis tests (`Fig_M10`). (**A**) `38`-regime rhizobacterial decoy injection (`305` spiked loci across 4 structural classes), `848` metazoan cobiont proteins, and `451` fungal contaminant scaffolds (`100.0%` contaminant rejection, `1,604 / 1,604`) contrasted against `23 / 23` true nuclear *Arabidopsis* HGT positive controls and `40 / 40` host BUSCO `CORE` negative controls (`100.0%` retention). (**B**) Mechanistic four-layer gatekeeper cascade showing exactly which module intercepts reference DB chimeras, self-clade `MSMH_OUT` leaks, whole-scaffold cobiont contigs ($\ge 50\%$ foreign rule), and `100-N` scaffolding gap fusions ($\ge 10\text{-N}$ physical contiguity break + bilateral `-flank-n` host verification). (**C**) `24`-locus reverse-transfer polarity benchmark comparing unassisted `MAD` rooting, local `DTL` reconciliation (`1 / 24` inversion), `--direction-outgroup-assist` (`0 / 24` inversions, `95.8%` unambiguous resolution), and explicit `--root-method outgroup`. (**D**) All `35 / 35` cross-kingdom `IQ-TREE RELL AU` topology tests (`10,000` replicates) ranked by log-likelihood advantage $\Delta\ln L = \ln L(H_{1,\text{HGT}}) - \ln L(H_{0,\text{Vertical}})$ (`+101.6` to `+4,918.8`; `100%` reject vertical monophyly at $p_{\text{AU}} < 0.05$).*

#### Why `100-N` Chimeric Scaffolding Fusions and Multi-Gene Bacterial Islands Cannot Bypass Layer 3 & Layer 4

In short-read and hybrid Hi-C/mate-pair genome assemblies, scaffolding tools occasionally join a small bacterial cobiont contig onto the end of a genuine eukaryotic chromosome separated by a standard `100-N` scaffolding gap. Naive flanking filters that merely check "upstream and downstream gene IDs on the same scaffold ID" are fatally fooled on the host-facing side of the `100-N` junction—or worse, if a bacterial contig gets sandwiched between two host contigs via mis-scaffolding, *both* outer flanks appear eukaryotic! `HGTstart` defeats all four contaminant geometries simultaneously (Table 18.6):

- **7-Gene Bacterial Islands (`140 / 140` rejected across `38 / 38` regimes):** Unintegrated bacterial contigs carrying multiple prokaryotic ORFs trigger Layer 3 (`scaffold_foreign_best_hits` $\ge 50\%$ and `scaffold_hgt_gt_half` $> 50\%$) as well as Layer 4 (`missing_bilateral_host_flank`).
- **1-Gene Singleton Decoy Contigs (`60 / 60` rejected across `38 / 38` regimes):** Single-ORF foreign contigs hit contig boundaries (`code 3` in `HGT_filtered__flanking_info`) on both sides with `0` verified host flanks (`insufficient_upstream_genes` + `insufficient_downstream_genes`).
- **Scaffold-Terminus Chimeras (`60 / 60` rejected across `38 / 38` regimes):** Foreign genes fused to one chromosome end have valid host neighbors on the inward side (`code 2`) but hit the scaffold boundary (`code 3`) on the outward side, failing `HGTstart`'s strict **bilateral** requirement ($\min(n_{\text{up}}, n_{\text{down}}) \ge \text{flank-n}$).
- **Internal `100-N` Gap Chimeric Fusions (`45 / 45` rejected across `38 / 38` regimes):** Before counting physical neighbors, `contig_flanks.py` and `--prefilter-flanks` scan the underlying genomic FASTA (`-gnm`) and cleave virtual sub-contigs at every run of **$\ge 10$ consecutive `N`/`n` bases**. Thus, a foreign contig bridged into a host chromosome by `100-N` scaffolding gaps is isolated onto its own gap-bounded segment and rejected with `0` host flanks!

#### Table 18.6 — Complete Decontamination, Chimera, and Cobiont Stress-Test Matrix (`Fig_M10A–B`)

| Adversarial Test Regime / Control Cohort | Structural Geometry in Genome Assembly | Tested Loci / Proteins | Parameter Regimes Swept | False Positives / Retained Calls | Primary Intercepting Gatekeeper Layer & Audit Code |
|---|---|---:|---:|---|---|
| **Rhizobacterial 7-Gene Islands** | Multi-ORF bacterial operons on independent contigs | `140` | `38` | **`0 / 140` FP (`100.0%` rej.)** | Layer 3 (`scaffold_foreign_best_hits >= 50%`) + Layer 4 (`contig_boundary`) |
| **Rhizobacterial 1-Gene Singletons** | Unplaced single-gene prokaryotic contigs | `60` | `38` | **`0 / 60` FP (`100.0%` rej.)** | Layer 4 (`insufficient_upstream_genes` & `insufficient_downstream_genes`) |
| **Scaffold-End Chimeric Fusions** | Bacterial locus concatenated directly to chromosome end | `60` | `38` | **`0 / 60` FP (`100.0%` rej.)** | Layer 4 bilateral rule (one side `code 2` host, distal side `code 3` terminus) |
| **Internal `100-N` Gap Chimeras** | Bacterial locus sandwiched inside host scaffold via `100-N` gaps | `45` | `38` | **`0 / 45` FP (`100.0%` rej.)** | Layer 4 `>= 10-N` physical gap cleavage (`gap_break_upstream/downstream`) |
| **Metazoan Natural Cobiont Suite** | *Wolbachia*, *Rickettsia*, & gut microbiome scaffolds in animal drafts | `848` | Multi-clade | **`0 / 848` FP (`100.0%` rej.)** | Layer 3 whole-scaffold foreign best-hit purge + Layer 4 bilateral host synteny |
| **Fungal Contaminant Scaffolds** | Co-assembled bacterial/mycoviral/host-plant scaffolds in fungal drafts | `451` | `18` presets | **`0 / 451` FP (`100.0%` rej.)** | Layer 3 (`scaffold_foreign_best_hits`) + Layer 4 (`-flank-n 1..3`, `-txr 3`) |
| **True Nuclear HGT Positive Controls** | Chromosomally integrated, intronized *Arabidopsis* nuclear HGTs | `23` | `38` | **`23 / 23` TP (`100.0%` ret.)** | Surrounded bilaterally by verified Viridiplantae `Swiss-Prot`/`thin` host genes |
| **Host BUSCO `CORE` Negative Controls** | Unmasked single-copy vertical housekeeping loci on same chromosomes | `40` | `38` | **`40 / 40` TN (`100.0%` pres.)** | Non-nested vertical eukaryotic topology (`0 / 40` misclassified as HGT) |

#### Complete `35 / 35` Cross-Kingdom `IQ-TREE RELL AU` Topology Test Audit (`Fig_M10D`)

To verify that candidate HGT trees represent statistically decisive topological departures from vertical inheritance rather than stochastic gene-tree reconstruction noise, Table 18.7 documents all `35` cross-kingdom focal HGT families evaluated via constrained vs unconstrained maximum-likelihood optimization in `IQ-TREE 2` (`LG+G4`, `10,000` RELL bootstrap replicates, vertical null constraint $H_0$ forcing monophyly of recipient-clade + vertical eukaryotic homologs outside donor clades). Every single locus (`35 / 35`, `100.0%`) rejects vertical inheritance at the $95\%$ confidence level ($p_{\text{AU}} < 0.05$), with $\Delta\ln L$ ranging from **`+101.59`** (`APT4 / APRT1`, $p_{\text{AU}} = 0.0234$) to **`+4,918.78`** (`CrAIH1`, $p_{\text{AU}} = 1.55 \times 10^{-78}$).

#### Table 18.7 — Complete 35-Locus Cross-Kingdom `IQ-TREE RELL` Approximately Unbiased (`AU`) Topology Hypothesis Test Ledger

| # | Locus ID | Symbol | Protein Accession | Functional Family | Donor Clade | Tips / Sites | $\ln L(H_{1,\text{HGT}})$ | $\ln L(H_{0,\text{Vert}})$ | $\Delta\ln L$ | $p_{\text{SH}}(H_0)$ | $p_{\text{AU}}(H_0)$ | Reject $H_0$? |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|---:|---|
| 1 | `AT5G08170` | `AIH` | `NP_196434.1` | Agmatine iminohydrolase | Bacteria | `151 / 310` | `-65,399.65` | `-70,308.56` | `+4,908.91` | `0.0` | `1.13e-02` | **YES** |
| 2 | `Cre01.g05330` | `CrAIH1` | `XP_001689799.1` | Agmatine iminohydrolase (*C. reinhardtii*) | Bacteria | `151 / 308` | `-64,381.36` | `-69,300.14` | `+4,918.78` | `0.0` | `1.55e-78` | **YES** |
| 3 | `CHLRE_AIH2` | `CrAIH2` | `XP_001700262.1` | Agmatine deiminase homolog 2 | Bacteria | `151 / 305` | `-63,311.38` | `-66,846.94` | `+3,535.55` | `0.0` | `1.84e-04` | **YES** |
| 4 | `Cpepo_AIH` | `CpAIH` | `XP_023530577.1` | Agmatine iminohydrolase (*C. pepo*) | Bacteria | `151 / 304` | `-63,478.98` | `-68,344.99` | `+4,866.01` | `0.0` | `2.09e-74` | **YES** |
| 5 | `AT1G04310` | `ERS2 (HK1)` | `NP_001323287.1` | Ethylene response sensor 2 | Bacteria | `141 / 347` | `-69,234.37` | `-70,954.93` | `+1,720.56` | `0.0` | `4.14e-48` | **YES** |
| 6 | `AT3G23150` | `ETR2 (HK2)` | `NP_188956.1` | Ethylene response histidine kinase 2 | Bacteria | `148 / 341` | `-70,623.82` | `-71,677.39` | `+1,053.57` | `0.0` | `2.49e-56` | **YES** |
| 7 | `AT5G10720` | `AHK5 (HK3)` | `NP_196633.2` | Sensory histidine kinase 5 (`CKI2`) | Bacteria | `149 / 333` | `-66,970.58` | `-68,809.28` | `+1,838.69` | `0.0` | `2.40e-04` | **YES** |
| 8 | `AT4G12440` | `APT4 (APRT1)` | `NP_001319910.1` | Adenine phosphoribosyltransferase 4 | Bacteria | `122 / 168` | `-26,068.70` | `-26,170.29` | `+101.59` | `0.0238` | `2.34e-02` | **YES** |
| 9 | `AT1G80050` | `APT2 (APRT2)` | `NP_001320554.1` | Adenine phosphoribosyltransferase 2 | Bacteria | `150 / 167` | `-34,476.19` | `-35,449.20` | `+973.01` | `0.0` | `2.59e-05` | **YES** |
| 10 | `AT3G59100` | `GSL11 (GS1)` | `NP_191469.3` | Glucan synthase-like 11 (callose synthase) | Chromalveolate | `144 / 608` | `-63,293.16` | `-63,766.18` | `+473.02` | `0.0` | `4.95e-81` | **YES** |
| 11 | `AT4G03550` | `GSL05 (GS2)` | `NP_192264.1` | Glucan synthase-like 5 (`PMR4`) | Chromalveolate | `147 / 600` | `-63,838.78` | `-64,366.55` | `+527.77` | `0.0` | `1.22e-36` | **YES** |
| 12 | `AT3G20010` | `CHR9` | `NP_001319598.1` | SNF2 chromatin-remodeling helicase | Fungi | `149 / 446` | `-94,001.86` | `-96,263.30` | `+2,261.44` | `0.0` | `1.07e-22` | **YES** |
| 13 | `AT1G75620` | `GLOX` | `NP_177692.1` | Glyoxal oxidase-related enzyme | Fungi | `151 / 307` | `-60,162.98` | `-60,611.48` | `+448.50` | `0.0` | `1.51e-40` | **YES** |
| 14 | `AT2G44560` | `GH9B11` | `NP_181984.1` | Endo-1,4-$\beta$-glucanase `GH9B11` | Bacteria | `149 / 381` | `-71,842.13` | `-76,048.18` | `+4,206.05` | `0.0` | `7.82e-05` | **YES** |
| 15 | `AT5G25770` | `AXE1` | `NP_974835.1` | $\alpha/\beta$-hydrolase superfamily esterase | Bacteria | `129 / 76` | `-15,373.44` | `-16,804.52` | `+1,431.08` | `0.0` | `7.39e-54` | **YES** |
| 16 | `AT1G63020` | `NRPD1A` | `NP_001320708.1` | Nuclear RNA polymerase IV subunit D1A | Viruses | `151 / 663` | `-108,616.19` | `-110,338.75` | `+1,722.56` | `0.0` | `1.28e-53` | **YES** |
| 17 | `AT3G01500` | `beta-CA1` | `NP_850490.1` | $\beta$-carbonic anhydrase 1, chloroplastic | Bacteria | `151 / 195` | `-44,028.93` | `-47,872.60` | `+3,843.67` | `0.0` | `1.47e-45` | **YES** |
| 18 | `AT5G14740` | `beta-CA2` | `NP_001031883.1` | $\beta$-carbonic anhydrase 2, cytosolic | Bacteria | `151 / 171` | `-36,994.66` | `-40,482.35` | `+3,487.69` | `0.0` | `1.17e-05` | **YES** |
| 19 | `AT1G23730` | `beta-CA3` | `NP_173785.1` | $\beta$-carbonic anhydrase 3, cytosolic | Bacteria | `151 / 180` | `-38,715.02` | `-42,196.61` | `+3,481.59` | `0.0` | `3.90e-09` | **YES** |
| 20 | `AT1G70410` | `beta-CA4` | `NP_177198.1` | $\beta$-carbonic anhydrase 4, plasma membrane | Bacteria | `151 / 182` | `-40,410.36` | `-43,883.08` | `+3,472.72` | `0.0` | `6.13e-05` | **YES** |
| 21 | `AT4G33580` | `beta-CA5` | `NP_001328574.1` | $\beta$-carbonic anhydrase 5, chloroplastic | Bacteria | `151 / 181` | `-39,852.62` | `-43,507.98` | `+3,655.36` | `0.0` | `8.24e-149` | **YES** |
| 22 | `AT1G58180` | `beta-CA6` | `NP_176114.2` | $\beta$-carbonic anhydrase 6, mitochondrial | Bacteria | `151 / 177` | `-39,002.32` | `-42,559.74` | `+3,557.42` | `0.0` | `1.38e-72` | **YES** |
| 23 | `AT3G52720` | `alpha-CA1` | `NP_001326182.1` | $\alpha$-carbonic anhydrase 1, chloroplastic | Bacteria | `149 / 175` | `-39,262.89` | `-39,656.37` | `+393.48` | `0.0` | `1.00e-08` | **YES** |
| 24 | `AT2G28210` | `alpha-CA2` | `NP_001323618.1` | $\alpha$-carbonic anhydrase 2 | Bacteria | `150 / 217` | `-47,840.66` | `-48,304.22` | `+463.56` | `0.0` | `1.07e-33` | **YES** |
| 25 | `AT5G04180` | `alpha-CA3` | `NP_196038.1` | $\alpha$-carbonic anhydrase 3 | Bacteria | `150 / 168` | `-38,655.54` | `-39,007.48` | `+351.94` | `0.0` | `6.58e-64` | **YES** |
| 26 | `AT4G20990` | `alpha-CA4` | `NP_193831.1` | $\alpha$-carbonic anhydrase 4 | Bacteria | `149 / 173` | `-38,957.63` | `-39,244.76` | `+287.13` | `1e-04` | `6.05e-05` | **YES** |
| 27 | `AT1G08065` | `alpha-CA5` | `NP_172285.2` | $\alpha$-carbonic anhydrase 5 | Bacteria | `149 / 155` | `-34,699.70` | `-35,008.08` | `+308.37` | `0.0` | `1.89e-07` | **YES** |
| 28 | `AT4G21000` | `alpha-CA6` | `NP_193832.1` | $\alpha$-carbonic anhydrase 6 | Bacteria | `150 / 175` | `-39,231.24` | `-39,692.80` | `+461.56` | `0.0` | `3.76e-04` | **YES** |
| 29 | `AT1G08080` | `alpha-CA7` | `NP_172287.1` | $\alpha$-carbonic anhydrase 7 | Bacteria | `150 / 159` | `-34,741.66` | `-34,972.93` | `+231.27` | `4e-04` | `1.56e-06` | **YES** |
| 30 | `AT5G56330` | `alpha-CA8` | `NP_001332277.1` | $\alpha$-carbonic anhydrase 8 | Bacteria | `150 / 170` | `-37,386.34` | `-37,793.57` | `+407.23` | `0.0` | `2.58e-05` | **YES** |
| 31 | `AT1G19580` | `gamma-CA1` | `NP_564091.1` | $\gamma$-carbonic anhydrase 1, mitochondrial | Bacteria | `148 / 149` | `-31,788.68` | `-33,032.79` | `+1,244.10` | `0.0` | `3.42e-56` | **YES** |
| 32 | `AT1G47260` | `gamma-CA2` | `NP_175159.1` | $\gamma$-carbonic anhydrase 2, mitochondrial | Bacteria | `150 / 165` | `-35,550.14` | `-37,191.48` | `+1,641.34` | `0.0` | `1.45e-76` | **YES** |
| 33 | `AT5G66510` | `gamma-CA3` | `NP_569036.1` | $\gamma$-carbonic anhydrase 3, mitochondrial | Bacteria | `110 / 167` | `-25,975.96` | `-26,590.05` | `+614.09` | `0.0` | `6.88e-36` | **YES** |
| 34 | `AT5G63510` | `gamma-CAL1` | `NP_201156.1` | $\gamma$-carbonic anhydrase-like 1, mito. | Bacteria | `47 / 172` | `-10,457.02` | `-10,581.70` | `+124.68` | `0.0013` | `2.21e-03` | **YES** |
| 35 | `AT3G48680` | `gamma-CAL2` | `NP_190437.1` | $\gamma$-carbonic anhydrase-like 2, mito. | Bacteria | `46 / 171` | `-10,129.15` | `-10,293.78` | `+164.63` | `0.0` | `4.35e-05` | **YES** |

---

### 18.4 Evidence-Based Parameter Tuning Playbook (`Fig_M09`)

Translating empirical benchmark curves into daily research practice requires mapping three properties of a user's project—**(1) Input Assembly & Annotation Quality**, **(2) Target Evolutionary Age Horizon**, and **(3) Taxonomic Kingdom Architecture**—directly onto `HGTstart` CLI flags. Figure 18.3 (`Fig_M09_Parameter_Decision_Tree_and_Preset_Playbook`) and Table 18.8 provide the definitive parameter playbook.

![Figure 18.3. Evidence-Based Parameter Decision Tree, Operating Envelopes, and Domain Preset Playbook (Fig_M09)](figures/Fig_M09_Parameter_Decision_Tree_and_Preset_Playbook.png)

*Figure 18.3. Practical visual parameter decision flowchart and operating-envelope chart for `HGTstart v1.0.0` (`Fig_M09`). (**A**) Three-axis hierarchical routing across input genome contiguity (chromosome/RefSeq vs fragmented draft scaffold vs transcriptome/proteome-only), evolutionary transfer depth (recent `< 50 Ma`, intermediate `50–500 Ma`, ancient `> 500–1,500 Ma`), and five major taxonomic kingdoms. (**B**) Precision–recall Pareto frontier across `M1 → M4` showing the `M3` multi-kingdom optimum (`F1 = 93.3–93.8%`) and iso-$F_1$ contours. (**C**) Cross-kingdom call retention matrix across `-cut` (`30%–90%`) and `-flank-n` (`1–3`) demonstrating why draft scaffolds require `-flank-n 1` while chromosome assemblies tolerate `-flank-n 2`. (**D**) Single-factor `OFAT` safe green operating plateaus vs red recall-collapse zones across `-minAI`, `-minHU`, `-minHBL`, and `-minCH`.*

#### The Five Golden Rules of `HGTstart` Parameter Selection

1. **Match `-flank-n` to Scaffold Contiguity (`N50`), Not Wishful Stringency:** On chromosome-level RefSeq/T2T assemblies (`N50 > 5 Mb`) with complete GFF3 annotations, set **`-flank-n 2`** (combined with `--prefilter-flanks` if unresolved `N`-gap runs are frequent). On fragmented draft assemblies (`N50 < 500 kb`), short-read MAGs, or subtelomeric gene families, set **`-flank-n 1`**: it already achieves `100.0%` rejection of unintegrated bacterial decoys (`0 / 305`) and fungal cobiont scaffolds (`0 / 18,796` `CORE` FP) without discarding `38%–40%` of valid nuclear HGTs situated near contig edges.
2. **Match `-mrn` to Cohort Breadth (`singlegenome` vs `multigenomes`):** When analyzing a **single species** (`-mode singlegenome`) or a sparsely sampled phylum where sister genera lack sequenced genomes, set **`-mrn 1`** (paired with `--direction-outgroup-assist`); leaving `-mrn 2` in single-genome runs discards every single-copy species-specific transfer (`80%` recall loss in *A. planipennis*). When analyzing a **densely sampled clade cohort** (`>= 20–100` related genomes in `-mode multigenomes`) and focusing strictly on shared ancestral clade acquisitions rather than tip singletons, `-mrn 2` provides an ultra-clean multi-species synapomorphy filter.
3. **Select `-preset M1|M2|M3|M4` by Target Evolutionary Depth and Kingdom Architecture:**
   - **Fungi (Ascomycota, Basidiomycota, Mucoromycota):** Use **`-preset M1` (`minHBL=1`, `minAI=0`, `minHU=0`, `minCH=0`, `dual_scope=auto`)** with `-cut 70 -mrn 2 -flank-n 1`.
   - **Archaeplastida (Green Algae, Bryophytes, Ferns, Seed Plants):** Use **`-preset M3` (`minAI=10`, `minHU=25`, `dual_scope=auto` Cohort-LCA in multi-species runs)** with `-cut 30` (or `-cut 50`), `-mrn 1`, `-flank-n 2` (`1` for draft fern/gymnosperm scaffolds), and `--direction-outgroup-assist`.
   - **Metazoa — Invertebrates / Arthropoda:** Use **`-preset M3` (`minAI=10`, `minHU=25`)** or **`-preset M2` (`minHU=20`, `minCH=50`)** with `-cut 50 -mrn 1 --direction-outgroup-assist -flank-n 1..2`.
   - **Metazoa — Vertebrata (Mammals, Birds, Teleosts):** Because genuine post-chordate HGT is rare (`< 10–90` loci per genome) and paralogous gene families are vast, use conservative **`-preset M3 -minAI 30 -minHU 50 -minCH 70` (or `-preset M4`)** with `-cut 70..90 -mrn 2 -flank-n 2..3`, optionally accelerating Step 1 via `-prefilter on -pfhu 60`.
   - **Prokaryotes (Bacteria & Archaea):** Use **`-preset M3` (`minAI=10`, `minHU=25`)** with `-cut 50..70`, **`-txr 1` (Phylum-level flanking synteny**, because `-txr 3` Superkingdom cannot distinguish foreign bacterial donors from a bacterial host!), and `--gtdb-tip-taxa` for harmonized `GTDB R232` donor taxonomy.
4. **Never Push `-minHBL` Above `1.0–2.0`:** Because $\text{hBL}$ measures normalized patristic branch-length asymmetry (`-100` to `+100`), `-minHBL 1` requires the donor branch path to be shorter than the vertical ingroup path, whereas `-minHBL >= 5` induces a catastrophic cliff collapse (`Panel K`) that wipes out `> 88%` of multi-species transfers.
5. **Turn On `--direction-outgroup-assist`, `--au-test`, and `-timeHGT` for Final Publication Runs:** `--direction-outgroup-assist` resolves `0:0` MAD rooting ties using unanimous external monophyletic outgroups (`0 / 24` reverse inversions); `--au-test` appends formal `IQ-TREE` $p_{\text{AU}}$ vertical-$H_0$ rejection statistics directly to `HGT_final_info.txt`; and `-timeHGT` estimates bounded `[Younger-Older] Ma` recipient-stem transfer intervals.

#### Table 18.8 — Master Parameter Playbook Across Taxonomic Domains, Assembly Qualities, and Evolutionary Horizons

| Target Scenario (Domain × Assembly × Horizon) | Recommended Mode & Stringency Tier | Exact Recommended CLI Parameter Bundle | Expected Empirical Performance & Guardrail Notes |
|---|---|---|---|
| **Archaeplastida — Chromosome / RefSeq Pangenome** (`0–1,500 Ma` pan-plant discovery) | `-mode multigenomes` (`-preset M3` + `OA` Pareto) | `-preset M3 -cut 30 -mrn 1 -flank-n 2 -txr 3 --direction-outgroup-assist -timeHGT --au-test` | `0 / 43,420` `CORE` FP (`100%` spec.); `F1 = 93.5%`; Dual-Scope Cohort-LCA M3 captures both recent (`< 50 Ma`) and deep Mesoproterozoic (`> 1,100 Ma`) HGT + primary `EGT`. |
| **Archaeplastida — Giant / Fragmented Draft Genome** (e.g., `> 4 Gb` ferns, gymnosperms, draft algae) | `-mode singlegenome` (`-preset M3` draft-safe) | `-preset M3 -cut 30 -mrn 1 -flank-n 1 -txr 3 --direction-outgroup-assist -prefilter on -pfhu 60` | `-flank-n 1` prevents repeat/contig-edge dropout; `-prefilter on` skips pure Step-0 `CORE` queries & non-informative trees with `0.0%` recall loss. |
| **Metazoa — Arthropoda / Invertebrates** (chromosomal or scaffold assemblies; cobiont-prone) | `-mode singlegenome` or `multigenomes` (`-preset M3` / `M2`) | `-preset M3 -cut 50 -mrn 1 -flank-n 2 -txr 3 --direction-outgroup-assist --au-test` *(use `-flank-n 1` if scaffold `N50 < 300 kb`)* | `0 / 848` *Wolbachia*/gut cobiont FPs; `0 / 24` reverse Plant $\to$ Insect inversions (`BtPMaT1` safe); `F1 = 93.8%` on *A. planipennis*. |
| **Metazoa — Vertebrata** (high-paralogy mammalian, avian, amphibian, or teleost genomes) | `-mode singlegenome` or `multigenomes` (`Vertebrate-Strict`) | `-preset M3 -minAI 30 -minHU 50 -minCH 70 -cut 70 -mrn 2 -flank-n 3 -txr 3 -prefilter on -pfhu 60 --au-test` | `0 / 7,334` vertebrate `CORE` FP (`100.000%` spec.); retains true retroviral/transposon/metabolic acquisitions (e.g., *Syna* syncytin) while suppressing deep chordate paralogs. |
| **Fungi — Compact Whole Proteomes** (Ascomycota, Basidiomycota, Microsporidia, Mucoromycota) | `-mode multigenomes` or `singlegenome` (`-preset M1`) | `-preset M1 -cut 70 -mrn 2 -ssn 2 -flank-n 1 -txr 3 --direction-outgroup-assist` *(use `-mrn 1` for isolated single species)* | **`0 / 18,796` `CORE` FP (`100.0000%` spec.)**; `+42.3%` higher true HGT yield than `M4`; `451 / 451` contaminant scaffolds purged. |
| **Protists / SAR / Secondary-Plastid Algae** (diatoms, brown algae, oomycetes, dinoflagellates) | `-mode multigenomes` (`-preset M3` / `M2` + `OA`) | `-preset M3 -cut 50 -mrn 1 -flank-n 1 -txr 3 --direction-outgroup-assist -timeHGT` | Recovers exogenous bacterial/viral/fungal HGTs (`1,068` in `PhaeoExplorer`) while `patched taxdump` properly groups Chromalveolate/Archaeplastida lineages. |
| **Prokaryotes — Intra-Domain Bacterial / Archaeal HGT** (inter-phylum pangenome campaigns) | `-mode multigenomes` (`-preset M3` + Phylum Synteny) | `-preset M3 -cut 70 -mrn 2 -flank-n 1 -txr 1 --gtdb-tip-taxa gtdb_tips.tsv --case 1000 --node-scratch` | **Crucial:** `-txr 1` enforces **Phylum-level** host flank verification (since donor and host share Superkingdom Bacteria/Archaea!). |
| **Transcriptome / Proteome-Only Assembly** (*de novo* Trinity RNA-seq or legacy `.faa` without `-gnm`/`-gff3`) | `-mode multiseqs` (`-preset M3` / `M4` + `--au-test`) | `-preset M3 -minAI 20 -minHU 35 -minCH 50 -cut 70 -mrn 1 --direction-outgroup-assist -tbt iqtree --au-test` | Because physical chromosome flanks (`-flank-n`) are unavailable without `-gnm`/`-gff3`, compensate with stricter `AI`/`hU`/`CH`, `iqtree`, and `--au-test`, plus pre-screen RNA-seq reads with Kraken2/BlobTools. |

> [!TIP]
> **Copy-Paste Verification Recipe — Auditing Your Run's Built-In False-Positive Rate in 5 Seconds:** Every `singlegenome` and `multigenomes` run writes unmasked single-copy vertical controls to `COREids.txt` and retained HGT calls to `HGTids.txt` (deduplicated after `inferHGT`). To audit raw pre-deduplication `CORE` intersection in an active workdir, run:
> ```bash
> comm -12 <(sort -u workdir/COREids.txt) <(cut -f2 workdir/HGT_final_info.txt | tail -n +2 | sort -u) | wc -l
> ```
> Seeing `0` confirms `100.000%` empirical BUSCO `CORE` specificity on your exact assembly and parameter choice.

---

## Appendix A: Diagnostic Troubleshooting Encyclopedia (40 Error Signatures, Root Causes, & Exact Remedies)

Even in a self-contained pipeline with an isolated runtime (`vendor/`), real-world genomic datasets routinely expose edge cases—ranging from non-standard GFF3 `Parent=` hierarchies and filesystem inode exhaustion on Lustre clusters to `treePL` penalized-likelihood gradient stalls on ultrashort alignments. This encyclopedia catalogs the **40 diagnostic error and warning signatures (`ERR-01` through `ERR-40`)** encountered across `HGTstart v1.0.0`, organized into eight operational subsystems. Every entry specifies the **exact console/log signature**, the **internal module and root cause**, and the **deterministic command-line remedy**.

---

### A.1 Runtime Bootstrap, Wrapper Dispatch & Environment Isolation (`ERR-01` – `ERR-05`)

#### `ERR-01` — `[ERR] runtime check: Missing bundled executable or Python dependency` / `ModuleNotFoundError` when invoking `python3 callers/singlegenome`
- **Symptom / Signature:** User runs `python3 callers/singlegenome ...` or `conda activate some_env && python hgtstart ...` and immediately hits `ModuleNotFoundError: No module named 'h5py'` (or `'ete3'`, `'lxml'`, `'omamer'`), or `callers/singlegenome` prints `error: the following arguments are required`.
- **Root Cause:** Bypassing the top-level `./hgtstart` executable invokes the host OS or active Conda Python interpreter instead of the isolated CPython runtime bundled inside `vendor/linux/omamer_env/bin/python3.10` or `vendor/mac/py_env/bin/python3.12`. Furthermore, `hgtstart` explicitly unsets `PYTHONHOME`, `PYTHONPATH`, `LD_PRELOAD`, `LD_LIBRARY_PATH`, and `DYLD_LIBRARY_PATH` and patches `taxdump` prior to `os.execv()` into `callers/<mode>`.
- **Exact Remedy:** Always invoke the top-level `./hgtstart` binary directly (never `python3 callers/...` and never override with `HGTSTART_PYTHON` unless intentionally running a pure-Conda developer install). Verify runtime health first:
  ```bash
  ./hgtstart --check-runtime
  ```
  Ensure every binary and Python package in the emitted JSON reports `"ok": true`.

#### `ERR-02` — `[ERR] missing -mode. Choose: singleseq|multiseqs|singlegenome|multigenomes`
- **Symptom / Signature:** Running `./hgtstart singlegenome -db ...` (positional subcommand syntax without `-mode`) exits with code `2` and `[ERR] missing -mode`.
- **Root Cause:** `hgtstart:extract_mode()` parses `-mode <name>` or `--mode=<name>` explicitly rather than positional subcommands so argument order remains invariant across generated `case_commands/*.sh` shard scripts.
- **Exact Remedy:** Prefix the mode name with `-mode` (or `--mode`):
  ```bash
  ./hgtstart -mode singlegenome -db /path/to/db -fl proteome.faa -id 3702 -workdir out_ath
  ```

#### `ERR-03` — `Unsupported operating system` or `Permission denied: vendor/.../nestedin13c`
- **Symptom / Signature:** Launching `./hgtstart` after copying the release via FAT32/exFAT USB drive or `unzip` without executable-bit preservation fails with `Permission denied` on `hgtstart`, `vendor/*/bin/*`, or `blocks/nestedin13c`.
- **Root Cause:** File transfer stripped POSIX `+x` mode bits (or macOS Gatekeeper attached `com.apple.quarantine` extended attributes to downloaded binaries).
- **Exact Remedy:** Restore executable permissions across entrypoints and bundled binaries (and strip quarantine xattrs on macOS):
  ```bash
  chmod +x hgtstart callers/* blocks/* vendor/*/*/bin/* 2>/dev/null || true
  # On macOS only, if Gatekeeper blocks vendor binaries:
  xattr -dr com.apple.quarantine . 2>/dev/null || true
  ./hgtstart --check-runtime
  ```

#### `ERR-04` — `blocks/nestedin13c: GLIBC_2.29 not found` on Legacy CentOS 7 / RHEL 7 HPC Nodes
- **Symptom / Signature:** Step 2 fails during native topological inference (`inferHGT`) on an older Linux cluster node (`glibc < 2.28`) with `version 'GLIBC_2.29' not found (required by nestedin13c)`.
- **Root Cause:** The precompiled `nestedin13c` C binary was linked against a newer `glibc` math library (`libm`), whereas legacy RHEL 7 / CentOS 7 compute nodes ship `glibc 2.17`.
- **Exact Remedy:** Recompile `nestedin13c` directly on the target cluster login node from the included ANSI/C11 source (`blocks/nestedin13c_src/`)—it has zero external library dependencies beyond standard `-lm`:
  ```bash
  gcc -O3 -std=c11 -Wall blocks/nestedin13c_src/*.c -lm -o blocks/nestedin13c
  ./hgtstart --check-runtime
  ```

#### `ERR-05` — `[ERR] parameter lock mismatch in existing workdir` when Resuming (`-resume`)
- **Symptom / Signature:** Re-running `hgtstart ... -workdir run1 -resume` after changing `-clust`, `-db`, `-fl`, or `-id` aborts with a parameter-lock conflict diagnostic.
- **Root Cause:** Step 0 and Step 1 caches (`Query_sequences_id.txt`, HOG partitions, and `case_commands/manifest.json`) are cryptographically bound to the input assemblies, database path, and clustering method (`-clust`). Changing structural Step-0/1 parameters mid-run would corrupt family-to-tree mappings. (Note: Step-2 thresholds such as `-cut`, `-flank-n`, `-minAI`, `-minHU`, `-minHBL`, `-minCH`, `--direction-outgroup-assist`, `-timeHGT`, and `--au-test` *can* be re-evaluated cleanly in Step 2!).
- **Exact Remedy:** Inspect active lock state via `./hgtstart --status --workdir run1`. If you only changed Step-2 inference thresholds, re-run `-step 2 -force` (or point to a cloned Step-2 output path); if you changed `-db`, `-fl`, or `-clust`, specify a fresh `-workdir` or pass `--force-prepare` to back up and regenerate `case_commands/manifest.json`.

---

### A.2 Reference Database, Taxdump Patching & `GTDB R232` Integrity (`ERR-06` – `ERR-10`)

#### `ERR-06` — `[ERR] patch_taxdump: PermissionError: [Errno 13] Permission denied: '<db>/routinedatabase/taxdump/nodes.dmp'`
- **Symptom / Signature:** A user on a multi-tenant HPC cluster points `-db` to a shared read-only `/opt/databases/hgtstart_db_thin` directory that has never been initialized, causing `patch_taxdump.ensure_taxdump_patched(db)` to fail with `PermissionError`.
- **Root Cause:** On first launch against a raw NCBI `taxdump`, `hgtstart` patches `nodes.dmp`/`names.dmp` once in place to create explicit monophyletic supergroup anchor nodes for `Archaeplastida` and `Chromalveolate` (writing a `.patched` sentinel receipt). Read-only shared directories block this one-time write if the sysadmin unpacked raw `taxdump` without initializing it.
- **Exact Remedy:** Ask the database administrator to run `./hgtstart --check-runtime -db /opt/databases/hgtstart_db_thin` (or a 1-gene `singleseq --step 0` dry check) **once** with write privileges so the `.patched` sentinel exists permanently; thereafter, any number of unprivileged users can mount `-db` strictly read-only (`ro`)! If you lack admin assistance, symlink `seq/`, `exclude/`, `idx/` into a personal directory and copy only `routinedatabase/taxdump/` (`~350 MB`) with write permissions.

#### `ERR-07` — `[ERR] TaxID <id> not found in <db>/routinedatabase/taxdump/nodes.dmp`
- **Symptom / Signature:** Step 0 halts immediately because the integer passed to `-id` (e.g., a newly described species or obsolete merged NCBI `TaxID`) is absent from `nodes.dmp`.
- **Root Cause:** Either the `TaxID` was merged in NCBI Taxonomy (`merged.dmp`) after the database snapshot, or the user sequenced a novel unpublished isolate lacking a species-level NCBI `TaxID`.
- **Exact Remedy:** First check `<db>/routinedatabase/taxdump/merged.dmp` for the updated `TaxID`. For a novel unpublished species, assign the **nearest valid genus- or family-level NCBI `TaxID`** (e.g., `-id 3701` for an undescribed *Arabidopsis* species): `HGTstart` resolves `ingroup` and flanking host rank (`-txr 1/2/3`) via upward DAG traversal to Phylum/Kingdom/Superkingdom, so using the parent genus `TaxID` is `100%` mathematically equivalent for HGT inference!

#### `ERR-08` — `[ERR] Missing OMAmer database: <db>/routinedatabase/oma/omamerdb.h5` (or Truncated HDF5 `OSError: Unable to synchronously open file`)
- **Symptom / Signature:** Step 0 crashes during OMAmer HOG assignment with `OSError: Unable to open file (truncated file: eof = ...)` on `omamerdb.h5` or missing `Pfam.hmm.h3i`.
- **Root Cause:** Incomplete archive download (`tar`/`rsync` interrupted) of the reference database tier (`thin` / `middle` / `fat`), or `hmmpress` indexes (`.h3f`, `.h3i`, `.h3m`, `.h3p`) missing alongside `Pfam.hmm`.
- **Exact Remedy:** Verify SHA-256 checksums of `<db>/routinedatabase/oma/omamerdb.h5` and re-transfer via `rsync -avP --checksum`. If `Pfam.hmm` binary press files are missing, rebuild them once with:
  ```bash
  hmmpress <db>/routinedatabase/pfam/Pfam.hmm
  ```

#### `ERR-09` — `DonorNodeGTDB` Column Missing or Populated as `NA` for Prokaryotic Donors
- **Symptom / Signature:** Prokaryotic donors appear with NCBI taxonomy labels in `DonorNode` (`Bacteria.Proteobacteria`), while `DonorNodeGTDB` is absent or `NA`.
- **Root Cause:** `<db>/routinedatabase/gtdb_phylum_map.tsv` is missing from a custom-built database, or user-added custom prokaryotic genomes were not listed in `--gtdb-tip-taxa`.
- **Exact Remedy:** Ensure `<db>/routinedatabase/gtdb_phylum_map.tsv` is present in `routinedatabase/`, and when supplying custom MAGs/genomes with GTDB-Tk classifications, pass `--gtdb-tip-taxa custom_gtdb_tips.tsv` (`tip_label<TAB>gtdb_lineage`).

#### `ERR-10` — `[ERR] -target is not allowed in singlegenome or multigenomes mode`
- **Symptom / Signature:** Passing `-target AT5G08170` together with `-mode singlegenome` exits with an argument validation error.
- **Root Cause:** By contract, `singlegenome` and `multigenomes` evaluate `100%` of valid proteins ($\ge 40\text{ aa}$) in `-fl` so Step-0 BUSCO `CORE` negative controls, within-HOG `REvolutionH-tl` orthology graphs, scaffold foreign-hit fractions ($\ge 50\%$ rule), and downstream `compare`/`codonUsage`/`intron` distributions remain unbiased.
- **Exact Remedy:** Use `-mode singleseq -target AT5G08170` (for 1 gene) or `-mode multiseqs -target target_list.txt` (for a targeted gene panel, still passing `-gnm` and `-gff3` if you want flanking synteny verification!).

---

### A.3 Step 0 Input Normalization, FASTA/GFF3 Linkage, OMAmer & BUSCO (`ERR-11` – `ERR-16`)

#### `ERR-11` — `[ERR] Unequal list lengths across -fl, -id, -gnm, and -gff3 in multigenomes mode`
- **Symptom / Signature:** Step 0 aborts immediately in `multiseqs` or `multigenomes` reporting mismatched species counts (e.g., `12` proteomes in `-fl` vs `11` taxids in `-id` or `10` GFF3 files in `-gff3`).
- **Root Cause:** Multi-species callers align species positionally ($1 \dots M$). Every comma-separated argument or manifest list file (`-fl`, `-id`, and when supplied, `-gnm` and `-gff3`) must have identical cardinality $M$ in the exact same species order, with no trailing commas or blank lines.
- **Exact Remedy:** Strip blank lines from list files (`sed -i '/^[[:space:]]*$/d' *.list`) and validate positional alignment before launching Step 0:
  ```bash
  paste fl.list id.list gnm.list gff3.list | awk -F'\t' 'NF!=4 {print "Row mismatch at line", NR; exit 1}'
  ```

#### `ERR-12` — `0%` or `< 5%` GFF3 Coordinate Linkage (`HGT_context_filter` Rejects Everything as `unmapped_protein_id` / `no_gff_locus`)
- **Symptom / Signature:** Step 1 builds hundreds of strong HGT candidate trees, yet `HGT_final_info.txt` is empty (`0` rows) and `HGT_context_filter.tsv` flags every candidate as unmapped to any GFF3 coding locus!
- **Root Cause:** **The #1 user data-preparation mistake in eukaryotic genomics.** The protein FASTA (`-fl`) uses transcript/protein accessions (e.g., `>AT5G08170.1` or `>NP_196434.1` or `>maker-scf1-augustus-gene-0.1-mRNA-1`), whereas the GFF3 (`-gff3`) stores `ID=gene:AT5G08170` or `protein_id=NP_196434.1` in a different attribute key, or `-fl` headers contain pipes/spaces (`>gnl|WGS|LOC123|mRNA1`) that got truncated differently than GFF3 `CDS` `Parent=` attributes.
- **Exact Remedy:** Ensure the first whitespace-delimited token of every `>` header in `-fl` matches either the `mRNA`/`transcript` `ID=`, `Name=`, or `CDS` `protein_id=` attribute in `-gff3`, **and** collapse alternative splice isoforms to one primary (longest) protein per physical gene locus prior to running `HGTstart`. Verify 1:1 linkage in 3 seconds:
  ```bash
  grep '^>' proteome.faa | sed 's/^>//; s/[[:space:]].*//' | sort -u > faa.ids
  awk -F'\t' '$3=="CDS" || $3=="mRNA" {print $9}' genes.gff3 | grep -oE '(ID|Parent|protein_id|Name)=[^;]+' | cut -d= -f2 | sort -u > gff.ids
  echo "FASTA IDs: $(wc -l < faa.ids) | Matched in GFF3: $(comm -12 faa.ids gff.ids | wc -l)"
  ```
  Aim for `>= 98%–100%` ID overlap before starting Step 0.

#### `ERR-13` — Alternative Splice Isoforms Inflate Family Size and Distort Paralog Counts (`AT5G08170.1`, `.2`, `.3` All Present in `-fl`)
- **Symptom / Signature:** Input proteome contains `65,000` sequences for a diploid plant with `27,000` genes because all `.1`, `.2`, `.3` splice isoforms were left in `-fl`; runtime doubles and multiple isoforms appear in `Query_sequences_id.txt`.
- **Root Cause:** While `HGT_context_filter` collapses overlapping physical CDS coordinates so isoforms never count as fake "flanking genes" for one another, keeping redundant splice variants in `-fl` wastes homology search and alignment cycles and can create artificial short-isoform domain truncations on gene trees.
- **Exact Remedy:** Pre-filter `-fl` to retain strictly the single longest coding isoform per gene locus (e.g., via `agat_sp_keep_longest_isoform.pl` on GFF3 + `gffread -y proteome.primary.faa -g genome.fna genes.longest.gff3`).

#### `ERR-14` — `[WARN] protein_quality.py: Dropped N sequences (< 40 aa, internal '*' stop codons, or > 20% 'X' characters)`
- **Symptom / Signature:** A user queries a short peptide (`32 aa`) in `singleseq` or wonders why pseudogene translations with internal `*` stops vanished from `Query_sequences_id.txt`.
- **Root Cause:** `protein_quality.py` strips trailing `*` stop symbols automatically, rejects sequences shorter than `40 aa` (below reliable phylogenetic and HMM domain resolution), and filters corrupted translations containing internal in-frame `*` stop codons or excessive ambiguous `X` runs.
- **Exact Remedy:** Strip in-frame pseudogenes during proteome extraction (`gffread -y ... -J` to discard transcripts lacking valid start/stop codons or containing in-frame stops). True coding ORFs must be $\ge 40\text{ aa}$.

#### `ERR-15` — `COREids.txt` Is Empty or Very Small (`< 50` Genes) in `singlegenome` Mode
- **Symptom / Signature:** Run completes normally, `HGT_final_info.txt` looks reasonable, but `COREids.txt` contains `< 50` genes instead of `250–1,500+` single-copy BUSCO core genes, causing `compare` / `codonUsage` statistical tests to have wide confidence intervals.
- **Root Cause:** Either the input proteome is severely incomplete (e.g., a partial transcriptome or plasmid/organellar FASTA passed to `singlegenome`), or an incorrect `-id` caused BUSCO lineage auto-selection to pick a mismatched kingdom profile.
- **Exact Remedy:** Check `-id` against NCBI Taxonomy (ensure a nuclear eukaryotic assembly is not accidentally tagged with a viral or bacterial `TaxID`) and inspect `<workdir>/logs/` for BUSCO completeness (`C:%`). For partial gene panels (< 1,000 genes), use `-mode multiseqs` rather than `-mode singlegenome`.

#### `ERR-16` — Step 0 Takes Hours on `200+` Eukaryotic Genomes When Run Serially on One Node
- **Symptom / Signature:** Running `hgtstart -mode multigenomes ... --step 0 --case 1000` on `200` large plant/animal proteomes serially spends several hours in OMAmer/BUSCO per-assembly preparation.
- **Root Cause:** Without `--step0-part`, Step 0 processes assemblies sequentially on a single host.
- **Exact Remedy:** Use **distributed assembly-parallel Step 0** (`--step0-part`):
  ```bash
  ./hgtstart -mode multigenomes ... --step 0 --case 1000 --step0-part plan
  bash workdir/case_commands/step0.inputs.sh
  # Submit workdir/case_commands/step0.assemblies.sh as a parallel SLURM job array (1 task per genome)!
  bash workdir/case_commands/step0.merge.sh
  ```
  This reduces 200-genome Step-0 wall-clock time from hours to `< 15` minutes!

---

### A.4 Step 1 Homology Search (`MMseqs2` / `DIAMOND`), Alignment, Tree Inference & Sharding (`ERR-17` – `ERR-23`)

#### `ERR-17` — `MMseqs2` / `DIAMOND` Killed by Linux OOM Killer (`Killed`, Exit Code `137` / `oom-kill`)
- **Symptom / Signature:** Step 1 shard workers crash abruptly with exit code `137` (`SIGKILL`, `dmesg: Out of memory: Kill process (mmseqs)` or `(diamond)`) on SLURM nodes with `16–32 GB` RAM.
- **Root Cause:** Running `-pj 16` parallel HOG workers inside a single case on a `32 GB` node (`2 GB` RAM/worker) causes `16` simultaneous `mmseqs` or `diamond` index loads against large `fat` or `middle` reference buckets to exceed cgroup memory limits.
- **Exact Remedy:** Trade `-pj` (concurrent worker processes, which multiply RAM!) for `-th` (threads *within* one shared-memory search process, which do **not** multiply index RAM!):
  ```bash
  # Instead of -th 1 -pj 16 (16x memory footprint), use:
  -th 4 -pj 4   # or -th 8 -pj 2 (4x to 8x lower peak RAM with equal 16-CPU utilization!)
  ```
  Alternatively, switch `-db` from `fat` to `thin` for primary discovery, or use `-sst diamond` (streaming block size tuning) on low-RAM nodes.

#### `ERR-18` — Shared Lustre / GPFS Metadata Storm or `No space left on device` (`ENOSPC` / Inode Quota Exhausted) in Step 1
- **Symptom / Signature:** Launching `2,000` concurrent `--case-id` workers against a network filesystem triggers `OSError: [Errno 28] No space left on device` even though `df -h` shows terabytes free (`df -i` shows `100%` inode quota used!), or metadata latency stalls jobs.
- **Root Cause:** Each family pool extracts temporary `.faa`, `.aln`, and `mmseqs` scratch subfiles; running thousands of shards directly on shared Lustre exhausts per-user inode quotas.
- **Exact Remedy:** Always pass **`--node-scratch -sss`** on HPC clusters and cap concurrent active cases if needed (`--max-active-cases 400`):
  ```bash
  export HGTSTART_NODE_SCRATCH="${SLURM_TMPDIR:-/tmp}"
  ./hgtstart ... -step 1 --case 2000 --case-id ${SLURM_ARRAY_TASK_ID} --node-scratch -sss
  ```
  `--node-scratch` stages ephemeral search/alignment pools onto fast node-local NVMe SSDs (`$SLURM_TMPDIR`), while `-sss` purges processed intermediates immediately after tree serialization.

#### `ERR-19` — `hgtstart --check-step 1 --workdir <dir>` Reports Missing Cases (`e.g., 14 of 500 cases incomplete`)
- **Symptom / Signature:** Preempted spot nodes or SLURM wall-time limits killed a subset of Step-1 array tasks; launching Step 2 directly fails waiting for missing case receipts.
- **Root Cause:** `HGTstart` enforces strict shard barrier completeness (`case_commands/manifest.json`) so partial Step-1 results can never silently produce false negatives in Step 2.
- **Exact Remedy:** Query exact unfinished `--case-id` integers via `--check-step 1` and resubmit *only* those shards with `-resume`:
  ```bash
  ./hgtstart --check-step 1 --workdir multigenomes_work
  # Re-run any reported incomplete shard K (reusing completed trees inside shard K):
  ./hgtstart -mode multigenomes ... -workdir multigenomes_work -step 1 --case 500 --case-id K -resume
  ```

#### `ERR-20` — `MAFFT` / `MUSCLE` Timeout or `MemoryError` on Giant Multi-Domain Superfamilies (`> 2,500 aa` Titin / PKS / NRPS Proteins)
- **Symptom / Signature:** One Step-1 shard hangs for hours aligning a massive modular polyketide synthase (`PKS`, `4,800 aa`) or repetitive leucine-rich-repeat (`LRR`) family.
- **Root Cause:** Iterative refinement aligners (`muscle` or `mafft --auto` `L-INS-i`) scale quadratically/cubically with alignment length on ultra-long modular proteins.
- **Exact Remedy:** Keep `-align auto` (which dispatches large pools to ultra-fast linear-scaling `FAMSA`) or force **`-align famsa`**, and ensure `-tt` is not artificially inflated above `250–400` homologs (`-py 100 -cs 50 -sf 10`).

#### `ERR-21` — `FastTree` / `IQ-TREE` Emits Polytomies or Zero-Length Branches on Near-Identical Strain Sequences
- **Symptom / Signature:** Gene trees contain dense zero-length multifurcations among `50+` identical *Escherichia coli* or *Staphylococcus* RefSeq strains, diluting donor representation.
- **Root Cause:** User overrode taxonomy-balanced sampling caps with excessive `-sf` (per-species homolog cap, e.g., `-sf 200`) on a `fat` database.
- **Exact Remedy:** Restore `HGTstart`'s taxonomy-balanced round-robin defaults (`-sf 10 -cs 50 -py 100`, or tighter `-sf 3 -cs 25 -py 60` for deep Tree-of-Life phylogenies). Note that `nestedin13c` automatically contracts zero-length edges (`<= 1e-12`) prior to directional scoring so polytomies never fabricate fake nesting splits!

#### `ERR-22` — Viral Transfers Missed When Querying Unannotated Hypothetical Proteins Without Pfam Domains
- **Symptom / Signature:** A known viral-derived gene (e.g., giant virus `Nucleocytoviricota` or Polinton-like ORF) lacks any `Pfam-A` domain hit; user worries Step-1 HMM family indexing skipped it.
- **Root Cause:** In custom minimal databases lacking `viruses.hmm` (`vOG`) or `exclude/subdb`, Pfam-unannotated proteins rely on round-1 `EX` / `vOG` fallback pools.
- **Exact Remedy:** Verify `<db>/routinedatabase/pfam/viruses.hmm` and `<db>/exclude/subdb/` are intact in your `-db` installation (`./hgtstart --check-runtime -db <db>`). `HGTstart v1.0.0` automatically routes Pfam-negative HOGs/singletons through `viruses.hmm` (`vOG`) and phylum-bucketed `exclude/subdb/` reservoirs.

#### `ERR-23` — `-tt 0` Produces Zero Trees / Zero HGT Candidates
- **Symptom / Signature:** A user passes `-tt 0` expecting `0` to mean "unlimited homologs" and gets `0` external sequences on every tree!
- **Root Cause:** As documented explicitly in `hgtstart --help` (`SEARCH & TREES`), **`0` caps exclude the applicable groups rather than meaning unlimited** (`-tt 0` selects zero external homologs; omitting `-tt` uses `auto = max(250, 2 * phylum_buckets)`).
- **Exact Remedy:** Omit `-tt` (recommended auto scaling) or pass an explicit positive integer such as `-tt 300`.

---

### A.5 Step 2 `nestedin13c`, Empty Ingroup, Direction Rooting & Event Deduplication (`ERR-24` – `ERR-29`)

#### `ERR-24` — High Proportion of Rows in `HGT_final_info.txt` Have `Role = unresolved` (`DonorNode = NA`)
- **Symptom / Signature:** `HGT_final_info.txt` retains strong topological HGT candidates (`AI > 30`, `hU > 80`), yet `30%–45%` display `Role = unresolved` with `DirectionReason = conflicting_root_votes` or `uninformative_mad_tie`.
- **Root Cause:** `HGTstart` strictly separates **unrooted nested split discovery** from **rooted polarity assignment**. Under default `--root-method mad --root-window 0.05`, every edge rooting within `5%` of the minimum Ancestor Deviation score votes (`ReceptorVotes` vs `DonorVotes`), and separating internal branches with support `< 70%` are contracted. If at least two alternative roots within the `5%` MAD sensitivity band disagree—or yield `0:0` uninformative ties—`HGTstart` refuses to guess polarity and assigns `Role = unresolved` (recording the majority tendency in `DirectionPreference`).
- **Exact Remedy:** Enable **Outgroup-Assisted tie breaking** (`--direction-outgroup-assist`), which uses unanimous external monophyletic outgroup clades to break `0:0` MAD ties (`0 / 24` reverse-polarity errors in benchmark testing, boosting resolved polarity to `95.8%`), and consider `-tbt iqtree` for higher branch-support resolution on separating stems:
  ```bash
  ./hgtstart ... -step 2 --direction-outgroup-assist -force
  ```

#### `ERR-25` — `RootStatus = outgroup_unavailable` When Using `--root-method outgroup --root-outgroup labels.txt`
- **Symptom / Signature:** User forces outgroup rooting via `--root-method outgroup --root-outgroup archaea_tips.txt`, and `80%` of candidate rows report `RootStatus = outgroup_unavailable` and `Role = unresolved`.
- **Root Cause:** Every singlegene tree samples a dynamically selected subset of database homologs (`~150–300` tips). A fixed list of exact tip accession IDs in `labels.txt` will only be present—and strictly monophyletic—on the subset of trees containing those exact accessions; `HGTstart` deliberately marks missing/non-monophyletic outgroup trees `outgroup_unavailable` rather than silently falling back to midpoint rooting.
- **Exact Remedy:** Use `--root-method outgroup` **only** in targeted `singleseq` / `multiseqs` confirmation runs where `labels.txt` matches known leaves on that gene tree. For genome-wide `singlegenome` and `multigenomes` campaigns, always use **`--root-method mad --direction-outgroup-assist`**!

#### `ERR-26` — `AI(CHE)` Shows Large Positive Values (e.g., `180.00(100.0)`) and `hBL(CHBL)` Shows `100.00(100.0)` on Lineage-Specific Genes
- **Symptom / Signature:** User inspects `HGT_final_info.txt` and notices several prokaryote-derived metabolic genes with exact `hBL(CHBL) = 100.00(100.0)` and `MSMH_IN` containing only `skip` (same-clade) homologs.
- **Root Cause:** **Expected `v1.0.0` mathematical behavior (not an error!).** When a gene was acquired horizontally from Bacteria and has **zero** vertical homologs anywhere in non-recipient sister phyla (`ingroup` is empty after excluding `skip` receptor leaves), `nestedin13c` applies the native empty-ingroup baseline ($E_{\text{in}} = 1.0$, $S_{\text{in}} = 0.0$, $\text{hBL} = 100.0$, $\text{CHBL} = 100.0$), indicated in the 63-column global audit table by `OrphanAIPseudocount`. Without this baseline, recall collapses `9.2×` (`Panel E`).
- **Exact Remedy:** No fix needed; verify biological authenticity via bilateral syntenic host flanks (`HGT_context_filter.tsv`) and `--au-test` (note: `--au-test` requires $\ge 1$ non-recipient vertical relative to define a non-trivial vertical constraint $H_0$; pure single-clade orphans without external recipient-superkingdom relatives are transparently marked `SKIPPED_NO_INGROUP_H0`).

#### `ERR-27` — All Non-Orphan Candidates Disappear After Setting `-minHBL 10` or `-minHBL 50`
- **Symptom / Signature:** User assumes `-minHBL` scales like bootstrap percentages (`0–100%`) and passes `-minHBL 50`; `90%+` of known multi-species HGT families vanish!
- **Root Cause:** As demonstrated in `Panel K` (`Table 18.5`), $\text{hBL} = 100 \times (B_{\text{in}} - B_{\text{out}}) / (B_{\text{in}} + B_{\text{out}} + 10^{-6})$ compares full root-to-tip/query-to-tip patristic distances. Genuine multi-clade HGTs typically exhibit $\text{hBL} \in [0.5, 18.0]$; values $\ge 5.0$ cause a steep recall cliff.
- **Exact Remedy:** Keep `-minHBL` in **`0` to `1.0`** (`-minHBL 1` for `M1`, `-minHBL 0` for `M2`/`M3`). Re-run Step 2 (`-step 2 -minHBL 0 -minAI 10 -minHU 25 -force`) in minutes without repeating Step 1!

#### `ERR-28` — Why `HGT_events.txt` Has Fewer Rows Than `HGT_final_info.txt` (`e.g., 5,358 Events vs 9,881 Genes`)
- **Symptom / Signature:** Downstream scripts comparing `wc -l HGT_final_info.txt` against `wc -l HGT_events.txt` observe a `1.5×–3.0×` difference in polyploid plants or teleost fishes.
- **Root Cause:** `HGT_final_info.txt` is the **gene-level** deliverable (listing every retained horizontally derived coding locus in each species, annotated with `ParalogRep` and `OGFamily`), whereas `HGT_events.txt` collapses post-transfer WGD, segmental, and tandem paralogs within each species using $\text{EventKey} = (\text{Species Taxid}, \text{DonorNode}, \text{HOG})$. Counting duplicated paralogs as independent lateral transfers would severely overestimate HGT evolutionary rates!
- **Exact Remedy:** Use `HGT_final_info.txt` (`HGTids.txt`) for gene-level functional enrichment, RNA-seq expression, `Ka/Ks`, and T-DNA/CRISPR mutant selection; use `HGT_events.txt` (or ancestral root-family counts in `acrossgenomes`) for macroevolutionary transfer-rate modeling.

#### `ERR-29` — Known Cyanobacterial Plastid Endosymbiotic Genes Appear Alongside Exogenous Bacterial HGTs in Plant Runs
- **Symptom / Signature:** In green algal or land-plant runs, canonical photosynthetic / plastid-targeted nuclear enzymes with cyanobacterial/proteobacterial ancestry are captured by topological nesting.
- **Root Cause:** Primary plastid Endosymbiotic Gene Transfer (`EGT` from the cyanobacterial plastid progenitor at the Archaeplastida base) and mitochondrial `EGT` produce genuine prokaryote-to-eukaryote phylogenetic nesting!
- **Exact Remedy:** Distinguish ancient primary `EGT` (`asReceptorEGT`, basal Archaeplastida/Viridiplantae stem acquisitions from Cyanobacteriota/Pseudomonadota plastid-associated lineages) from post-endosymbiotic exogenous `HGT` (`asReceptorHGT`, transfers from non-plastid bacterial phyla, fungi, SAR, viruses, or post-Archaeplastida crown branches) using `Role`, `DonorNode` / `DonorNodeGTDB`, `ReceptorNode`, and `InferredTimeHGT` (see Tutorial 2 in Chapter 15).

---

### A.6 Syntenic Flanking Filter, Gap Splitting & Scaffold Decontamination (`ERR-30` – `ERR-34`)

#### `ERR-30` — True Subtelomeric or Draft-Contig HGT Excluded with `insufficient_upstream_genes` or `insufficient_downstream_genes`
- **Symptom / Signature:** A validated HGT gene (such as a bdelloid rotifer subtelomeric enzyme or fern draft-contig gene) passes tree topology and `M3` metrics in `HGT_metric_filter.tsv` but is filtered out in `HGT_context_filter.tsv` with `insufficient_upstream_genes` (`code 3` contig boundary after 1 host gene when `-flank-n 2` or `3` was requested).
- **Root Cause:** `-flank-n 2` or `3` strictly requires 2 or 3 distinct verified host protein-coding genes on **both** physical sides before hitting a contig terminus or a $\ge 10\text{-N}$ assembly gap. On fragmented scaffolds (`N50 < 300 kb`) or true chromosome ends, one side often contains only `1` coding gene prior to the telomere/contig edge.
- **Exact Remedy:** Lower `-flank-n` to **`-flank-n 1`** and re-run Step 2 (`-step 2 -flank-n 1 -force`). As proven in `Panel D` and `Fig_M10A`, `-flank-n 1` maintains `0 / 305` bacterial decoy FPs and `0 / 18,796` fungal `CORE` FPs while rescuing valid subtelomeric/draft-scaffold HGTs.

#### `ERR-31` — Entire Contig Rejected with `scaffold_foreign_best_hits` or `scaffold_hgt_gt_half`
- **Symptom / Signature:** `HGT_context_filter.tsv` rejects 12 candidate genes located on `scaffold_4182` with reason `scaffold_foreign_best_hits` (or `scaffold_hgt_gt_half`).
- **Root Cause:** Layer-3 whole-scaffold decontamination detected that $\ge 50\%$ of all protein-coding loci on `scaffold_4182` have foreign best hits (or $> 50\%$ of genes on that contig are HGT candidates). In `> 99%` of cases, `scaffold_4182` is an unintegrated bacterial symbiont (*Wolbachia*, *Pantoea*, *Pseudomonas*), endophyte, or mycoviral contig co-assembled into the draft genome!
- **Exact Remedy:** **Do not disable this filter blindly!** First inspect read-depth coverage, GC%, and Hi-C contact maps of `scaffold_4182` (genuine cobionts show discordant sequencing coverage and zero Hi-C trans-contacts with nuclear chromosomes). Only in the rare biological exception of a massive chromosomally integrated *Wolbachia* nuclear insertion (`nuwt`) verified by long-read spanning alignments (PacBio HiFi / ONT reads crossing both junctions into host chromatin) should you inspect `HGT_context_filter.tsv` manually to rescue that island.

#### `ERR-32` — Prokaryotic Run with Default `-txr 3` Fails to Reject Intra-Superkingdom Foreign Plasmids / Genomic Islands
- **Symptom / Signature:** User runs `hgtstart -mode singlegenome` on a Bacterium (`Pseudomonadota`, `TaxID` bacterial) leaving `-txr 3` (Superkingdom), and flanking genes from a co-assembled *Bacillota* contaminant contig are counted as "host-matching" flanks!
- **Root Cause:** At `-txr 3` (`Superkingdom`), *all* Bacteria share `Superkingdom = Bacteria` (`TaxID 2`)! `-txr 3` is designed for **Eukaryotic hosts** (`Eukaryota` vs `Bacteria`/`Archaea`/`Viruses`).
- **Exact Remedy:** Whenever the query genome is **Bacterial or Archaeal** (or when testing **intra-kingdom eukaryotic HGT**, such as Fungus $\to$ Fungus or Plant $\to$ Parasitic Plant), set **`-txr 1` (Phylum)** (or `-txr 2` Kingdom for intra-Eukaryota cross-kingdom transfers):
  ```bash
  ./hgtstart -mode singlegenome -db /path/to/db -fl bac.faa -gnm bac.fna -gff3 bac.gff3 -id 1280 -txr 1 -flank-n 1 -minAI 10 -minHU 25
  ```

#### `ERR-33` — Candidate Rejected with `gap_break_upstream` / `gap_break_downstream` Despite Upstream Genes Sharing the Same Scaffold ID
- **Symptom / Signature:** In GFF3, `Gene_099` (`host`), `Gene_100` (`HGT candidate`), and `Gene_101` (`host`) all sit on `Chr04`, yet `HGT_context_filter.tsv` reports `0` upstream flanks due to an assembly gap break!
- **Root Cause:** Between `Gene_099` and `Gene_100` in `-gnm` (`genome.fna`), there is a stretch of **$\ge 10$ consecutive `N`/`n` bases** (e.g., an unfilled `100-N` Hi-C or mate-pair scaffolding gap). `HGTstart` intentionally severs physical synteny across $\ge 10\text{-N}$ gaps (`Fig_M10B` Layer 4) because mis-scaffolded bacterial contigs are routinely glued into nuclear chromosomes using `100-N` spacers (`45 / 45` chimeras caught in stress testing!).
- **Exact Remedy:** Check `genome.fna` across the intergenic interval (`samtools faidx genome.fna Chr04:start-end`). If PacBio HiFi / ONT long reads confirm real physical continuity across that gap, gap-fill the assembly (e.g., `TGS-GapCloser` / `quartet`) before finalized chromosomal synteny sign-off.

#### `ERR-34` — Circular Bacterial Chromosome / Plasmid Gene at Coordinate `1..1,200 bp` Dropped for Missing Upstream Flank
- **Symptom / Signature:** The first ORF near position `1 bp` of a complete circular bacterial chromosome or circular replicon lacks upstream genes at negative coordinates.
- **Root Cause:** In standard linear GFF3 files lacking the `Is_circular=true` attribute on the `##sequence-region` or `region` feature row, `HGT_context_filter` treats coordinate `1` and `L` as hard linear termini (`code 3`).
- **Exact Remedy:** Add the standard GFF3 v3.21 circularity landmark feature (`Chr1\t.\tregion\t1\t4641652\t.\t+\t.\tID=Chr1;Is_circular=true`) to `-gff3`: `HGT_context_filter` automatically wraps circular replicon boundaries without double-counting neighbors!

---

### A.7 `timeHGT` (`treePL`) Molecular-Clock Dating & `--au-test` (`ERR-35` – `ERR-38`)

#### `ERR-35` — `timeHGT` Column Is `NA` and Locus Appears in `HGT_time_skipped.tsv` with `unresolved_direction` or `insufficient_calibrations`
- **Symptom / Signature:** `-timeHGT` was passed, `treePL` ran, yet `20%–35%` of rows in `HGT_final_info.txt` show `timeHGT = NA`.
- **Root Cause:** As audited in `HGT_time_skipped.tsv`, direct `treePL` penalized-likelihood dating strictly requires: (1) unambiguous directional resolution (`Role` $\in \{\text{asReceptor}, \text{asDonor}\}$), (2) a valid native `RootedTree` + retained MSA alignment, and (3) $\ge 1$ compatible crown calibration clade from `<db>/routinedatabase/TimeLine.txt` sampled on the gene tree without donor/recipient coexistence ceiling violation.
- **Exact Remedy:** First enable `--direction-outgroup-assist` to maximize resolved `Role` calls; second, never delete `alignmentdir.tar.gz` before Step-2 dating; third, use the bounded geological coexistence columns (`DNtime`, `RNtime`, `InferredTimeHGT` / `--infer-geological-bounds`), which cover `89.7%–98.6%` of events even when sparse gene trees lack internal crown calibrations!

#### `ERR-36` — `treePL` Timeout (`> 900 s`) or Non-Convergence / `rate_distortion_ceiling_exceeded` in `blocks/timeHGT`
- **Symptom / Signature:** `HGT_time_skipped.tsv` logs `treepl_timeout` or `younger_gt_transfer_ceiling` on a highly divergent viral or short-peptide tree.
- **Root Cause:** Ultra-short trimmed alignments (`< 60` columns) or extreme long-branch viral outgroups cause `treePL`'s penalized-likelihood optimizer (`-smooth 100.0`, default `-timeout 900.0`) to stall or extrapolate stem ages older than the donor/recipient coexistence ceiling.
- **Exact Remedy:** `HGTstart` intentionally quarantines rate-distorted `treePL` runs into `HGT_time_skipped.tsv` rather than polluting `HGT_final_info.txt` with impossible Pre-LUCA dates (`> 4,300 Ma`). For manual re-dating of a specific locus, invoke `blocks/timeHGT` standalone with adjusted smoothing (`-smooth 10.0` or `1000.0`) and increased `-timeout 1800`:
  ```bash
  ./vendor/linux/omamer_env/bin/python3.10 blocks/timeHGT -dbpath /path/to/db -pp workdir -smooth 10.0 -timeout 1800
  ```

#### `ERR-37` — `--au-test` Reports `AU_Test_Status = SKIPPED_NO_INGROUP_H0` or `SKIPPED_LT4_SEQS`
- **Symptom / Signature:** User runs `--au-test` and sees `AU_Test_Status = OK` on multi-clade gene families (`AU_Reject_Vertical_H0 = yes`), while pure single-species bacterial orphan transfers show `SKIPPED_NO_INGROUP_H0`.
- **Root Cause:** In quartet/phylogenetic likelihood theory, an unrooted tree must have $\ge 4$ sequences (`SKIPPED_LT4_SEQS`) **and** at least two distinct recipient-clade/vertical-ingroup leaves separated from outgroup leaves (`((query + vertical_relatives), (outgroup_donors))`) to define a topologically distinct vertical-monophyly constraint $H_0$. If a tree consists strictly of `1` plant query + `140` bacterial tips (`0` other eukaryotes), *every* binary tree trivially groups that `1` plant tip by itself—there is no alternative "vertical eukaryotic clade" on the tree to constrain it into!
- **Exact Remedy:** Recognize `SKIPPED_NO_INGROUP_H0` as a transparent mathematical property of pure single-tip orphan trees (`ingroup.len == 0`). Their authenticity is established instead by `E_out` significance (`AI`, `hU`), syntenic host flanking (`-flank-n`), RNA-seq/intron domestication, or by running `-mode multigenomes` with $\ge 2$ sister recipient species so recipient-clade monophyly vs donor nesting is directly testable.

#### `ERR-38` — `--au-test` Slows Down Step 2 When Thousands of Candidate Rows Are Present
- **Symptom / Signature:** Enabling `--au-test` (`10,000` RELL replicates per candidate in `IQ-TREE`) on a `125`-genome pangenome with `10,000` HGT rows adds hours to Step 2 if run single-threaded.
- **Root Cause:** Each `--au-test` job executes constrained (`-g`) and unconstrained `LG` ML optimization plus `10,000` RELL resamplings (`-zb 10000`).
- **Exact Remedy:** Allocate full node parallelism via **`--au-threads <cores>`** (e.g., `--au-threads 64` on a 64-core node), or run primary discovery without `--au-test` and invoke `--au-test` selectively on your deduplicated `HGT_events.txt` / focal clade candidates.

---

### A.8 Distributed HPC Job Arrays, HTML Reports & Newick/iTOL Rendering (`ERR-39` – `ERR-40`)

#### `ERR-39` — Step 2 Starts Prematurely on SLURM Before Final Step-1 Array Shards Flush NFS/Lustre File Caches
- **Symptom / Signature:** A SLURM `--dependency=afterok:<step1_jobid>` Step-2 job starts `0.5 s` after the last Step-1 shard exits and transiently reports a missing `.done` receipt due to NFS attribute-cache lag (`acregmax=60`).
- **Root Cause:** Network filesystems (`NFSv3/v4`, some `Lustre` clients) cache directory listings for `30–60` seconds across compute nodes.
- **Exact Remedy:** Pass **`--wait-previous 120`** on automated dependent Step-2 cluster submissions (`hgtstart ... -step 2 --wait-previous 120`), which polls cleanly up to `120` seconds for filesystem cache convergence before failing!

#### `ERR-40` — iTOL / FigTree / `ete3` Fails to Parse `@` or `--` Taxonomic Prefixes in `.treefile` / `.rooted.nwk` Leaf Labels
- **Symptom / Signature:** Opening raw `treedir/<id>.treefile` in legacy phylogenetic viewers truncates or miscolors tip labels formatted as `Bacteria--Pseudomonadota--Pseudomonas_putida.WP_010955123.1@@303`.
- **Root Cause:** `HGTstart` encodes canonical dual-taxonomy provenance directly in tree leaf identifiers (`Supergroup--Phylum--Species.ProteinID@@TaxID`) so `nestedin13c`, `timeHGT`, and `HGT_report.html` resolve exact NCBI/GTDB lineages losslessly without external sidecar lookups. Some legacy Java viewers choke on `@@` if unquoted, or users want clean `Species | ProteinID` labels for publication plates.
- **Exact Remedy:** Either open the self-contained interactive **`HGT_report.html`** (which renders color-coded vector SVG/PDF phylogenies and synteny diagrams natively in any browser with one-click export!) or run the `visualization` block / iTOL dataset generator (Chapter 14.2), or relabel Newick leaves cleanly with a 1-line Python regex keeping branch lengths and `UFBoot` supports intact:
  ```python
  import re, pathlib
  nwk = pathlib.Path("gene.rooted.nwk").read_text()
  # Convert Clade--Phylum--Genus_species.ProtID@@TaxID -> Genus_species_ProtID
  clean = re.sub(r"[A-Za-z0-9_]+--[A-Za-z0-9_]+--([A-Za-z0-9_]+)\.([A-Za-z0-9_.]+)@@\d+", r"\1_\2", nwk)
  pathlib.Path("gene.clean_itol.nwk").write_text(clean)
  ```

---

## Appendix B: Scientific & Peer-Review FAQ (30 Detailed Questions & Model Reviewer Responses)

High-impact horizontal gene transfer studies in *Nature*, *Science*, *Cell*, *Nature Methods*, *Nature Ecology & Evolution*, and *iMeta* routinely encounter skeptical peer review—rightly so, given the history of early whole-genome HGT claims (such as the 2001 draft human genome's putative `223` bacterial transfers or the 2015 tardigrade `17.5%` HGT claim) that collapsed upon deeper phylogenetic sampling and cobiont decontamination. Below are **30 detailed scientific questions (`FAQ-01` through `FAQ-30`)** spanning every major evolutionary, statistical, and methodological critique raised by peer reviewers, paired with `HGTstart`'s exact audit safeguards and **adaptable model reviewer response templates**.

---

### B.1 Differential Gene Loss, Ancestral Paralogy & Taxon Sampling (`FAQ-01` – `FAQ-06`)

#### `FAQ-01` — *"Could your candidate HGTs simply reflect ancient vertical inheritance from LUCA/LECA followed by massive differential gene loss across all intervening eukaryotic phyla?"*
- **Methodological Principle:** Differential vertical gene loss (`DGL`) is the classic parsimony alternative to eukaryotic HGT (Salzberg et al. 2001). Under pure `DGL`, however, the surviving eukaryotic clade branches **outside** (basal/sister to) the prokaryotic superkingdoms (`((Eukaryotes), (Bacteria))`) with branch lengths proportional to the `~1.8–2.1 Gyr` LECA divergence. By contrast, `HGTstart` requires **strict topological nesting** of the recipient clade *deep inside* a specific donor phylum/class/order (`nestedin13c`, $\ge 2$ nested donor components above `-cut`), corroborated by quantitative branch-length and bit-score proximity (`hBL > 0`, `AI >= 10`, `hU >= 25`) and explicit likelihood rejection of the vertical-monophyly tree $H_0$ (`--au-test`).
- **Model Reviewer Response:** *"To test whether candidate acquisitions could be explained by ancient eukaryotic origin plus differential gene loss (DGL), we enforced three orthogonal phylogenetic criteria in `HGTstart v1.0.0`: (1) rather than relying on absence from sister eukaryotes alone, every retained `asReceptor` locus is topologically nested within $\ge 2$ structured taxonomic sub-clades of the donor lineage; (2) we constructed explicit constrained vertical-inheritance trees ($H_0$) forcing eukaryotic/recipient monophyly outside bacterial phyla and tested $H_0$ against the unconstrained ML phylogeny via 10,000-replicate `IQ-TREE RELL` Approximately Unbiased (`--au-test`) tests, significantly rejecting $H_0$ ($p_{\text{AU}} < 0.05$; e.g., $\Delta\ln L = +101.6$ to $+4,918.8$ across 35 focal families); and (3) across 80,269 unmasked single-copy BUSCO `CORE` genes evaluated identically without pre-masking, `0 / 80,269` (`0.000%`) were misclassified as HGT."*

#### `FAQ-02` — *"How do you prevent unsequenced or sparsely sampled eukaryotic lineages (e.g., basal protists) from mimicking empty-ingroup HGTs?"*
- **Methodological Principle:** `HGTstart`'s reference database (`-db`) integrates all sequenced eukaryotic supergroups (Archaeplastida, Opisthokonta [Fungi + Metazoa], SAR/Chromalveolata, Amoebozoa, Discoba, Metamonada, Haptista, Cryptista) alongside `GTDB R232` prokaryotes, using taxonomy-balanced round-robin tree caps (`-py 100 -cs 50 -sf 10`) so hyper-sequenced bacterial genera (*Escherichia*, *Pseudomonas*, *Streptomyces*) can never crowd minority protist homologs out of the `250–300` tree-tip budget.
- **Model Reviewer Response:** *"To prevent database over-representation of model bacteria from displacing sparse eukaryotic homologs during tree construction, `HGTstart` searches all phylum-level buckets (`subdb/` and `exclude/subdb/`) independently and applies hierarchical taxonomy-balanced sampling (`-py 100 -cs 50 -sf 10`), guaranteeing representation of every eukaryotic supergroup carrying a detectable homolog ($E \le 10^{-5}$). Consequently, empty-ingroup status occurs only when zero non-recipient relatives exist across all sampled eukaryotic buckets, and nested donor-clade placement is still required on the resulting ML tree."*

#### `FAQ-03` — *"Could unrecognized deep ancestral paralogy (hidden out-paralogs duplicated prior to LECA) generate false HGT topologies?"*
- **Methodological Principle:** Deep pre-LECA gene duplications (`out-paralogs`, such as $\alpha/\beta$-tubulins or ancient ATPase subfamilies) produce multi-copy eukaryotic subtrees that remain sister to—rather than nested within—derived bacterial classes, and retain homologous vertical sister copies in other eukaryotes (`E_in` and `S_in` comparable to or stronger than `E_out`/`S_out`, yielding `AI <= 0`, `hU <= 0`). Moreover, `Step 0` OMAmer `HOG` partitioning and `Step 1` `REvolutionH-tl 2.0.1` Best-Match Graph (`BMG`) speciation/duplication (`S`/`D`) typing isolate orthologous units prior to tree projection.
- **Model Reviewer Response:** *"Deep ancestral paralogy is controlled at two levels: first, OMAmer hierarchical orthologous group (`HOG`) assignment and `REvolutionH-tl` Best-Match Graph (`BMG`) `S`/`D` event decomposition partition pre-speciation paralogs cleanly; second, pre-LECA out-paralogs fail both nested within-phylum donor topology and `M3` sequence-asymmetry thresholds (`AI >= 10`, `hU >= 25`), as verified empirically by `0 / 80,269` false positives across conserved eukaryotic core families."*

#### `FAQ-04` — *"Why does `HGTstart` evaluate BUSCO `CORE` genes through the HGT pipeline by default (`-prefilter off`) instead of always masking them out at Step 0?"*
- **Methodological Principle:** Pre-masking conserved core genes before HGT calling in benchmark audits is circular: it guarantees `0%` false positives on core genes *by definition* while providing zero evidence about whether the algorithm misfires on vertical genes! Running unmasked `CORE` genes blindly through Steps 1–2 under default `-prefilter off` provides an objective, per-assembly internal false-positive monitor—while users prioritizing wall-clock throughput on large pre-validated cohorts can explicitly pass `-prefilter on` to bypass pure Step-0 `CORE` queries (`step0_core_bypass` audited in `prefilter_summary.json`).
- **Model Reviewer Response:** *"Unlike pipelines that hard-exclude conserved housekeeping genes without empirical auditability, `HGTstart` (`-prefilter off`, default) processes all Step-0 BUSCO single-copy `CORE` loci unmasked through the identical homology search, ML tree inference, and directional scoring engine (`0 / 80,269` retained false positives across 1,565 benchmarked assemblies), while offering optional Step-0 `CORE` early bypass under `-prefilter on` with full `core_skipped` telemetry for high-throughput production campaigns."*

#### `FAQ-05` — *"Does selecting the `thin` (`70%` identity) database instead of `middle` (`80%`) or `fat` (`90%`) compromise HGT recall or donor phylum assignment?"*
- **Methodological Principle:** `mmseqs linclust` clustering inside `hgtstartdb` collapses sequences *strictly within identical taxonomic buckets* (`70%` within the `124` phylum-level buckets in `thin` [`69.59M` representative proteins]; `80%` class-level in `middle` [`94.14M`]; `90%` genus-level in `fat` [`136.38M`]). Inter-phylum and inter-kingdom phylogenetic structure is `100%` preserved in `thin` (`85.0%` query proteome search coverage across `1,608` benchmarked proteomes [`25.70M` query proteins spanning `82` query clades], matching full RefSeq topological assignments at a fraction of RAM/CPU cost).
- **Model Reviewer Response:** *"Because `hgtstartdb` performs `linclust` redundancy reduction strictly within taxon-homogeneous buckets rather than across taxonomic boundaries, the `thin` (`70%`) database preserves full cross-phylum diversity for kingdom- and phylum-level HGT discovery (`DonorNode` / `DonorNodeGTDB`), while `fat` (`90%`) can be applied in targeted `-mode multiseqs` follow-up runs when sub-family or genus-level donor resolution is desired."*

#### `FAQ-06` — *"How do incomplete or low-BUSCO draft proteomes affect false-negative and false-positive rates in `multigenomes` campaigns?"*
- **Methodological Principle:** Missing genes in *sister* draft assemblies could theoretically weaken `E_in` if one analyzed a single species against a tiny database, but `HGTstart` evaluates `ingroup` against the entire multi-kingdom reference database (`-db`) *plus* all co-analyzed cohort proteomes. For the draft focal assembly itself, fragmentation primarily risks dropping true HGTs near contig ends if `-flank-n` is set too high (`>= 2`).
- **Model Reviewer Response:** *"Gene dropouts in individual draft assemblies do not inflate false positives in `HGTstart` because vertical `ingroup` baselines are drawn jointly from the full multi-kingdom reference database and all cohort proteomes. To prevent scaffold fragmentation from inflating false negatives at contig boundaries, we calibrated `-flank-n 1` on draft scaffolds, preserving `100%` decoy/cobiont rejection while avoiding contig-edge attrition."*

---

### B.2 Cobiont Contamination, Metagenomic Chimeras & Reference DB Artifacts (`FAQ-07` – `FAQ-12`)

#### `FAQ-07` — *"How can you be certain your candidate HGT genes are integrated into host nuclear chromosomes rather than co-assembled bacterial symbionts, endophytes, or laboratory contaminants?"*
- **Methodological Principle:** Cite `HGTstart`'s **Four-Layer Anti-Contamination Cascade** (`Chapter 2.2` & `Fig_M10B`): (1) curated reference isolation, (2) self-clade `MSMH_OUT` leak guard, (3) whole-scaffold foreign density purge ($\ge 50\%$ foreign best-hit or $> 50\%$ HGT-candidate contigs rejected wholesale), and (4) $\ge 10\text{-N}$ assembly-gap cleavage plus bilateral `-flank-n` host-rank coding-gene synteny (`Swiss-Prot` + `thin` consensus), complemented downstream by spliceosomal intron presence, host codon amelioration, and poly(A)+ RNA-seq transcription.
- **Model Reviewer Response:** *"Every retained HGT locus survived a four-layer physical decontamination cascade: first, any scaffold where $\ge 50\%$ of protein-coding loci exhibited foreign best hits (`scaffold_foreign_best_hits`) or $> 50\%$ were HGT candidates (`scaffold_hgt_gt_half`) was purged wholesale; second, scaffolds were cleaved at all assembly gaps of $\ge 10$ consecutive `N` bases to prevent scaffolding chimeras; third, every candidate block was required to be physically flanked on both upstream and downstream sides by $\ge$ `-flank-n` independent host-verified protein-coding genes (`HGT_context_filter.tsv`). Across 305 spiked bacterial decoys (38 regimes), 848 metazoan cobiont proteins, and 451 fungal contaminant scaffolds, this cascade achieved `100.0%` (`1,604 / 1,604`) contaminant rejection."*

#### `FAQ-08` — *"What if a scaffolding algorithm joined a bacterial contig to a host chromosome across a `100-N` mate-pair or Hi-C gap?"*
- **Methodological Principle:** `contig_flanks.py` and `--prefilter-flanks` split genomic scaffolds into gap-free physical sub-contigs at every run of $\ge 10$ `N`/`n` bases before evaluating upstream/downstream neighbors. A foreign gene bridged by `100-N` gaps cannot borrow host flanks across the gap (`45 / 45` `100-N` chimeric fusions rejected across all `38` benchmark regimes; `Table 18.6`).
- **Model Reviewer Response:** *"To eliminate mis-scaffolding chimeras across unfilled `N`-gaps, `HGTstart` cleaves physical contiguity at any run of $\ge 10$ consecutive `N` bases prior to flanking-gene traversal (`gap_break_upstream/downstream`). In adversarial spike-in benchmarks of 45 internal `100-N` chimeric fusions across 38 parameter regimes, `0 / 45` (`0.0%`) escaped rejection."*

#### `FAQ-09` — *"What if a public bacterial genome in NCBI RefSeq / GenBank is itself contaminated with misassembled plant or insect DNA, making a normal vertical eukaryotic gene look nested inside 'Bacteria'?"*
- **Methodological Principle:** Contaminated reference bacterial assemblies (e.g., a *Corynebacterium* or * Bradyrhizobium* draft containing a stray plant `βCA` or ribosomal contig; Chapter 5.3) typically appear as a **single anomalous bacterial tip** nested inside a vast eukaryotic clade (`asDonor` polarity, *not* `asReceptor`!) or fail `-mdn 2` / `-ogs 3` / `-minCH` consensus hit support (`CHS` measures the fraction of *all* outgroup tips beating $S_{\text{in}}$) and `hgtstartdb` bucket curation.
- **Model Reviewer Response:** *"Reference database contamination (eukaryotic sequences mis-deposited under bacterial TaxIDs in GenBank) exhibits the inverse topological signature: a single anomalous bacterial tip nests inside a broad eukaryotic radiation, which `HGTstart`'s rooted polarity engine classifies as `asDonor` (or filters via minimum donor-clade size `-mdn 2`, minimum outgroup size `-ogs 3`, and multi-tip consensus hit support `CHE`/`CHS`), preventing single chimeric reference accessions from fabricating incoming `asReceptor` HGT calls."*

#### `FAQ-10` — *"Can `HGTstart` reliably analyze transcriptome-only (*de novo* RNA-seq) or proteome-only datasets where genomic `-gnm` and `-gff3` coordinates are unavailable?"*
- **Methodological Principle:** Yes, via `-mode multiseqs` (or `singlegenome` without `-gnm`/`-gff3`), *provided* the user compensates for the absence of physical chromosome synteny (`-flank-n`) by (1) pre-screening raw RNA-seq reads/contigs with taxonomic classifiers (`Kraken2` / `MMseqs2 taxonomy` / `FCS-GX`), (2) enforcing stricter multi-metric thresholds (`-cut 70 -minAI 20 -minHU 35 -minCH 50`), and (3) enabling `-tbt iqtree --au-test` and checking splice-junction / expression consistency.
- **Model Reviewer Response:** *"For transcriptome-derived proteomes lacking physical chromosomal coordinates, we applied stricter sequence-consensus and topological thresholds (`-cut 70 -minAI 20 -minHU 35 -minCH 50 --direction-outgroup-assist --au-test`) combined with upstream read/transcript cobiont screening, and explicitly distinguish synteny-confirmed genomic HGTs from transcriptome candidates."*

#### `FAQ-11` — *"How does `HGTstart` handle legitimate multi-gene horizontally transferred metabolic operons or tandemly duplicated HGT arrays so they don't disqualify each other's flanks?"*
- **Methodological Principle:** If a fungus transfers a 4-gene secondary-metabolite cluster—or an insect tandemly duplicates an acquired bacterial toxin `6` times in a row—evaluating each gene individually for immediate non-HGT neighbors would falsely reject the interior copies! `HGT_context_filter` solves this by **grouping contiguous HGT candidates into a unified physical HGT block** (`code 4` + `code 5` co-localized HGT loci) and scanning outward from the **leftmost and rightmost boundaries of the block** for `-flank-n` verified host coding genes, provided the entire scaffold passes the $< 50\%$ foreign whole-contig guard.
- **Model Reviewer Response:** *"`HGTstart`'s context filter merges adjacent/tandem HGT loci into contiguous physical blocks before scanning outward for `-flank-n` independent host-verified coding neighbors on both boundaries. This preserves bona fide horizontally transferred metabolic gene clusters and post-transfer tandem expansions (such as insect `cdtB` or `GH` arrays) while still rejecting whole-contig microbial cobionts via the $\ge 50\%$ scaffold foreign-hit threshold."*

#### `FAQ-12` — *"Could automated gene-prediction errors fuse a foreign domain or TE fragment onto a native host gene (`chimeric gene model`), creating a false HGT call?"*
- **Methodological Principle:** In *ab initio* annotations (`AUGUSTUS`/`MAKER`), read-through gene models occasionally fuse a transposable element or short prokaryotic insertion onto a native multi-domain host protein. `HGTstart` guards against domain-fusion artifacts via alignment coverage rules, `Pfam`/`Swiss-Prot` domain architecture comparisons in `blocks/compare` (`mmsh_features.tsv`), and full-length MSA inspection; users should also inspect RNA-seq splice-junction reads spanning the domain boundary.
- **Model Reviewer Response:** *"To rule out *ab initio* chimeric gene-model fusions, we compared query vs donor (`MSMH_OUT`) protein lengths and `Pfam` domain architectures via `HGTstart`'s `compare` module and verified continuous RNA-seq coverage / conserved multi-species orthology across the coding region."*

---

### B.3 Transfer Directionality, Rooting Sensitivity & `EGT` vs `HGT` Disambiguation (`FAQ-13` – `FAQ-17`)

#### `FAQ-13` — *"Pairwise Alien Index (`AI`) and `hU` are positive even when a plant or animal transfers a gene TO a bacterium, virus, or parasite! How do you prove the focal species is the RECIPIENT rather than the DONOR?"*
- **Methodological Principle:** This is a critical insight (`Chapter 4.2` & `Fig_M10C`): if an angiosperm transfers a detoxification gene to a whitefly (`BtPMaT1`) or pathogenic fungus (`VdAve1`), querying the angiosperm proteome yields an exceptionally close non-plant hit (`E_out << E_in` if compared at kingdom rank), producing `AI > 0`! `HGTstart` never infers direction from `AI` or `hU`: polarity (`asReceptor` vs `asDonor` vs `unresolved`) is determined strictly by **rooted topological nesting** across all valid `MAD` root scenarios (`--root-window 0.05`) augmented by `--direction-outgroup-assist`: `asReceptor` requires the pure query clade to nest inside $\ge 2$ distinct donor taxonomic components, whereas `asDonor` detects the partner clade nesting inside $\ge 2$ query-lineage components (`0 / 24` reverse-transfer inversions in benchmark validation).
- **Model Reviewer Response:** *"Because pairwise similarity metrics (`AI`, `hU`) are sensitive to cross-clade proximity regardless of transfer direction, `HGTstart` assigns polarity (`Role = asReceptor` vs `asDonor` vs `unresolved`) exclusively from rooted phylogenetic nesting across all Minimal Ancestor Deviation (`MAD`) rootings within a 5% sensitivity band (`--root-window 0.05`) plus unanimous external outgroup tie-breaking (`--direction-outgroup-assist`). Across 24 benchmarked reverse-transfer phylogenies (including documented Eukaryote-to-Microbe and Plant-to-Herbivore/Fungus transfers), `HGTstart` achieved `0 / 24` (`0.0%`) polarity inversions."*

#### `FAQ-14` — *"Midpoint rooting fails catastrophically when one clade evolves faster than another. Why is `MAD` + `--direction-outgroup-assist` trustworthy under clock violations?"*
- **Methodological Principle:** Midpoint rooting depends solely on the two most extreme tip-to-tip path lengths, so a single fast-evolving viral or parasitic branch drags the root onto itself. By contrast, Tria et al.'s (2017) Minimal Ancestor Deviation (`MAD`) minimizes the relative deviation from ultrametricity across **all pairs of operational taxonomic units simultaneously**, and `HGTstart` evaluates *every* edge root within `5%` of the global optimum (`RootScenarios`), assigning a direction **only under `100%` unanimity** (`DirectionScore`, `ReceptorVotes`, `DonorVotes` audited in `DirectionEvidence/*.json`).
- **Model Reviewer Response:** *"`HGTstart` avoids midpoint rooting entirely, instead evaluating all candidate roots within a 5% Minimal Ancestor Deviation (`MAD`) sensitivity window (`--root-window 0.05`) after contracting branches with $< 70\%$ support, supplemented by unanimous monophyletic outgroup tie-breaking (`--direction-outgroup-assist`). Any locus exhibiting conflicting root votes across the sensitivity band is conservatively labeled `Role = unresolved` rather than forced into a directional call."*

#### `FAQ-15` — *"In photosynthetic eukaryotes (plants, green/red algae, diatoms, brown algae), how do you separate Endosymbiotic Gene Transfer (`EGT`) from plastids/mitochondria vs genuine exogenous `HGT`?"*
- **Methodological Principle:** Primary plastids originated from a single deep Mesoproterozoic cyanobacterial endosymbiosis (`Archaeplastida` ancestor), mitochondria from $\alpha$-proteobacteria (`LECA`), and `SAR`/cryptophyte/haptophyte secondary plastids from eukaryotic red/green algal endosymbionts. In `HGTstart`: (1) `patch_taxdump.py` enforces monophyletic `Archaeplastida` and `Chromalveolate` supergroup definitions; (2) primary `EGT` candidates (`asReceptorEGT`, basal Archaeplastida/Viridiplantae stem acquisitions nesting strictly with plastid/cyanobacterial or $\alpha$-proteobacterial organellar progenitors) are explicitly separated from post-endosymbiotic and non-organellar exogenous `HGT` (`asReceptorHGT`, e.g., Acidobacteriota, Bacillota, Actinomycetota, Myxococcota, Fungi, SAR, Viruses, or derived land-plant crown acquisitions); and (3) recent nuclear plastid/mitochondrial DNA insertions (`nupts`/`numts`, `IGT`) show `95%–100%` nucleotide identity to the host's own organellar genome and are immediately identifiable by BLASTN against host ptDNA/mtDNA.
- **Model Reviewer Response:** *"We explicitly partitioned endosymbiotic organellar heritage from exogenous HGT: recent intracellular organelle-to-nucleus insertions (`nupts`/`numts`) share near-identical nucleotide sequence with host ptDNA/mtDNA, while ancient primary organellar transfers (`asReceptorEGT`) map to the basal Archaeplastida stem with canonical cyanobacterial/plastid donor affinity (`2,496` genes in our 123-genome pan-plant dataset) and are reported separately from the `7,385` exogenous `asReceptorHGT` acquisitions derived from non-plastid bacterial phyla, fungi, SAR, and viruses across post-endosymbiotic divergences."*

#### `FAQ-16` — *"How should we report and interpret candidates with `Role = unresolved` in `HGT_final_info.txt`?"*
- **Methodological Principle:** An `unresolved` row **passed** unrooted nested clade discovery, quantitative `M1–M4` metric cutoffs, and bilateral host chromosomal synteny—meaning lateral gene sharing between `QueryNode` and `PartnerNode` is strongly supported, while exact donor-vs-receptor root polarity could not be unanimously fixed across all evaluated rootings.
- **Model Reviewer Response:** *"Loci with `Role = unresolved` satisfy all unrooted topological nesting, quantitative similarity (`AI`/`hU`/`hBL`), and bilateral nuclear host-synteny criteria for lateral transfer between the focal and partner clades, but exhibit root-placement ambiguity within the 5% MAD sensitivity window. Following conservative best practice, we exclude `unresolved` loci from directional donor-flux and `timeHGT` molecular-clock totals while retaining them in the full audited catalog (`HGT_final_info.txt`) with their majority vote recorded in `DirectionPreference`."*

#### `FAQ-17` — *"What if the same gene family experienced MULTIPLE sequential horizontal transfers across different kingdoms (e.g., Bacteria $\to$ Fungi $\to$ Plants, or Bacteria $\to$ Oomycetes $\to$ Land Plants)?"*
- **Methodological Principle:** Reticulate "stepping-stone" transfers are common in soil/rhizosphere and marine ecosystems (for example, callose/glucan synthases `GS1`/`GS2` or cell-wall modifying hydrolases shared between Bacteria, SAR/Oomycetes, Fungi, and Plants). `nestedin13c` evaluates nested clades hierarchically across `NodeLevel` (`1, 2, ...`), selecting the **most proximate direct donor clade** (smallest accepted `NodeLevel`, e.g., `Chromalveolate` or `Fungi` when plants nest directly inside the oomycete/fungal radiation, which itself nests inside Bacteria!).
- **Model Reviewer Response:** *"In multi-step reticulate families (e.g., Prokaryote $\to$ Microbial Eukaryote $\to$ Land Plant), `HGTstart` evaluates nested topological splits hierarchically by `NodeLevel` and assigns `DonorNode` to the immediate proximate donor clade directly subtending the recipient radiation (verified on full ~150-tip multi-kingdom phylogenies and `IQ-TREE RELL AU` tests), rather than collapsing all ultimately prokaryotic superfamilies to Bacteria."*

---

### B.4 Substitution Saturation, Ancient Sequence Amelioration & Parameter Thresholds (`FAQ-18` – `FAQ-22`)

#### `FAQ-18` — *"Over 500–1,500 million years, nucleotide composition (`GC`, `GC3s`) and codon usage completely ameliorate to the host genome, and `Ks` saturates (`Ks >> 3`). Doesn't this erase HGT signal or invalidate ancient calls?"*
- **Methodological Principle:** That critique invalidates **Generation-1 nucleotide composition / $k$-mer tools** (which decay within `50–100 Ma`), **not** amino-acid maximum-likelihood phylogenetics (`LG+G4`)! Protein primary structure and active-site motifs conserve deep phylogenetic signal across `> 2–3 Gyr` (which is why universal ribosomal and metabolic trees resolve Archaea vs Bacteria). Furthermore, full compositional and intron amelioration in ancient HGTs is a **positive biological confirmation** of long-term nuclear residency rather than recent contamination!
- **Model Reviewer Response:** *"While nucleotide composition (`GC3s`) and synonymous substitutions (`Ks`) ameliorate and saturate over $> 100\text{–}300\text{ Ma}$—which is precisely why `HGTstart` never relies on compositional skew for discovery—amino-acid maximum-likelihood phylogenetics under `LG+G4` rate heterogeneity preserves deep topological nesting across $> 1.5\text{ Gyr}$ (as confirmed by $\Delta\ln L > +3,400\text{ to }+4,900$ in `IQ-TREE AU` tests on Mesoproterozoic `AIH` and `βCA` transfers). Indeed, the observed host-like `GC3s`, codon adaptation, and spliceosomal intron density of ancient transfers independently confirm their long-term nuclear integration."*

#### `FAQ-19` — *"Could Long-Branch Attraction (`LBA`) pull a fast-evolving native eukaryotic gene into a long-branched bacterial or viral clade?"*
- **Methodological Principle:** `LBA` is most severe under maximum parsimony or single-rate models with sparse taxon sampling. `HGTstart` mitigates `LBA` in four ways: (1) dense, taxonomy-balanced taxon sampling (`~150–300` tips breaking long branches across phyla/classes), (2) alignment column trimming removing hypervariable gappy tails, (3) gamma-distributed site-rate heterogeneity (`IQ-TREE2 LG+G4` confirmation + `--au-test`), and (4) **`hBL` branch-length proximity** (`hBL > 0` requires the query-to-donor patristic distance $B_{\text{out}}$ to be *shorter* than $B_{\text{in}}$, penalizing runaway long terminal query branches!) alongside bit-score margin `hU >= 25`.
- **Model Reviewer Response:** *"To guard against Long-Branch Attraction (`LBA`), `HGTstart` breaks long branches via taxonomy-balanced multi-phylum sampling (`-py 100 -cs 50 -sf 10`), evaluates site-rate-heterogeneous ML models (`LG+G4` in `IQ-TREE 2` with `10,000`-replicate RELL `--au-test`), and couples topology to positive bit-score margins (`hU >= 25`) and patristic branch-length proximity (`hBL`), rejecting hyper-divergent runaway orphan branches that lack genuine sequence affinity to the putative donor clade."*

#### `FAQ-20` — *"Your bootstrap cutoff `-cut 30` (or `-cut 50`) in plants seems lower than the traditional `70%` or `95%` threshold used in single-gene systematics. Doesn't `-cut 30` admit poorly supported trees?"*
- **Methodological Principle:** Two crucial facts answer this decisively: (1) in `HGTstart`, `-cut 30` governs *candidate sub-split retention* across `~250`-tip multi-kingdom trees where dense within-donor bacterial strain radiation often partitions local bootstrap support across short adjacent backbone internodes (`35%–65%`) even when global clade nesting has **`UFBoot = 98%–100%` and $p_{\text{AU}} < 10^{-40}$**; and (2) **directional polarity (`Role = asReceptor`) still enforces a conservative `70%` support contraction floor** (`DirectionCutoff = 70%`), while `M3` (`-minAI 10 -minHU 25`) and `-flank-n 2` hold BUSCO `CORE` false positives to **`0 / 43,420` (`0.000%`)**! Raising `-cut` to `90%` discards `72%` of true ancient plant transfers (`Panel C`, `Table 18.3`).
- **Model Reviewer Response:** *"In dense 150–250-tip multi-kingdom gene trees, short internal bacterial backbone edges frequently split local resampling support across adjacent nodes even when global nesting of the recipient clade inside Bacteria is decisive. Notably, `HGTstart` still contracts edges $< 70\%$ during directional polarity voting (`DirectionCutoff = 70%`) and pairs `-cut 30..50` with `M3` (`AI >= 10, hU >= 25`) and bilateral synteny (`-flank-n 2`). Empirical ablation across 50,677 plant nuclear loci and 43,420 unmasked BUSCO `CORE` controls proves that `-cut 30..50` maintains `0 / 43,420` `CORE` false positives (`100.000%` specificity) while avoiding the `3.6×` ancient-HGT recall collapse caused by `-cut 90%`, and `35 / 35` focal families independently pass `IQ-TREE RELL AU` tests ($p_{\text{AU}} < 0.05$)."*

#### `FAQ-21` — *"Aren't your `M1–M4` metric cutoffs (`-minAI 10`, `-minHU 25`, `-minHBL 1`, `-minCH 50`) somewhat arbitrary or overfitted to one dataset?"*
- **Methodological Principle:** Point directly to the **`399`-run multi-kingdom `0 → 100` `OFAT` sweeps (`Panels I–L`, `Table 18.5`)** and **`Panel B` cross-domain `F1` curves**: `M3` (`-minAI 10 -minHU 25`) sits squarely inside a broad, flat plateau (`minAI ∈ [5, 20]`, `minHU ∈ [15, 30]`) that simultaneously achieves peak $F_1$ across independent synthetic (`93.3%`), metazoan (`93.8%`), and plant (`93.5%`) cohorts without per-species tuning.
- **Model Reviewer Response:** *"Rather than tuning thresholds ad hoc on a single species, `M1–M4` were calibrated across 399 single-factor `0 → 100` `OFAT` runs spanning simulated (`138` `T1–T6` events), plant (`50,677` loci), fungal (`26` proteomes), and metazoan (`A. planipennis` + `82×2` sweeps) datasets (`Panels B, I–L`). `M3` (`-minAI 10 -minHU 25`) resides within a broad cross-kingdom performance plateau (`F1 = 93.3%–93.8%`), demonstrating high parameter stability and zero cohort overfitting."*

#### `FAQ-22` — *"Doesn't assigning $E_{\text{in}} = 1.0$ and $S_{\text{in}} = 0.0$ when the vertical ingroup is empty artificially inflate `AI` and `hU` for orphan genes?"*
- **Methodological Principle:** Under BLAST/MMseqs2 statistics, an absent vertical homolog ($0$ hits at search sensitivity $E \le 10^{-5}$) literally means the best vertical match is no better than random chance ($E_{\text{in}} \ge 1.0$, bit-score $S_{\text{in}} = 0$). Using $E_{\text{in}} = 1.0, S_{\text{in}} = 0.0$ is therefore the exact statistical boundary of a non-hit—not an arbitrary bonus—and a weak external match (e.g., $E_{\text{out}} = 10^{-4}$, $S_{\text{out}} = 18$ bits) still **fails** `M3` (`AI = 4 < 10`, `hU = 18 < 25`), while topological nesting and bilateral host synteny (`-flank-n`) remain strictly enforced.
- **Model Reviewer Response:** *"When zero non-recipient vertical homologs exist across all sampled reference buckets (`ingroup` empty), setting $E_{\text{in}} = 1.0$ and $S_{\text{in}} = 0.0$ represents the exact expectation floor of a null alignment rather than an artificial score inflation: any candidate must still achieve strong donor similarity ($E_{\text{out}} \le 10^{-10}$ and $S_{\text{out}} \ge 25$ bits under `M3`), nested donor-clade topology, and bilateral host chromosomal synteny (`0 / 80,269` `CORE` FP), while preventing the `9.2×` recall collapse on genuine lineage-specific metabolic novelties (`Panel E`)."*

---

### B.5 Molecular-Clock Dating, Geological Coexistence Bounds & WGD Event Counting (`FAQ-23` – `FAQ-26`)

#### `FAQ-23` — *"Single-gene trees have notorious rate variation and few internal fossils. Why do you report bounded `[Younger–Older] Ma` intervals instead of exact point ages with 95% Bayesian HPD bars?"*
- **Methodological Principle:** Presenting a single point estimate (e.g., `"transferred at 112.4 Ma"`) on a 200-aa horizontal gene tree creates a false sense of precision, because transfer could have occurred anywhere along the **recipient stem branch** between the recipient crown radiation (`YoungerBound` = $T_{\text{crown}}$, when all extant recipient descendants already carried the gene) and the stem split from the last non-carrier sister clade / donor coexistence ceiling (`OlderBound` = $\min(T_{\text{stem}}, T_{\text{donor\_ceiling}})$). `HGTstart` explicitly labels `timeHGT` intervals `recipient_stem_conditional_not_confidence_interval` (`Chapter 8` & `Chapter 10.2`), grounding chronology in topological synapomorphy + fossil-calibrated `TimeLine.txt` coexistence algebra (`Spearman ρ = 0.958` across calibrated host nodes; `Panel H`).
- **Model Reviewer Response:** *"Because lateral gene acquisition can occur at any point along the recipient stem branch prior to recipient crown diversification, single-point node ages conflate branch-span uncertainty with clock estimation error. `HGTstart` therefore reports bounded `[T_younger, T_older] Ma` transfer windows (`recipient_stem_conditional_not_confidence_interval`) combining penalized-likelihood `treePL` crown calibrations (`TimeLine.txt`) with donor–recipient geological coexistence ceilings (`Spearman ρ = 0.958` across calibrated host nodes)."*

#### `FAQ-24` — *"How do you enforce physical/geological time consistency so a transfer isn't dated older than the evolutionary origin of the donor clade?"*
- **Methodological Principle:** `blocks/timeHGT` and `--infer-geological-bounds` independently look up donor lineage age bounds (`DNtime`) and recipient lineage age bounds (`RNtime`) from `TimeLine.txt` (and optional `--timetree-dir` caches). The permissible transfer window is strictly intersected with the donor stem origin ceiling; if `treePL` rate distortion pushes `YoungerBound` above the transfer ceiling, `TimeConstraintStatus` flags the locus and excludes the distorted `treePL` point run in favor of audited geological bounds.
- **Model Reviewer Response:** *"`HGTstart` enforces strict temporal coexistence consistency: every `timeHGT` interval is bounded above by the donor-lineage origin ceiling (`DNtime`) and recipient stem divergence (`RNtime`), automatically flagging and quarantining any rate-distorted gene tree where penalized-likelihood smoothing violates donor–recipient coexistence (`TimeConstraintStatus`)."*

#### `FAQ-25` — *"Plants and vertebrates underwent repeated whole-genome duplications (`WGDs`) and tandem expansions. How do you avoid counting 1 ancient HGT duplicated into 12 paralogs as '12 independent HGT events'?"*
- **Methodological Principle:** Point to `HGTstart`'s **Four-Layer Ortholog/Paralog & Event Consolidation Engine** (`Chapter 6` in v4.0 / `Chapters 8 & 10` in v5.0): OMAmer `HOG` assignment $\to$ `REvolutionH-tl 2.0.1` `S`/`D` speciation-duplication event trees $\to$ `HGT_events.txt` composite-key deduplication $(\text{Species Taxid}, \text{DonorNode}, \text{HOG})$ per genome $\to$ `blocks/acrossgenomes` multi-genome root-family consolidation (e.g., collapsing `9,881` pan-Archaeplastida HGT gene copies into `5,358` species-level acquisition units and `2,055` ancestral root families!).
- **Model Reviewer Response:** *"We explicitly separated post-transfer gene family expansion (via WGD and tandem duplication) from independent horizontal acquisition events. `HGTstart` assigns every protein to an OMAmer `HOG`, resolves speciation (`S`) vs duplication (`D`) nodes via `REvolutionH-tl 2.0.1`, deduplicates within-species paralogs into unique `(TaxID, DonorNode, HOG)` events (`HGT_events.txt`), and consolidates shared multi-species orthologs into ancestral acquisition families (`acrossgenomes`), ensuring post-transfer duplications never inflate macroevolutionary HGT rates."*

#### `FAQ-26` — *"Why do `FastTree` and `IQ-TREE 2` occasionally yield slightly different local branch supports (`-cut`), and when should we use `-tbt iqtree`?"*
- **Methodological Principle:** `FastTree` uses approximate ML (`CAT` site rates + `SH-aLRT` local support), running `10×–30×` faster for initial `100–1,000`-genome discovery, whereas `IQ-TREE 2` optimizes full gamma rate heterogeneity (`LG+G4`) with `1,000`-replicate Ultrafast Bootstrap (`UFBoot`) and `SH-aLRT`. Both produce near-identical unrooted HGT clade nesting on strong `M3` transfers, while `-tbt iqtree` + `--au-test` provides gold-standard maximum-likelihood rigor for final confirmation and figure trees.
- **Model Reviewer Response:** *"Following a two-tier computational validation protocol, genome-wide candidate screening across millions of proteins was executed with `HGTstart`'s taxonomy-balanced ML engine and verified on focal/retained families using `IQ-TREE 2` (`LG+G4`, `1,000` `UFBoot` + `SH-aLRT` replicates and `10,000`-replicate RELL `--au-test`)."*

---

### B.6 Functional Domestication, Transcriptomic Expression & Wet-Lab Validation (`FAQ-27` – `FAQ-30`)

#### `FAQ-27` — *"Many horizontally transferred DNA fragments become non-functional pseudogenes (`dead-on-arrival`, like `numts`). What evidence proves your HGT genes are functionally active and under purifying selection?"*
- **Methodological Principle:** Combine five built-in lines of multi-omics evidence from `HGTstart` downstream modules (`compare`, `codonUsage`, `intron`) and Tutorial 6: (1) intact full-length ORF conservation across multiple descendant species over tens to hundreds of Myr, (2) strong purifying selection ($K_a / K_s = d_N / d_S \ll 1$, typically median $K_a / K_s \in [0.08, 0.28]$), (3) acquisition of canonical `GT–AG` spliceosomal introns (`blocks/intron`), (4) codon usage and `GC3s` amelioration toward host `CORE` optima (`blocks/codonUsage`), and (5) active poly(A)+ RNA-seq expression (`TPM > 1` / differential stress induction).
- **Model Reviewer Response:** *"Five independent signatures rule out non-functional pseudogenization: (1) multi-species coding-frame conservation across jutaan-to-hundreds of Myr; (2) pervasive purifying selection ($K_a/K_s \ll 0.5$, median $< 0.25$); (3) acquisition of canonical `GT–AG` spliceosomal introns verified by `blocks/intron`; (4) progressive `GC3s` and `CAI` amelioration toward host `CORE` distributions (`blocks/codonUsage`); and (5) active poly(A)+ mRNA transcription across developmental and stress transcriptomes."*

#### `FAQ-28` — *"Why do recently acquired prokaryotic HGTs often show lower baseline expression (`log2[TPM+1]`) and higher tissue/condition specificity (`CV`) than conserved `CORE` genes?"*
- **Methodological Principle:** As detailed in Chapter 2.4, newly integrated prokaryotic ORFs lack native eukaryotic enhancers and initially survive by capturing basal or stress-inducible promoters (or remaining epigenetically damped by flanking transposable elements until adaptive refinement). Over `0–1,500 Ma`, surviving HGTs follow a **nonlinear domestication trajectory**: acquiring spliceosomal introns (which enhance mRNA export via intron-mediated enhancement, `IME`), shedding proximal TE repression, and converging toward `CORE`-like constitutive expression breadth!
- **Model Reviewer Response:** *"Lower mean expression and elevated condition specificity (`CV`) among young prokaryotic-derived HGTs (`HGT-Pr`) reflect the canonical eukaryotic domestication lifecycle rather than artifactual noise: newly captured foreign ORFs initially function as specialized ecological/stress effectors before gradually acquiring spliceosomal introns, cis-regulatory enhancers, and `CORE`-like expression breadth over hundreds of millions of years."*

#### `FAQ-29` — *"Can spliceosomal introns inside an HGT candidate actually argue AGAINST prokaryotic origin?"*
- **Methodological Principle:** **No—quite the opposite for intermediate and ancient transfers!** While a *brand-new* (`< 1–5 Ma`) bacterial transfer typically enters as a single-exon ORF, spliceosomal introns are continuously gained inside nuclear genes over `50–1,000+ Ma` via intron transposition, tandem genomic duplication, and proto-splice-site (`MAG|R`) insertion (Chapter 2.3). Presence of canonical `GT–AG` host-spliced introns inside a phylogenetically bacterial-nested protein is **definitive molecular proof** that the gene resides inside the eukaryotic nucleus and cannot be an external bacterial contaminant!
- **Model Reviewer Response:** *"Far from contradicting prokaryotic ancestry, the presence of canonical `GT–AG` spliceosomal introns—showing intermediate exon counts and host-specific splice-site motifs between intronless bacterial donors (`MSMH_OUT`) and ancient vertical `CORE` genes (`blocks/intron`)—provides definitive molecular proof of physical eukaryotic nuclear integration and post-transfer structural domestication."*

#### `FAQ-30` — *"If a reviewer asks for experimental wet-lab validation of top HGT candidates, how should we prioritize loci from `HGT_final_info.txt` for CRISPR/Cas9 or T-DNA knockout phenotyping?"*
- **Methodological Principle:** Follow the six-criterion experimental prioritization score in Tutorial 6 (Chapter 17.2): select loci with (1) `Role = asReceptor` (`DirectionScore = 1.0`) and `AU_Reject_Vertical_H0 = yes` ($p_{\text{AU}} < 0.01$), (2) clean low-copy paralog status (`1–2` copies in host so single knockouts are not masked by `10` redundant paralogs!), (3) bilateral host synteny (`-flank-n >= 2`) + verified exon–intron transcription (`TPM >= 5`), (4) strong purifying selection ($K_a/K_s < 0.25$), (5) non-redundant metabolic/signaling annotation (`KEGG`/`Pfam`, e.g., `AIH`, `HK1–HK3`, `APRT1/2`, `GS1/2`), and (6) available homozygous T-DNA (`SALK`/`NASC`) or high-efficiency CRISPR sgRNA target exons.
- **Model Reviewer Response:** *"To bridge computational discovery with causal physiology, we prioritized low-copy, synteny-verified, `AU`-confirmed (`p_AU < 0.01`), transcriptionally active `asReceptor` loci under strong purifying selection for homozygous loss-of-function mutant phenotyping, demonstrating significant developmental, metabolic, and stress-response phenotypes relative to wild-type controls."*

---

## Appendix C: Mathematical Notation Glossary & Quick-Reference CLI Tear-Out Cheat Cards

### C.1 Unified Mathematical Notation & Algorithmic Variable Glossary

Table C.1 defines every mathematical symbol, topological set, likelihood test statistic, chronological bound, and sequence-amelioration index used across Parts I through VI of this monograph.

#### Table C.1 — Master Mathematical & Algorithmic Symbol Glossary (`HGTstart v1.0.0`)

| Symbol / Variable | Domain / Range | Governing Module | Formal Mathematical Definition & Biological Meaning |
|---|---|---|---|
| $\mathcal{T} = (V, E, \ell)$ | Unrooted / rooted ML tree | `buildtree`, `nestedin13c` | Phylogenetic gene tree with leaf/internal vertex set $V$, edge set $E$, and non-negative branch-length function $\ell: E \to \mathbb{R}_{\ge 0}$ (substitutions/site). |
| $q$ | $q \in L(\mathcal{T})$ | `nestedin13c` | Focal query protein sequence evaluated on gene tree $\mathcal{T}$. |
| $\mathcal{S}_{\text{skip}}$ (`skip`) | $\mathcal{S}_{\text{skip}} \subset L(\mathcal{T})$ | `hgt.c` (`nestedin13c`) | **Receptor Clade Set:** Focal query $q$ plus all sampled leaves on $\mathcal{T}$ belonging to the evaluated candidate receptor clade (`MSMH_IN` sorted by E-value). |
| $\mathcal{S}_{\text{out}}$ (`outgroup`) | $\mathcal{S}_{\text{out}} \subset L(\mathcal{T})$ | `hgt.c` (`nestedin13c`) | **Donor Clade Set:** Sampled tree leaves belonging to the nested partner/donor lineage at the evaluated `NodeLevel`; best E-value member reported as `MSMH_OUT`. |
| $\mathcal{S}_{\text{in}}$ (`ingroup`) | $\mathcal{S}_{\text{in}} \subset L(\mathcal{T}) \setminus \mathcal{S}_{\text{skip}}$ | `hgtinfo_find_ingroup()` | **Vertical Background Relatives:** Tree leaves sharing the taxonomic rank of the receptor's ancestor (`ancestor_of_receptor`), strictly excluding $\mathcal{S}_{\text{skip}}$ and $q$. |
| $E_{\text{in}},\, E_{\text{out}}$ | $[0, +\infty)$ | `nestedin13c` | Minimum pairwise homology E-values from query $q$ to $\mathcal{S}_{\text{in}}$ and $\mathcal{S}_{\text{out}}$, respectively; when $\mathcal{S}_{\text{in}} = \emptyset$, native baseline sets $E_{\text{in}} = 1.0$. |
| $S_{\text{in}},\, S_{\text{out}}$ | $[0, +\infty)$ (bits) | `nestedin13c` | Maximum pairwise alignment bit-scores from query $q$ to $\mathcal{S}_{\text{in}}$ and $\mathcal{S}_{\text{out}}$, respectively; when $\mathcal{S}_{\text{in}} = \emptyset$, native baseline sets $S_{\text{in}} = 0.0$. |
| $B_{\text{in}},\, B_{\text{out}}$ | $(0, +\infty)$ (subst./site) | `nestedin13c` | Minimum patristic path-length distance $d_{\mathcal{T}}(q, v)$ on ML tree $\mathcal{T}$ from $q$ to $v \in \mathcal{S}_{\text{in}}$ and $v \in \mathcal{S}_{\text{out}}$, respectively. |
| $\text{AI}$ | $(-\infty, +200]$ | `nestedin13c` (`-minAI`) | **Phylogeny-Coupled Alien Index:** $\text{AI} = \log_{10}(E_{\text{in}} + 10^{-200}) - \log_{10}(E_{\text{out}} + 10^{-200})$; $\text{AI} \ge 10 \implies E_{\text{out}} \le 10^{-10} E_{\text{in}}$. |
| $\text{hU}$ | $(-\infty, +\infty)$ (bits) | `nestedin13c` (`-minHU`) | **HGT Bit-Score Margin:** $\text{hU} = S_{\text{out}} - S_{\text{in}}$; database-size-invariant bit-score advantage of best donor homolog over best vertical relative. |
| $\text{hBL}$ | $(-100, +100]$ | `nestedin13c` (`-minHBL`) | **Normalized Branch-Length Support:** $\text{hBL} = 100 \times \frac{B_{\text{in}} - B_{\text{out}}}{B_{\text{in}} + B_{\text{out}} + 10^{-6}}$; native empty-ingroup baseline sets $\text{hBL} = 100.0$. |
| $\text{CHE},\, \text{CHS},\, \text{CHBL}$ | $[0, 100]\%$ | `calc_ch` (`-minCH`) | **Consensus Hit Support Percentages:** Percentage of all $v \in \mathcal{S}_{\text{out}}$ strictly outperforming $E_{\text{in}}$ ($E_v < E_{\text{in}}$), $S_{\text{in}}$ ($S_v > S_{\text{in}}$), or $B_{\text{in}}$ ($B_v < B_{\text{in}}$); `-minCH` gates $\min(\text{CHE}, \text{CHS})$. |
| $\text{AD}(\rho)$ | $[0, +\infty)$ | `mad.c` (`--root-method mad`) | **Minimal Ancestor Deviation** at candidate root position $\rho$: RMS relative deviation of ancestral midpoint distances $r(\rho) = \arg\min_\rho \text{AD}(\rho)$ (Tria et al. 2017). |
| $w_{\text{root}}$ | $[0, +\infty)$ (`0.05` default) | `--root-window` | **MAD Rooting Sensitivity Band:** Evaluates all distinct edge roots satisfying $\text{AD}(\rho) \le \text{AD}_{\min} \times (1 + w_{\text{root}}) + 10^{-12}$. |
| $N_{\text{roots}},\, V_{\text{rec}},\, V_{\text{don}}$ | $\mathbb{Z}_{\ge 0}$ | `HGTdirection` | Number of evaluated root scenarios (`RootScenarios`) and unanimous directional votes for `asReceptor` (`ReceptorVotes`) vs `asDonor` (`DonorVotes`). |
| $D_{\text{score}}$ | $[0, 1]$ | `DirectionScore` | **Root-Stability Score:** $D_{\text{score}} = \max(V_{\text{rec}}, V_{\text{don}}) / \max(1, N_{\text{roots}})$; strict unanimity required for final `Role` assignment. |
| $n_{\text{flank}}$ | $\mathbb{Z}_{\ge 1}$ (`1` or `2`) | `HGT_context_filter` (`-flank-n`) | Required count of distinct host-affiliated protein-coding (`CDS`) loci on **each** physical side (upstream & downstream) of an HGT block before a contig end or $\ge 10\text{-N}$ gap. |
| $r_{\text{tx}}$ | $\{1, 2, 3\}$ (`3` default) | `HGT_context_filter` (`-txr`) | Taxonomic rank required for flanking-gene host consensus: `1` = Phylum, `2` = Kingdom, `3` = Superkingdom. |
| $\Delta\ln L$ | $\mathbb{R}$ | `blocks/auTest` (`--au-test`) | **Log-Likelihood Topology Margin:** $\Delta\ln L = \ln L(\hat{\mathcal{T}}_{\text{ML}}) - \ln L(\hat{\mathcal{T}}_{H_0})$, where $H_0$ constrains recipient + vertical relatives into monophyly. |
| $p_{\text{AU}}$ | $[0, 1]$ | `blocks/auTest` (`IQ-TREE`) | **Approximately Unbiased $p$-Value** (Shimodaira 2002, `10,000` multiscale RELL bootstrap replicates); $p_{\text{AU}} < 0.05$ rejects vertical inheritance $H_0$. |
| $\mathcal{L}_{\text{PL}}(\mathbf{t}, \mathbf{r}; \lambda)$ | Penalized log-likelihood | `blocks/timeHGT` (`treePL`) | $\mathcal{L}_{\text{PL}} = \ln L_{\text{Pois}}(\mathbf{t}, \mathbf{r}) - \lambda \sum_{(u,v)} (r_u - r_v)^2$, with rate-smoothing penalty $\lambda = \text{smooth}$ (`100.0` default). |
| $[T_{\text{younger}},\, T_{\text{older}}]$ | $\mathbb{R}_{\ge 0}^2$ (Mya) | `timeHGT` / `InferredTimeHGT` | **Conditional Recipient-Stem Transfer Window:** $T_{\text{younger}} = T_{\text{crown}}(\text{recipient})$, $T_{\text{older}} = \min\big(T_{\text{stem}}(\text{recipient}),\, T_{\text{ceiling}}(\text{donor}, \text{recipient})\big)$. |
| $\text{Key}_{\text{event}}$ | Tuple | `dedup_hgt_events` | **Within-Species Event Deduplication Key:** $(\text{Species TaxID},\, \text{DonorNode},\, \text{HOG})$, collapsing post-HGT WGD/tandem paralogs into `HGT_events.txt`. |
| $\text{GC},\, \text{GC3s}$ | $[0, 1]$ or $[0, 100]\%$ | `blocks/codonUsage` | Total coding G+C fraction and G+C content at synonymous third-codon positions (`CodonW`). |
| $N_c$ (`ENC`) | $[20, 61]$ | `blocks/codonUsage` | **Effective Number of Codons** (Wright 1990): $N_c = 2 + \frac{9}{\bar{F}_2} + \frac{1}{\bar{F}_3} + \frac{5}{\bar{F}_4} + \frac{3}{\bar{F}_6}$; lower $N_c$ denotes stronger translational codon bias. |
| $\text{CAI}$ | $(0, 1]$ | `blocks/codonUsage` | **Codon Adaptation Index** (Sharp & Li 1987): geometric mean $\text{CAI} = \left(\prod_{k=1}^{L} w_k\right)^{1/L}$ of relative adaptiveness weights $w_k = \text{RSCU}_k / \text{RSCU}_{\max}$ calibrated against host `CORE` genes. |
| $K_a,\, K_s,\, \omega$ | $[0, +\infty)$ | Domestication suite | Nonsynonymous substitutions per nonsynonymous site ($K_a = d_N$), synonymous substitutions per synonymous site ($K_s = d_S$), and selective pressure ratio $\omega = K_a / K_s$ (`YN00`, Yang & Nielsen 2000). |

---

### C.2 Quick-Reference CLI Tear-Out Cheat Card 1 — Core Execution Modes & Diagnostics

```bash
# ==============================================================================
# CARD 1: HGTstart v1.0.0 — PRE-FLIGHT DIAGNOSTICS & FOUR CORE EXECUTION MODES
# ==============================================================================

# 0. Verify isolated bundled runtime, helper binaries, and reference database:
./hgtstart --check-runtime
./hgtstart --version

# 1. Mode 1 — SINGLESEQ (< 2 min rapid check of 1 target protein + optional synteny):
./hgtstart -mode singleseq \
  -db /path/to/hgtstart_db_thin \
  -fl proteome.faa -target AT5G08170 -id 3702 \
  -gnm genome.fna -gff3 genes.gff3 \
  -preset M3 -cut 50 -flank-n 1 --direction-outgroup-assist --au-test \
  -th 8 -workdir out_AIH_single

# 2. Mode 2 — MULTISEQS (targeted candidate panel across 1 or N species):
./hgtstart -mode multiseqs \
  -db /path/to/hgtstart_db_fat \
  -fl sp1.faa,sp2.faa -id 3702,3055 \
  -gnm sp1.fna,sp2.fna -gff3 sp1.gff3,sp2.gff3 \
  -target candidate_ids.txt \
  -preset M3 -cut 50 -mrn 1 -flank-n 1 \
  --direction-outgroup-assist -tbt iqtree --au-test -timeHGT \
  -th 8 -pj 2 -workdir out_candidates_fat

# 3. Mode 3 — SINGLEGENOME (complete proteome + BUSCO CORE + codon/intron/HTML report):
./hgtstart -mode singlegenome \
  -db /path/to/hgtstart_db_thin \
  -fl proteome.primary.faa -gnm genome.fna -gff3 genes.longest.gff3 -id 3702 \
  -preset M3 -cut 30 -mrn 1 -flank-n 2 -txr 3 \
  --direction-outgroup-assist -timeHGT --au-test \
  -th 4 -pj 4 -sss -workdir out_Athaliana_M3

# 4. Mode 4 — MULTIGENOMES (joint cross-species HOG/BMG pangenome campaign + Dual-Scope Cohort-LCA):
./hgtstart -mode multigenomes \
  -db /path/to/hgtstart_db_thin \
  -fl proteomes.list -id taxids.list -gnm genomes.list -gff3 gffs.list \
  -preset M3 -cut 30 -mrn 1 -flank-n 2 -txr 3 \
  --direction-outgroup-assist -timeHGT \
  -th 4 -pj 4 -sss -workdir out_CladePangenome
```

---

### C.3 Quick-Reference CLI Tear-Out Cheat Card 2 — Stringency Tiers (`M1–M4`) & Domain Recipes

```bash
# ==============================================================================
# CARD 2: STANDARDIZED STRINGENCY TIERS (M1–M4) & DOMAIN-OPTIMAL FLAG BUNDLES
# ==============================================================================

# --- THE FOUR FIRST-CLASS CALIBRATED PRESETS (-preset M1|M2|M3|M4; explicit -min* flags override) ---
# -preset M1 (Branch-Length Discovery / Fungal Optimal):  minHBL=1,  minAI=0,  minHU=0,  minCH=0,  dual_scope=auto
# -preset M2 (Moderate Consensus / Metazoa & Protists):   minHU=20,  minCH=50, minAI=0,  minHBL=0, dual_scope=auto
# -preset M3 (Universal Pareto Default, F1=93.3-93.8%):   minAI=10,  minHU=25, minHBL=0, minCH=0,  dual_scope=auto
# -preset M4 (Ultra-Strict Recent Transfer Gate):         minAI=45,  minHU=70, minHBL=1, minCH=80, dual_scope=off

# [A] ARCHAEPLASTIDA (Plants & Green/Red Algae — Chromosome Assembly):
-preset M3 -cut 30 -mrn 1 -flank-n 2 -txr 3 --direction-outgroup-assist -timeHGT
# (Note: switch to -flank-n 1 for fragmented draft ferns/gymnosperms; add -prefilter on -pfhu 60 for >4 Gb genomes)

# [B] FUNGI (Ascomycota, Basidiomycota, Mucoromycota — 0/18,796 CORE FP Preset):
-preset M1 -cut 70 -mrn 2 -ssn 2 -flank-n 1 -txr 3 --direction-outgroup-assist
# (Note: use -mrn 1 when running a single isolated fungal genome without sister species)

# [C] METAZOA — INVERTEBRATES / ARTHROPODA (Cobiont & Reverse-Polarity Hardened):
-preset M3 -cut 50 -mrn 1 -flank-n 2 -txr 3 --direction-outgroup-assist --au-test
# (Note: switch to -flank-n 1 if scaffold N50 < 300 kb)

# [D] METAZOA — VERTEBRATA (High-Paralogy Chordate Genomes):
-preset M3 -minAI 30 -minHU 50 -minCH 70 -cut 70 -mrn 2 -flank-n 3 -txr 3 -prefilter on -pfhu 60 --au-test

# [E] PROKARYOTES — BACTERIA & ARCHAEA (Inter-Phylum Transfers + GTDB R232):
-preset M3 -cut 70 -mrn 2 -flank-n 1 -txr 1 --gtdb-tip-taxa gtdb_tips.tsv
# (CRITICAL: -txr 1 enforces Phylum-rank flanks; never leave -txr 3 Superkingdom on prokaryotic hosts!)
```

---

### C.4 Quick-Reference CLI Tear-Out Cheat Card 3 — HPC Sharding, Checkpointing & Rapid Audits

```bash
# ==============================================================================
# CARD 3: DISTRIBUTED HPC SHARDING (SLURM / PBS / LSF) & POST-RUN QUALITY AUDITS
# ==============================================================================

# 1. Distributed Step 0 across 100+ assemblies (assembly-parallel preparation):
./hgtstart -mode multigenomes -db $DB -fl fl.list -id id.list -gnm gnm.list -gff3 gff.list \
  -workdir work_123spp --step 0 --case 500 --step0-part plan
bash work_123spp/case_commands/step0.inputs.sh
# -> Submit lines of work_123spp/case_commands/step0.assemblies.sh as SLURM array [1..M]
bash work_123spp/case_commands/step0.merge.sh

# 2. Distributed Step 1 across 500 family-aligned shards (using node-local NVMe scratch):
# Inside SLURM array script (#SBATCH --array=1-500 --cpus-per-task=16 --mem=32G):
export HGTSTART_NODE_SCRATCH="${SLURM_TMPDIR:-/tmp}"
./hgtstart -mode multigenomes -db $DB -fl fl.list -id id.list -gnm gnm.list -gff3 gff.list \
  -workdir work_123spp -step 1 --case 500 --case-id ${SLURM_ARRAY_TASK_ID} \
  -th 4 -pj 4 --node-scratch -sss -resume

# 3. Audit Step-1 barrier completion & resubmit any preempted shards:
./hgtstart --check-step 1 --workdir work_123spp
./hgtstart --status --workdir work_123spp

# 4. Execute Step 2 (inference, synteny decontamination, dating, HTML & species collation):
./hgtstart -mode multigenomes -db $DB -fl fl.list -id id.list -gnm gnm.list -gff3 gff.list \
  -workdir work_123spp -step 2 --case 500 --wait-previous 120 \
  -preset M3 -cut 30 -mrn 1 -flank-n 2 --direction-outgroup-assist -timeHGT \
  -th 8 -pj 4

# 5. Five-Second Post-Run Quality & Specificity Audit One-Liners:
# (a) Count retained HGT loci by directional Role:
awk -F'\t' 'NR>1 {c[$3]++} END {for (k in c) print k, c[k]}' work_123spp/HGT_final_info.txt
# (b) Verify 0 overlap between BUSCO CORE negative controls and retained HGTs:
comm -12 <(sort -u sp1_dir/COREids.txt) <(sort -u sp1_dir/HGTids.txt) | wc -l
# (c) Summarize flanking/scaffold rejection reasons in HGT_context_filter.tsv:
awk -F'\t' 'NR>1 {c[$NF]++} END {for (k in c) print c[k], k}' sp1_dir/HGT_context_filter.tsv | sort -nr


# ==============================================================================
# CARD 4: PRACTICAL FIELD TIPS & TWO-STAGE FASTTREE -> IQ-TREE WORKFLOW
# ==============================================================================

# 1. Two-Stage Fast-Screen -> High-Precision IQ-TREE Refinement (Single Genome):
#    For large eukaryotic proteomes (20,000–50,000+ proteins), run a rapid whole-genome
#    prefiltered FastTree screen first (using permissive -preset M1 so zero borderline
#    candidates are lost), then refine ONLY the candidate HGT IDs with full IQ-TREE ML,
#    RELL AU topology testing, and treePL dating via `-mode multiseqs -target`:
./hgtstart -mode singlegenome -db /path/to/hgtstart_db_thin \
  -fl sp.faa -id 3702 -gnm sp.fna -gff3 sp.gff3 \
  -prefilter on -tbt FastTree -preset M1 -cut 50 -flank-n 1 -sss -th 16 -workdir sp_stage1_fast

./hgtstart -mode multiseqs -db /path/to/hgtstart_db_thin \
  -fl sp.faa -id 3702 -target sp_stage1_fast/results/HGTids.txt \
  -gnm sp.fna -gff3 sp.gff3 \
  -tbt iqtree -preset M3 -cut 70 -flank-n 1 --au-test -timeHGT -th 16 -workdir sp_stage2_iqtree

# 2. Instant Preset & Flanking Sweeps Without Rebuilding Gene Trees:
#    Once Step 1 trees exist, evaluate M1/M2/M3/M4 or `-flank-n 1|2|3` in seconds via
#    `-step 2 -force` (or `blocks/inferHGT --annotate-only`) with zero alignment/tree cost.

# 3. Giant Multi-Domain Proteins (>3,000 aa):
#    Keep `-align auto` (default): HGTstart automatically switches from MUSCLE to
#   MAFFT/FAMSA above 3,000 aa so ultra-long proteins are never dropped during alignment.

# 4. Demo vs. Production Reference Databases & Web Portal Scope:
#    The bundled `demo/mini_thin_db` (<2 MB) is strictly for <1 min 4-mode installation
#    verification. Always use the full `thin` (69.59M), `middle` (94.14M), or `fat` (136.38M)
#    reference database (https://www.hgtstart.cn/download/) for real biological analyses.
#    The web portal (https://www.hgtstart.cn) supports Search, Browse, and `singleseq`
#    Predict queries; run `multiseqs`, `singlegenome`, and `multigenomes` via the CLI.
```

---

## Appendix D: Comprehensive Curated Bibliography (120 Foundational & Modern References, 1928–2026)

1. **Griffith, F.** (1928). The significance of pneumococcal types. *Journal of Hygiene*, 27(2), 113–159. *(Discovery of the bacterial "transforming principle," the historical foundation of horizontal gene transfer.)*
2. **Avery, O. T., MacLeod, C. M., & McCarty, M.** (1944). Studies on the chemical nature of the substance inducing transformation of pneumococcal types: Induction of transformation by a desoxyribonucleic acid fraction isolated from Pneumococcus Type III. *Journal of Experimental Medicine*, 79(2), 137–158.
3. **Lederberg, J., & Tatum, E. L.** (1946). Gene recombination in *Escherichia coli*. *Nature*, 158(4016), 558.
4. **Freeman, V. J.** (1951). Studies on the virulence of bacteriophage-infected strains of *Corynebacterium diphtheriae*. *Journal of Bacteriology*, 61(6), 675–688. *(First demonstration of phage-mediated transduction of toxin virulence.)*
5. **Zinder, N. D., & Lederberg, J.** (1952). Genetic exchange in *Salmonella*. *Journal of Bacteriology*, 64(5), 679–699.
6. **Ochiai, K., Yamanaka, T., Kimura, K., & Sawada, O.** (1959). Inheritance of drug resistance (and its transfer) between *Shigella* strains and between *Shigella* and *E. coli* strains. *Nihon Iji Shimpo*, 1861, 34–46.
7. **Akiba, T., Koyama, K., Ishiki, Y., Kimura, S., & Fukushima, T.** (1960). On the mechanism of the development of multiple-drug-resistant clones of *Shigella*. *Japanese Journal of Microbiology*, 4(2), 219–227.
8. **Watanabe, T.** (1963). Infective heredity of multiple drug resistance in bacteria. *Bacteriological Reviews*, 27(1), 87–115.
9. **Sagan, L. (Margulis, L.)** (1967). On the origin of mitosing cells. *Journal of Theoretical Biology*, 14(3), 225–274.
10. **Margulis, L.** (1970). *Origin of Eukaryotic Cells*. Yale University Press, New Haven, CT.
11. **Felsenstein, J.** (1978). Cases in which parsimony or compatibility methods will be positively misleading. *Systematic Zoology*, 27(4), 401–410. *(Formal characterization of Long-Branch Attraction.)*
12. **Felsenstein, J.** (1981). Evolutionary trees from DNA sequences: A maximum likelihood approach. *Journal of Molecular Evolution*, 17(6), 368–376.
13. **Ikemura, T.** (1981). Correlation between the abundance of *Escherichia coli* transfer RNAs and the occurrence of the respective codons in its protein genes (`Fop`). *Journal of Molecular Biology*, 151(3), 389–409.
14. **Syvanen, M.** (1985). Cross-species gene transfer; implications for a new theory of evolution. *Journal of Theoretical Biology*, 112(2), 333–343.
15. **Sharp, P. M., & Li, W.-H.** (1987). The Codon Adaptation Index—a measure of directional synonymous codon usage bias, and its potential applications (`CAI`). *Nucleic Acids Research*, 15(3), 1281–1295.
16. **Kishino, H., & Hasegawa, M.** (1989). Evaluation of the maximum likelihood estimate of the evolutionary tree topologies from DNA sequence data, and the branching order in Hominoidea (`KH` test). *Journal of Molecular Evolution*, 29(2), 170–179.
17. **Smith, M. W., Feng, D. F., & Doolittle, R. F.** (1992). Evolution by acquisition: The case for horizontal gene transfers. *Trends in Biochemical Sciences*, 17(12), 489–493.
18. **Wright, F.** (1990). The 'effective number of codons' used in a gene (`Nc` / `ENC`). *Gene*, 87(1), 23–29.
19. **Médigue, C., Rouxel, T., Vigier, P., Hénaut, A., & Danchin, A.** (1991). Evidence for horizontal gene transfer in *Escherichia coli* speciation. *Journal of Molecular Biology*, 222(4), 851–856.
20. **Kidwell, M. G.** (1992). Horizontal transfer of *P* elements and other short inverted repeat transposons. *Genetica*, 86(1–3), 275–286.
21. **Kyte, J., & Doolittle, R. F.** (1982). A simple method for displaying the hydropathic character of a protein (`GRAVY`). *Journal of Molecular Biology*, 157(1), 105–132.
22. **Lobry, J. R., & Gautier, C.** (1994). Hydrophobicity, expressivity and aromaticity are the major trends of amino-acid usage in 999 *Escherichia coli* chromosome-encoded genes (`Aromo`). *Nucleic Acids Research*, 22(15), 3174–3180.
23. **Karlin, S., & Burge, C.** (1995). Dinucleotide relative abundance extremes: A genomic signature. *Trends in Genetics*, 11(7), 283–290.
24. **Lawrence, J. G., & Ochman, H.** (1997). Amelioration of bacterial genomes: Rates of change and exchange. *Journal of Molecular Evolution*, 44(4), 383–397. *(Foundational mathematical model of post-transfer sequence amelioration.)*
25. **Lawrence, J. G., & Ochman, H.** (1998). Molecular archaeology of the *Escherichia coli* genome. *Proceedings of the National Academy of Sciences USA*, 95(16), 9413–9417.
26. **Doolittle, W. F.** (1998). You are what you eat: A gene transfer ratchet could account for bacterial genes in eukaryotic nuclear genomes. *Trends in Genetics*, 14(8), 307–311.
27. **Woese, C. R.** (1998). The universal ancestor. *Proceedings of the National Academy of Sciences USA*, 95(12), 6854–6859.
28. **Doolittle, W. F.** (1999). Phylogenetic classification and the universal tree. *Science*, 284(5423), 2124–2128.
29. **Jain, R., Rivera, M. C., & Lake, J. A.** (1999). Horizontal gene transfer among genomes: The complexity hypothesis. *Proceedings of the National Academy of Sciences USA*, 96(7), 3801–3806.
30. **Nelson, K. E., Clayton, R. A., Gill, S. R., Gwinn, M. L., Dodson, R. J., Haft, D. H., ... & Fraser, C. M.** (1999). Evidence for lateral gene transfer between Archaea and Bacteria from genome sequence of *Thermotoga maritima*. *Nature*, 399(6734), 323–329.
31. **Shimodaira, H., & Hasegawa, M.** (1999). Multiple comparisons of log-likelihoods with applications to phylogenetic inference (`SH` test). *Molecular Biology and Evolution*, 16(8), 1114–1116.
32. **Ochman, H., Lawrence, J. G., & Groisman, E. A.** (2000). Lateral gene transfer and the nature of bacterial innovation. *Nature*, 405(6784), 299–304.
33. **Garcia-Vallvé, S., Romeu, A., & Palau, J.** (2000). Horizontal gene transfer in bacterial and archaeal complete genomes (`HGT-DB`). *Genome Research*, 10(11), 1719–1725.
34. **Yang, Z., & Nielsen, R.** (2000). Estimating synonymous and nonsynonymous substitution rates under realistic evolutionary models (`YN00` $K_a/K_s$). *Molecular Biology and Evolution*, 17(1), 32–43.
35. **Peden, J. F.** (2000). *Analysis of Codon Usage* (`CodonW`). PhD Thesis, University of Nottingham, UK.
36. **International Human Genome Sequencing Consortium.** (2001). Initial sequencing and analysis of the human genome. *Nature*, 409(6822), 860–921.
37. **Salzberg, S. L., White, O., Peterson, J., & Eisen, J. A.** (2001). Microbial genes in the human genome: Lateral transfer or gene loss? *Science*, 292(5523), 1903–1906. *(Classic refutation of pairwise BLAST HGT claims caused by sparse eukaryotic sampling and differential gene loss.)*
38. **Stanhope, M. J., Lupas, A., Italia, M. J., Koretke, K. K., Volker, C., & Brown, J. R.** (2001). Phylogenetic analyses do not support horizontal gene transfers from bacteria to vertebrates. *Nature*, 411(6840), 940–944.
39. **Koonin, E. V., Makarova, K. S., & Aravind, L.** (2001). Horizontal gene transfer in prokaryotes: Quantification and classification. *Annual Review of Microbiology*, 55, 709–742.
40. **Karlin, S.** (2001). Detecting anomalous gene clusters and pathogenicity islands in diverse bacterial genomes. *Trends in Microbiology*, 9(7), 335–343.
41. **Shimodaira, H.** (2002). An approximately unbiased test of phylogenetic tree selection (`AU` test via multiscale `RELL` bootstrap). *Systematic Biology*, 51(3), 492–508.
42. **Woese, C. R.** (2002). On the evolution of cells. *Proceedings of the National Academy of Sciences USA*, 99(13), 8742–8747.
43. **Sanderson, M. J.** (2002). Estimating absolute rates of molecular evolution and divergence times: A penalized likelihood approach (`r8s` / `treePL` foundation). *Molecular Biology and Evolution*, 19(1), 101–109.
44. **Martin, W., Rujan, T., Richly, E., Hansen, A., Cornelsen, S., Lins, T., ... & Penny, D.** (2002). Evolutionary analysis of *Arabidopsis*, cyanobacterial, and chloroplast genomes reveals plastid phylogeny and thousands of cyanobacterial genes in the nucleus (`EGT`). *Proceedings of the National Academy of Sciences USA*, 99(19), 12246–12251.
45. **Gogarten, J. P., Doolittle, W. F., & Lawrence, J. G.** (2002). Prokaryotic evolution in light of gene transfer. *Molecular Biology and Evolution*, 19(12), 2226–2238.
46. **Boucher, Y., Douady, C. J., Papke, R. T., Walsh, D. A., Boudreau, M. E. R., Nesbø, C. L., ... & Doolittle, W. F.** (2003). Lateral gene transfer and the origins of prokaryotic groups. *Annual Review of Genetics*, 37, 283–328.
47. **Andersson, J. O., Sjögren, Å. M., Davis, L. A., Embley, T. M., & Roger, A. J.** (2003). Phylogenetic analyses of diplomonad genes reveal frequent lateral gene transfers affecting eukaryotes. *Current Biology*, 13(2), 94–104.
48. **Timmis, J. N., Ayliffe, M. A., Huang, C. Y., & Martin, W.** (2004). Endosymbiotic gene transfer: Organelle genomes forge eukaryotic chromosomes (`EGT` and `IGT`). *Nature Reviews Genetics*, 5(2), 123–135.
49. **Edgar, R. C.** (2004). MUSCLE: Multiple sequence alignment with high accuracy and high throughput. *Nucleic Acids Research*, 32(5), 1792–1797.
50. **Hall, C., Brachat, S., & Dietrich, F. S.** (2005). Contribution of horizontal gene transfer to the evolution of *Saccharomyces cerevisiae*. *Eukaryotic Cell*, 4(6), 1102–1115.
51. **Gogarten, J. P., & Townsend, J. P.** (2005). Horizontal gene transfer, genome innovation and evolution. *Nature Reviews Microbiology*, 3(9), 679–687.
52. **Thomas, C. M., & Nielsen, K. M.** (2005). Mechanisms of, and barriers to, horizontal gene transfer between bacteria. *Nature Reviews Microbiology*, 3(9), 711–721.
53. **Waack, S., Keller, O., Asper, R., Brodag, T., Damm, C., Fricke, W. F., ... & Merkl, R.** (2006). Score-based prediction of genomic islands in prokaryotic genomes using hidden Markov models (`SIGI-HMM`). *BMC Bioinformatics*, 7, 142.
54. **Vernikos, G. S., & Parkhill, J.** (2006). Interpolated variable order motifs for identification of horizontally acquired DNA: Revisiting the *Salmonella* pathogenicity island (`Alien_Hunter`). *Bioinformatics*, 22(18), 2196–2203.
55. **Podell, S., & Gaasterland, T.** (2007). DarkHorse: A method for genome-wide prediction of horizontal gene transfer (`LPI`). *Genome Biology*, 8(2), R16.
56. **Hotopp, J. C. D., Clark, M. E., Oliveira, D. C., Foster, J. M., Fischer, P., Torres, M. C. M., ... & Werren, J. H.** (2007). Widespread lateral gene transfer from intracellular bacteria (*Wolbachia*) to multicellular eukaryotes. *Science*, 317(5845), 1753–1756.
57. **Yue, J., Hu, X., Sun, H., Yang, Y., & Huang, J.** (2012). Widespread impact of horizontal gene transfer on plant colonization of land (*Physcomitrium patens*). *Nature Communications*, 3, 1152.
58. **Gladyshev, E. A., Meselson, M., & Arkhipova, I. R.** (2008). Massive horizontal gene transfer in bdelloid rotifers. *Science*, 320(5880), 1210–1213. *(Introduced the Alien Index `AI` formulation.)*
59. **Keeling, P. J., & Palmer, J. D.** (2008). Horizontal gene transfer in eukaryotic evolution. *Nature Reviews Genetics*, 9(8), 605–618.
60. **Hsiao, W., Wan, I., Jones, S. J., & Brinkman, F. S.** (2003). IslandPath: Aiding detection of genomic islands in prokaryotes. *Bioinformatics*, 19(3), 418–420.
61. **Langille, M. G., Hsiao, W. W., & Brinkman, F. S.** (2008). Evaluation of genomic island predictors using a comparative genomics approach (`IslandPath-DIMOB`). *BMC Bioinformatics*, 9, 329.
62. **Boto, L.** (2010). Horizontal gene transfer in evolution: Facts and challenges. *Proceedings of the Royal Society B*, 277(1683), 819–827.
63. **Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L.** (2009). BLAST+: Architecture and applications. *BMC Bioinformatics*, 10, 421.
64. **Capella-Gutiérrez, S., Silla-Martínez, J. M., & Gabaldón, T.** (2009). trimAl: A tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics*, 25(15), 1972–1973.
65. **Moran, N. A., & Jarvik, T.** (2010). Lateral transfer of genes from fungi underlies carotenoid production in aphids. *Science*, 328(5978), 624–627.
66. **Price, M. N., Dehal, P. S., & Arkin, A. P.** (2010). FastTree 2—approximately maximum-likelihood trees for large alignments. *PLoS ONE*, 5(3), e9490.
67. **Yoshida, S., Maruyama, S., Nozaki, H., & Shirasu, K.** (2010). Horizontal gene transfer by the parasitic plant *Striga hermonthica*. *Science*, 328(5982), 1128.
68. **Danchin, E. G. J., Rosso, M.-N., Vieira, P., de Almeida-Engler, J., Coutinho, P. M., Henrissat, B., & Abad, P.** (2010). Multiple lateral gene transfers and duplications have promoted plant parasitism ability in nematodes. *Proceedings of the National Academy of Sciences USA*, 107(41), 17651–17656.
69. **Richards, T. A., Soanes, D. M., Jones, M. D., Vasieva, O., Leonard, G., Paszkiewicz, K., ... & Talbot, N. J.** (2011). Horizontal gene transfer facilitated the evolution of plant parasitic mechanisms in the oomycetes. *Proceedings of the National Academy of Sciences USA*, 108(37), 15258–15263.
70. **Eddy, S. R.** (2011). Accelerated profile HMM searches (`HMMER3`). *PLoS Computational Biology*, 7(10), e1002195.
71. **Bansal, M. S., Alm, E. J., & Kellis, M.** (2012). Efficient algorithms for the reconciliation problem with gene duplication, horizontal transfer and loss (`RANGER-DTL`). *Bioinformatics*, 28(12), i283–i291.
72. **Stolzer, M., Lai, H., Xu, M., Sathaye, D., Vernot, B., & Durand, D.** (2012). Inferring duplications, losses, transfers and incomplete lineage sorting with nonbinary species trees (`Notung`). *Bioinformatics*, 28(18), i409–i415.
73. **Smith, S. A., & O'Meara, B. C.** (2012). `treePL`: Divergence time estimation using penalized likelihood for large phylogenies. *Bioinformatics*, 28(20), 2689–2690.
74. **de Jonge, R., van Esse, H. P., Maruthachalam, K., Bolton, M. D., Santhanam, P., Saber, M. K., ... & Thomma, B. P.** (2012). Tomato immune receptor Ve1 recognizes effector of multiple fungal pathogens uncovered by genome and RNA sequencing (`VdAve1` plant-to-fungus reverse transfer). *Proceedings of the National Academy of Sciences USA*, 109(13), 5110–5115.
75. **Acuña, R., Padilla, B. E., Flórez-Ramos, C. P., Rubio, J. D., Herrera, J. C., Benavides, P., ... & Rose, J. K.** (2012). Adaptive horizontal transfer of a bacterial gene (`HhMAN1`) to an invasive insect pest of coffee. *Proceedings of the National Academy of Sciences USA*, 109(11), 4197–4202.
76. **Lang, A. S., Zhaxybayeva, O., & Beatty, J. T.** (2012). Gene transfer agents: Phage-like elements of genetic exchange (`GTAs`). *Nature Reviews Microbiology*, 10(7), 472–482.
77. **Schönknecht, G., Chen, W.-H., Ternes, C. M., Barbier, G. G., Shrestha, R. P., Stanke, M., ... & Weber, A. P.** (2013). Gene transfer from bacteria and archaea facilitated evolution of an extremophilic eukaryotic alga (*Galdieria sulphuraria*). *Science*, 339(6124), 1207–1210.
78. **Huang, J.** (2013). Horizontal gene transfer in eukaryotes: The weak-link model. *BioEssays*, 35(10), 868–875.
79. **Katoh, K., & Standley, D. M.** (2013). MAFFT multiple sequence alignment software version 7: Improvements in performance and usability. *Molecular Biology and Evolution*, 30(4), 772–780.
80. **Szöllősi, G. J., Rosikiewicz, W., Boussau, B., Tannier, E., & Daubin, V.** (2013). Efficient exploration of the space of reconciled gene trees (`ALE`). *Systematic Biology*, 62(6), 901–912.
81. **Wybouw, N., Dermauw, W., Tirry, L., Stevens, C., Grbić, M., Feyereisen, R., & Van Leeuwen, T.** (2014). A gene horizontally transferred from bacteria protects arthropods from host plant cyanide poisoning. *eLife*, 3, e02365.
82. **Li, F.-W., Villarreal, J. C., Kelly, S., Rothfels, C. J., Melkonian, M., Frangedakis, E., ... & Pryer, K. M.** (2014). Horizontal transfer of an adaptive chimeric photoreceptor (`neochrome`) from bryophytes to ferns. *Proceedings of the National Academy of Sciences USA*, 111(18), 6672–6677.
83. **Zhu, Q., Kosoy, M., & Dittmar, K.** (2014). `HGTector`: An automated method facilitating genome-wide discovery of putative horizontal gene transfers. *BMC Genomics*, 15, 717.
84. **Buchfink, B., Xie, C., & Huson, D. H.** (2015). Fast and sensitive protein alignment using `DIAMOND`. *Nature Methods*, 12(1), 59–60.
85. **Crisp, A., Boschetti, C., Perry, M., Tunnacliffe, A., & Micklem, G.** (2015). Expression of multiple horizontally acquired genes is a hallmark of both vertebrate and invertebrate genomes (`hU` bit-score margin). *Genome Biology*, 16, 50.
86. **Soucy, S. M., Huang, J., & Gogarten, J. P.** (2015). Horizontal gene transfer: Building the web of life. *Nature Reviews Genetics*, 16(8), 472–482.
87. **Ku, C., Nelson-Sathi, S., Roettger, M., Sousa, F. L., Lockhart, P. J., Bryant, D., ... & Martin, W. F.** (2015). Endosymbiotic origin and differential loss of eukaryotic genes. *Nature*, 524(7566), 427–432.
88. **Boothby, T. C., Tenlen, J. R., Smith, F. W., Wang, J. R., Patanella, K. A., Nishimura, E. O., ... & Goldstein, B.** (2015). Evidence for extensive horizontal gene transfer from the draft genome of a tardigrade. *Proceedings of the National Academy of Sciences USA*, 112(52), 15976–15981. *(Cautionary benchmark case later shown to reflect bacterial cobiont co-assembly.)*
89. **Koutsovoulos, G., Kumar, S., Laetsch, D. R., Stevens, L., Daub, J., Conlon, C., ... & Blaxter, M.** (2016). No evidence for extensive horizontal gene transfer in the genome of the tardigrade *Hypsibius dujardini*. *Proceedings of the National Academy of Sciences USA*, 113(18), 5053–5058. *(Definitive demonstration of why cobiont scaffold decontamination and synteny verification are mandatory.)*
90. **Deorowicz, S., Debudaj-Grabysz, A., & Gudyś, A.** (2016). `FAMSA`: Fast and accurate multiple sequence alignment of huge protein families. *Scientific Reports*, 6, 33964.
91. **Huerta-Cepas, J., Serra, F., & Bork, P.** (2016). `ETE 3`: Reconstruction, analysis, and visualization of phylogenomic data. *Molecular Biology and Evolution*, 33(6), 1635–1638.
92. **Yang, Z., Wafula, E. K., Honaas, L. A., Zhang, H., Das, M., Fernandez-Aparicio, M., ... & dePamphilis, C. W.** (2016). Horizontal gene transfer is more frequent with increased heterotrophy and contributes to parasite adaptation (*Cuscuta* / Orobanchaceae). *Proceedings of the National Academy of Sciences USA*, 113(45), E7010–E7019.
93. **Yuan, L.,chen, X., Wang, Z., & Zhu, S.** (2023 / 2017 lineage). `HGTphyloDetect`: Facilitating the identification and phylogenetic analysis of horizontal gene transfer. *Briefings in Bioinformatics*, 24(2), bbad035.
94. **Husnik, F., & McCutcheon, J. P.** (2018). Functional horizontal gene transfer from bacteria to eukaryotes. *Nature Reviews Microbiology*, 16(2), 67–79.
95. **Steinegger, M., & Söding, J.** (2017). `MMseqs2` enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35(11), 1026–1028.
96. **Tria, F. D. K., Landan, G., & Dagan, T.** (2017). Phylogenetic rooting using minimal ancestor deviation (`MAD`). *Nature Ecology & Evolution*, 1(7), 0193.
97. **Kumar, S., Stecher, G., Suleski, M., & Hedges, S. B.** (2017). `TimeTree`: A resource for timelines, timetrees, and divergence times. *Molecular Biology and Evolution*, 34(7), 1812–1819.
98. **Hoang, D. T., Chernomor, O., von Haeseler, A., Minh, B. Q., & Vinh, L. S.** (2018). `UFBoot2`: Improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution*, 35(2), 518–522.
99. **Bansal, M. S., Kellis, M., Kordi, M., & Kundu, S.** (2018). `RANGER-DTL 2.0`: Rigorous reconstruction of gene-family evolution by duplication, transfer and loss. *Bioinformatics*, 34(18), 3214–3216.
100. **Parks, D. H., Chuvochina, M., Waite, D. W., Rinke, C., Skarshewski, A., Chaumeil, P.-A., & Hugenholtz, P.** (2018). A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life (`GTDB`). *Nature Biotechnology*, 36(10), 996–1004.
101. **Song, W., Wemheuer, B., Zhang, S., Steensen, K., & Thomas, T.** (2019). `MetaCHIP`: Community-level horizontal gene transfer identification through the combination of best-match and phylogenetic approaches. *Microbiome*, 7, 36.
102. **Sánchez-Soto, D., Agüero-Chapin, G., Armijos-Jaramillo, V., Perez-Castillo, Y., Tejera, E., Antunes, A., & Sánchez- Rodríguez, A.** (2020). `ShadowCaster`: Compositional methods under the shadow of phylogenetic models to detect horizontal gene transfers in prokaryotes. *Genes*, 11(7), 756.
103. **Cheng, S., Xian, W., Fu, Y., Marin, B., Keller, J., Wu, T., ... & Melkonian, M.** (2019). Genomes of subaerial Zygnematophyceae (*Spirogloea*, *Mesotaenium*) provide insights into land plant evolution and bacterial `GRAS`/`PYL` HGT. *Cell*, 179(5), 1057–1070.
104. **Minh, B. Q., Schmidt, H. A., Chernomor, O., Schrempf, D., Woodhams, M. D., von Haeseler, A., & Lanfear, R.** (2020). `IQ-TREE 2`: New models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution*, 37(5), 1530–1534.
105. **Morel, B., Kozlov, A. M., Stamatakis, A., & Szöllősi, G. J.** (2020). `GeneRax`: A tool for species-tree-aware maximum likelihood-based gene family tree inference under gene duplication, transfer, and loss. *Molecular Biology and Evolution*, 37(9), 2763–2774.
106. **Steenwyk, J. L., Buida, T. J., Li, Y., Shen, X.-X., & Rokas, A.** (2020). `ClipKIT`: A multiple sequence alignment trimming software for accurate phylogenomic inference. *PLoS Biology*, 18(12), e3001007.
107. **Wang, Y., Xu, J., & Fungal Secondary Metabolism Consortium.** (2020). Horizontal gene cluster transfers in *Penicillium* and filamentous Ascomycota. *Fungal Genetics and Biology*, 144, 103441.
108. **Buchfink, B., Reuter, K., & Drost, H.-G.** (2021). Sensitive protein alignments at tree-of-life scale using `DIAMOND`. *Nature Methods*, 18(4), 366–368.
109. **Manni, M., Berkeley, M. R., Seppey, M., Simão, F. A., & Zdobnov, E. M.** (2021). `BUSCO` update: Novel and streamlined workflows along with broader and deeper phylogenetic coverage for scoring of eukaryotic, prokaryotic, and viral genomes. *Molecular Biology and Evolution*, 38(10), 4647–4654.
110. **Rossier, V., Vesztrocy, A. W., Robinson-Rechavi, M., & Dessimoz, C.** (2021). `OMAmer`: Tree-driven and alignment-free protein assignment to subfamilies outperforms closest sequence approaches. *Bioinformatics*, 37(18), 2866–2873.
111. **Letunic, I., & Bork, P.** (2021). Interactive Tree Of Life (`iTOL`) v5: An online tool for phylogenetic tree display and annotation. *Nucleic Acids Research*, 49(W1), W293–W296.
112. **Xia, J., Guo, Z., Yang, Z., Han, H., Wang, S., Xu, H., ... & Zhang, Y.** (2021). Whitefly hijacks a plant detoxification gene (`BtPMaT1`) that neutralizes plant toxins. *Cell*, 184(7), 1693–1705. *(Landmark plant-to-insect reverse HGT benchmark case.)*
113. **Mistry, J., Chuguransky, S., Williams, L., Qureshi, M., Salazar, G. A., Sonnhammer, E. L., ... & Bateman, A.** (2021). `Pfam`: The protein families database in 2021. *Nucleic Acids Research*, 49(D1), D412–D419.
114. **Parks, D. H., Chuvochina, M., Rinke, C., Mussig, A. J., Chaumeil, P.-A., & Hugenholtz, P.** (2022). `GTDB`: An ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. *Nucleic Acids Research*, 50(D1), D785–D794.
115. **Ma, J., Wang, S., Zhu, X., Sun, G., Chang, G., Li, L., ... & Huang, J.** (2022). Major episodes of horizontal gene transfer drove the evolution of land plants. *Molecular Plant*, 15(5), 857–871.
116. **Li, Y., Liu, Z., Liu, C., Shi, Z., Pang, L., Chen, C., ... & Shen, X.-X.** (2022). HGT is widespread in insects and contributes to male courtship in lepidopterans (*Agrilus planipennis* & 218-insect whole-proteome benchmark). *Cell*, 185(16), 2975–2987.
117. **Koutsovoulos, G. D., Poullet, M., Elashry, A., Kozlowski, D. K., Sallet, E., Da Rocha, M., ... & Danchin, E. G. J.** (2022). `AvP`: A software package for automatic phylogenetic detection of candidate horizontal gene transfers. *PLoS Computational Biology*, 18(11), e1010686.
118. **Sahu, N., Indic, B., Wong-Bajracharya, J., Merényi, Z., Ke, H.-M., Ahrendt, S., ... & Nagy, L. G.** (2023). Vertical and horizontal gene transfer shaped plant colonization and biomass degradation in the fungal genus *Mortierella* / early-diverging fungi. *Nature Microbiology*, 8(9), 1668–1681.
119. **Ramírez-Rafael, J. A., Korchmaros, T., Stadler, P. F., & Hernandez-Rosales, M.** (2024). `REvolutionH-tl`: Fast reconstruction of orthology, paralogy, and species/gene trees from Best-Match Graphs (`BMG`). *Bioinformatics*, 40(Suppl 1), i190–i199.
120. **Denoeud, F., Godfroy, O., Cruaud, C., Heesch, S., Nehr, Z., Tadrent, N., ... & Cock, J. M.** (2024–2025). Evolutionary genomics of the emergence of brown algae as key components of coastal ecosystems (`PhaeoExplorer` 124-genome stramenopile resource). *Cell*, 187(24), 6943–6965.
