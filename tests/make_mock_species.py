#!/usr/bin/env python3
"""Generate mock multispecies result directories to test acrossgenomes matrices and heatmaps.

Layout follows v2 resultdir:
  <species>_dir/
    Query_sequences_id.txt    Eight-column QID: nid defn hid filename species mode_label HOG annot
    HGTids.txt                One HGT gene hid per line
    filesdir/<nid>_omamer.out  Optional OMAmer output for fallback tests

Create six species with 20 genes each, a pool of 30 HOGs, and 5-8 HGT genes per
species. Some HOGs are shared across species; others are species-specific.
"""
import os
import random
import shutil
import sys

random.seed(42)

# Species: (group, genus/species name, taxid, abbreviation).
SPECIES = [
    ("Glaucophyta",  "Cyanophora_paradoxa",      "2762", "Gla"),
    ("Rhodophyta",   "Porphyra_umbilicalis",     "2786", "Rho"),
    ("Rhodophyta",   "Galdieria_sulphuraria",    "130081", "Gal"),
    ("Chlorophyta",  "Chlamydomonas_reinhardtii","3055", "Chl"),
    ("Streptophyta", "Arabidopsis_thaliana",     "3702", "Ath"),
    ("Streptophyta", "Oryza_sativa",             "4530", "Osa"),
]

N_GENES = 20
N_HOGS = 30
# Widespread HOGs shared across species and private HOGs.
SHARED_HOGS = [f"HOG:E{i:07d}" for i in range(1, 9)]      # Eight widespread HOGs.
PRIVATE_HOGS = [f"HOG:E{i:07d}" for i in range(9, 31)]    # Twenty-two private HOGs.
ALL_HOGS = SHARED_HOGS + PRIVATE_HOGS


def gen_species(root, idx, clade, name, taxid, abbr):
    rd = os.path.join(root, f"{name}_dir")
    filesdir = os.path.join(rd, "filesdir")
    os.makedirs(filesdir, exist_ok=True)

    genes = [f"{name}.g{i:02d}" for i in range(1, N_GENES + 1)]
    # Assign HOG, superfamily, and mmseqs groups to each gene to simulate annotations.
    gene_hog = {}
    gene_sf = {}
    gene_mm = {}
    for i, g in enumerate(genes):
        if random.random() < 0.35:
            gene_hog[g] = random.choice(SHARED_HOGS)
        else:
            gene_hog[g] = random.choice(ALL_HOGS)
        # Leave about one-quarter of HOGs as NA to exercise the missing-OMAmer fallback.
        if random.random() < 0.25:
            gene_hog[g] = ""
        gene_sf[g] = f"SF_{random.randint(1, 12):02d}"
        gene_mm[g] = f"CLUST_{random.randint(0, 5)}"

    # Select 5-8 genes as HGT candidates.
    n_hgt = random.randint(5, 8)
    hgt_genes = random.sample(genes, n_hgt)

    # Write 8-column QID: column 7 is HOG, column 8 annot contains the mmseqs group.
    qid_path = os.path.join(rd, "Query_sequences_id.txt")
    with open(qid_path, "w") as f:
        for i, g in enumerate(genes):
            nid = f"n__{i}@@{taxid}"
            defn = f"{clade}--{clade}--{name}.{g}@@{taxid}"
            species = name.replace("_", " ")
            hog = gene_hog[g] if gene_hog[g] else "NA"
            f.write(f"{nid}\t{defn}\t{g}\t{name}.faa\t{species}\tSINGLEGENOME\t{hog}\t{gene_mm[g]}\n")

    # Write HGTids.txt.
    with open(os.path.join(rd, "HGTids.txt"), "w") as f:
        for g in hgt_genes:
            f.write(f"{g}\n")

    # Write HGT_final_info.txt: Shortname=hid in column 2 and SuperFamilyTerm in column 17.
    info_header = ["#GeneName", "Shortname", "Role", "DonorNode", "DNtime", "ReceptorNode",
                   "RNtime", "MSMH_OUT", "MSMH_IN", "AI(CHE)", "hU(CHS)", "hBL(CHBL)",
                   "NodeLevel", "OG1157Term", "EGGNOGTerm", "PANTHERTerm", "SuperFamilyTerm",
                   "InterproscanTerm", "GOTerm", "KEGGTerm", "PfamTerm", "KO"]
    with open(os.path.join(rd, "HGT_final_info.txt"), "w") as f:
        f.write("\t".join(info_header) + "\n")
        for g in genes:
            row = [""] * 22
            row[0] = f"{clade}--{clade}--{name}.{g}@@{taxid}"
            row[1] = g                       # Shortname = hid
            row[2] = "asReceptor" if g in hgt_genes else "none"
            row[3] = random.choice(["Bacteria.Firmicutes", "Bacteria.Proteobacteria",
                                    "Archaea.Euryarchaeota", "Eukaryota.Viridiplantae",
                                    "Eukaryota.Metazoa"]) if g in hgt_genes else "NA"
            row[16] = gene_sf[g]             # SuperFamilyTerm
            f.write("\t".join(row) + "\n")

    # Write filesdir omamer.out (nid -> hogid) for fallback tests.
    for i, g in enumerate(genes):
        nid = f"n__{i}@@{taxid}"
        with open(os.path.join(filesdir, f"{nid}_omamer.out"), "w") as f:
            f.write("!omamer-version: 2.1.0\n")
            f.write("qseqid\thogid\thoglevel\n")
            hog = gene_hog[g] if gene_hog[g] else "N/A"
            f.write(f"{nid}\t{hog}\tSar\n")

    return rd, hgt_genes, gene_hog


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else "/tmp/mock_species"
    if os.path.isdir(root):
        shutil.rmtree(root)
    os.makedirs(root)

    print("species\tclade\tn_hgt\tHGT genes")
    for idx, (clade, name, taxid, abbr) in enumerate(SPECIES):
        rd, hgt, gh = gen_species(root, idx, clade, name, taxid, abbr)
        print(f"{name}\t{clade}\t{len(hgt)}\t{','.join(hgt)}")

    print(f"\n[OK] mock data -> {root}")
    print(f"  {len(SPECIES)} species, {N_GENES} genes each, {N_HOGS} HOGs")


if __name__ == "__main__":
    main()
