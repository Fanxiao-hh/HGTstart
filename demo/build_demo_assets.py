#!/usr/bin/env python3
"""Build a self-contained, structurally authentic miniature HGTstart database
(`demo/mini_thin_db/`) and canonical textbook HGT demo dataset (`demo/data/`).

Demo biology:
  Query organism: Arabidopsis thaliana (NCBI taxid 3702)
  1. Ath_HGT_01     -- Canonical bacterial-to-Viridiplantae HGT positive control
                       (possesses BOTH a real finite vertical Viridiplantae ingroup
                        AND a strongly nested Bacillota bacterial donor outgroup ->
                        high finite AI > 50, high hU, high hBL, CHE=100%, CHS=100%,
                        unanimous asReceptor direction, native host flanking genes).
  2. Ath_flank_up1  -- Native Viridiplantae upstream flanking protein (negative control).
  3. Ath_flank_dn1  -- Native Viridiplantae downstream flanking protein (negative control).
  4. Ath_CORE_01    -- Conserved vertical eukaryotic RRM control protein (negative control).
"""
import gzip
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEMO_DIR = Path(__file__).resolve().parent
DB_DIR = DEMO_DIR / 'mini_thin_db'
DATA_DIR = DEMO_DIR / 'data'

AA_ALPHABET = 'ACDEFGHIKLMNPQRSTVWY'


def _plat():
    return 'mac' if sys.platform == 'darwin' else 'linux'


def _tool(name):
    p = ROOT / 'vendor' / _plat() / name
    if p.is_file() and os.access(p, os.X_OK):
        return str(p)
    found = shutil.which(name)
    if found:
        return found
    raise RuntimeError(f'Required tool not found: {name}')


def _rand_seq(rng, length):
    return 'M' + ''.join(rng.choice(AA_ALPHABET) for _ in range(length - 1))


def _mutate(rng, seq, frac):
    """Mutate fraction `frac` of positions (keeping leading M) to yield target divergence."""
    chars = list(seq)
    n_mut = max(1, int(round((len(chars) - 1) * frac)))
    idxs = rng.sample(range(1, len(chars)), min(n_mut, len(chars) - 1))
    for i in idxs:
        choices = [a for a in AA_ALPHABET if a != chars[i]]
        chars[i] = rng.choice(choices)
    return ''.join(chars)


def _write_taxdump(td_dir):
    td_dir.mkdir(parents=True, exist_ok=True)
    # (taxid, parent, rank, name)
    taxa = [
        ('1', '1', 'no rank', 'root'),
        ('131567', '1', 'no rank', 'cellular organisms'),
        ('2759', '131567', 'superkingdom', 'Eukaryota'),
        ('243', '2759', 'clade', 'Archaeplastida'),
        ('233', '2759', 'kingdom', 'Chromalveolate'),
        ('3027', '233', 'class', 'Cryptophyceae'),
        ('2608109', '233', 'clade', 'Haptista'),
        ('38254', '243', 'phylum', 'Glaucophyta'),
        ('2763', '243', 'phylum', 'Rhodophyta'),
        ('33090', '243', 'kingdom', 'Viridiplantae'),
        ('35493', '33090', 'phylum', 'Streptophyta'),
        ('3041', '33090', 'phylum', 'Chlorophyta'),
        ('3701', '35493', 'genus', 'Arabidopsis'),
        ('3702', '3701', 'species', 'Arabidopsis thaliana'),
        ('81972', '3701', 'species', 'Arabidopsis lyrata'),
        ('4527', '35493', 'genus', 'Oryza'),
        ('4530', '4527', 'species', 'Oryza sativa'),
        ('3217', '35493', 'genus', 'Physcomitrium'),
        ('3218', '3217', 'species', 'Physcomitrium patens'),
        ('3196', '35493', 'genus', 'Marchantia'),
        ('3197', '3196', 'species', 'Marchantia polymorpha'),
        ('3041', '33090', 'phylum', 'Chlorophyta'),
        ('3052', '3041', 'genus', 'Chlamydomonas'),
        ('3055', '3052', 'species', 'Chlamydomonas reinhardtii'),
        ('33208', '2759', 'kingdom', 'Metazoa'),
        ('7711', '33208', 'phylum', 'Chordata'),
        ('9605', '7711', 'genus', 'Homo'),
        ('9606', '9605', 'species', 'Homo sapiens'),
        ('4751', '2759', 'kingdom', 'Fungi'),
        ('4890', '4751', 'phylum', 'Ascomycota'),
        ('4930', '4890', 'genus', 'Saccharomyces'),
        ('4932', '4930', 'species', 'Saccharomyces cerevisiae'),
        ('2698737', '233', 'clade', 'Sar'),
        ('2836', '2698737', 'phylum', 'Bacillariophyta'),
        ('2850', '2836', 'species', 'Phaeodactylum tricornutum'),
        ('2', '131567', 'superkingdom', 'Bacteria'),
        ('1239', '2', 'phylum', 'Bacillota'),
        ('186826', '1239', 'order', 'Lactobacillales'),
        ('33958', '186826', 'family', 'Lactobacillaceae'),
        ('1578', '33958', 'genus', 'Lactobacillus'),
        ('1579', '1578', 'species', 'Lactobacillus acidophilus'),
        ('1300', '186826', 'family', 'Streptococcaceae'),
        ('1357', '1300', 'genus', 'Lactococcus'),
        ('1358', '1357', 'species', 'Lactococcus lactis'),
        ('1301', '1300', 'genus', 'Streptococcus'),
        ('1313', '1301', 'species', 'Streptococcus pneumoniae'),
        ('81852', '186826', 'family', 'Enterococcaceae'),
        ('1350', '81852', 'genus', 'Enterococcus'),
        ('1351', '1350', 'species', 'Enterococcus faecalis'),
        ('1224', '2', 'phylum', 'Pseudomonadota'),
        ('561', '1224', 'genus', 'Escherichia'),
        ('562', '561', 'species', 'Escherichia coli'),
        ('2157', '131567', 'superkingdom', 'Archaea'),
        ('28890', '2157', 'phylum', 'Euryarchaeota'),
        ('2189', '28890', 'genus', 'Methanocaldococcus'),
        ('2190', '2189', 'species', 'Methanocaldococcus jannaschii'),
    ]
    nodes_lines = []
    names_lines = []
    tail = ['', '0', '0', '11', '1', '0', '1', '1', '0', '']
    for tid, pa, rk, sci in taxa:
        nodes_lines.append('\t|\t'.join([tid, pa, rk] + tail) + '\t|\n')
        names_lines.append('\t|\t'.join([tid, sci, '', 'scientific name']) + '\t|\n')
    (td_dir / 'nodes.dmp').write_text(''.join(nodes_lines))
    (td_dir / 'names.dmp').write_text(''.join(names_lines))
    (td_dir / 'merged.dmp').write_text('')
    import hashlib
    md5 = hashlib.md5((td_dir / 'nodes.dmp').read_bytes()).hexdigest()
    (td_dir / '.hgtstart_patched.md5').write_text(f'{md5}\t2026-12-06 00:00:00\n')


def _generate_families():
    rng = random.Random(20261206)

    # Family 1: Canonical bacterial-to-plant HGT (PF01180.22 / DHOdehase)
    # Ancestral sequence -> distant outgroup, vertical plant ingroup (~38% id),
    # and bacterial donor clade -> transferred receptor clade (~80% id to Bacillota).
    anc_hgt = _rand_seq(rng, 240)
    bac_node = _mutate(rng, anc_hgt, 0.35)
    bac_sub1 = _mutate(rng, bac_node, 0.08)   # Lac / Lla / Receptor ancestor
    bac_sub2 = _mutate(rng, bac_node, 0.14)   # Spn / Efa ancestor
    rec_anc = _mutate(rng, bac_sub1, 0.12)    # HGT recipient ancestor

    ath_hgt = _mutate(rng, rec_anc, 0.03)     # Query Ath_HGT_01 (3702)
    aly_hgt = _mutate(rng, rec_anc, 0.04)     # Sister receptor Aly_HGT_01 (81972)

    lac_hgt = _mutate(rng, bac_sub1, 0.04)    # Lactobacillus acidophilus (1579)
    lla_hgt = _mutate(rng, bac_sub1, 0.06)    # Lactococcus lactis (1358)
    spn_hgt = _mutate(rng, bac_sub2, 0.05)    # Streptococcus pneumoniae (1313)
    efa_hgt = _mutate(rng, bac_sub2, 0.06)    # Enterococcus faecalis (1351)

    # Vertical Viridiplantae ingroup (~38-42% id to Ath_HGT_01, well within blastp/mmseqs detection)
    vert_plant_anc = _mutate(rng, anc_hgt, 0.28)
    ppa_hgt = _mutate(rng, vert_plant_anc, 0.06)  # Physcomitrium patens (3218)
    mpo_hgt = _mutate(rng, vert_plant_anc, 0.07)  # Marchantia polymorpha (3197)
    cre_hgt = _mutate(rng, vert_plant_anc, 0.10)  # Chlamydomonas reinhardtii (3055)

    # Distant Eukaryote/Archaea outgroups (for clean MAD rooting)
    hsa_hgt = _mutate(rng, anc_hgt, 0.42)     # Homo sapiens (9606)
    sce_hgt = _mutate(rng, anc_hgt, 0.44)     # Saccharomyces cerevisiae (4932)
    mja_hgt = _mutate(rng, anc_hgt, 0.48)     # Methanocaldococcus jannaschii (2190)

    # Family 2: Native upstream flank (PF00069.25 / Pkinase)
    anc_up = _rand_seq(rng, 220)
    plant_up = _mutate(rng, anc_up, 0.08)
    ath_up = _mutate(rng, plant_up, 0.02)
    aly_up = _mutate(rng, plant_up, 0.03)
    osa_up = _mutate(rng, plant_up, 0.07)
    ppa_up = _mutate(rng, plant_up, 0.10)
    cre_up = _mutate(rng, plant_up, 0.14)
    hsa_up = _mutate(rng, anc_up, 0.35)
    eco_up = _mutate(rng, anc_up, 0.55)

    # Family 3: Native downstream flank (PF00083.24 / Sugar_tr)
    anc_dn = _rand_seq(rng, 220)
    plant_dn = _mutate(rng, anc_dn, 0.08)
    ath_dn = _mutate(rng, plant_dn, 0.02)
    aly_dn = _mutate(rng, plant_dn, 0.03)
    osa_dn = _mutate(rng, plant_dn, 0.07)
    ppa_dn = _mutate(rng, plant_dn, 0.10)
    cre_dn = _mutate(rng, plant_dn, 0.14)
    hsa_dn = _mutate(rng, anc_dn, 0.35)
    eco_dn = _mutate(rng, anc_dn, 0.55)

    # Family 4: Conserved vertical eukaryotic BUSCO control (PF00076.22 / RRM_1)
    anc_core = _rand_seq(rng, 220)
    plant_core = _mutate(rng, anc_core, 0.06)
    ath_core = _mutate(rng, plant_core, 0.02)
    aly_core = _mutate(rng, plant_core, 0.03)
    osa_core = _mutate(rng, plant_core, 0.05)
    ppa_core = _mutate(rng, plant_core, 0.08)
    cre_core = _mutate(rng, plant_core, 0.12)
    hsa_core = _mutate(rng, anc_core, 0.25)
    sce_core = _mutate(rng, anc_core, 0.28)
    eco_core = _mutate(rng, anc_core, 0.55)

    queries = [
        ('Ath_flank_up1', ath_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP'),
        ('Ath_HGT_01', ath_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT'),
        ('Ath_flank_dn1', ath_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN'),
        ('Ath_CORE_01', ath_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE'),
    ]

    # Reference DB sequences: (nid_num, taxid, bucket, defn_prefix, hid, seq, pfam_acc, pfam_name, hog, sp_ac)
    db_records = [
        # --- Family 1 (HGT): Receptor sister + Bacillota donors + Vertical plants + Outgroups ---
        ('1001', '81972', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Arabidopsis_lyrata', 'Aly_HGT_01', aly_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'Q9DEMO1'),
        ('1002', '1579', 'Bacteria--Bacillota', 'Bacteria--Bacillota--Lactobacillus_acidophilus', 'Lac_dhodh', lac_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'P0DEMO1'),
        ('1003', '1358', 'Bacteria--Bacillota', 'Bacteria--Bacillota--Lactococcus_lactis', 'Lla_dhodh', lla_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'P0DEMO2'),
        ('1004', '1313', 'Bacteria--Bacillota', 'Bacteria--Bacillota--Streptococcus_pneumoniae', 'Spn_dhodh', spn_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'P0DEMO3'),
        ('1005', '1351', 'Bacteria--Bacillota', 'Bacteria--Bacillota--Enterococcus_faecalis', 'Efa_dhodh', efa_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'P0DEMO4'),
        ('1006', '3218', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Physcomitrium_patens', 'Ppa_dhodh', ppa_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'A9DEMO1'),
        ('1007', '3197', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Marchantia_polymorpha', 'Mpo_dhodh', mpo_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'A9DEMO2'),
        ('1008', '3055', 'Viridiplantae--Chlorophyta', 'Archaeplastida.Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii', 'Cre_dhodh', cre_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'A8DEMO1'),
        ('1009', '9606', 'Metazoa--Chordata', 'Metazoa--Chordata--Homo_sapiens', 'Hsa_dhodh', hsa_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'Q02127'),
        ('1010', '4932', 'Fungi--Ascomycota', 'Fungi--Ascomycota--Saccharomyces_cerevisiae', 'Sce_dhodh', sce_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'P28272'),
        ('1011', '2190', 'Archaea--Euryarchaeota', 'Archaea--Euryarchaeota--Methanocaldococcus_jannaschii', 'Mja_dhodh', mja_hgt, 'PF01180.22', 'DHOdehase', 'HOG:DEMO_HGT', 'Q58000'),

        # --- Family 2 (Upstream native flank) ---
        ('2001', '81972', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Arabidopsis_lyrata', 'Aly_kin', aly_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP', 'Q9KIN01'),
        ('2002', '4530', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Oryza_sativa', 'Osa_kin', osa_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP', 'Q9KIN02'),
        ('2003', '3218', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Physcomitrium_patens', 'Ppa_kin', ppa_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP', 'Q9KIN03'),
        ('2004', '3055', 'Viridiplantae--Chlorophyta', 'Archaeplastida.Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii', 'Cre_kin', cre_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP', 'Q9KIN04'),
        ('2005', '9606', 'Metazoa--Chordata', 'Metazoa--Chordata--Homo_sapiens', 'Hsa_kin', hsa_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP', 'Q9KIN05'),
        ('2006', '562', 'Bacteria--Pseudomonadota', 'Bacteria--Pseudomonadota--Escherichia_coli', 'Eco_kin', eco_up, 'PF00069.25', 'Pkinase', 'HOG:DEMO_UP', 'P0KIN06'),

        # --- Family 3 (Downstream native flank) ---
        ('3001', '81972', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Arabidopsis_lyrata', 'Aly_str', aly_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN', 'Q9STR01'),
        ('3002', '4530', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Oryza_sativa', 'Osa_str', osa_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN', 'Q9STR02'),
        ('3003', '3218', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Physcomitrium_patens', 'Ppa_str', ppa_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN', 'Q9STR03'),
        ('3004', '3055', 'Viridiplantae--Chlorophyta', 'Archaeplastida.Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii', 'Cre_str', cre_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN', 'Q9STR04'),
        ('3005', '9606', 'Metazoa--Chordata', 'Metazoa--Chordata--Homo_sapiens', 'Hsa_str', hsa_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN', 'Q9STR05'),
        ('3006', '562', 'Bacteria--Pseudomonadota', 'Bacteria--Pseudomonadota--Escherichia_coli', 'Eco_str', eco_dn, 'PF00083.24', 'Sugar_tr', 'HOG:DEMO_DN', 'P0STR06'),

        # --- Family 4 (Vertical eukaryotic control) ---
        ('4001', '81972', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Arabidopsis_lyrata', 'Aly_rrm', aly_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'Q9RRM01'),
        ('4002', '4530', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Oryza_sativa', 'Osa_rrm', osa_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'Q9RRM02'),
        ('4003', '3218', 'Viridiplantae--Streptophyta', 'Archaeplastida.Viridiplantae--Streptophyta--Physcomitrium_patens', 'Ppa_rrm', ppa_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'Q9RRM03'),
        ('4004', '3055', 'Viridiplantae--Chlorophyta', 'Archaeplastida.Viridiplantae--Chlorophyta--Chlamydomonas_reinhardtii', 'Cre_rrm', cre_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'Q9RRM04'),
        ('4005', '9606', 'Metazoa--Chordata', 'Metazoa--Chordata--Homo_sapiens', 'Hsa_rrm', hsa_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'Q9RRM05'),
        ('4006', '4932', 'Fungi--Ascomycota', 'Fungi--Ascomycota--Saccharomyces_cerevisiae', 'Sce_rrm', sce_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'Q9RRM06'),
        ('4007', '562', 'Bacteria--Pseudomonadota', 'Bacteria--Pseudomonadota--Escherichia_coli', 'Eco_rrm', eco_core, 'PF00076.22', 'RRM_1', 'HOG:DEMO_CORE', 'P0RRM07'),
    ]
    return queries, db_records


def _build_pfam_hmm(queries, db_records, pfam_dir, idx_dir, tmp_dir):
    pfam_dir.mkdir(parents=True, exist_ok=True)
    hmmbuild = _tool('hmmbuild')
    hmmpress = _tool('hmmpress')
    mafft = _tool('mafft')

    by_pfam = {}
    for qid, seq, acc, name, _ in queries:
        by_pfam.setdefault((acc, name), []).append((qid, seq))
    for num, tid, _, _, hid, seq, acc, name, _, _ in db_records:
        by_pfam.setdefault((acc, name), []).append((hid, seq))

    combined_hmm = pfam_dir / 'Pfam.hmm'
    ga_rows = []
    hmm_chunks = []
    for (acc, name), members in sorted(by_pfam.items()):
        fa = tmp_dir / f'{name}.faa'
        aln = tmp_dir / f'{name}.aln.faa'
        hmm = tmp_dir / f'{name}.hmm'
        fa.write_text(''.join(f'>{m_id}\n{m_seq}\n' for m_id, m_seq in members))
        res = subprocess.run([mafft, '--quiet', '--auto', str(fa)], capture_output=True, text=True, check=True)
        aln.write_text(res.stdout)
        subprocess.run([hmmbuild, '-n', name, str(hmm), str(aln)], check=True, capture_output=True)
        # Inject ACC and GA lines so buildhog parse_pf_pool picks up exact acc--name
        lines = hmm.read_text().splitlines(True)
        patched = []
        for ln in lines:
            patched.append(ln)
            if ln.startswith('NAME '):
                patched.append(f'ACC   {acc}\n')
            elif ln.startswith('CKSUM '):
                patched.append('GA    25.00 25.00;\n')
        hmm_chunks.append(''.join(patched))
        ga_rows.append(f'{acc}\t25.0\n')

    combined_hmm.write_text(''.join(hmm_chunks))
    for ext in ('.h3f', '.h3i', '.h3m', '.h3p'):
        p = pfam_dir / ('Pfam.hmm' + ext)
        if p.exists():
            p.unlink()
    subprocess.run([hmmpress, str(combined_hmm)], check=True, capture_output=True)
    (idx_dir / 'pfam_ga.tsv').write_text(''.join(ga_rows))


def _protein_to_cds(pep):
    codon = {
        'A': 'GCT', 'C': 'TGC', 'D': 'GAC', 'E': 'GAA', 'F': 'TTC',
        'G': 'GGT', 'H': 'CAC', 'I': 'ATC', 'K': 'AAA', 'L': 'CTG',
        'M': 'ATG', 'N': 'AAC', 'P': 'CCG', 'Q': 'CAG', 'R': 'CGT',
        'S': 'TCT', 'T': 'ACC', 'V': 'GTT', 'W': 'TGG', 'Y': 'TAC',
    }
    return ''.join(codon[a] for a in pep)


def _write_demo_inputs(queries):
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    (DATA_DIR / 'Ath_demo.faa').write_text(
        ''.join(f'>{qid}\n{seq}\n' for qid, seq, *_ in queries)
    )
    # Construct a 12,000 bp chromosome with real coding sequences embedded at exact GFF3 coordinates
    rng = random.Random(99)
    dna = [rng.choice('ACGT') for _ in range(12000)]
    starts = [500, 2500, 4500, 7000]
    gff_lines = ['##gff-version 3\n', 'Chr1\tHGTstart_demo\tregion\t1\t12000\t.\t+\t.\tID=Chr1\n']
    for idx, ((qid, seq, *_), st) in enumerate(zip(queries, starts), 1):
        cds = _protein_to_cds(seq) + 'TAA'
        en = st + len(cds) - 1
        for k, ch in enumerate(cds):
            dna[st - 1 + k] = ch
        gid = f'gene_{idx}'
        tid = f'mrna_{idx}'
        cid = f'cds_{idx}'
        gff_lines.append(f'Chr1\tHGTstart_demo\tgene\t{st}\t{en}\t.\t+\t.\tID={gid};Name={qid}\n')
        gff_lines.append(f'Chr1\tHGTstart_demo\tmRNA\t{st}\t{en}\t.\t+\t.\tID={tid};Parent={gid}\n')
        gff_lines.append(f'Chr1\tHGTstart_demo\tCDS\t{st}\t{en}\t.\t+\t0\tID={cid};Parent={tid};protein_id={qid}\n')
    genome_seq = ''.join(dna)
    wrapped = '\n'.join(genome_seq[i:i + 80] for i in range(0, len(genome_seq), 80))
    (DATA_DIR / 'Ath_demo.fna').write_text(f'>Chr1 Arabidopsis_thaliana_demo_chr\n{wrapped}\n')
    (DATA_DIR / 'Ath_demo.gff3').write_text(''.join(gff_lines))


def main():
    if DB_DIR.exists():
        shutil.rmtree(DB_DIR)
    if DATA_DIR.exists():
        shutil.rmtree(DATA_DIR)

    queries, db_records = _generate_families()
    _write_demo_inputs(queries)

    rdb = DB_DIR / 'routinedatabase'
    idx_dir = DB_DIR / 'idx'
    subdb_dir = DB_DIR / 'subdb'
    ex_subdb_dir = DB_DIR / 'exclude' / 'subdb'
    uniprot_dir = rdb / 'uniprot'
    tmp_dir = DEMO_DIR / '.tmp_build'
    for d in (rdb / 'taxdump', rdb / 'pfam', uniprot_dir, idx_dir, subdb_dir, ex_subdb_dir, tmp_dir):
        d.mkdir(parents=True, exist_ok=True)

    _write_taxdump(rdb / 'taxdump')
    _build_pfam_hmm(queries, db_records, rdb / 'pfam', idx_dir, tmp_dir)

    # TimeLine.txt & gtdb_phylum_map.tsv
    (rdb / 'TimeLine.txt').write_text(
        'Eukaryota\tArabidopsis_thaliana\t3702\t110\n'
        'Eukaryota\tStreptophyta\t35493\t470\n'
        'Eukaryota\tViridiplantae\t33090\t1000\n'
        'Eukaryota\tEukaryota\t2759\t1800\n'
        'Bacteria\tBacillota\t1239\t2800\n'
        'Bacteria\tBacteria\t2\t4000\n'
    )
    (rdb / 'gtdb_phylum_map.tsv').write_text('1239\tBacillota\n1224\tPseudomonadota\n')

    # Populate subdb/ (taxid2bucket.tsv, sub_*.pep, sub_*.offset) and idx/pfidx.gz + hogidx.gz
    tax2bucket = {}
    by_bucket = {}
    pfidx = {}
    hogidx = {}
    sp_faa_lines = []
    sp_map_lines = []

    # Include query host proteins in Swiss-Prot for rich functional & flank annotation
    for idx_q, (qid, seq, acc, name, hog) in enumerate(queries, 1):
        ac = f'Q9ATH0{idx_q}'
        sp_faa_lines.append(f'>sp|{ac}|{qid}_ARATH {name} domain protein\n{seq}\n')
        sp_map_lines.append(
            f'{ac}\tGO:0005515\tIPR000001\tPTHR10001\t{acc}\tSSF10001\tath:{qid}\tENOG50_DEMO\tK00001\n'
        )
    # Add native Arabidopsis lyrata flanking proteins to Swiss-Prot so flank_swissprot finds Viridiplantae hits!
    for num, tid, bucket, defn_prefix, hid, seq, acc, name, hog, sp_ac in db_records:
        nid = f'n_{num}@@{tid}'
        defn = f'{defn_prefix}.{hid}@@{tid}'
        tax2bucket[tid] = bucket
        by_bucket.setdefault(bucket, []).append((nid, defn, hid, seq, hog, name))
        pfidx.setdefault(f'{acc}--{name}', []).append(nid)
        hogidx.setdefault(hog, []).append(nid)
        if hid.startswith(('Aly_kin', 'Osa_kin', 'Aly_str', 'Osa_str', 'Lac_', 'Lla_')):
            sp_faa_lines.append(f'>sp|{sp_ac}|{hid} {name} homolog\n{seq}\n')
            sp_map_lines.append(
                f'{sp_ac}\tGO:0005515\tIPR000001\tPTHR10001\t{acc}\tSSF10001\tko:{sp_ac}\tENOG50_DEMO\tK00001\n'
            )

    # Also populate dual-layout subdb/<bucket>/hog/ so reference_sequences.py / blocks/compare
    # can verify CDS + protein integrity without fallback warnings.
    dual_groups = {}
    for num, tid, bucket, defn_prefix, hid, seq, acc, name, hog, sp_ac in db_records:
        nid = f'n_{num}@@{tid}'
        defn = f'{defn_prefix}.{hid}@@{tid}'
        dual_groups.setdefault((bucket, hog), []).append((nid, defn, name, hog, seq))
    for (bucket, hog), items in dual_groups.items():
        hog_dir = subdb_dir / bucket / 'hog'
        hog_dir.mkdir(parents=True, exist_ok=True)
        (hog_dir / f'{hog}.annot').write_text(''.join(f'{n}\t{d}\t{fn}\t{h}\n' for n, d, fn, h, _ in items))
        (hog_dir / f'{hog}.fasta').write_text(''.join(f'>{n}\n{s}\n' for n, _, _, _, s in items))
        (hog_dir / f'{hog}.cds').write_text(''.join(f'>{n}\n{_protein_to_cds(s)}TAA\n' for n, _, _, _, s in items))

    (subdb_dir / 'taxid2bucket.tsv').write_text(
        ''.join(f'{tid}\t{b}\n' for tid, b in sorted(tax2bucket.items()))
    )
    for bucket, recs in sorted(by_bucket.items()):
        pep_p = subdb_dir / f'sub_{bucket}.pep'
        off_p = subdb_dir / f'sub_{bucket}.offset'
        off_rows = []
        with pep_p.open('wb') as pf:
            for nid, defn, hid, seq, hog, func in recs:
                row = f'{nid}\t{defn}\t{hid}\tmini_thin_db\t{defn_prefix}\t{hog}\t{seq}\t{func}\n'.encode('utf-8')
                pos = pf.tell()
                pf.write(row)
                off_rows.append(f'{nid}\t{pos}\t{len(row)}\n')
        off_p.write_text(''.join(off_rows))

    with gzip.open(idx_dir / 'pfidx.gz', 'wt') as f:
        for pk, nids in sorted(pfidx.items()):
            f.write(pk + '\t' + '\t'.join(nids) + '\n')
    with gzip.open(idx_dir / 'hogidx.gz', 'wt') as f:
        for hk, nids in sorted(hogidx.items()):
            f.write(hk + '\t' + '\t'.join(nids) + '\n')

    # Populate exclude/subdb/ with an empty placeholder bucket (or non-overlapping reservoir)
    # so exdb directory checks pass cleanly without polluting main families
    (ex_subdb_dir / 'subdb_list.txt').write_text('Viruses--Unclassified\t1\n')
    ex_faa = ex_subdb_dir / 'sub_Viruses--Unclassified.faa'
    ex_faa.write_text('>Viruses--Unclassified--Viral_placeholder.v1@@10239\n' + ('MKLV' * 15) + '\n')
    diamond = _tool('diamond')
    subprocess.run([diamond, 'makedb', '--in', str(ex_faa), '-d', str(ex_faa) + '.dmnd', '--threads', '1'],
                   check=True, capture_output=True)

    # Populate Swiss-Prot mini DB
    sp_faa = uniprot_dir / 'uniprot_sprot.faa'
    sp_faa.write_text(''.join(sp_faa_lines))
    subprocess.run([diamond, 'makedb', '--in', str(sp_faa), '-d', str(uniprot_dir / 'uniprot_sprot.dmnd'), '--threads', '1'],
                   check=True, capture_output=True)
    with gzip.open(uniprot_dir / 'sp_annotation.tsv.gz', 'wt') as f:
        f.write(''.join(sp_map_lines))

    # Pre-warm idx/subdb_lookup SQLite indexes so mini_thin_db works on read-only mounts (e.g. Code Ocean /data)
    sys.path.insert(0, str(ROOT))
    from lib import subdb_sequences
    all_names = [f'{defn_prefix}.{hid}@@{tid}' for _, tid, _, defn_prefix, hid, *_ in db_records]
    subdb_sequences.lookup(DB_DIR, all_names)

    shutil.rmtree(tmp_dir, ignore_errors=True)
    print(f'[OK] Built mini_thin_db -> {DB_DIR}')
    print(f'[OK] Built demo inputs -> {DATA_DIR}')


if __name__ == '__main__':
    main()
