import hashlib
import json
import os
from pathlib import Path
import runpy
import shutil
import tempfile
import unittest

import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "lib") not in sys.path:
    sys.path.insert(0, str(ROOT / "lib"))

from lib import ex_global_families as egf
from lib import flank_swissprot
from lib import native_assessability as assess
from lib import step3_shards
from tools import plant_coverage_gate


def _sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _write_minimal_tax_and_db(db_root: Path) -> Path:
    tax = db_root / "routinedatabase" / "taxdump"
    tax.mkdir(parents=True, exist_ok=True)
    # 1 -> 131567 -> {2 (Bacteria -> 1224 -> 562), 2759 (Eukaryota -> {33090 Viridiplantae -> 3702, 38254 Glaucophyta -> 2762, 4751 Fungi -> 4932})}
    nodes = [
        (1, 1, "no rank"),
        (131567, 1, "cellular organisms"),
        (2, 131567, "superkingdom"),
        (1224, 2, "phylum"),
        (562, 1224, "species"),
        (2759, 131567, "superkingdom"),
        (33090, 2759, "kingdom"),
        (3702, 33090, "species"),
        (38254, 2759, "phylum"),
        (2762, 38254, "species"),
        (4751, 2759, "kingdom"),
        (4932, 4751, "species"),
    ]
    names = [
        (1, "root"),
        (131567, "cellular organisms"),
        (2, "Bacteria"),
        (1224, "Proteobacteria"),
        (562, "Escherichia coli"),
        (2759, "Eukaryota"),
        (33090, "Viridiplantae"),
        (3702, "Arabidopsis thaliana"),
        (38254, "Glaucophyta"),
        (2762, "Cyanophora paradoxa"),
        (4751, "Fungi"),
        (4932, "Saccharomyces cerevisiae"),
    ]
    with (tax / "nodes.dmp").open("w") as f:
        for tid, pid, rank in nodes:
            f.write(f"{tid}\t|\t{pid}\t|\t{rank}\t|\t\n")
    with (tax / "names.dmp").open("w") as f:
        for tid, nm in names:
            f.write(f"{tid}\t|\t{nm}\t|\t\t|\tscientific name\t|\n")
    (tax / "merged.dmp").write_text("")
    # Also create nesteddb layout expected by nestedin13c (-dbpath <nesteddb>/taxonomy)
    ndb = db_root / "_nesteddb" / "taxonomy"
    ndb.mkdir(parents=True, exist_ok=True)
    for fn in ("nodes.dmp", "names.dmp", "merged.dmp"):
        shutil.copy2(tax / fn, ndb / fn)
    return db_root


class TestSingleLeafAndFlankRouteDev19117(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.infer = runpy.run_path(str(ROOT / "blocks" / "inferHGT"), run_name="inferHGT_dev19117")

    def _populate_step3_case(self, case_dir: Path, include_viridiplantae: bool = False):
        trees = case_dir / "treedir"
        filesdir = case_dir / "filesdir"
        trees.mkdir(parents=True, exist_ok=True)
        filesdir.mkdir(parents=True, exist_ok=True)

        q_single = "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_single@@2762"
        q_hgt = "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_hgt@@2762"
        q_vert = "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_vert@@2762"

        b1 = "Bacteria--Proteobacteria--Escherichia_coli.b1@@562"
        b2 = "Bacteria--Proteobacteria--Escherichia_coli.b2@@562"
        b3 = "Bacteria--Proteobacteria--Escherichia_coli.b3@@562"
        f1 = "Fungi--Ascomycota--Saccharomyces_cerevisiae.f1@@4932"
        f2 = "Fungi--Ascomycota--Saccharomyces_cerevisiae.f2@@4932"
        f3 = "Fungi--Ascomycota--Saccharomyces_cerevisiae.f3@@4932"
        g2 = "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.g2@@2762"

        (trees / f"{q_single}.treefile").write_text(f"({q_single}:0.0000000001);\n")
        (trees / f"{q_hgt}.treefile").write_text(
            f"(({f1}:0.2,{f2}:0.2)95:0.2,({f3}:0.2,({b1}:0.1,({b2}:0.08,({b3}:0.05,{q_hgt}:0.05)96:0.08)95:0.1)92:0.2)90:0.2);\n"
        )
        (trees / f"{q_vert}.treefile").write_text(
            f"(({f1}:0.2,{f2}:0.2)95:0.2,({f3}:0.2,({q_vert}:0.05,{g2}:0.05)98:0.2)90:0.2);\n"
        )

        qid_lines = [
            f"n__1@@2762\t{q_single}\tA001_single\tsp.faa\n",
            f"n__2@@2762\t{q_hgt}\tA001_hgt\tsp.faa\n",
            f"n__3@@2762\t{q_vert}\tA001_vert\tsp.faa\n",
        ]
        db_lines = [
            f"n__b1@@562\t{b1}\n",
            f"n__b2@@562\t{b2}\n",
            f"n__b3@@562\t{b3}\n",
            f"n__f1@@4932\t{f1}\n",
            f"n__f2@@4932\t{f2}\n",
            f"n__f3@@4932\t{f3}\n",
            f"n__g2@@2762\t{g2}\n",
        ]
        if include_viridiplantae:
            q_vsingle = "Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT_single@@3702"
            (trees / f"{q_vsingle}.treefile").write_text(f"({q_vsingle}:0.0000000001);\n")
            qid_lines.append(f"n__4@@3702\t{q_vsingle}\tAT_single\tat.faa\n")

        (case_dir / "Query_sequences_id.txt").write_text("".join(qid_lines))
        (case_dir / "Database_sequences_id.txt").write_text("".join(db_lines))
        for ln in qid_lines:
            full = ln.split("\t")[1]
            (filesdir / f"{full}_2refseq.txt").write_text("")
        return trees

    def test_1_single_leaf_tree_native_nestedin13c_sharded_unsharded_and_mixed_recipient(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            db = _write_minimal_tax_and_db(base / "db")

            # A. Sharded layout (.step3_shards/case1)
            sharded_root = base / "sharded_global"
            case1 = sharded_root / ".step3_shards" / "case1"
            trees = self._populate_step3_case(case1, include_viridiplantae=False)
            before_hashes = {p.name: assess.digest(p) for p in trees.iterdir()}

            valid = self.infer["validate_treefiles"](str(trees))
            self.assertEqual(len(valid), 3)
            out = self.infer["run_nestedIn13_by_recipient"](
                str(trees),
                str(db / "_nesteddb"),
                donor="Bacteria,Fungi",
                thread=2,
                ssnode=2,
                asnode=2,
                outgroupsize=3,
                cutoff=70,
                mrn=1,
                mdn=2,
                root_method="mad",
                root_window=0.05,
            )
            self.assertEqual(out["Bacteria"]["count"], 1)
            self.assertEqual(out["Fungi"]["count"], 0)
            self.assertEqual({p.name: assess.digest(p) for p in trees.iterdir()}, before_hashes)

            coll = step3_shards.collate_step3_shards(sharded_root, case_n=1)
            self.assertTrue(coll["collated"])
            g_summary = json.loads((sharded_root / assess.GLOBAL).read_text())
            self.assertEqual(
                g_summary["states"],
                {
                    "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_single@@2762.treefile": assess.UNKNOWN,
                    "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_hgt@@2762.treefile": assess.PROCESSED,
                    "Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_vert@@2762.treefile": assess.PROCESSED,
                },
            )

            # B. Unsharded mixed-recipient layout (Glaucophyta + Viridiplantae)
            unsharded = base / "unsharded_global"
            utrees = self._populate_step3_case(unsharded, include_viridiplantae=True)
            self.infer["validate_treefiles"](str(utrees))
            uout = self.infer["run_nestedIn13_by_recipient"](
                str(utrees),
                str(db / "_nesteddb"),
                donor="Bacteria,Fungi",
                thread=2,
                ssnode=2,
                asnode=2,
                outgroupsize=3,
                cutoff=70,
                mrn=1,
                mdn=2,
            )
            self.assertIn("Glaucophyta", uout)
            self.assertIn("Viridiplantae", uout)
            step3_shards.collate_step3_shards(unsharded, case_n=0)
            ug_summary = json.loads((unsharded / assess.GLOBAL).read_text())
            self.assertEqual(
                ug_summary["states"]["Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT_single@@3702.treefile"],
                assess.UNKNOWN,
            )
            self.assertEqual(
                ug_summary["states"]["Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_hgt@@2762.treefile"],
                assess.PROCESSED,
            )

    def test_2_plant_coverage_gate_and_negative_tamper_gates(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            db = _write_minimal_tax_and_db(base / "db")
            work = base / "work"
            shard = work / ".step3_shards" / "case1"
            trees = self._populate_step3_case(shard)
            self.infer["run_nestedIn13_by_recipient"](
                str(trees), str(db / "_nesteddb"), donor="Bacteria", thread=1, cutoff=70
            )
            step3_shards.collate_step3_shards(work, case_n=1)

            roster = base / "roster.tsv"
            roster.write_text(
                "Unit\tRole\tTreeFile\n"
                "u_single\tCORE\tGlaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_single@@2762.treefile\n"
                "u_hgt\tPOSITIVE\tGlaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_hgt@@2762.treefile\n"
                "u_vert\tNEGATIVE\tGlaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_vert@@2762.treefile\n"
                "u_absent\tCORE\tabsent_gene@@2762.treefile\n"
            )
            rep = plant_coverage_gate.inspect(work, 1, roster, assess.digest(roster))
            self.assertEqual(rep["denominators"], {"CORE": 2, "POSITIVE": 1, "NEGATIVE": 1})
            self.assertFalse(rep["official_ranking_eligible"])
            self.assertFalse(rep["all_roster_units_have_processed_tree"])
            self.assertEqual(
                rep["unassessed_roster_units"],
                {
                    "u_single": {"role": "CORE", "assessment": assess.UNKNOWN},
                    "u_absent": {"role": "CORE", "assessment": "NO_MATCHED_TREE_RECEIPT"},
                },
            )

            # Negative gate 1: missing raw .assessability.tsv
            raw_tsv = next(shard.glob("*.assessability.tsv"))
            hold = raw_tsv.with_suffix(".hold")
            raw_tsv.rename(hold)
            try:
                with self.assertRaises(FileNotFoundError):
                    plant_coverage_gate.inspect(work, 1, roster, assess.digest(roster))
            finally:
                hold.rename(raw_tsv)

            # Negative gate 2: missing HGT_tree_assessment.case.json in strict collate_step3_shards
            case_json = shard / assess.SHARD
            chold = case_json.with_suffix(".hold")
            case_json.rename(chold)
            try:
                with self.assertRaises(FileNotFoundError):
                    step3_shards.collate_step3_shards(work, case_n=1, allow_incomplete=False)
            finally:
                chold.rename(case_json)

            # Negative gate 3: missing case2
            with self.assertRaises(FileNotFoundError):
                plant_coverage_gate.inspect(work, 2, roster, assess.digest(roster))

            # Negative gate 4: stale roster sha
            with self.assertRaises(ValueError):
                plant_coverage_gate.inspect(work, 1, roster, "0" * 64)

            # Negative gate 5: malformed treefile raises ValueError WITHOUT deleting original
            bad_dir = base / "bad_trees"
            bad_dir.mkdir()
            bad_tree = bad_dir / "malformed.treefile"
            bad_tree.write_text("not_a_newick_tree\n")
            with self.assertRaises(ValueError):
                self.infer["validate_treefiles"](str(bad_dir))
            self.assertEqual(bad_tree.read_text(), "not_a_newick_tree\n")

            # Empty treedir produces valid empty receipt
            empty_trees = base / "empty_case" / "treedir"
            empty_trees.mkdir(parents=True)
            self.infer["run_nestedIn13_by_recipient"](
                str(empty_trees), str(db / "_nesteddb"), donor="Bacteria"
            )
            self.assertEqual(
                json.loads((empty_trees.parent / assess.SHARD).read_text()),
                {"states": {}, "receipts": {}},
            )

    def test_3_screened_global_flanks_small_per_file_and_large_bulk_all_faa_bit_identical(self):
        for n_flanks in (12, 160):
            with self.subTest(n_flanks=n_flanks), tempfile.TemporaryDirectory() as tmp:
                proj = Path(tmp) / "work"
                state = proj / ".hgtstart6"
                prep = state / "prepared"
                gdir = state / "global"
                fam0 = state / "families" / "0"
                for d in (prep / "filesdir", gdir / "filesdir", fam0 / "filesdir", proj / "case_commands"):
                    d.mkdir(parents=True, exist_ok=True)

                # 2 planned targets in family 0
                q_targets = [
                    ("n__1@@3702", "Viridiplantae--Streptophyta--Arabidopsis.AT1@@3702", "AT1", "TARGET", "MKTLLILAVVAA"),
                    ("n__2@@3702", "Viridiplantae--Streptophyta--Arabidopsis.AT2@@3702", "AT2", "TARGET", "MGGKLSSTVVAA"),
                ]
                flank_items = []
                calls = {}
                for i in range(n_flanks):
                    qid = f"n__{10 + i}@@3702"
                    prot = f"AT_FLANK_{i}"
                    full = f"Viridiplantae--Streptophyta--Arabidopsis.{prot}@@3702"
                    seq = f"MFLANKSEQ{i:04d}ACDEFGHIKLMNPQRSTVWY"
                    flank_items.append((qid, full, prot, "FLANKING", seq))
                    if i % 2 == 0:
                        calls[qid] = {"protein": prot, "host": "3702", "reason": "same", "bits": 250.0}
                    else:
                        calls[qid] = {"protein": prot, "host": "3702", "reason": "needs_thin", "thin": {"reason": "same"}}

                all_items = q_targets + flank_items
                qid_lines = []
                all_faa_lines = []
                for qid, full, prot, role, seq in all_items:
                    row = f"{qid}\t{full}\t{prot}\tsp.faa\tchr1\t+\t1-100:0\trna1\t1\t{role}\n"
                    qid_lines.append(row)
                    all_faa_lines.append(f">{qid}\n{seq}\n")
                    (prep / "filesdir" / qid).write_text(f">{qid}\n{seq}\n")
                    (gdir / "filesdir" / qid).write_text(f">{qid}\n{seq}\n")

                qid_text = "".join(qid_lines)
                (prep / "Query_sequences_id.txt").write_text(qid_text)
                (gdir / "Query_sequences_id.txt").write_text(qid_text)
                (prep / "filesdir" / "all.faa").write_text("".join(all_faa_lines))
                (gdir / "filesdir" / "all.faa").write_text("".join(all_faa_lines))

                # Family 0 contains only the 2 planned targets (unbatched/ minimal receipt)
                fam_qid = "".join(qid_lines[:2])
                (fam0 / "Query_sequences_id.txt").write_text(fam_qid)
                for qid, _, _, _, seq in q_targets:
                    (fam0 / "filesdir" / qid).write_text(f">{qid}\n{seq}\n")
                s2_rec = {
                    "database": {"engine": "mmseqs", "scheduling_version": 2},
                    "query_annotations_sha256": _sha(fam_qid.encode()),
                }
                fp = _sha(json.dumps(s2_rec, sort_keys=True).encode())
                s2_rec["fingerprint"] = fp
                s2_rec["representatives"] = [
                    {"gid": 0, "rep": "n__1@@3702", "members": ["n__1@@3702"], "sequence_sha256": _sha(q_targets[0][4].encode())},
                    {"gid": 1, "rep": "n__2@@3702", "members": ["n__2@@3702"], "sequence_sha256": _sha(q_targets[1][4].encode())},
                ]
                (fam0 / ".step2_inputs.json").write_text(json.dumps(s2_rec, sort_keys=True))
                (gdir / ".family_scopes.json").write_text(json.dumps([str(fam0)]))

                screen_payload = {"policy": flank_swissprot.POLICY, "level": 3, "calls": calls}
                screen_bytes = (json.dumps(screen_payload, sort_keys=True) + "\n").encode()
                (prep / flank_swissprot.SCREEN).write_bytes(screen_bytes)

                manifest = {
                    "schema": 6,
                    "config": {"mode": "multiseqs", "parameters": {"prefilter": "off"}},
                    "families": [["HOG1", ["n__1@@3702", "n__2@@3702"]]],
                    "cases": [[0]],
                    "flank_screen_sha256": _sha(screen_bytes),
                }
                (proj / "case_commands" / "manifest.json").write_text(json.dumps(manifest, sort_keys=True))

                ev = egf.FamilyEvidence(gdir, None)
                self.assertEqual(len(ev.rows), 2 + n_flanks)
                self.assertEqual(len(ev.screened), n_flanks)
                for qid, _, _, _, seq in flank_items:
                    rec = ev.search(ev.route[qid])
                    self.assertEqual(rec["status"], "not_available")
                    self.assertEqual(rec["source"], "step0_screened_flank")
                    self.assertEqual(rec["sequence_sha256"], _sha(seq.encode()))

                # For n_flanks >= 128, verify bulk all.faa fingerprint == per-file fingerprint bit-for-bit!
                if n_flanks >= 128:
                    fp_bulk = ev.fingerprint
                    (gdir / "filesdir" / "all.faa").unlink()
                    (prep / "filesdir" / "all.faa").unlink()
                    ev_perfile = egf.FamilyEvidence(gdir, None)
                    self.assertEqual(fp_bulk, ev_perfile.fingerprint)

                # Negative check: dropping a planned target must fail
                routed_only = {q: k for q, k in ev.route.items() if q not in ev.screened}
                del routed_only["n__1@@3702"]
                with self.assertRaises(ValueError):
                    egf._screened_global_flanks(gdir, ev.rows, routed_only)

    def test_4_vendor_only_no_shutil_which(self):
        checked_paths = [
            ROOT / "blocks" / "inferHGT",
            ROOT / "lib" / "ex_global_families.py",
            ROOT / "lib" / "native_assessability.py",
            ROOT / "lib" / "step3_shards.py",
            ROOT / "tools" / "plant_coverage_gate.py",
        ]
        for p in checked_paths:
            self.assertNotIn("shutil.which", p.read_text(), f"Forbidden shutil.which in {p}")


if __name__ == "__main__":
    unittest.main()
