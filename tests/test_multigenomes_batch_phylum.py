"""Regression & unit tests for dev19.6 multigenomes upgrades (Plan A + Plan B1 + Plan B2)."""
from argparse import Namespace
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "lib"))

import caller_steps as cs
import early_prefilter as gate
import ex_global_families as egf
import family_flow as flow
import flank_swissprot as swiss
import round1_pool


# Bacterial-like taxonomy with strain -> species -> genus (monotypic!) -> family -> class -> phylum -> kingdom -> superkingdom
# Host strain '12' -> species '11' -> genus '110' (ONLY species '11', so IN_SPECIES=0 at species->genus!)
# -> family '10' (has sibling species '13') -> class '50' -> phylum '5' (has sibling class/species '51')
# -> kingdom '3' (Bacillati; sibling phylum '6' with species '61' = cross-phylum bacterium!)
# -> superkingdom '2' (Bacteria; sibling domain '2157' with species '2158' = Archaea!)
P_BACT = {
    "12": "11",
    "11": "110",
    "110": "10",
    "13": "10",
    "10": "50",
    "50": "5",
    "51": "5",
    "5": "3",
    "61": "6",
    "6": "3",
    "3": "2",
    "2": "1",
    "2158": "2157",
    "2157": "1",
    "9999": "2157",  # unmapped strain/taxon with NO species rank in lineage!
    "1": "1",
}
R_BACT = {
    "12": "strain",
    "11": "species",
    "110": "genus",
    "13": "species",
    "10": "family",
    "50": "class",
    "51": "species",
    "5": "phylum",
    "61": "species",
    "6": "phylum",
    "3": "kingdom",
    "2": "superkingdom",
    "2158": "species",
    "2157": "superkingdom",
}
TAX_BACT = (P_BACT, R_BACT, {t: f"tax_{t}" for t in P_BACT})


def blast_hit(nid, bits, ev="1e-40"):
    return f">{nid}\n Score = {bits} bits (100),  Expect = {ev},\n"


class MultigenomesBatchPhylumTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_plan_b2_pure_ingroup_rejects_while_out_only_and_unmapped_stay_unresolved(self):
        hmm = self.root / "hmm"
        ex = self.root / "ex"

        # 1. Purely bacterial/ingroup gene: strong hits in family(13), phylum(51), other bacterial phylum(61),
        #    ZERO Archaea/Eukaryota hits at kingdom->Bacteria (OUT_SPECIES=0, BIT_OUT=0),
        #    AND monotypic genus (IN_SPECIES=0 at species->genus).
        #    - Without min_rank ('none'): monotypic genus has OUT_SPECIES > 0 & IN_SPECIES == 0 -> unresolved.
        #    - With min_rank='phylum': evaluates ingroup in (phylum 5, kingdom 3, superkingdom 2);
        #      at phylum 5: IN(51)=400 vs OUT(61)=180 -> negative hU/delta;
        #      at kingdom 3: IN(51,61)=400 vs OUT=0 (pure_ingroup!) -> NOT uncertain;
        #      at superkingdom 2: IN=400 vs OUT=0 (pure_ingroup!) -> NOT uncertain;
        #      => decision MUST be 'reject'!
        hmm.write_text(blast_hit("n_1@@13", 450, "1e-130") + blast_hit("n_2@@51", 400, "1e-110"))
        ex.write_text(blast_hit("n_3@@61", 180, "1e-45"))

        rec_full = gate.evaluate("q1", [hmm, ex], "12", TAX_BACT, (30, -1, 80), "superkingdom", "0", -1,
                                 delta_rule=(3, 0.0), min_rank=None)
        self.assertEqual(rec_full["decision"], "unresolved")

        rec_ph = gate.evaluate("q1", [hmm, ex], "12", TAX_BACT, (30, -1, 80), "superkingdom", "0", -1,
                               delta_rule=(3, 0.0), min_rank="phylum")
        self.assertEqual([lv["ingroup"] for lv in rec_ph["levels"]], ["5", "3", "2"])
        self.assertEqual(rec_ph["decision"], "reject")

        # Standard AI/CHS mode also rejects pure_ingroup cleanly without false unresolved:
        rec_std = gate.evaluate("q1", [hmm, ex], "12", TAX_BACT, (30, 10, 80), "superkingdom", "0", -1,
                                delta_rule=None, min_rank="phylum")
        self.assertEqual(rec_std["decision"], "reject")

        # 2. Cross-phylum bacterial HGT (donor in phylum '6' species '61' = 520 bits >> host phylum '5' = 200 bits):
        #    MUST PASS ('pass') under min_rank='phylum'!
        hmm.write_text(blast_hit("n_2@@51", 200, "1e-50"))
        ex.write_text(blast_hit("n_3@@61", 520, "1e-150"))
        rec_xph = gate.evaluate("q_xph", [hmm, ex], "12", TAX_BACT, (30, -1, 80), "superkingdom", "0", -1,
                                delta_rule=(3, 0.0), min_rank="phylum")
        self.assertEqual(rec_xph["decision"], "pass")
        self.assertTrue(rec_xph["levels"][0]["passed"])  # ingroup == '5' (phylum) passed!

        # 3. Monotypic-phylum / orphan cross-phylum HGT (0 hits in host phylum '5', strong hit in phylum '6'):
        #    At ingroup='5', IN_SPECIES=0, OUT_SPECIES=1 ('out_only') -> MUST stay 'unresolved' (builds tree, 0 FN)!
        hmm.write_text("")
        ex.write_text(blast_hit("n_3@@61", 520, "1e-150"))
        rec_orphan = gate.evaluate("q_orphan", [hmm, ex], "12", TAX_BACT, (30, -1, 80), "superkingdom", "0", -1,
                                   delta_rule=(3, 0.0), min_rank="phylum")
        self.assertEqual(rec_orphan["decision"], "unresolved")

        # 4. Unmapped foreign taxid ('9999' under Archaea '2157' without species rank):
        #    OUT_SPECIES=0, IN_SPECIES>0, BUT BIT_OUT=500 > 0 -> MUST NOT be treated as pure_ingroup; stays 'unresolved'!
        hmm.write_text(blast_hit("n_2@@51", 200, "1e-50"))
        ex.write_text(blast_hit("n_u@@9999", 500, "1e-140"))
        rec_unmapped = gate.evaluate("q_unmap", [hmm, ex], "12", TAX_BACT, (30, -1, 80), "superkingdom", "0", -1,
                                     delta_rule=(3, 0.0), min_rank="phylum")
        self.assertEqual(rec_unmapped["decision"], "unresolved")

        # 5. Zero non-self hits anywhere (all levels hU == 'NA') MUST remain 'unresolved' in delta mode too!
        hmm.write_text("")
        ex.write_text("")
        rec_empty = gate.evaluate("q_empty", [hmm, ex], "12", TAX_BACT, (30, -1, 80), "superkingdom", "0", -1,
                                  delta_rule=(3, 0.0), min_rank="phylum")
        self.assertEqual(rec_empty["decision"], "unresolved")
        self.assertEqual(rec_empty["reason"], "no_classifiable_hit")

    def test_plan_b2_multigenomes_default_min_rank_and_legacy_manifest_compat(self):
        # Legacy manifest prepared without 'pfminrank' (e.g. dev19.4 bacteria495) must pass check_config!
        saved_cfg = {
            "mode": "multigenomes",
            "parameters": {
                "fl": "a.faa", "db": "db", "id": "12", "prefilter": "on",
                "pfhu": 30.0, "pfai": 10.0, "pfchs": 80.0, "pfrank": "superkingdom",
                "pft": "0", "pfskip": -1, "mode_tag": "multigenomes",
            },
        }
        data = {"case_n": 2, "requested": 2, "max_active_cases": 2, "node_scratch": False, "config": saved_cfg}
        args = Namespace(
            fl="a.faa", db="db", id="12", prefilter="on",
            pfhu=30.0, pfai=10.0, pfchs=80.0, pfrank="superkingdom",
            pfminrank=None, pft="0", pfskip=-1, mode_tag="multigenomes",
            pdelta=0.0, pdelta_n=3, root_method="mad", root_window=0.05, root_outgroup=None,
            no_probe=False, no_throttle=False, probe_gain=0.05, probe_max_th=16, probe_step2=False,
            shared_cache_dir=None, case=2, max_active_cases=None, node_scratch=False,
        )
        # Should NOT raise ValueError:
        flow.check_config(args, "multigenomes", data)

        # Explicit non-default override (-pfminrank species) against legacy manifest SHOULD raise ValueError:
        args_override = Namespace(**vars(args))
        args_override.pfminrank = "species"
        with self.assertRaisesRegex(ValueError, "differ from the prepared manifest"):
            flow.check_config(args_override, "multigenomes", data)

    def test_plan_a_assemble_writes_swissprot_frontier_screen_for_genome_modes(self):
        for mode in ("singlegenome", "multigenomes"):
            with self.subTest(mode=mode):
                state = self.root / mode / ".hgtstart6"
                prep = state / "prepared"
                (prep / "filesdir").mkdir(parents=True)
                (prep / "groups").mkdir(parents=True)
                (prep / "filesdir/n__0@@12").write_text(">n__0@@12\nMTPA\n")
                qid_line = "n__0@@12\tSp.g1@@12\tg1\tsp.faa\t12\tMULTIGENOMES\tHOG:1\tNA\tNA\tTARGET\n"
                (prep / "Query_sequences_id.txt").write_text(qid_line)
                fam0 = state / "families/0"
                (fam0 / "filesdir").mkdir(parents=True)
                (fam0 / "groups").mkdir(parents=True)
                (fam0 / "Query_sequences_id.txt").write_text(qid_line)
                (fam0 / "Database_sequences_id.txt").write_text("")
                (fam0 / "groups/groups.tsv").write_text("0\tn__0@@12\tn__0@@12\t0\n")
                (fam0 / "filesdir/n__0@@12.prefilter.json").write_text(
                    json.dumps({"query": "n__0@@12", "decision": "reject", "levels": []}))
                (fam0 / "outputs.json").write_text(
                    json.dumps({"outputs": ["filesdir/n__0@@12.prefilter.json"], "subgroups": 1}))

                dest = state / "global"
                data = {"config": {"mode": mode, "parameters": {}}, "families": [("HOG:1", ["n__0@@12"])]}
                args = Namespace(taxonresolution=3, db=str(self.root), workdir=str(state.parent),
                                 target=None, singleseq_mode=False)
                with patch.object(flow.cs, "step3_inferhgt"), \
                     patch.object(flow.cs, "distribute_results"), \
                     patch.object(flow.cs, "species_stems", return_value=["sp"]), \
                     patch.object(flow.cs, "per_species_args", side_effect=lambda a, i, s: a), \
                     patch.object(flow.cs, "step4_codonusage"), \
                     patch.object(flow.cs, "step4_compare"), \
                     patch.object(flow.cs, "step4_intron"), \
                     patch.object(flow.cs, "step4_collate"), \
                     patch.object(flow.cs, "step5_visualization"):
                    flow.assemble(args, state, data, dest)
                screen_file = dest / swiss.SCREEN
                self.assertTrue(screen_file.is_file())
                screen = json.loads(screen_file.read_text())
                self.assertEqual(screen["policy"], swiss.POLICY)
                self.assertEqual(screen["calls"], {})

    def test_plan_b1_ex_case_batches_multiple_families_once_and_reuses_on_resume(self):
        state = self.root / "work/.hgtstart6"
        files = state / "prepared/filesdir"
        files.mkdir(parents=True)
        db = self.root / "db"
        exdb = db / "exclude/subdb"
        exdb.mkdir(parents=True)
        (exdb / "subdb_list.txt").write_text("Bacteria--Test\t2\n")
        (exdb / "sub_Bacteria--Test.faa").write_text(">n_1@@12\nMTPA\n")
        (exdb / "sub_Bacteria--Test.faa.dmnd").write_text("dmnd")

        # 4 target families + 1 all-FLANKING family in a single case
        families = [
            ("H0", ["q0", "q0b"]),
            ("H1", ["q1"]),
            ("H2", ["q2"]),
            ("H3", ["q3"]),
            ("HF", ["qf"]),
        ]
        rows = {}
        qid_lines = []
        for idx, (_h, members) in enumerate(families):
            for m in members:
                role = "FLANKING" if m == "qf" else "TARGET"
                (files / m).write_text(f">{m}\nMTPAAAA{idx}\n")
                row = [m, f"g_{m}", m, "sp.faa", "12", "MULTIGENOMES", f"H{idx}", "NA", "NA", role]
                rows[m] = row
                qid_lines.append("\t".join(row) + "\n")
        (state / "prepared/Query_sequences_id.txt").write_text("".join(qid_lines))

        plans = {
            0: [("q0", ["q0", "q0b"])],
            1: [("q1", ["q1"])],
            2: [("q2", ["q2"])],
            3: [("q3", ["q3"])],
            4: [("qf", ["qf"])],
        }
        args = Namespace(db=str(db), sst="diamond", prefilter="on", prefilter_only=False,
                         representative_round1=True, th=2, pj=4, align="auto", tbt="iqtree",
                         tt=None, py=100, cs=50, sf=10, evalue=1e-5)

        ex_calls = []

        def fake_ex_run(cmd, allow_fail=False):
            ex_calls.append(cmd)
            bdir = Path(cmd[cmd.index("--batch-exdb-dir") + 1])
            qfile = Path(cmd[cmd.index("-q") + 1])
            tokens = [ln[1:].split()[0] for ln in qfile.read_text().splitlines() if ln.startswith(">")]
            # Write valid schema-2 atomic bucket completion for Bacteria--Test
            hits_dir = bdir / ".bucket_results/Bacteria--Test/hits"
            hits_dir.mkdir(parents=True, exist_ok=True)
            sizes, hashes = {}, {}
            for tok in tokens:
                payload = b""
                (hits_dir / f"{tok}.tsv").write_bytes(payload)
                sizes[tok] = 0
                hashes[tok] = hashlib.sha256(payload).hexdigest()
            (bdir / ".bucket_results/Bacteria--Test/complete.json").write_text(json.dumps({
                "schema": 2, "all_bucket_hits": True, "query_sizes": sizes, "query_sha256": hashes,
            }))
            return 0

        import ex_step2
        with patch.object(ex_step2, "_tool", return_value=str(exdb / "sub_Bacteria--Test.faa")), \
             patch.object(ex_step2.subprocess, "check_output", return_value="diamond v2.1.9\n"), \
             patch.object(flow.cs, "run", side_effect=fake_ex_run):
            scratch = self.root / "scratch"
            scratch.mkdir()
            case_ex = flow.ex_case(args, state, 7, [0, 1, 2, 3, 4], families, rows, plans, {}, scratch)

            # Exactly ONE batch call for all 4 non-flanking target families (q0, q1, q2, q3)!
            self.assertEqual(len(ex_calls), 1)
            self.assertEqual(set(case_ex["lookup"].keys()), {"q0", "q1", "q2", "q3"})

            # Simulate crash after family 0 & 1 complete, then resume case 7:
            for done_gid in (0, 1):
                outp = state / "families" / str(done_gid) / "outputs.json"
                outp.parent.mkdir(parents=True, exist_ok=True)
                outp.write_text("{}")
            plans_resumed = {2: [("q2", ["q2"])], 3: [("q3", ["q3"])], 4: [("qf", ["qf"])]}
            case_ex_resumed = flow.ex_case(args, state, 7, [0, 1, 2, 3, 4], families, rows, plans_resumed, {}, scratch)

            # ZERO additional DIAMOND batch runs on resume — verified hits reused!
            self.assertEqual(len(ex_calls), 1)
            self.assertEqual(set(case_ex_resumed["lookup"].keys()), {"q2", "q3"})

            # Verify round1_pool.prepare consumes case_ex_lookup without calling prepare_member_ex_batches!
            fam_w = self.root / "fam2"
            (fam_w / "filesdir").mkdir(parents=True)
            (fam_w / "filesdir/q2").symlink_to(files / "q2")
            (fam_w / "groups/g0/subdb").mkdir(parents=True)
            (fam_w / "groups/g0/search_db.faa").write_text(">s\nMTPA\n")
            (fam_w / "groups/g0/groups.tsv").write_text("0\tq2\tq2\t0\n")
            (fam_w / "Query_sequences_id.txt").write_text("\t".join(rows["q2"]) + "\n")

            pool_args = Namespace(
                workdir=str(fam_w), db=str(db), qid_file=str(fam_w / "Query_sequences_id.txt"),
                sst="diamond", prefilter="on", prefilter_only=False, representative_round1=True,
                mode_tag="multigenomes", pfminrank=None, pfhu=30.0, pfai=10.0, pfchs=80.0,
                pfrank="superkingdom", pft="0", pfskip=-1, pdelta=0.0, pdelta_n=3,
                th=8, round1_jobs=1, search_threads=8, case_ex_lookup=case_ex_resumed["lookup"],
                flank_ids=set(),
            )
            captured_bt = []

            def fake_round1_query(*r_args, **r_kwargs):
                captured_bt.append((r_args, r_kwargs))
                base = r_args[9]
                Path(base + ".gate.json").write_text(json.dumps({"query": "q2", "decision": "reject", "levels": []}))
                return True

            with patch.object(round1_pool, "prepare_member_ex_batches",
                              side_effect=AssertionError("must not run per-family EX batch")), \
                 patch.object(round1_pool, "run_round1_query", side_effect=fake_round1_query):
                round1_pool.prepare(pool_args, [("H2", ["q2"])], [0], str(fam_w / ".round1"))

            self.assertEqual(len(captured_bt), 1)
            self.assertEqual(captured_bt[0][1]["batch_query"], case_ex_resumed["lookup"]["q2"][1])
            # Also verify Plan B2 set min_rank='phylum' automatically for multigenomes!
            self.assertEqual(pool_args.early_gate_configs["q2"]["min_rank"], "phylum")


if __name__ == "__main__":
    unittest.main()
