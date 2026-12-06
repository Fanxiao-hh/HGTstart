import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "lib"), str(ROOT / "tests")]

import caller_steps as cs
import deferred_flanks as df
import evidence_flanks as ef
import family_flow
import protein_quality as pq


class MissingFlankAndLegacyCompatTests(unittest.TestCase):
    def test_multi_isoform_locus_with_one_missing_keeps_valid_isoform_and_halts_outward(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            faa = root / "p.faa"
            gff = root / "p.gff"
            # Pos 1: far_up (40aa), Pos 2: same CDS locus with iso_present (40aa) + iso_missing (absent in faa), Pos 3: target (40aa)
            faa.write_text(
                ">far_up\n" + "MKTW" * 10 + "\n"
                ">iso_present\n" + "MKTW" * 10 + "\n"
                ">target\n" + "MKTW" * 10 + "\n"
            )
            gff.write_text(
                "c\t.\tCDS\t100\t250\t.\t+\t0\tID=c1;protein_id=far_up\n"
                "c\t.\tgene\t400\t550\t.\t+\t.\tID=g2\n"
                "c\t.\tmRNA\t400\t550\t.\t+\t.\tID=m2a;Parent=g2\n"
                "c\t.\tmRNA\t400\t550\t.\t+\t.\tID=m2b;Parent=g2\n"
                "c\t.\tCDS\t400\t550\t.\t+\t0\tID=c2a;Parent=m2a;protein_id=iso_present\n"
                "c\t.\tCDS\t400\t550\t.\t+\t0\tID=c2b;Parent=m2b;protein_id=iso_missing\n"
                "c\t.\tCDS\t800\t950\t.\t+\t0\tID=c3;protein_id=target\n"
            )
            a = SimpleNamespace(fls=[str(faa)], target="target", clust="hog", workdir=td,
                                flank_n=2, gff3=str(gff), gtf=None, gff=None)
            rows, targets, roles = cs.select_multi_queries(a)
            # iso_present is retained, outward walk stops at pos 2 (far_up is NOT pulled as 2nd flank)
            self.assertEqual({x[0] for x in rows}, {"target", "iso_present"})
            audit = json.loads((root / "flank_quality_selection.json").read_text())
            self.assertEqual([x["id"] for x in audit["missing"]], ["iso_missing"])

            # deferred_flanks.prepare + check marks neighborhood 'defer' cleanly without crashing
            qrows = [[p + "@@1", "", p, str(faa), "", "", "", "", "", roles[p]] for p, _, _ in rows]
            calls = {p + "@@1": dict(reason="same", quality_policy="protein-min40-homopolymer-v1")
                     for p, _, _ in rows if roles[p] == "FLANKING"}
            prep_dir = root / "state/prepared"
            prep_dir.mkdir(parents=True)
            a_prep = SimpleNamespace(workdir=str(prep_dir), flank_n=2, gff3=str(gff), gtf=None, gff=None)
            self.assertTrue(df.prepare(a_prep, qrows, calls))
            res = df.check(root / "state", ["target@@1"], SimpleNamespace(db="", taxonresolution=3, flank_n=2), 1)
            self.assertEqual(res["target@@1"], "defer")

    def test_step2_select_flanks_unassessed_on_missing_protein_without_resolver(self):
        with tempfile.TemporaryDirectory() as td:
            faa = Path(td) / "p.faa"
            faa.write_text(">p1\n" + "MKTW" * 10 + "\n>target\n" + "MKTW" * 10 + "\n")
            q = pq.FlankEligibility()
            loci = {1: ["p1"], 2: ["missing_cds"], 3: ["target"]}
            loc = {"genelocation": {"c": {1: "p1", 2: "missing_cds", 3: "target"}}}
            contexts = {"target": dict(chrom="c", block_start=3, block_end=3, block_genes=1, reasons=[])}

            def status(c, pos):
                genes, missing = q.inspect_locus(faa, loci[pos])
                if missing:
                    return "unassessed"
                if not genes:
                    return "excluded_short"
                return "hit"

            called_resolver = []
            ef.select_flanks(loc, contexts, 1, status, lambda pending: called_resolver.append(pending))
            self.assertEqual(called_resolver, [])
            self.assertIn("unassessed_upstream_flank_quality", contexts["target"]["reasons"])
            self.assertEqual(contexts["target"]["up_positions"], [])
            self.assertEqual(len(q.missing), 1)

    def test_check_config_accepts_legacy_manifest_missing_new_defaults_but_rejects_mismatch(self):
        old_data = {
            "case_n": 500,
            "requested": 500,
            "max_active_cases": 500,
            "node_scratch": False,
            "config": {"mode": "multigenomes", "parameters": {"db": "/db", "cutoff": 70.0}},
        }
        args_ok = SimpleNamespace(
            max_active_cases=500, node_scratch=False, case=500,
            db="/db", cutoff=70.0, pdelta=0.0, pdelta_n=3, root_method="mad", root_window=0.05,
            pfminrank=None, step="2", th=8, pj=1, resume=True,
        )
        family_flow.check_config(args_ok, "multigenomes", old_data)

        args_changed = SimpleNamespace(
            max_active_cases=500, node_scratch=False, case=500,
            db="/other_db", cutoff=50.0, pdelta=0.0, pdelta_n=3, step="2", th=8, pj=1, resume=True,
        )
        with self.assertRaisesRegex(ValueError, "Run parameters differ"):
            family_flow.check_config(args_changed, "multigenomes", old_data)


if __name__ == "__main__":
    unittest.main()
