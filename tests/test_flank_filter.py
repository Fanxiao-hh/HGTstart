"""Genomic-context regressions using tiny annotation/candidate fixtures.

No external alignment program, sequence database, or real sample is required.
Direction-column annotation is independent of the context filter and mocked.
"""

import contextlib
import csv
import importlib.machinery
import importlib.util
import io
import json
from pathlib import Path
import re
import tempfile
import unittest
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
LOADER = importlib.machinery.SourceFileLoader(
    "flank_filter_inferHGT", str(ROOT / "blocks" / "inferHGT"))
SPEC = importlib.util.spec_from_loader(LOADER.name, LOADER)
INFER = importlib.util.module_from_spec(SPEC)
LOADER.exec_module(INFER)


class FlankFilterTests(unittest.TestCase):
    def run_filter(self, count, candidates, flank_n=3, *, singleseq=False,
                   names=None, with_gff=True, blast_hits=None, prefix_hit=None,
                   shared_paralog=False, nofilter=False, rerun_nofilter=False,
                   min_ai=None, ai_values=None, refilter=False, gene_types=None, rna_positions=(), absent_hits=(), search_results=None, swiss=None, short_positions=()):
        """Build one scaffold of physical genes, numbered from one.

        All query IDs map to distinct protein IDs on gene/mRNA/CDS records.
        HGT rows are the real twelve-column native-intermediate format.
        """
        proteins = names or ["p%d" % i for i in range(1, count + 1)]
        self.assertEqual(len(proteins), count)
        fullnames = ["Host--%s@@100" % p for p in proteins]
        with tempfile.TemporaryDirectory(prefix="hgt-flank-test-") as temp:
            work = Path(temp) / "work_dir"
            work.mkdir()
            files = work / "filesdir"
            files.mkdir()
            qid_lines = []
            gff_lines = ["##gff-version 3"]
            for i, (protein, full) in enumerate(zip(proteins, fullnames), 1):
                nid = "n__%d@@100" % i
                rep = "n__1@@100" if shared_paralog else "NA"
                qid_cols = [nid, full, protein, str(work/"proteome.faa"), "NA", "NA", "NA", rep]
                if gene_types is not None:
                    qid_cols += ['NA', gene_types.get(i, 'TARGET')]
                qid_lines.append("\t".join(qid_cols))
                start, end = i * 100, i * 100 + 49
                for feature, attributes in [
                    ("gene", "ID=locus%d" % i),
                    ("mRNA", "ID=tx%d;Parent=locus%d" % (i, i)),
                    ("CDS", "ID=cds%d;Parent=tx%d;protein_id=%s" % (i, i, protein)),
                ]:
                    gff_lines.append("\t".join([
                        "scaffold1", "fixture", feature, str(start), str(end),
                        ".", "+", "0" if feature == "CDS" else ".", attributes]))
                hit = None if i in absent_hits else (blast_hits or {}).get(i, "101")
                if hit is not None:
                    (files / (nid + "_2refseq_merged")).write_text(
                        (">decoy_n__9@@200\n Score = 60.8 bits, Expect = 1e-99\n" if i == prefix_hit else "")
                        + ">Reference--n__999@@%s\n  Score = 100 bits\n" % hit)
            (work / "Query_sequences_id.txt").write_text("\n".join(qid_lines) + "\n")
            gff = work / "annotation.gff3"
            for j, start in enumerate(rna_positions):
                for feature, attributes in [('gene','ID=rna_gene%d'%j), ('lnc_RNA','ID=XR_%d;Parent=rna_gene%d;protein_id=fake%d'%(j,j,j))]:
                    gff_lines.append('\t'.join(['scaffold1','fixture',feature,str(start),str(start+9),'.','+','.',attributes]))
            if with_gff:
                gff.write_text("\n".join(gff_lines) + "\n")
            raw_rows = []
            for i in sorted(candidates):
                full = fullnames[i - 1]
                raw_rows.append("\t".join([
                    full, "asReceptor", "Bacteria", "NA", "Host", "NA",
                    "donor@@200", full, "%s(90)" % (ai_values or {}).get(i, 45),
                    "70(90)", "3(90)", "1"]))
            raw_header = "#GeneName\tRole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMSMH_OUT\tMSMH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n"
            (work / "HGT_work.info.txt").write_text(raw_header + "\n".join(raw_rows) + "\n")
            if min_ai is not None:
                (work / "HGT_work.info.annotation.txt").write_text(
                    raw_header + "\n".join(row + "\t" + "\t".join(["NA"] * 9)
                                            for row in raw_rows) + "\n")

            fasta=work/'proteome.faa';fasta.write_text(''.join('>'+p+'\n'+('MNPKS' if i in short_positions else 'MKTW'*10)+'\n' for i,p in enumerate(proteins,1)))
            db=work/'database';db.mkdir()
            if swiss is not None:
                calls = {protein: dict(protein=protein, proteome=str(fasta), host='100',
                                       reason=reason, bits=90, taxids=['101'])
                         for protein, reason in swiss.items()}
                (work / INFER.flank_swissprot.SCREEN).write_text(json.dumps(dict(
                    calls=calls, policy=INFER.flank_swissprot.POLICY, level=3)))
            def search(cmd,check):
                if search_results is None:raise AssertionError('Unexpected search')
                for gene in cmd[cmd.index('--protein-ids')+1].split(','):
                    value=search_results[gene]
                    if isinstance(value,Exception):raise value
                    nid='n__%d@@100'%(proteins.index(gene)+1)
                    (files/(nid+'_2refseq_merged')).write_text('' if value is None else '>Reference--n__999@@%s\n  Score = 100 bits\n'%value)
                return mock.Mock(returncode=0)
            def tax_header(taxid, _taxonomy):
                return ("HostPhylum", "HostKingdom", "Eukaryota") if str(taxid) in {"100", "101"} else (
                    "OtherPhylum", "OtherKingdom", "Bacteria")

            with mock.patch.object(INFER.subprocess,"run",side_effect=search), \
                    mock.patch.object(INFER, "append_direction_columns"), \
                    mock.patch.object(INFER, "get_taxonomy_header", side_effect=tax_header), \
                    contextlib.redirect_stdout(io.StringIO()):
                if min_ai is not None:
                    INFER.run_add_annotation(str(work), "", minAI=min_ai)
                result = INFER.run_hgt_filter(
                    str(work), str(work),
                    gff_file=str(gff) if with_gff else None,
                    flank_n=flank_n, singleseq=singleseq, nofilter=nofilter,
                    fl_file=str(fasta) if search_results is not None else None,dbpath=str(db) if search_results is not None else None)
                if rerun_nofilter:
                    with (work / "HGT_context_filter.tsv").open() as stream:
                        previous_audit = list(csv.DictReader(stream, delimiter="\t"))
                    self.assertTrue(any(row["status"] == "excluded" for row in previous_audit))
                    old_flanks = work / "HGT_filtered__flanking_info"
                    old_svg = work / "HGT_filtered__flanking_info.svg"
                    original_flanks = old_flanks.read_bytes()
                    INFER.visualize_flanking(str(old_flanks), str(old_svg))
                    original_svg = old_svg.read_bytes()
                    unrelated = work / "HGT_filtered__flanking_info.custom.svg"
                    unrelated.write_text("user-owned sibling")
                    result = INFER.run_hgt_filter(
                        str(work), str(work), gff_file=str(gff) if with_gff else None,
                        flank_n=flank_n, singleseq=singleseq, nofilter=True)
                    self.assertFalse(old_flanks.exists())
                    self.assertFalse(old_svg.exists())
                    self.assertEqual(unrelated.read_text(), "user-owned sibling")
                    if refilter:
                        result = INFER.run_hgt_filter(
                            str(work), str(work), gff_file=str(gff) if with_gff else None,
                            flank_n=flank_n, singleseq=singleseq)
                        self.assertEqual(old_flanks.read_bytes(), original_flanks)
                        INFER.visualize_flanking(str(old_flanks), str(old_svg))
                        self.assertEqual(old_svg.read_bytes(), original_svg)

            with (work / "HGT_final_info.txt").open() as stream:
                final_rows = list(csv.DictReader(stream, delimiter="\t"))
            ids = (work / "HGTids.txt").read_text().splitlines()
            final_ids = [row["Shortname"] for row in final_rows]
            # Rejected candidates must not leak into sequence extraction or
            # downstream analysis through a stale/unfiltered HGTids list.
            self.assertEqual(sorted(ids), sorted(final_ids))
            self.assertEqual(sorted(result["hgt_ids"]), sorted(final_ids))
            self.assertEqual(len(ids), len(set(ids)))
            flank_rows = {}
            flanking_path = work / "HGT_filtered__flanking_info"
            if flanking_path.exists():
                with flanking_path.open() as stream:
                    flank_rows = {row["gene"]: row for row in csv.DictReader(stream, delimiter="\t")}
            audit_path = work / "HGT_context_filter.tsv"
            if audit_path.exists():
                with audit_path.open() as stream:
                    audit = list(csv.DictReader(stream, delimiter="\t"))
            else:
                audit = []
            if swiss is not None:
                with (work/'HGT_flank_evidence.tsv').open() as stream:
                    self.evidence = {r['protein']:r for r in csv.DictReader(stream, delimiter='\t')}
            return set(ids), final_rows, flank_rows, audit

    def test_existing_thin_foreign_takes_precedence_over_swiss(self):
        kept, *_ = self.run_filter(7, {4}, flank_n=1, blast_hits={3:'200'}, swiss={'p3':'same'})
        self.assertEqual(kept, set())
        self.assertEqual(self.evidence['p3']['decision_database'], 'thin')

    def test_two_flanks_can_pass_using_different_libraries(self):
        kept, *_ = self.run_filter(7, {4}, flank_n=1, absent_hits=(3,5),
                                   swiss={'p3':'same','p5':'foreign'}, search_results={'p5':'101'})
        self.assertEqual(kept, {'p4'})
        self.assertEqual(self.evidence['p3']['decision_database'], 'Swiss-Prot')
        self.assertEqual(self.evidence['p5']['decision_database'], 'thin')
        self.assertEqual(self.evidence['p5']['swiss_screen'], 'foreign')

    def test_ambiguous_swiss_requires_thin_confirmation(self):
        kept, *_ = self.run_filter(7, {4}, flank_n=1, absent_hits=(3,),
                                   swiss={'p3':'conflicting_tie'}, search_results={'p3':'200'})
        self.assertEqual(kept, set())
        self.assertEqual(self.evidence['p3']['call'], 'foreign')

    def test_thin_one_vote_each_does_not_pass(self):
        kept, _, flanks, _ = self.run_filter(7, {4}, flank_n=1, prefix_hit=3)
        self.assertEqual(kept, set())

    def test_completed_nohit_is_final_failure(self):
        kept,_,flanks,audit=self.run_filter(11,{6},absent_hits=(5,7),search_results={'p5':None,'p7':None})
        self.assertEqual(kept,set());self.assertIn('no_thin_majority_upstream', audit[0]['reasons'])
        self.assertEqual(audit[0]['flank_hit_policy'],'round2-top5-majority-min40-outward-v2')
    def test_actual_filter_failure_stops_instead_of_skipping(self):
        with self.assertRaisesRegex(RuntimeError,'failed'):
            self.run_filter(11,{6},absent_hits=(5,),search_results={'p5':RuntimeError('failed')})
    def test_actual_filter_missing_unsearched_input_stops(self):
        with self.assertRaisesRegex(RuntimeError,'source proteome'):
            self.run_filter(11,{6},absent_hits=(5,))
    def test_actual_filter_nohits_cannot_meet_boundary(self):
        kept,_,_,audit=self.run_filter(7,{4},absent_hits=(3,),search_results={'p3':None})
        self.assertEqual(kept,set());self.assertIn('no_thin_majority_upstream',audit[0]['reasons'])

    def test_exact_three_genes_on_each_side_pass(self):
        kept, _, _, _ = self.run_filter(7, {4})
        self.assertEqual(kept, {"p4"})

    def test_projected_flanking_tree_is_not_a_target_even_without_filter(self):
        kept, _, _, audit = self.run_filter(
            9, {4, 5}, gene_types={5: 'FLANKING'}, nofilter=True)
        self.assertEqual(kept, {'p4'})
        self.assertEqual(len(audit), 1)

    def test_flanking_candidate_remains_a_physical_neighbor(self):
        kept, _, flanks, _ = self.run_filter(
            7, {4, 5}, gene_types={5: 'FLANKING'}, shared_paralog=True)
        self.assertEqual(kept, {'p4'})
        self.assertTrue(flanks['p4']['DOWN1'].endswith('(p5)'))

    def test_insufficient_genes_at_either_end_fail(self):
        for position in (1, 2, 3, 7, 8, 9):
            with self.subTest(position=position):
                kept, _, _, _ = self.run_filter(9, {position})
                self.assertEqual(kept, set())

    def test_short_scaffold_cannot_supply_both_flanks(self):
        kept, _, _, _ = self.run_filter(5, {3})
        self.assertEqual(kept, set())

    def test_positive_flank_counts_one_two_and_six(self):
        for flank_n in (1, 2, 6):
            with self.subTest(flank_n=flank_n):
                kept, _, _, _ = self.run_filter(2 * flank_n + 1, {flank_n + 1}, flank_n)
                self.assertEqual(kept, {"p%d" % (flank_n + 1)})
                kept, _, _, _ = self.run_filter(2 * flank_n + 1, {flank_n}, flank_n)
                self.assertEqual(kept, set())

    def test_adjacent_hgt_block_passes_without_blast_or_copy_assignment(self):
        kept, _, flanks, _ = self.run_filter(8, {4, 5})
        self.assertEqual(kept, {"p4", "p5"})
        for gene in kept:
            self.assertTrue(flanks[gene]["UP1"].endswith("(p3)"))
            self.assertTrue(flanks[gene]["DOWN1"].endswith("(p6)"))

    def test_boundary_failure_rejects_all_members_of_adjacent_block(self):
        for candidates in ({3, 4, 5}, {5, 6, 7}):
            with self.subTest(candidates=candidates):
                # p4/p5/p6 would pass a per-gene test, but their block has
                # only two physical genes beyond one of its outer ends.
                kept, _, _, _ = self.run_filter(9, candidates)
                self.assertEqual(kept, set())

    def test_density_counts_every_adjacent_hgt_gene(self):
        # Seven HGT genes + six non-HGT genes: the single block has three
        # genes on each side, but raw HGT density is 7/13, greater than 1/2.
        kept, _, _, _ = self.run_filter(13, set(range(4, 11)))
        self.assertEqual(kept, set())

    def test_exactly_half_hgt_density_is_allowed(self):
        kept, _, _, _ = self.run_filter(6, {3, 4, 5}, flank_n=1)
        self.assertEqual(kept, {"p3", "p4", "p5"})

    def test_density_is_not_recomputed_after_boundary_rejection(self):
        # Removing the first block would lower density to 3/8. The original
        # 5/8 candidate count must reject even the well-flanked middle block.
        kept, _, _, _ = self.run_filter(8, {1, 2, 4, 5, 7}, flank_n=1)
        self.assertEqual(kept, set())

    def test_nonadjacent_blocks_remain_separate_even_with_same_paralog_rep(self):
        kept, _, _, _ = self.run_filter(10, {2, 6}, shared_paralog=True)
        self.assertEqual(kept, {"p6"})

    def test_external_hgt_block_members_each_count_as_one_flanking_gene(self):
        kept, _, flanks, _ = self.run_filter(10, {4, 5, 7})
        self.assertEqual(kept, {"p4", "p5", "p7"})
        # Skip only p7's own block: p5 and p4 count individually, even though
        # they belong to a different contiguous HGT block.
        upstream = [re.search(r"\((.*)\)$", flanks["p7"]["UP%d" % i]).group(1)
                    for i in (1, 2, 3)]
        self.assertEqual(upstream, ["p6", "p5", "p4"])

    def test_original_protein_ids_survive_block_filtering(self):
        names = ["before_a", "before_b", "before_c", "XP_001.2", "XP_099.7",
                 "after_a", "after_b", "after_c"]
        kept, rows, _, _ = self.run_filter(8, {4, 5}, names=names)
        self.assertEqual(kept, {"XP_001.2", "XP_099.7"})
        self.assertEqual({row["#GeneName"] for row in rows},
                         {"Host--XP_001.2@@100", "Host--XP_099.7@@100"})

    def test_valid_leading_dot_and_trailing_xx_are_not_removed_from_ids(self):
        for protein in (".query", "queryxx"):
            with self.subTest(protein=protein):
                names = ["left1", "left2", "left3", protein, "right1", "right2", "right3"]
                kept, rows, _, _ = self.run_filter(7, {4}, names=names)
                self.assertEqual(kept, {protein})
                self.assertEqual(rows[0]["Shortname"], protein)

    def test_singleseq_mode_also_enforces_boundary_and_raw_density(self):
        for count, candidates, flank_n, expected in [
            (9, {3, 4}, 3, set()),
            (13, set(range(4, 11)), 3, set()),
            (6, {3, 4, 5}, 1, {"p3", "p4", "p5"}),
        ]:
            with self.subTest(count=count, candidates=candidates):
                kept, _, _, _ = self.run_filter(count, candidates, flank_n, singleseq=True)
                self.assertEqual(kept, expected)

    def test_missing_annotation_remains_excluded(self):
        kept, _, _, _ = self.run_filter(7, {4}, with_gff=False)
        self.assertEqual(kept, set())

    def test_existing_foreign_best_hit_filter_applies_to_whole_hgt_block(self):
        kept, _, _, _ = self.run_filter(8, {4, 5}, blast_hits={3: "200"})
        self.assertEqual(kept, set())
        kept, _, _, _ = self.run_filter(8, {4, 5}, blast_hits={3: "101", 6: "101"})
        self.assertEqual(kept, {"p4", "p5"})

    def test_audit_includes_retained_and_excluded_original_candidates(self):
        kept, _, _, audit = self.run_filter(10, {2, 6})
        self.assertEqual(kept, {"p6"})
        rows = {row["gene"]: row for row in audit}
        self.assertEqual(set(rows), {"p2", "p6"})
        for row in rows.values():
            self.assertEqual(row["scaffold"], "scaffold1")
            self.assertTrue(row["annotation"].endswith("annotation.gff3"))
            self.assertEqual((row["total_genes"], row["hgt_genes"], row["required_flanks"]),
                             ("10", "2", "3"))
            self.assertEqual(float(row["hgt_fraction"]), 0.2)
        self.assertEqual(rows["p2"]["status"], "excluded")
        self.assertIn("insufficient_upstream_genes", rows["p2"]["reasons"])
        self.assertEqual(rows["p6"]["status"], "retained")
        self.assertEqual(rows["p6"]["reasons"], "PASS")

    def test_audit_preserves_raw_density_and_shared_block_bounds(self):
        _, _, _, audit = self.run_filter(13, set(range(4, 11)))
        self.assertEqual(len(audit), 7)
        for row in audit:
            self.assertEqual((row["total_genes"], row["hgt_genes"], row["block_genes"]),
                             ("13", "7", "7"))
            self.assertEqual((row["block_start"], row["block_end"]), ("4", "10"))
            self.assertEqual((row["upstream_genes"], row["downstream_genes"]), ("3", "3"))
            self.assertAlmostEqual(float(row["hgt_fraction"]), 7 / 13)
            self.assertEqual(row["status"], "excluded")
            self.assertEqual(row["reasons"], "scaffold_hgt_gt_half")

    def test_audit_explains_missing_annotation(self):
        _, _, _, audit = self.run_filter(7, {4}, with_gff=False)
        self.assertEqual(len(audit), 1)
        self.assertEqual(audit[0]["gene"], "p4")
        self.assertEqual(audit[0]["status"], "excluded")
        self.assertEqual(audit[0]["reasons"], "missing_gene_location")
        self.assertEqual(audit[0]["scaffold"], "NA")

    def test_nofilter_rerun_replaces_previous_exclusion_audit(self):
        kept, _, _, audit = self.run_filter(5, {3}, rerun_nofilter=True)
        self.assertEqual(kept, {"p3"})
        self.assertEqual(len(audit), 1)
        self.assertEqual(audit[0]["gene"], "p3")
        self.assertEqual(audit[0]["status"], "not_applied")
        self.assertEqual(audit[0]["reasons"], "nofilter")
        self.assertEqual(audit[0]["required_flanks"], "3")
        self.assertEqual(audit[0]["total_genes"], "5")

    def test_filter_after_nofilter_recreates_flank_table_svg_and_verdicts(self):
        kept, _, flanks, audit = self.run_filter(10, {2, 6}, rerun_nofilter=True, refilter=True)
        self.assertEqual(kept, {"p6"})
        self.assertEqual(set(flanks), {"p6"})
        self.assertEqual({row["gene"]: row["status"] for row in audit},
                         {"p2": "excluded", "p6": "retained"})

    def test_nofilter_preserves_metric_threshold_exclusions_in_all_outputs(self):
        # p1 passes AI but cannot satisfy the physical flank rule: nofilter
        # bypasses that rule. p5 fails AI and must not return through HGTids.
        kept, _, _, audit = self.run_filter(
            9, {1, 5}, nofilter=True, min_ai=3, ai_values={1: 5, 5: 1})
        self.assertEqual(kept, {"p1"})
        self.assertEqual([row["gene"] for row in audit], ["p1"])
        self.assertEqual(audit[0]["status"], "not_applied")
        self.assertEqual(audit[0]["reasons"], "nofilter")

    def test_nofilter_all_metric_candidates_removed_writes_empty_ids_and_audit(self):
        kept, final, _, audit = self.run_filter(9, {1, 5}, nofilter=True, min_ai=50)
        self.assertEqual(kept, set())
        self.assertEqual(final, [])
        self.assertEqual(audit, [])


if __name__ == "__main__":
    unittest.main()
