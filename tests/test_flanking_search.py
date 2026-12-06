"""On-demand search IDs must never overwrite selected-query search files."""
import contextlib
import csv
import importlib.machinery
import importlib.util
import io
from pathlib import Path
import sys
import tempfile
import json
import unittest
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "lib") not in sys.path:
    sys.path.insert(0, str(ROOT / "lib"))
LOADER = importlib.machinery.SourceFileLoader(
    "test_flanking_search_block", str(ROOT / "lib" / "flanking_blast"))
SPEC = importlib.util.spec_from_loader(LOADER.name, LOADER)
SEARCH = importlib.util.module_from_spec(SPEC)
LOADER.exec_module(SEARCH)


class FlankingSearchTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="hgt-flanking-search-")
        self.addCleanup(temporary.cleanup)
        self.work = Path(temporary.name)
        self.files = self.work / "filesdir"
        self.files.mkdir()
        self.proteome = self.work / "sample.faa"
        self.proteome.write_text(">first\nMAAA\n>second\nMCCC\n>selected\nMDDD\n")

    def qid(self, nid="n__0@@100", protein="selected", source=None):
        text = "\t".join([nid, protein + "@@100", protein,
                          str(source or self.proteome)]) + "\n"
        (self.work / "Query_sequences_id.txt").write_text(text)
        return text

    def map_rows(self):
        with (self.work / "flanking_gene_map.tsv").open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            self.assertEqual(reader.fieldnames, ["protein_id", "nid", "taxid", "proteome"])
            return list(reader)

    def test_selected_qid_reused_and_all_existing_namespaces_reserved(self):
        original_qid = self.qid()
        (self.files / "n__0@@100").write_text(">n__0@@100 selected\nMDDD\n")
        (self.files / "n__9@@200_2refseq_ex").write_text("existing other-taxon result\n")
        mapping, sequences = SEARCH.index_fasta(self.proteome, 100, self.work)
        self.assertEqual(mapping, {"first": "n__10@@100", "second": "n__11@@100", "selected": "n__0@@100"})
        self.assertEqual(sequences[mapping["first"]], "MAAA")
        self.assertEqual(sequences[mapping["selected"]], "MDDD")
        self.assertEqual((self.work / "Query_sequences_id.txt").read_text(), original_qid)
        self.assertEqual(len(self.map_rows()), 3)

    def test_sequential_rerun_reuses_mapping_without_duplicate_rows(self):
        self.qid()
        first, _ = SEARCH.index_fasta(self.proteome, 100, self.work)
        before = (self.work / "flanking_gene_map.tsv").read_bytes()
        again, _ = SEARCH.index_fasta(self.proteome, 100, self.work)
        self.assertEqual(first, again)
        self.assertEqual((self.work / "flanking_gene_map.tsv").read_bytes(), before)
        with self.proteome.open("a") as stream:
            stream.write(">added\nMEEE\n")
        expanded, _ = SEARCH.index_fasta(self.proteome, 100, self.work)
        self.assertEqual({key: expanded[key] for key in first}, first)
        self.assertNotIn(expanded["added"], first.values())
        self.assertEqual(len(self.map_rows()), 4)

    def test_orphan_sequence_header_reuses_id_only_for_matching_sequence(self):
        (self.files / "n__4@@100").write_text(">n__4@@100 first\nMAAA\n")
        (self.files / "n__5@@100").write_text(">n__5@@100 second\nWRONG\n")
        mapping, sequences = SEARCH.index_fasta(self.proteome, 100, self.work)
        self.assertEqual(mapping["first"], "n__4@@100")
        self.assertNotEqual(mapping["second"], "n__5@@100")
        self.assertEqual(sequences[mapping["second"]], "MCCC")
        self.assertEqual((self.files / "n__5@@100").read_text(), ">n__5@@100 second\nWRONG\n")

    def test_different_proteome_with_same_short_ids_gets_distinct_ids(self):
        self.qid()
        first, _ = SEARCH.index_fasta(self.proteome, 100, self.work)
        other = self.work / "other.faa"
        other.write_text(">selected\nMDDD\n")
        second, _ = SEARCH.index_fasta(other, 100, self.work)
        self.assertNotIn(second["selected"], first.values())
        rows = [row for row in self.map_rows() if row["protein_id"] == "selected"]
        self.assertEqual(len(rows), 2)
        self.assertEqual({row["proteome"] for row in rows},
                         {str(self.proteome.resolve()), str(other.resolve())})
        repeated, _ = SEARCH.index_fasta(other, 100, self.work)
        self.assertEqual(repeated, second)

    def test_wrong_taxid_or_source_qid_is_not_reused(self):
        for source, taxid in [(self.work / "other.faa", 100), (self.proteome, 200)]:
            with self.subTest(source=source, taxid=taxid):
                self.qid(source=source)
                mapping, _ = SEARCH.index_fasta(self.proteome, taxid, self.work)
                self.assertNotEqual(mapping["selected"], "n__0@@100")
                self.assertTrue(mapping["selected"].endswith("@@%d" % taxid))

    def test_changed_sequence_does_not_reuse_stale_search_namespace(self):
        self.qid()
        (self.files / "n__0@@100").write_text(">n__0@@100 selected\nOLDER\n")
        mapping, sequences = SEARCH.index_fasta(self.proteome, 100, self.work)
        self.assertNotEqual(mapping["selected"], "n__0@@100")
        self.assertEqual(sequences[mapping["selected"]], "MDDD")

    def test_exact_resolution_preserves_pipe_ids_and_rejects_real_duplicates(self):
        self.assertEqual(SEARCH.resolve_nid("XP.1", {"XP.10": "n__0@@100"}), ("XP.1", None))
        self.assertEqual(SEARCH.resolve_nid("p|one", {"p_one": "n__3@@100"}), ("p|one", None))
        self.proteome.write_text(">p|one\nMAAA\n>p_one\nMBBB\n")
        mapping, sequences = SEARCH.index_fasta(self.proteome, 100, self.work)
        self.assertEqual(set(mapping), {"p|one", "p_one"})
        self.assertNotEqual(mapping["p|one"], mapping["p_one"])
        self.assertEqual(sequences[mapping["p|one"]], "MAAA")
        self.assertEqual(sequences[mapping["p_one"]], "MBBB")
        self.proteome.write_text(">p|one\nMAAA\n>p|one\nMBBB\n")
        with self.assertRaisesRegex(ValueError, "duplicate FASTA"):
            SEARCH.index_fasta(self.proteome, 100, self.work)

    def test_main_writes_assigned_sequence_header_without_modifying_qid(self):
        seq44 = "MKTW" * 11
        self.proteome.write_text(f">first\n{seq44}\n>second\n{seq44}\n>selected\n{seq44}\n")
        original_qid = self.qid()
        db = self.work / "database"
        db.mkdir()
        (db / 'READY').touch()
        import flanking_cases as cases

        def run_worker(supervisor):
            manifest = Path(supervisor.plan['workdir']) / 'manifest.json'
            cases.run_case(manifest, 1)

        def compute(command, *, check):
            self.assertTrue(check)
            out = Path(command[command.index('-o') + 1])
            if Path(command[1]).name == 'buildhog':
                (out / 'search_db.faa').write_text('>ref\nMAAA\n')
            else:
                query = Path(command[command.index('-q') + 1])
                out.mkdir()
                (out / (query.name + '_2refseq_merged')).write_text('>ref@@101\n Score = 100 bits\n')

        import flank_pool
        with mock.patch.object(flank_pool, 'prepare', return_value={'mode':'database', 'database':str(db/'round2.faa.dmnd')}), \
                mock.patch.object(cases.SearchSupervisor, 'run', run_worker), \
                mock.patch.object(cases.subprocess, 'run', side_effect=compute) as run, \
                contextlib.redirect_stdout(io.StringIO()):
            code = SEARCH.main(["-fl", str(self.proteome), "-db", str(db),
                                "-w", str(self.work), "-id", "100",
                                "--protein-ids", "first", "-quiet"])
        self.assertEqual(code, 0)
        self.assertEqual(run.call_count, 2)
        first = next(row for row in self.map_rows() if row["protein_id"] == "first")
        self.assertNotEqual(first["nid"], "n__0@@100")
        record = json.loads(next(self.work.glob('.flanking_cases/*/case1.result.json')).read_text())
        attempt = Path(record['attempt'])
        self.assertFalse((attempt / 'groups').exists())
        self.assertEqual((self.files / (first['nid'] + '_2refseq_merged')).read_text(),
                         '>ref@@101\n Score = 100 bits\n')
        self.assertEqual((attempt / first["nid"]).read_text(),
                         ">%s first\n%s\n" % (first["nid"], seq44))
        self.assertEqual((self.work / "Query_sequences_id.txt").read_text(), original_qid)

    def test_annotation_wrapper_sorts_physical_loci_and_collapses_isoforms(self):
        gff = self.work / "annotation.gff3"
        gff.write_text("\n".join([
            "s\tx\tCDS\t300\t350\t.\t+\t0\tID=cdsB;Parent=txB;protein_id=pB",
            "s\tx\tmRNA\t300\t350\t.\t+\t.\tID=txB;Parent=gB",
            "s\tx\tgene\t300\t350\t.\t+\t.\tID=gB",
            "s\tx\tCDS\t100\t150\t.\t+\t0\tID=cdsA2;Parent=txA2;protein_id=pA2",
            "s\tx\tCDS\t100\t150\t.\t+\t0\tID=cdsA1;Parent=txA1;protein_id=pA1",
            "s\tx\tmRNA\t100\t150\t.\t+\t.\tID=txA2;Parent=gA",
            "s\tx\tmRNA\t100\t150\t.\t+\t.\tID=txA1;Parent=gA",
            "s\tx\tgene\t100\t150\t.\t+\t.\tID=gA",
        ]) + "\n")
        chrom, reverse, location, counts = SEARCH.parse_gff(gff, "gff3")
        self.assertEqual(counts, {"s": 2})
        self.assertEqual(location["s"], {1: "pA1", 2: "pB"})
        self.assertEqual(reverse["s"]["pA1"], reverse["s"]["pA2"])
        self.assertEqual(chrom["pB"], "s")


if __name__ == "__main__":
    unittest.main()
