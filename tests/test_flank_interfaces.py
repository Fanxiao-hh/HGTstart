"""CLI, rendered flank columns, and multi-proteome search integration."""
import argparse
import contextlib
import csv
import importlib.machinery
import importlib.util
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock
import xml.etree.ElementTree as ET

from test_flank_filter import INFER
from test_flanking_search import SEARCH


ROOT = Path(__file__).resolve().parents[1]


def load_caller(name):
    loader = importlib.machinery.SourceFileLoader("flank_cli_" + name, str(ROOT / "callers" / name))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


class FlankInterfaceTests(unittest.TestCase):
    def test_all_callers_accept_aliases_and_reject_nonpositive_or_fractional_n(self):
        base = ["-fl", "sample.faa", "-db", "database", "-id", "100"]
        for name in ("singleseq", "multiseqs", "singlegenome", "multigenomes"):
            caller = load_caller(name)
            for alias in ("-flank-n", "--flank-n", "-flank_n", "--flank_n"):
                with self.subTest(caller=name, alias=alias):
                    self.assertEqual(caller.parse_args(base + [alias, "6"]).flank_n, 6)
            for value in ("0", "-1", "2.5", "nan"):
                with self.subTest(caller=name, value=value), contextlib.redirect_stderr(io.StringIO()):
                    with self.assertRaises(SystemExit) as raised:
                        caller.parse_args(base + ["-flank_n", value])
                    self.assertEqual(raised.exception.code, 2)

    def test_infer_cli_uses_same_aliases_and_validation(self):
        # Stop immediately after the real parser succeeds: no pipeline stage
        # should run merely to verify command-line argument handling.
        class Parsed(Exception):
            def __init__(self, args):
                self.args_namespace = args

        original = argparse.ArgumentParser.parse_args

        def capture(parser, *args, **kwargs):
            raise Parsed(original(parser, *args, **kwargs))

        for alias in ("-fn", "-flank-n", "--flank-n", "-flank_n", "--flank_n"):
            with self.subTest(alias=alias), \
                    mock.patch.object(sys, "argv", ["inferHGT", "-dbpath", "database", alias, "6"]), \
                    mock.patch.object(argparse.ArgumentParser, "parse_args", capture):
                with self.assertRaises(Parsed) as parsed:
                    INFER.main()
                self.assertEqual(parsed.exception.args_namespace.flank_n, 6)
        for value in ("0", "-1", "1.5", "inf"):
            with self.subTest(value=value), \
                    mock.patch.object(sys, "argv", ["inferHGT", "-dbpath", "database", "-flank_n", value]), \
                    mock.patch.object(argparse.ArgumentParser, "parse_args", capture), \
                    contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as rejected:
                    INFER.main()
                self.assertEqual(rejected.exception.code, 2)

    def test_svg_has_actual_flank_columns_and_valid_escaped_xml(self):
        namespace = {"svg": "http://www.w3.org/2000/svg"}
        for n in (1, 3, 6):
            with self.subTest(n=n), tempfile.TemporaryDirectory() as temp:
                folder = Path(temp)
                headers = ["UP%d" % i for i in range(n, 0, -1)] + ["HGT"] + [
                    "DOWN%d" % i for i in range(1, n + 1)]
                gene = 'protein<&"001'
                values = ["2(left%d<&>)" % i for i in range(n)] + ["5(%s)" % gene] + [
                    "6(right%d<&>)" % i for i in range(n)]
                table = folder / "flanks.tsv"
                table.write_text("\t".join(["gene"] + headers) + "\n" +
                                 "\t".join([gene] + values) + "\n")
                output = folder / "flanks.svg"
                INFER.visualize_flanking(str(table), str(output))
                root = ET.parse(output).getroot()
                width = float(root.attrib["viewBox"].split()[2])
                groups = root.findall("svg:g", namespace)
                self.assertEqual(len(groups), 1)
                group = groups[0]
                self.assertEqual(group.find("svg:title", namespace).text, gene)
                rectangles = group.findall("svg:rect", namespace)
                self.assertEqual(len(rectangles), 2 * n + 1)
                column_titles = [element.text for element in root.findall("svg:text", namespace)
                                 if element.get("y") == "86"]
                self.assertEqual(column_titles, headers)
                positions = [float(rect.attrib["x"]) for rect in rectangles]
                self.assertEqual(positions, sorted(positions))
                self.assertTrue(all(float(rect.attrib["x"]) + float(rect.attrib["width"]) <= width
                                    for rect in rectangles))
                self.assertEqual(rectangles[n].find("svg:title", namespace).text, gene)

    def test_multi_proteome_searches_use_exact_ids_and_each_hosts_taxonomy(self):
        self.run_multi_proteome_search()

    def test_multi_proteome_search_preserves_pipe_ids_when_reading_new_hits(self):
        self.run_multi_proteome_search(separator="|")

    def test_qid_fallback_rejects_other_source_or_taxid_without_dedicated_map(self):
        for provenance in ("other_proteome", "other_taxid", "matching"):
            with self.subTest(provenance=provenance), tempfile.TemporaryDirectory() as temp:
                work = Path(temp) / "work_dir"
                work.mkdir()
                files = work / "filesdir"
                files.mkdir()
                database = work / "database"
                database.mkdir()
                fasta = work / "sample.faa"
                fasta.write_text(">distal\nMEEEMEEEMEEEMEEEMEEEMEEEMEEEMEEEMEEEMEEE\n>left\nMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAA\n>query\nMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCCMCCC\n>right\nMDDDMDDDMDDDMDDDMDDDMDDDMDDDMDDDMDDDMDDD\n")
                gff = work / "sample.gff3"
                gff.write_text("\n".join(
                    "scaffold\tfixture\tCDS\t%d\t%d\t.\t+\t0\tID=%s;protein_id=%s" %
                    (i * 100, i * 100 + 40, gene, gene)
                    for i, gene in enumerate(("distal", "left", "query", "right"), 1)) + "\n")
                tid = "300" if provenance == "other_taxid" else "100"
                source = work / "other.faa" if provenance == "other_proteome" else fasta
                foreign_nid = "n__55@@" + tid
                # Keep query last so the host scaffold is unambiguously taxid
                # 100. The extra QID describes the contested left gene only.
                (work / "Query_sequences_id.txt").write_text(
                    "%s\tleft@@%s\tleft\t%s\nn__0@@100\tquery@@100\tquery\t%s\n" %
                    (foreign_nid, tid, source, fasta))
                with (work / "Query_sequences_id.txt").open("a") as stream:
                    for i, gene in enumerate(("distal", "right"), 33):
                        nid = "n__%d@@100" % i
                        stream.write(f"{nid}\t{gene}@@100\t{gene}\t{fasta}\n")
                        (files / (nid + "_2refseq_merged")).write_text(">ref_n__1@@101\n Score = 100 bits\n")
                (work / "HGT_work.info.txt").write_text("\t".join([
                    "query@@100", "asReceptor", "Donor", "NA", "Host", "NA",
                    "donor@@200", "query@@100", "45(90)", "70(90)", "3(90)", "1"]) + "\n")

                def simulate_legacy_search(command, *, check):
                    self.assertTrue(check)
                    self.assertEqual(command[command.index("-id") + 1], "100")
                    # No dedicated map is created: do not attach this evidence
                    # to the host solely because the short name is identical.
                    (files / (foreign_nid + "_2refseq_merged")).write_text(
                        ">foreign_n__2@@200\n Score = 100 bits\n")
                    return 0

                def taxonomy_header(taxid, _taxonomy):
                    group = "Eukaryota" if str(taxid) in {"100", "101"} else "Bacteria"
                    return group, group, group

                with mock.patch.object(INFER, "append_direction_columns"), \
                        mock.patch.object(INFER, "add_gtdb_donor_column", None), \
                        mock.patch.object(INFER, "get_taxonomy_header", side_effect=taxonomy_header), \
                        mock.patch.object(INFER.subprocess, "run", side_effect=simulate_legacy_search), \
                        contextlib.redirect_stdout(io.StringIO()):
                    if provenance != 'matching':
                        with self.assertRaisesRegex(RuntimeError, 'without complete evidence'):
                            INFER.run_hgt_filter(str(work), str(work), gff_file=str(gff),
                                                 fl_file=str(fasta), dbpath=str(database), flank_n=1)
                        continue
                    result = INFER.run_hgt_filter(
                        str(work), str(work), gff_file=str(gff), fl_file=str(fasta),
                        dbpath=str(database), flank_n=1,
                        flanking_blast_path=str(ROOT / "lib" / "flanking_blast"))
                self.assertFalse((work / "flanking_gene_map.tsv").exists())
                self.assertEqual(result["hgt_ids"], [] if provenance == "matching" else ["query"])

    def run_multi_proteome_search(self, separator=""):
        with tempfile.TemporaryDirectory(prefix="hgt-two-proteomes-") as temp:
            work = Path(temp) / "work_dir"
            work.mkdir()
            files = work / "filesdir"
            files.mkdir()
            database = work / "database"
            database.mkdir()
            fastas, annotations, qid, info = [], [], [], []
            for species, tid, nid in (("A", "100", "n__0@@100"), ("B", "300", "n__1@@300")):
                fasta = work / (species + ".faa")
                fasta.write_text("".join(">%s%s%s\nMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAAMAAA\n" % (species, separator, role)
                                         for role in ("left", "query", "right")))
                fastas.append(fasta)
                gff = work / (species + ".gff3")
                lines = []
                for position, role in enumerate(("left", "query", "right"), 1):
                    protein = species + separator + role
                    for kind, attrs in [
                        ("gene", "ID=g" + protein),
                        ("mRNA", "ID=t%s;Parent=g%s" % (protein, protein)),
                        ("CDS", "ID=c%s;Parent=t%s;protein_id=%s" % (protein, protein, protein)),
                    ]:
                        lines.append("\t".join(["same_scaffold_label", "fixture", kind,
                                                str(position * 100), str(position * 100 + 40),
                                                ".", "+", ".", attrs]))
                gff.write_text("\n".join(lines) + "\n")
                annotations.append(gff)
                fullname = "%s%squery@@%s" % (species, separator, tid)
                qid.append("\t".join([nid, fullname, species + separator + "query", str(fasta)]))
                info.append("\t".join([fullname, "asReceptor", "Donor", "NA", "Host", "NA",
                                        "donor@@200", fullname, "45(90)", "70(90)", "3(90)", "1"]))
            qid_path = work / "Query_sequences_id.txt"
            qid_path.write_text("\n".join(qid) + "\n")
            original_qid = qid_path.read_bytes()
            (work / "HGT_work.info.txt").write_text("\n".join(info) + "\n")
            # This comes first in filesdir and contains its own nid in Query.
            # A substring-based reader would incorrectly choose it for others.
            (files / "n__99@@999_2refseq_merged").write_text(
                "Query= n__99@@999 unrelated\n>ref_n__1@@200\n Score = 999 bits\n")
            calls = []

            def simulate_search(command, *, check):
                self.assertTrue(check)
                fasta = Path(command[command.index("-fl") + 1])
                tid = command[command.index("-id") + 1]
                genes = set(command[command.index("--protein-ids") + 1].split(","))
                species = fasta.stem
                self.assertEqual(genes, {species + separator + "left", species + separator + "right"})
                self.assertEqual(tid, "100" if species == "A" else "300")
                mapping, _ = SEARCH.index_fasta(fasta, tid, work)
                for protein in genes:
                    _, nid = SEARCH.resolve_nid(protein, mapping)
                    self.assertIsNotNone(nid)
                    (files / (nid + "_2refseq_merged")).write_text(
                        "Query= %s %s\n>ref_n__2@@101\n Score = 100 bits\n" % (nid, protein))
                calls.append((species, tid, genes))
                return 0

            def taxonomy_header(tid, _taxonomy):
                group = "Eukaryota" if str(tid) in {"100", "101"} else "Bacteria"
                return group, group, group

            with mock.patch.object(INFER, "append_direction_columns"), \
                    mock.patch.object(INFER, "add_gtdb_donor_column", None), \
                    mock.patch.object(INFER, "get_taxonomy_header", side_effect=taxonomy_header), \
                    mock.patch.object(INFER.subprocess, "run", side_effect=simulate_search), \
                    contextlib.redirect_stdout(io.StringIO()):
                result = INFER.run_hgt_filter(
                    str(work), str(work), gff_file=",".join(map(str, annotations)),
                    fl_file=",".join(map(str, fastas)), dbpath=str(database), flank_n=1,
                    flanking_blast_path=str(ROOT / "lib" / "flanking_blast"))
            self.assertEqual({call[0] for call in calls}, {"A", "B"})
            self.assertEqual(len(calls), 2)
            aquery, bquery = "A" + separator + "query", "B" + separator + "query"
            self.assertEqual(result["hgt_ids"], [aquery])
            self.assertEqual(qid_path.read_bytes(), original_qid)
            self.assertEqual((work / "HGTids.txt").read_text(), aquery + "\n")
            with (work / "HGT_context_filter.tsv").open() as stream:
                rows = {row["gene"]: row for row in csv.DictReader(stream, delimiter="\t")}
            self.assertEqual(rows[aquery]["status"], "retained")
            self.assertEqual(rows[bquery]["status"], "excluded")
            self.assertIn("foreign_upstream_hit", rows[bquery]["reasons"])
            self.assertEqual(rows[aquery]["total_genes"], "3")
            self.assertEqual(rows[bquery]["total_genes"], "3")


if __name__ == "__main__":
    unittest.main()
