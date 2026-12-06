import csv
import importlib.machinery
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'lib'))


def _load_intron_block():
    loader = importlib.machinery.SourceFileLoader('intron_mod', str(ROOT / 'blocks' / 'intron'))
    spec = importlib.util.spec_from_loader('intron_mod', loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


class IntronClassifiedQueryFastDev19114Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.intron = _load_intron_block()

    def test_blastn_command_carries_lossless_identity_and_qcov_filters(self):
        captured = {}

        def fake_run(query_fa, out_file, cmd, dbs, threads, kind):
            captured['query_fa'] = query_fa
            captured['cmd'] = cmd
            Path(out_file).write_text('')
            return True

        import search_cases as sc
        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / 'test.intron.blast'
            with patch.object(self.intron, '_ensure_blastn', return_value=('/v/makeblastdb', '/v/blastn')), \
                 patch.object(sc, 'blast_database', return_value=(Path(td) / 'db', [])), \
                 patch.object(sc, 'run', side_effect=fake_run):
                ok = self.intron._run_blast('q.fas', 'd.fas', str(out_p), threads=4)
            self.assertTrue(ok)
            cmd = captured['cmd']
            self.assertIn('-perc_identity', cmd)
            self.assertEqual(cmd[cmd.index('-perc_identity') + 1], '70')
            self.assertIn('-qcov_hsp_perc', cmd)
            self.assertEqual(cmd[cmd.index('-qcov_hsp_perc') + 1], '49')

    def test_classified_only_queries_skip_na_introns_keep_full_target_dbs_and_clean_search_cases(self):
        # Build synthetic genome with:
        #   - g_euk (eukhgt): 1 intron matching an intergenic region AND an NA background intron (>=70% id & len)
        #   - g_core (core):  1 intron matching an exon
        #   - g_na1..g_na20:  20 unclassified background genes with introns (including the self-hit partner of g_euk!)
        intron_shared = 'GTAAGT' + ('ACGTACGTACGT' * 8) + 'TTTTTTCTTACAG'  # 115 bp canonical GT-AG + YTRAY/YTNAY
        intron_core = 'GTAAGT' + ('GGCCTTAAGGCC' * 8) + 'CTCTCTCTTACAG'    # 115 bp
        intron_bg = 'GTAAGT' + ('TTAACCGGTTAA' * 8) + 'CCCCCCCCCCCAG'      # 115 bp
        exon_a = 'ATG' + ('GCT' * 35)                                      # 108 bp
        exon_b = ('GGT' * 35) + 'TAA'                                      # 108 bp
        # Embed intron_core inside g_na2's exon_a so g_core's intron has a genuine exon hit in others_fa!
        exon_with_core_intron = 'ATG' + intron_core + 'TAA'                # 121 bp (divisible? 121 not needed for GFF CDS span)

        blocks = []
        gff_lines = ['##gff-version 3']
        pos = 1

        def add_gene(gid, pid, ex1, intr, ex2, intergenic_tail='A' * 60):
            nonlocal pos
            s1 = pos
            e1 = s1 + len(ex1) - 1
            si = e1 + 1
            ei = si + len(intr) - 1
            s2 = ei + 1
            e2 = s2 + len(ex2) - 1
            blocks.append(ex1 + intr + ex2 + intergenic_tail)
            pos = e2 + len(intergenic_tail) + 1
            gff_lines.append(f'chr1\tmock\tgene\t{s1}\t{e2}\t.\t+\t.\tID={gid}')
            gff_lines.append(f'chr1\tmock\tmRNA\t{s1}\t{e2}\t.\t+\t.\tID={gid}.t1;Parent={gid}')
            gff_lines.append(f'chr1\tmock\tCDS\t{s1}\t{e1}\t.\t+\t0\tID={gid}.c1;Parent={gid}.t1;protein_id={pid}')
            gff_lines.append(f'chr1\tmock\tCDS\t{s2}\t{e2}\t.\t+\t0\tID={gid}.c2;Parent={gid}.t1;protein_id={pid}')

        # g_euk followed by intergenic copy of intron_shared -> intergenic hit = 1!
        add_gene('g_euk', 'prot_euk', exon_a, intron_shared, exon_b, intergenic_tail='NNNNN' + intron_shared + 'NNNNN')
        add_gene('g_core', 'prot_core', exon_a, intron_core, exon_b)
        # g_na1 carries intron_shared as its intron -> g_euk self_hits against full intron_fa MUST still be 1!
        add_gene('g_na1', 'prot_na1', exon_a, intron_shared, exon_b)
        # g_na2 carries exon_with_core_intron -> g_core exon hit against full others_fa MUST be 1!
        add_gene('g_na2', 'prot_na2', exon_with_core_intron, intron_bg, exon_b)
        for k in range(3, 15):
            add_gene(f'g_na{k}', f'prot_na{k}', exon_a, intron_bg, exon_b)

        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            gnm = base / 'genome.fna'
            gff = base / 'annot.gff3'
            hgt_ids = base / 'HGTids.txt'
            core_ids = base / 'COREids.txt'
            hgt_info = base / 'HGT_final_info.txt'
            out_dir = base / 'Intron'

            gnm.write_text('>chr1\n' + ''.join(blocks) + '\n')
            gff.write_text('\n'.join(gff_lines) + '\n')
            hgt_ids.write_text('prot_euk\n')
            core_ids.write_text('prot_core\n')
            hgt_info.write_text(
                '#GeneName\tShortname\tDonorNode\tMSMH_OUT\tMSMH_IN\n'
                'Viridiplantae--Streptophyta--Arabith.prot_euk@@3702\tprot_euk\tOpisthokonta.Fungi\tOpisthokonta.Fungi--Ascomycota--Yeast.y1@@4932\tViridiplantae--Streptophyta--Arabith.prot_euk@@3702\n'
            )

            blast_calls = []

            def mock_blast(q_fa, d_fa, out_f, threads=1, evalue=1e-5):
                q_seqs = {}
                cur = None
                for ln in Path(q_fa).read_text().splitlines():
                    if ln.startswith('>'):
                        cur = ln[1:].split()[0]
                        q_seqs[cur] = ''
                    elif cur:
                        q_seqs[cur] += ln.strip()
                d_seqs = {}
                cur = None
                for ln in Path(d_fa).read_text().splitlines():
                    if ln.startswith('>'):
                        cur = ln[1:].split()[0]
                        d_seqs[cur] = ''
                    elif cur:
                        d_seqs[cur] += ln.strip()
                blast_calls.append((len(q_seqs), len(d_seqs)))
                # Simulate .search_cases directory to verify automatic cleanup
                sc_dummy = Path(out_f).parent / '.search_cases' / 'blastdb' / 'dummy'
                sc_dummy.mkdir(parents=True, exist_ok=True)
                (sc_dummy / 'db.nsq').write_bytes(b'X' * 1024)
                hits = []
                for qid, qs in q_seqs.items():
                    for sid, ss in d_seqs.items():
                        if qs in ss or ss in qs:
                            aln = min(len(qs), len(ss))
                            hits.append(f'{qid}\t{sid}\t100.0\t{aln}\t0\t0\t1\t{aln}\t1\t{aln}\t1e-40\t200\n')
                Path(out_f).write_text(''.join(hits))
                return True

            with patch.object(self.intron, '_run_blast', side_effect=mock_blast), \
                 patch.object(self.intron, '_generate_motif_logo'):
                res = self.intron.run_intron_compare(
                    str(gff), str(gnm), str(hgt_ids), str(core_ids), str(out_dir),
                    hgt_info_path=str(hgt_info), threads=2, keep_temp=False,
                )

            # 1) Query FASTA contained ONLY the 2 classified introns (not all 16!),
            #    while target DBs contained ALL 48 exons+intergenics and ALL 16 introns!
            self.assertEqual(len(blast_calls), 2)
            self.assertEqual(blast_calls[0][0], 2)   # 2 classified queries vs full others_fa
            self.assertEqual(blast_calls[1], (2, 16))  # 2 classified queries vs all 16 introns!

            # 2) Temporary .search_cases and *.classified_intron.fas were immediately cleaned up
            self.assertFalse((out_dir / '.search_cases').exists())
            self.assertEqual(list(out_dir.glob('*.classified_intron.fas')), [])

            # 3) Verify bit-exact hits for prot_euk and prot_core + honest NA on background genes
            feat_rows = {
                r['protein_id']: r
                for r in csv.DictReader(open(res['feature_file']), delimiter='\t')
            }
            self.assertEqual(feat_rows['prot_euk']['type'], 'eukhgt')
            self.assertEqual(feat_rows['prot_euk']['intergenic'], '1')
            self.assertEqual(feat_rows['prot_euk']['self_hits'], '1')  # Hit against NA intron preserved!
            self.assertEqual(feat_rows['prot_core']['type'], 'core')
            self.assertEqual(feat_rows['prot_core']['exon'], '1')
            self.assertEqual(feat_rows['prot_na1']['type'], 'NA')
            self.assertEqual(feat_rows['prot_na1']['self_hits'], 'NA')
            self.assertEqual(feat_rows['prot_na1']['exon'], 'NA')

            sum_rows = {
                r['type']: r
                for r in csv.DictReader(open(res['summary_file']), delimiter='\t')
            }
            self.assertEqual(sum_rows['eukhgt']['introns_with_hits'], '1')
            self.assertEqual(sum_rows['eukhgt']['self_hit_introns'], '1')
            self.assertEqual(sum_rows['core']['exon_hits'], '1')
            self.assertEqual(sum_rows['NA']['total_introns'], '14')
            self.assertEqual(sum_rows['NA']['introns_with_hits'], 'NA')


if __name__ == '__main__':
    unittest.main()
