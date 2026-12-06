"""dev19.11.8: opt-in --orphan-ai-pseudocount rescue and --au-test post-hoc AU topology test."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import runpy
import stat
import sys
import tempfile
import textwrap
import unittest

ROOT = Path(__file__).resolve().parents[1]
for _p in (str(ROOT), str(ROOT / 'lib')):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from lib import orphan_ai, au_test  # noqa: E402
from lib.thresholds import metric_rejection_reasons  # noqa: E402

Q = 'Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT_orphan@@3702'
B1 = 'Bacteria--Pseudomonadota--Escherichia_coli.b1@@562'
M1 = 'Metazoa--Chordata--Homo_sapiens.h1@@9606'


def blast_block(subject_nid, score, evalue):
    return ('>%s some description\n Length=300\n\n Score = %s bits (500),  Expect = %s, Method: Compositional\n'
            ' Identities = 100/300 (33%%)\n\n' % (subject_nid, score, evalue))


def make_run(tmp, eout='1e-45', msmh=B1, extra_rows=()):
    work = Path(tmp) / 'work'
    (work / 'filesdir').mkdir(parents=True)
    (work / 'Query_sequences_id.txt').write_text('n__1@@3702\t%s\tAT_orphan\tsp.faa\n' % Q)
    (work / 'Database_sequences_id.txt').write_text('n__b1@@562\t%s\nn__h1@@9606\t%s\n' % (B1, M1))
    (work / 'filesdir' / 'n__1@@3702_2refseq').write_text(
        blast_block('n__b1@@562', 180, eout) + blast_block('n__h1@@9606', 40, '2e-3'))
    header = '#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel'
    rows = ['\t'.join([Q, 'asReceptor', 'Bacteria', 'NA', 'Viridiplantae', 'NA', msmh, 'NA',
                       'NA(NA)', 'NA(NA)', 'NA(NA)', '1'] + ['NA'] * 9)]
    rows += list(extra_rows)
    cache = work / 'HGT_work.info.annotation.unfiltered.txt'
    cache.write_text(header + '\n' + '\n'.join(rows) + '\n')
    return work


class OrphanAiPseudocountTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.infer = runpy.run_path(str(ROOT / 'blocks/inferHGT'), run_name='inferHGT_dev19118')

    def tearDown(self):
        self.tmp.cleanup()

    def _parts(self, work):
        line = (work / 'HGT_work.info.annotation.unfiltered.txt').read_text().splitlines()[1]
        return line.split('\t')

    def test_1_rescue_only_verified_microbial_orphan_with_eout_bound(self):
        work = make_run(self.tmp.name)
        parts = self._parts(work)
        th = (0.0, 0.0, 0.0, 0.0)
        reasons = metric_rejection_reasons(parts[8:11], th)
        line, row = orphan_ai.Policy().evaluate(work, parts, reasons, th)
        self.assertEqual(row['Status'], 'rescued')
        self.assertEqual(float(row['E_out']), 1e-45)
        self.assertAlmostEqual(float(row['PseudoAI']), 45.0)
        self.assertTrue(line.split('\t')[8].startswith('45(100)'))
        self.assertEqual(line.split('\t')[9], '180(100)')
        self.assertEqual(line.split('\t')[10], '100(100)')
        # Tight max_eout rejects; minAI above pseudo AI rejects.
        self.assertEqual(orphan_ai.Policy(max_eout=1e-50).evaluate(work, parts, reasons, th)[1]['Status'], 'eout_above_max')
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts, reasons, (50.0, 0, 0, 0))[1]['Status'], 'pseudo_ai_below_minAI')
        # Non-zero -minHU/-minHBL/-minCH are now satisfied by the restored finite orphan metrics.
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts, reasons, (0, 1.0, 0, 0))[1]['Status'], 'rescued')
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts, reasons, (0, 0, 0, 5.0))[1]['Status'], 'rescued')
        # ... but impossible orphan thresholds still reject.
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts, reasons, (0, 200.0, 0, 0))[1]['Status'], 'orphan_hU_below_minHU')
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts, reasons, (0, 0, 200.0, 0))[1]['Status'], 'orphan_hBL_below_minHBL')
        # Non-microbial partner, unverified E_out and finite (negative) AI are never rescued.
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts[:6] + [M1] + parts[7:], reasons, th)[1]['Status'],
                         'partner_domain_not_allowed')
        neg = parts[:8] + ['-3.2(40)', '-10(30)', '0.1(20)'] + parts[11:]
        self.assertEqual(orphan_ai.Policy().evaluate(work, neg, metric_rejection_reasons(neg[8:11], (1, 0, 0, 0)),
                                                     (1, 0, 0, 0))[1]['Status'], 'not_orphan')
        (work / 'filesdir' / 'n__1@@3702_2refseq').unlink()
        self.assertEqual(orphan_ai.Policy().evaluate(work, parts, reasons, th)[1]['Status'], 'eout_unverified')

    def test_2_default_off_is_byte_identical_and_enabled_writes_audit(self):
        neg_row = '\t'.join(['Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT_neg@@3702', 'asReceptor', 'Bacteria',
                             'NA', 'Viridiplantae', 'NA', B1, 'x', '-3.5(80)', '20(90)', '0.2(70)', '1'] + ['NA'] * 9)
        work = make_run(self.tmp.name, extra_rows=[neg_row])
        out = work / 'HGT_work.info.annotation.txt'
        self.infer['run_add_annotation'](str(work), str(work))
        baseline = out.read_text()
        self.assertNotIn('AT_orphan', baseline)
        self.assertNotIn('AT_neg', baseline)  # finite negative AI stays rejected
        self.assertFalse((work / orphan_ai.AUDIT).exists())
        audit_off = (work / 'HGT_metric_filter.tsv').read_text()
        self.assertNotIn('passed_orphan_ai_pseudocount', audit_off)
        self.assertNotIn(orphan_ai.POLICY, audit_off)

        ns = argparse.Namespace(orphan_ai_pseudocount=True, orphan_ai_max_eout=1e-10,
                                orphan_ai_donor_domains='Bacteria,Archaea,Fungi,Viruses')
        self.infer['run_add_annotation'](str(work), str(work), orphan_policy=orphan_ai.Policy.from_args(ns))
        enabled = out.read_text()
        self.assertIn('AT_orphan', enabled)
        self.assertNotIn('AT_neg', enabled)
        self.assertEqual(orphan_ai.rescued_genes(work), {Q})
        self.assertIn('passed_orphan_ai_pseudocount', (work / 'HGT_metric_filter.tsv').read_text())
        # Disabling again restores the exact default output and removes the stale audit.
        self.infer['run_add_annotation'](str(work), str(work))
        self.assertEqual(out.read_text(), baseline)
        self.assertFalse((work / orphan_ai.AUDIT).exists())

    def test_3_cli_forwarding_policy_signature_and_final_column(self):
        ns = argparse.Namespace(orphan_ai_pseudocount=False)
        self.assertEqual(orphan_ai.forward_args(ns), [])
        self.assertIsNone(orphan_ai.policy_signature(ns))
        ns = argparse.Namespace(orphan_ai_pseudocount=True, orphan_ai_max_eout=1e-30,
                                orphan_ai_donor_domains='Bacteria')
        self.assertEqual(orphan_ai.forward_args(ns), ['--orphan-ai-pseudocount', '--orphan-ai-max-eout', '1e-30',
                                                      '--orphan-ai-donor-domains', 'Bacteria'])
        self.assertEqual(orphan_ai.policy_signature(ns)['max_eout'], 1e-30)
        for bad in ('0', '2', 'nan', '-1'):
            with self.assertRaises(argparse.ArgumentTypeError):
                orphan_ai.max_eout_value(bad)
        final = Path(self.tmp.name) / 'HGT_final_info.txt'
        final.write_text('#GeneName\tShortname\tAI(CHE)\nG1\ta\t45(NA)\nG2\tb\t3(90)\n')
        self.assertEqual(orphan_ai.append_final_column(final, {'G1'}), 1)
        lines = final.read_text().splitlines()
        self.assertEqual(lines[0].split('\t')[-1], 'OrphanAIPseudocount')
        self.assertEqual([l.split('\t')[-1] for l in lines[1:]], ['yes', 'no'])
        self.assertEqual(orphan_ai.append_final_column(final, set()), 0)  # idempotent refresh
        self.assertEqual(len(final.read_text().splitlines()[0].split('\t')), 4)

    def test_4_legacy_manifest_defaults_and_filter_policy_backward_compatible(self):
        from lib import family_flow
        saved = {'mode': 'multiseqs', 'parameters': {'minAI': 0.0}}
        actual = {'mode': 'multiseqs', 'parameters': {
            'minAI': 0.0, 'orphan_ai_pseudocount': False, 'orphan_ai_max_eout': 1e-10,
            'orphan_ai_donor_domains': 'Bacteria,Archaea,Fungi,Viruses', 'au_test': True,
            'au_replicates': 1000, 'au_threads': 8}}
        self.assertEqual(family_flow.normalize_legacy_config(actual, saved), saved)
        actual['parameters']['orphan_ai_pseudocount'] = True
        self.assertNotEqual(family_flow.normalize_legacy_config(actual, saved), saved)
        import caller_steps as cs
        base = argparse.Namespace(minAI=0.0, minHU=0.0, minHBL=0.0, minCH=0.0, flank_n=1, taxonresolution=3,
                                  nofilter=False, donor=None, optional=None, cutoff=0.0, ignore='', ssnode=2,
                                  asnode=2, outgroupsize=3, minimalReceptorNumber=2, minimalDonorNumber=2)
        self.assertNotIn('orphan_ai', cs._step3_filter_policy(base))
        base.orphan_ai_pseudocount = True
        base.orphan_ai_max_eout = 1e-20
        base.orphan_ai_donor_domains = 'Bacteria'
        self.assertEqual(cs._step3_filter_policy(base)['orphan_ai']['max_eout'], 1e-20)


FAKE_IQTREE = r'''#!/usr/bin/env python3
import sys, re
from pathlib import Path
a = sys.argv[1:]
pre = a[a.index('-pre') + 1]
names = [l[1:].strip() for l in Path(a[a.index('-s') + 1]).read_text().splitlines() if l.startswith('>')]
if '-z' in a:
    assert '-au' in a and a[a.index('-zb') + 1] and a[a.index('-n') + 1] == '0'
    Path(pre + '.iqtree').write_text("""USER TREES
----------

Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU
-------------------------------------------------------------------------
  1 -1000.000   0.0000   0.998 +  0.999 +      1 +     0.997 +    0.999 +
  2 -1052.500   52.500   0.002 -  0.001 -  0.001 -   0.00281 -  0.000371 -

deltaL  : logL difference from the maximal logl in the set.
""")
else:
    if '-g' in a:
        assert Path(a[a.index('-g') + 1]).read_text().startswith('((')
    Path(pre + '.treefile').write_text('(' + ','.join(names) + ');\n')
'''


class AuTestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.iqtree = self.base / 'iqtree'
        self.iqtree.write_text(FAKE_IQTREE.replace('#!/usr/bin/env python3', '#!' + sys.executable, 1))
        self.iqtree.chmod(self.iqtree.stat().st_mode | stat.S_IEXEC)

    def tearDown(self):
        self.tmp.cleanup()

    def _work(self):
        work = self.base / 'work'
        (work / 'filesdir').mkdir(parents=True)
        q1 = 'Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT1@@3702'
        q2 = 'Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT2@@3702'
        q3 = 'Viridiplantae--Streptophyta--Arabidopsis_thaliana.AT3@@3702'
        (work / 'Query_sequences_id.txt').write_text(
            'n__1@@3702\t%s\tAT1\tsp.faa\nn__2@@3702\t%s\tAT2\tsp.faa\nn__3@@3702\t%s\tAT3\tsp.faa\n' % (q1, q2, q3))
        (work / 'Database_sequences_id.txt').write_text(
            'n__v1@@4577\tViridiplantae--Streptophyta--Zea_mays.v1@@4577\n'
            'n__b1@@562\tBacteria--Pseudomonadota--Escherichia_coli.b1@@562\n'
            'n__b2@@287\tBacteria--Pseudomonadota--Pseudomonas.b2@@287\n'
            'n__b3@@1423\tBacteria--Bacillota--Bacillus.b3@@1423\n')
        seq = 'MKTAYIAKQRQISFVKSHFSRQ'
        (work / 'filesdir' / 'n__1@@3702.phy.txt').write_text(
            '5 %d\nn__1--3702 %s\nn__v1--4577 %s\nn__b1--562 %s\nn__b2--287 %s\nn__b3--1423 %s\n'
            % (len(seq), seq, seq, seq, seq, seq))
        (work / 'filesdir' / 'n__3@@3702.phy.txt').write_text(
            '4 %d\nn__3--3702 %s\nn__b1--562 %s\nn__b2--287 %s\nn__b3--1423 %s\n' % (len(seq), seq, seq, seq, seq))
        (work / 'HGT_final_info.txt').write_text(
            '#GeneName\tShortname\tRole\tAI(CHE)\n%s\tAT1\tasReceptor\t40(90)\n%s\tAT2\tasReceptor\t30(90)\n'
            '%s\tAT3\tasReceptor\t45(NA)\n' % (q1, q2, q3))
        return work

    def test_1_au_columns_summary_and_skips_never_fail(self):
        work = self._work()
        res = au_test.run_au_tests(work, replicates=1000, threads=2, iqtree=str(self.iqtree))
        q1, q2, q3 = [l.split('\t')[0] for l in (work / 'HGT_final_info.txt').read_text().splitlines()[1:]]
        self.assertEqual(res[q1]['AU_Test_Status'], 'OK')
        self.assertEqual(res[q1]['AU_p_Value'], '0.000371')
        self.assertEqual(res[q1]['AU_Delta_lnL'], '52.5')
        self.assertEqual(res[q1]['AU_Reject_Vertical_H0'], 'yes')
        self.assertEqual(res[q2]['AU_Test_Status'], 'SKIPPED_NO_ALIGNMENT')
        self.assertEqual(res[q3]['AU_Test_Status'], 'SKIPPED_NO_INGROUP_CONSTRAINT')
        lines = (work / 'HGT_final_info.txt').read_text().splitlines()
        self.assertEqual(lines[0].split('\t')[-4:], au_test.FINAL_COLUMNS)
        self.assertEqual(lines[1].split('\t')[-4:], ['OK', '52.5', '0.000371', 'yes'])
        self.assertEqual(lines[2].split('\t')[-4:], ['SKIPPED_NO_ALIGNMENT', 'NA', 'NA', 'NA'])
        with open(work / au_test.SUMMARY) as f:
            summary = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual([r['AU_Test_Status'] for r in summary],
                         ['OK', 'SKIPPED_NO_ALIGNMENT', 'SKIPPED_NO_INGROUP_CONSTRAINT'])
        self.assertEqual(summary[0]['IngroupWithQuery'], '2')
        self.assertEqual(summary[0]['Outgroup'], '3')
        self.assertFalse((work / '.au_test').exists())
        # Re-running refreshes columns in place instead of duplicating them.
        au_test.run_au_tests(work, replicates=1000, threads=1, iqtree=str(self.iqtree))
        self.assertEqual(len((work / 'HGT_final_info.txt').read_text().splitlines()[0].split('\t')), 8)

    def test_2_missing_iqtree_and_failing_iqtree_are_recorded(self):
        work = self._work()
        res = au_test.run_au_tests(work, replicates=10, iqtree=None)
        self.assertIn('SKIPPED_IQTREE_MISSING', {r['AU_Test_Status'] for r in res.values()})
        bad = self.base / 'bad_iqtree'
        bad.write_text('#!/bin/sh\nexit 3\n')
        bad.chmod(0o755)
        res = au_test.run_au_tests(work, replicates=10, iqtree=str(bad))
        self.assertIn('FAILED_IQTREE', {r['AU_Test_Status'] for r in res.values()})

    def test_3_parse_real_iqtree_report_and_cli_defaults(self):
        rep = self.base / 'x.iqtree'
        rep.write_text('junk\nUSER TREES\n----\n\nTree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU\n'
                       '---\n  1 -2300.12   0  0.9 +  0.95 +  1 +  0.9 +  0.97 +\n'
                       '  2 -2350.00  49.88  0.1 -  0.05 -  0.03 -  0.1 -  1.2e-05 -\n\nfoot\n')
        rows = au_test.parse_alignment('>Bacteria--Candidatus Cloacimonadota--X.a1@@1\nMK-A\n'
                                       '>Bacteria--Candidatus Omnitrophota--Y.a2@@2\nMKLA\n')
        self.assertEqual([n for n, _ in rows], ['Bacteria--Candidatus Cloacimonadota--X.a1@@1',
                                                 'Bacteria--Candidatus Omnitrophota--Y.a2@@2'])
        t = au_test.parse_iqtree_user_trees(rep)
        self.assertAlmostEqual(t[2]['p_AU'], 1.2e-05)
        self.assertAlmostEqual(t[2]['deltaL'], 49.88)
        p = argparse.ArgumentParser()
        au_test.add_cli_options(p)
        ns = p.parse_args([])
        self.assertEqual((ns.au_test, ns.au_replicates, ns.au_threads), (False, 10000, None))
        for text in (Path(ROOT / 'lib/au_test.py').read_text(), Path(ROOT / 'lib/orphan_ai.py').read_text(),
                     Path(ROOT / 'blocks/auTest').read_text()):
            self.assertNotIn('shutil.which', text)


if __name__ == '__main__':
    unittest.main()
