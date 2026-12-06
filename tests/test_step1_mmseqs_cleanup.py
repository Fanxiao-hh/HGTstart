"""-sss 增益计划·第三步: -sst mmseqs 模式的清理覆盖 (storage_cleanup + 收据登记 + EX 收据门禁).

覆盖: .mmtmp / clust_* / mmseqs_map.tsv (引擎无关聚类中间物), subdb/round2 的
mmseqs DB 家族 (仅非活动引擎登记), 收据登记行为, inode 弱化, ex_global_families
引擎门禁放开 diamond/mmseqs。
"""
import json
import os
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0, str(ROOT / 'lib'))
import storage_cleanup as sc
import caller_steps as cs
import ex_global_families as egf


class MmseqsCleanupTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.g = self.work / 'groups' / 'g7'
        (self.g / 'subdb').mkdir(parents=True)
        (self.g / 'subdb' / 'subdb_list.txt').write_text('sub_A.faa\n')
        (self.g / 'subdb' / 'sub_A.faa').write_text('>a\nMAAA\n')
        (self.g / 'subdb' / 'sub_A.faa.dmnd').write_text('dmnd\n')
        (self.g / 'subdb' / 'sub_A.faa.mmseqs.dbtype').write_text('dbtype\n')
        (self.g / 'subdb' / 'sub_A.faa.mmseqs.index').write_text('index\n')
        (self.g / 'search_db.faa').write_text('>a\nMAAA\n')
        (self.g / 'search_db.faa.dmnd').write_text('dmnd\n')
        (self.g / 'search_db.faa.mmseqs.dbtype').write_text('dbtype\n')
        (self.g / 'search_db.faa.phr').write_text('phr\n')
        (self.g / 'groups.tsv').write_text('0\ta\ta\n')
        (self.g / '.mmtmp').mkdir()
        (self.g / '.mmtmp' / 'clu_rep_h.dbtype').write_text('x\n')
        (self.g / 'clust_all_seqs.fasta').write_text('>a\nMAAA\n')
        (self.g / 'clust_cluster.tsv').write_text('a\ta\n')
        (self.g / 'clust_rep_seq.fasta').write_text('>a\nMAAA\n')
        (self.g / 'mmseqs_map.tsv').write_text('a\ta\n')
        (self.g / 'round2').mkdir()
        (self.g / 'round2' / 'round2.faa').write_text('>a\nMAAA\n')
        (self.g / 'round2' / 'round2.faa.mmseqs.dbtype').write_text('dbtype\n')
        (self.g / 'round2' / 'round2.faa.mmseqs.index').write_text('index\n')
        (self.g / 'round2' / 'round2.faa.dmnd').write_text('dmnd\n')
        (self.g / 'Database_sequences_id.txt').write_text('n__1\tn__1\n')
        (self.work / 'Database_sequences_id.txt').write_text('a\tb\n')
        self.proof = sc.proof(self.work, str(self.g / 'groups.tsv'))

    def receipt(self, step, tag, entries):
        sc.record(self.work, step, tag, entries)

    def status(self, tag):
        def _s(t):
            return 'DONE' if t == tag else 'MISSING'
        return _s

    def test_step1_deletes_mmtmp_clust_and_inactive_family(self):
        entries = [
            sc.target(self.work, str(self.g / '.mmtmp'), [self.proof]),
            sc.target(self.work, str(self.g / 'clust_all_seqs.fasta'), [self.proof]),
            sc.target(self.work, str(self.g / 'clust_cluster.tsv'), [self.proof]),
            sc.target(self.work, str(self.g / 'clust_rep_seq.fasta'), [self.proof]),
            sc.target(self.work, str(self.g / 'mmseqs_map.tsv'), [self.proof]),
            sc.target(self.work, str(self.g / 'subdb' / 'sub_A.faa.mmseqs.dbtype'), [self.proof]),
            sc.target(self.work, str(self.g / 'subdb' / 'sub_A.faa.mmseqs.index'), [self.proof]),
        ]
        self.receipt(1, 'case1', entries)
        removed = sc.cleanup_step(self.work, 1, self.status('case1'))
        self.assertEqual(removed, 7)
        self.assertFalse((self.g / '.mmtmp').exists())
        self.assertFalse((self.g / 'clust_all_seqs.fasta').exists())
        self.assertFalse((self.g / 'clust_cluster.tsv').exists())
        self.assertFalse((self.g / 'clust_rep_seq.fasta').exists())
        self.assertFalse((self.g / 'mmseqs_map.tsv').exists())
        self.assertFalse((self.g / 'subdb' / 'sub_A.faa.mmseqs.dbtype').exists())
        self.assertFalse((self.g / 'subdb' / 'sub_A.faa.mmseqs.index').exists())
        # retained: durable outputs + active-engine family + map skeleton
        for rel in ('groups.tsv', 'search_db.faa', 'subdb/subdb_list.txt',
                    'subdb/sub_A.faa.dmnd', 'round2/round2.faa.dmnd',
                    'round2/round2.faa.mmseqs.dbtype', 'Database_sequences_id.txt'):
            self.assertTrue((self.g / rel).exists(), rel)

    def test_unregistered_mmseqs_artifacts_untouched(self):
        sc.record(self.work, 1, 'case1', [])  # empty receipt
        removed = sc.cleanup_step(self.work, 1, self.status('case1'))
        self.assertEqual(removed, 0)
        self.assertTrue((self.g / '.mmtmp').is_dir())
        self.assertTrue((self.g / 'clust_cluster.tsv').is_file())
        self.assertTrue((self.g / 'subdb' / 'sub_A.faa.mmseqs.dbtype').is_file())

    def test_status_gate_keeps_artifacts_when_case_not_done(self):
        entries = [sc.target(self.work, str(self.g / '.mmtmp'), [self.proof])]
        self.receipt(1, 'case1', entries)
        removed = sc.cleanup_step(self.work, 1, lambda t: 'RUNNING')
        self.assertEqual(removed, 0)
        self.assertTrue((self.g / '.mmtmp').is_dir())

    def test_inode_mismatch_still_deletes_on_outputs_proof(self):
        entry = sc.target(self.work, str(self.g / 'clust_cluster.tsv'), [self.proof])
        entry['inode'] = 424242  # th4->th8 重生成换 inode (修改 35)
        entry['device'] = 999
        self.receipt(1, 'case1', [entry])
        removed = sc.cleanup_step(self.work, 1, self.status('case1'))
        self.assertEqual(removed, 1)
        self.assertFalse((self.g / 'clust_cluster.tsv').exists())

    def test_step2_round2_mmseqs_family_pattern_gate(self):
        entry = sc.target(self.work, str(self.g / 'round2' / 'round2.faa.mmseqs.dbtype'),
                          [self.proof])
        self.receipt(2, 'case1', [entry])
        removed = sc.cleanup_step(self.work, 2, self.status('case1'))
        self.assertEqual(removed, 1)
        self.assertFalse((self.g / 'round2' / 'round2.faa.mmseqs.dbtype').exists())
        self.assertTrue((self.g / 'round2' / 'round2.faa.dmnd').exists())
        self.assertTrue((self.g / 'round2' / 'round2.faa.mmseqs.index').exists())

    def test_step1_searchdb_index_family_deleted_faa_kept(self):
        entries = [
            sc.target(self.work, str(self.g / 'search_db.faa.dmnd'), [self.proof]),
            sc.target(self.work, str(self.g / 'search_db.faa.mmseqs.dbtype'), [self.proof]),
            sc.target(self.work, str(self.g / 'search_db.faa.phr'), [self.proof]),
        ]
        self.receipt(1, 'case1', entries)
        removed = sc.cleanup_step(self.work, 1, self.status('case1'))
        self.assertEqual(removed, 3)
        self.assertFalse((self.g / 'search_db.faa.dmnd').exists())
        self.assertFalse((self.g / 'search_db.faa.mmseqs.dbtype').exists())
        self.assertFalse((self.g / 'search_db.faa.phr').exists())
        self.assertTrue((self.g / 'search_db.faa').is_file())  # 本体保留


class Step1RegistrationTests(unittest.TestCase):
    """_record_step1_cleanup 把 mmseqs 产物登记进收据 (engine 语义)。"""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.g = self.work / 'groups' / 'g3'
        (self.g / 'subdb').mkdir(parents=True)
        (self.g / 'subdb' / 'subdb_list.txt').write_text('sub_A.faa\n')
        (self.g / 'subdb' / 'sub_A.faa.mmseqs.dbtype').write_text('dbtype\n')
        (self.g / 'subdb' / 'sub_A.faa.mmseqs.index').write_text('index\n')
        (self.g / 'search_db.faa').write_text('>a\nMAAA\n')
        (self.g / 'search_db.faa.dmnd').write_text('dmnd\n')
        (self.g / 'search_db.faa.mmseqs.dbtype').write_text('dbtype\n')
        (self.g / 'groups.tsv').write_text('0\ta\ta\n')
        (self.g / '.mmtmp').mkdir()
        (self.g / 'clust_cluster.tsv').write_text('a\ta\n')
        (self.g / 'clust_rep_seq.fasta').write_text('>a\nMAAA\n')
        (self.g / 'mmseqs_map.tsv').write_text('a\ta\n')

    def args(self, sst='diamond', sss=True):
        return SimpleNamespace(workdir=str(self.work), db=str(self.work / 'db'),
                               savestoragespace=sss, sst=sst)

    def entries(self, sst):
        cs._record_step1_cleanup(self.args(sst), str(self.g / 'nope.tblout'),
                                 str(self.g / 'nope.faa'), 1, [3])
        receipt = json.loads(Path(sc.receipt_path(self.work, 1, 'case1')).read_text())
        return [e['path'] for e in receipt['entries']]

    def test_diamond_run_registers_clust_and_inactive_mmseqs_family(self):
        paths = self.entries('diamond')
        self.assertIn('groups/g3/.mmtmp', paths)
        self.assertIn('groups/g3/clust_cluster.tsv', paths)
        self.assertIn('groups/g3/clust_rep_seq.fasta', paths)
        self.assertIn('groups/g3/mmseqs_map.tsv', paths)
        self.assertIn('groups/g3/subdb/sub_A.faa.mmseqs.dbtype', paths)
        self.assertIn('groups/g3/subdb/sub_A.faa.mmseqs.index', paths)
        self.assertNotIn('groups/g3/subdb/subdb_list.txt', paths)
        self.assertNotIn('groups/g3/groups.tsv', paths)
        # 5b: search_db 索引族登记、本体不登记
        self.assertIn('groups/g3/search_db.faa.dmnd', paths)
        self.assertIn('groups/g3/search_db.faa.mmseqs.dbtype', paths)
        self.assertNotIn('groups/g3/search_db.faa', paths)

    def test_mmseqs_run_keeps_active_family(self):
        paths = self.entries('mmseqs')
        self.assertIn('groups/g3/.mmtmp', paths)          # 聚类 scratch 引擎无关
        self.assertNotIn('groups/g3/subdb/sub_A.faa.mmseqs.dbtype', paths)  # 活动家族保留
        self.assertNotIn('groups/g3/subdb/sub_A.faa.mmseqs.index', paths)

    def test_auto_run_registers_clust_only(self):
        paths = self.entries('auto')
        self.assertIn('groups/g3/.mmtmp', paths)
        self.assertNotIn('groups/g3/subdb/sub_A.faa.mmseqs.dbtype', paths)

    def test_receipt_recorded_regardless_of_sss_flag(self):
        # 收据先行: 记录只授权后续清理, 删除动作由 -sss 触发的
        # cleanup_completed_steps/case_tracked 统一门禁, 故无 -sss 也照常记录。
        cs._record_step1_cleanup(self.args('diamond', sss=False),
                                 str(self.g / 'nope.tblout'),
                                 str(self.g / 'nope.faa'), 1, [3])
        self.assertTrue(Path(sc.receipt_path(self.work, 1, 'case1')).exists())


class ExEngineGateTests(unittest.TestCase):
    def test_diamond_and_mmseqs_accepted(self):
        egf.validate_ex_db({'engine': 'diamond', 'scheduling_version': 2})
        egf.validate_ex_db({'engine': 'mmseqs', 'scheduling_version': 2})

    def test_blastp_and_wrong_version_rejected(self):
        with self.assertRaises(ValueError):
            egf.validate_ex_db({'engine': 'blastp', 'scheduling_version': 2})
        with self.assertRaises(ValueError):
            egf.validate_ex_db({'engine': 'diamond', 'scheduling_version': 1})
        with self.assertRaises(ValueError):
            egf.validate_ex_db({'engine': 'diamond'})


if __name__ == '__main__':
    unittest.main(verbosity=2)
