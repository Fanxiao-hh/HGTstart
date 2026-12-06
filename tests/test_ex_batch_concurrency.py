"""Concurrent publishers, interrupted writers, and strict cache consumption."""
import json
import multiprocessing
import os
from pathlib import Path
import runpy
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import ex_batch


def worker(root, barrier=None, crash=False, locks=True, ready=None, script=None):
    bt = runpy.run_path(str(script or ROOT / 'blocks/buildtree'))
    fn = bt['search_multi_subdb_batch']
    g = fn.__globals__
    if not locks:
        # Deliberately model ineffective cross-node advisory locks. Integrity
        # must still hold. Both old flock and new lockf are disabled.
        g['fcntl'].flock = lambda *a: None
        g['fcntl'].lockf = lambda *a: None
    root = Path(root)

    def search(q, d, out, threads, cap, ev):
        fd = os.open(root/'search_calls', os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o600)
        try:
            os.write(fd, ('%d\n' % os.getpid()).encode())
        finally:
            os.close(fd)
        tokens = [s[1:] for s in Path(q).read_text().splitlines() if s.startswith('>')]
        with open(out, 'w') as stream:
            for token in tokens:
                stream.write('%s\t4\tn_%d@@2\t4\t100\t4\t1e-8\t80\n' % (token, os.getpid()))
        if crash:
            if ready:
                Path(ready).touch()
            os._exit(9)
        if barrier:
            barrier.wait(timeout=20)
        time.sleep(0.03)
    g['run_diamond'] = search
    fn(str(root/'queries.faa'), str(root/'db'), str(root/'cache'),
       'diamond', 1, 1e-5, shared=True)


class BatchConcurrencyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        (self.root/'db').mkdir()
        (self.root/'db/subdb_list.txt').write_text('Bacteria--Test\t3\n')
        (self.root/'db/sub_Bacteria--Test.faa').write_text('>n_1@@2\nMALW\n')
        (self.root/'db/sub_Bacteria--Test.faa.dmnd').touch()
        (self.root/'queries.faa').write_text('>Q0\nMALW\n>Q1\nMALF\n')
        self.bt = runpy.run_path(str(ROOT/'blocks/buildtree'))
        self.fn = self.bt['search_multi_subdb_batch']
        self.ctx = multiprocessing.get_context('spawn')

    def start(self, **kw):
        p = self.ctx.Process(target=worker, args=(str(self.root),), kwargs=kw)
        p.start()
        self.addCleanup(lambda: (p.terminate(), p.join(5)) if p.is_alive() else None)
        return p

    def join(self, processes, expected=0):
        for p in processes:
            p.join(30)
            self.assertEqual(p.exitcode, expected)

    def test_competing_publishers_safe_even_without_advisory_locks(self):
        n = 8
        barrier = self.ctx.Barrier(n)
        ps = [self.start(barrier=barrier, locks=False) for _ in range(n)]
        self.join(ps)
        self.assertTrue(ex_batch.complete(self.root/'cache', 'Bacteria--Test', ['Q0','Q1']))
        rows = [ex_batch.query_path(self.root/'cache','Bacteria--Test',q).read_text().split('\t')
                for q in ['Q0','Q1']]
        self.assertEqual(rows[0][2], rows[1][2])  # one whole winner, never mixed attempts
        self.assertEqual({p.name for p in (self.root/'cache'/ex_batch.RESULTS).iterdir()}, {'Bacteria--Test'})

    def test_record_lock_prevents_duplicate_search(self):
        self.join([self.start() for _ in range(6)])
        self.assertEqual(len((self.root/'search_calls').read_text().splitlines()), 1)
        self.assertTrue(ex_batch.complete(self.root/'cache','Bacteria--Test',['Q0','Q1']))

    def test_killed_writer_is_unpublished_and_next_worker_recovers(self):
        p = self.start(crash=True)
        self.join([p], expected=9)
        self.assertFalse(ex_batch.complete(self.root/'cache','Bacteria--Test'))
        self.join([self.start()])
        self.assertTrue(ex_batch.complete(self.root/'cache','Bacteria--Test',['Q0','Q1']))

    def invoke(self, search):
        with patch.dict(self.fn.__globals__, run_diamond=search):
            self.fn(str(self.root/'queries.faa'),str(self.root/'db'),
                    str(self.root/'cache'),'diamond',1,1e-5,shared=True)

    def test_no_hit_is_committed_as_explicit_empty_files(self):
        self.invoke(lambda q,d,o,*a: Path(o).write_text(''))
        for q in ['Q0','Q1']:
            self.assertTrue(ex_batch.complete(self.root/'cache','Bacteria--Test',query_token=q))
            self.assertEqual(ex_batch.query_path(self.root/'cache','Bacteria--Test',q).stat().st_size,0)

    def test_missing_output_is_failure_not_no_hit(self):
        with self.assertRaisesRegex(FileNotFoundError,'without its tabular output'):
            self.invoke(lambda *a: None)
        self.assertFalse(ex_batch.complete(self.root/'cache','Bacteria--Test'))

    def test_failed_search_never_publishes(self):
        def search(q,d,o,*a):
            Path(o).write_text('partial')
            raise RuntimeError('search failed')
        with self.assertRaisesRegex(RuntimeError,'search failed'):
            self.invoke(search)
        self.assertFalse(ex_batch.complete(self.root/'cache','Bacteria--Test'))

    def test_unknown_query_blocks_commit(self):
        with self.assertRaisesRegex(ValueError,'Unexpected query token'):
            self.invoke(lambda q,d,o,*a: Path(o).write_text('WRONG\t4\tn_1@@2\t4\t100\t4\t0\t80\n'))
        self.assertFalse(ex_batch.complete(self.root/'cache','Bacteria--Test'))

    def test_corruption_rejected_before_tree_consumption(self):
        self.join([self.start()])
        p = ex_batch.query_path(self.root/'cache','Bacteria--Test','Q0')
        old = p.read_bytes();p.write_bytes(old.replace(b'100',b'099'))  # same length
        self.assertFalse(ex_batch.complete(self.root/'cache','Bacteria--Test',query_token='Q0'))
        with self.assertRaisesRegex(RuntimeError,'incomplete results'):
            self.bt['load_multi_subdb_batch'](str(self.root/'cache'),'Q0',str(self.root/'db'),
                                             str(self.root/'tree'),'diamond',str(self.root/'text'),True)

    def test_committed_bucket_is_reused_without_search(self):
        self.join([self.start()])
        def unexpected(*a):
            raise AssertionError('completed bucket was searched again')
        self.invoke(unexpected)

    def test_missing_committed_query_fails_without_overwriting_siblings(self):
        self.join([self.start()])
        q1 = ex_batch.query_path(self.root/'cache','Bacteria--Test','Q1')
        old = q1.read_bytes()
        ex_batch.query_path(self.root/'cache','Bacteria--Test','Q0').unlink()
        with self.assertRaisesRegex(RuntimeError,'Damaged committed'):
            self.invoke(lambda *a: self.fail('must not overwrite damaged committed results'))
        self.assertEqual(q1.read_bytes(),old)


if __name__ == '__main__':
    unittest.main()
