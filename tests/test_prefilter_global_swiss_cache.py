"""Global SHA-keyed Swiss-Prot cache regression (user design 2026-11-25).

The per-assembly prefilter used to keep its own per-part evidence.sqlite3,
so an identical flank sequence was searched against Swiss-Prot once per
assembly. The global cache keys hits by sequence SHA256 and recomputes the
host-relative vote per assembly from cached raw hits.
"""
import hashlib
import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
sys.path.insert(0, str(ROOT))

from flank_votes import POLICY, vote as sprot_vote  # noqa: E402
import prefilter_flanks as pf  # noqa: E402

SEQ = 'MREIVHIQAGQCGNQIGAKFWEVISDEHGIDPTGSYHGDSDLQLERINVY'
SHA = hashlib.sha256(SEQ.encode()).hexdigest()
# hosts are excluded from their own votes (tid == host), so hits come from
# other species: Eukaryota subjects vote 'same' for host 9606, 'other' for a
# bacterial host such as 511145.
HITS = [('sp|O18835|TBA1B_CANLF', '9615', 800.0),
        ('sp|P81948|TBA4A_BOVIN', '9913', 790.0),
        ('sp|Q2HJ86|TBA1A_BOVIN', '9913', 780.0),
        ('sp|A0A2I3RRP2|TBB5_PANTR', '9598', 770.0),
        ('sp|P81947|TBB4A_PIG', '9823', 760.0)]
RANK = lambda t: {'1': 'Bacteria', '9606': 'Eukaryota', '9615': 'Eukaryota',
                  '9913': 'Eukaryota', '9598': 'Eukaryota', '9823': 'Eukaryota',
                  '511145': 'Bacteria'}.get(str(t))
DB_STAMP = '{"fake": true}'


class GlobalCacheTests(unittest.TestCase):
    def test_cache_path_defaults_to_parent(self):
        args = SimpleNamespace(shared_cache_dir=None)
        p = pf.global_cache_path(args, Path('/x/proj/gate/F001/part0001'))
        self.assertEqual(str(p), '/x/proj/gate/swissprot_evidence.sqlite3')
        args.shared_cache_dir = '/x/cache'
        self.assertEqual(str(pf.global_cache_path(args, Path('/x/proj/gate/F001'))),
                         '/x/cache/swissprot_evidence.sqlite3')

    def test_roundtrip_same_host_and_policy_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            conn = pf.open_global_cache(root / 'swissprot_evidence.sqlite3')
            rec = sprot_vote(HITS, '9606', RANK, None)
            rec.update(raw_hits=HITS, host='9606', truncated_at=None)
            with conn:
                conn.execute('insert or replace into hits values(?,?,?,?,?,?,?)',
                             ('swiss', SHA, 'protA', json.dumps(rec, sort_keys=True),
                              POLICY, DB_STAMP, '9606'))
                conn.execute('insert or replace into hit_engine values(?,?,?)',
                             ('swiss', SHA, 'mmseqs'))
                conn.commit()
            found = pf.load_global_swiss(conn, POLICY, DB_STAMP)
            self.assertIn(SHA, found)
            # wrong policy / db stamp entries are ignored, never reused
            self.assertNotIn(SHA, pf.load_global_swiss(conn, 'other-policy', DB_STAMP))
            self.assertNotIn(SHA, pf.load_global_swiss(conn, POLICY, 'other-db'))
            # same host materializes the stored record verbatim
            out = pf.materialize_swiss(['protA'], {'protA': SEQ}, {'protA': SHA},
                                       found, '9606', RANK)
            self.assertEqual(out['protA']['reason'], 'same')
            self.assertEqual(out['protA']['same_votes'], 5)
            conn.close()

    def test_other_host_recomputes_vote_from_raw_hits(self):
        with tempfile.TemporaryDirectory() as tmp:
            conn = pf.open_global_cache(Path(tmp) / 'swissprot_evidence.sqlite3')
            rec = sprot_vote(HITS, '9606', RANK, None)
            rec.update(raw_hits=HITS, host='9606', truncated_at=None)
            with conn:
                conn.execute('insert or replace into hits values(?,?,?,?,?,?,?)',
                             ('swiss', SHA, 'protA', json.dumps(rec, sort_keys=True),
                              POLICY, DB_STAMP, '9606'))
                conn.commit()
            found = pf.load_global_swiss(conn, POLICY, DB_STAMP)
            # same sequence, different host assembly (511145, Bacteria): the
            # five Eukaryota hits now vote against the host; no re-search needed
            out = pf.materialize_swiss(['protA'], {'protA': SEQ}, {'protA': SHA},
                                       found, '511145', RANK)
            self.assertEqual(out['protA']['same_votes'], 0)
            self.assertEqual(out['protA']['other_votes'], 5)
            self.assertIn(out['protA']['reason'], ('needs_thin', 'truncated_tie'))
            # a record without raw hits must not be reused for another host
            rec2 = sprot_vote(HITS, '9606', RANK, None)
            rec2.update(host='9606')
            with conn:
                conn.execute('insert or replace into hits values(?,?,?,?,?,?,?)',
                             ('swiss', SHA, 'protA', json.dumps(rec2, sort_keys=True),
                              POLICY, DB_STAMP, '9606'))
                conn.commit()
            found2 = pf.load_global_swiss(conn, POLICY, DB_STAMP)
            out2 = pf.materialize_swiss(['protA'], {'protA': SEQ}, {'protA': SHA},
                                        found2, '511145', RANK)
            self.assertEqual(out2, {})
            conn.close()


if __name__ == '__main__':
    unittest.main()
