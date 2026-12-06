import unittest
import tempfile
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
import deferred_flanks as df
class IndexTests(unittest.TestCase):
 def test_selection_preserves_legacy_and_prefers_current(self):
  with tempfile.TemporaryDirectory() as t:
   s=Path(t);p=s/'prepared';p.mkdir()
   self.assertIsNone(df.existing_index(s))
   old=p/df.LEGACY_INDEX;old.write_bytes(b'legacy evidence')
   self.assertEqual(df.existing_index(s),old)
   new=p/df.INDEX;new.write_bytes(b'current evidence')
   self.assertEqual(df.existing_index(s),new)
   self.assertEqual(old.read_bytes(),b'legacy evidence')
 def test_family_uses_same_index_resolver(self):
  import family_flow,inspect
  self.assertIn('deferred_flanks.existing_index(state)',inspect.getsource(family_flow.family))
if __name__=='__main__':unittest.main()
