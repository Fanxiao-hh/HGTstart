"""Step 3 must retain the species-specific BUSCO controls from Step 0."""
import contextlib
import importlib.machinery
import importlib.util
import io
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
import caller_steps as cs
loader = importlib.machinery.SourceFileLoader('core_preservation_infer', str(ROOT / 'blocks/inferHGT'))
spec = importlib.util.spec_from_loader(loader.name, loader)
infer = importlib.util.module_from_spec(spec)
loader.exec_module(infer)


class CorePreservationTests(unittest.TestCase):
    def filter_fixture(self, work, nofilter):
        (work / 'filesdir').mkdir(exist_ok=True)
        (work / 'Query_sequences_id.txt').write_text(
            'n__0@@100\tHost--p1@@100\tp1\tinput.faa\tNA\tNA\tNA\tNA\n')
        (work / 'HGT_work.info.txt').write_text(
            '#GeneName\tRole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMSMH_OUT\tMSMH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n')
        with mock.patch.object(infer, 'append_direction_columns'), \
                mock.patch.object(infer, 'get_taxonomy_header', return_value=('Host', 'Host', 'Eukaryota')), \
                contextlib.redirect_stdout(io.StringIO()):
            return infer.run_hgt_filter(str(work), str(work), nofilter=nofilter)

    def test_filtered_and_nofilter_keep_busco_bytes(self):
        for nofilter in (False, True):
            with self.subTest(nofilter=nofilter), tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp) / 'work_dir'; work.mkdir()
                (work / '.hgtstart_step0.json').write_text('{}')
                (work / 'COREids.txt').write_text('busco_alpha\nbusco_beta\n')
                before = (work / 'COREids.txt').read_bytes()
                self.filter_fixture(work, nofilter)
                self.assertEqual((work / 'COREids.txt').read_bytes(), before)

    def test_multiple_species_do_not_create_shared_core(self):
        for nofilter in (False, True):
            with self.subTest(nofilter=nofilter), tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp) / 'work_dir'; work.mkdir()
                (work / 'coregene').mkdir()
                self.filter_fixture(work, nofilter)
                self.assertFalse((work / 'COREids.txt').exists())

    def test_distribution_does_not_copy_shared_controls_to_multiple_species(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            for name in ('a', 'b'):
                folder = work / (name + '_dir'); folder.mkdir()
                (folder / 'COREids.txt').write_text(name + '_busco\n')
            (work / 'COREids.txt').write_text('legacy_mixed_controls\n')
            args = SimpleNamespace(workdir=str(work), fls=['a.faa', 'b.faa'],
                                   hid_species={'p1': 'a', 'p2': 'b'}, mode_tag='multiseqs')
            with contextlib.redirect_stdout(io.StringIO()):
                cs.distribute_results(args)
            for name in ('a', 'b'):
                self.assertEqual((work / (name + '_dir') / 'COREids.txt').read_text(), name + '_busco\n')

    def test_single_species_distribution_still_copies_busco(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp); (work / 'COREids.txt').write_text('a_busco\n')
            args = SimpleNamespace(workdir=str(work), fls=['a.faa'], hid_species={'p1': 'a'}, mode_tag='multiseqs')
            with contextlib.redirect_stdout(io.StringIO()):
                cs.distribute_results(args)
            self.assertEqual((work / 'a_dir/COREids.txt').read_text(), 'a_busco\n')


if __name__ == '__main__':
    unittest.main()
