import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import build_ex_profiles as build


class ProfileTests(unittest.TestCase):
    def test_profile_type_distinguishes_sequences(self):
        with tempfile.TemporaryDirectory() as temp:
            prefix=Path(temp)/'db'
            Path(str(prefix)+'.dbtype').write_bytes(struct.pack('<I',1))
            self.assertEqual(build.dbtype(prefix),1)
            Path(str(prefix)+'.dbtype').write_bytes(struct.pack('<I',2))
            self.assertEqual(build.dbtype(prefix),2)

    def test_msa_preserves_all_original_member_ids(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);prefix=root/'msa'
            data=b''.join(('>n_%d@@2\nMALW\n'%i).encode() for i in range(5))+b'\0'
            prefix.write_bytes(data);Path(str(prefix)+'.index').write_text('17\t0\t%d\n'%len(data))
            report=build.normalize_msa(prefix,{'17':{'family':123,'original_genes':5}},root/'out.sto')
            self.assertEqual(report['models'],1);self.assertEqual(report['original_genes'],5)
            self.assertIn('#=GF ID EXF000000123',(root/'out.sto').read_text())
            for i in range(5):self.assertIn('n_%d@@2 MALW'%i,(root/'out.sto').read_text())
            with self.assertRaisesRegex(ValueError,'member count'):
                build.normalize_msa(prefix,{'17':{'family':123,'original_genes':6}},root/'bad.sto')

    def test_msa_rejects_duplicate_original_ids(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);prefix=root/'msa';data=b'>same\nMALW\n>same\nMALW\n\0'
            prefix.write_bytes(data);Path(str(prefix)+'.index').write_text('17\t0\t%d\n'%len(data))
            with self.assertRaisesRegex(ValueError,'uniqueness'):
                build.normalize_msa(prefix,{'17':{'family':123,'original_genes':2}},root/'bad.sto')

    def test_dummy_msa_is_repaired_with_original_member_ids(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);prefix=root/'msa';data=b'>DUMMY\nMALW\n>DUMMY\nMALW\n\0'
            prefix.write_bytes(data);Path(str(prefix)+'.index').write_text('17\t0\t%d\n'%len(data))
            calls=[]
            def repair(key,meta):
                calls.append((key,meta['family']))
                return [(b'n_1@@2',b'MALW'),(b'n_2@@2',b'MAIW')]
            report=build.normalize_msa(prefix,{'17':{'family':123,'original_genes':2}},root/'out.sto',repair)
            self.assertEqual(calls,[(17,123)])
            self.assertEqual(report['mafft_repaired_families'],[123])
            self.assertIn('n_2@@2 MAIW',(root/'out.sto').read_text())

    def test_repaired_msa_still_requires_all_original_members(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);prefix=root/'msa';data=b'>DUMMY\nMALW\n\0'
            prefix.write_bytes(data);Path(str(prefix)+'.index').write_text('17\t0\t%d\n'%len(data))
            with self.assertRaisesRegex(ValueError,'member count'):
                build.normalize_msa(prefix,{'17':{'family':123,'original_genes':2}},root/'bad.sto',
                                    lambda key,meta:[(b'one',b'MALW')])

    def test_profile_merge_keeps_record_bytes_and_rekeys_both_indices(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);parts=[]
            for i in range(2):
                part=root/str(i);part.mkdir();parts.append(part);p=part/'profiles'
                raw=bytes([i+1,3,4,0]);p.write_bytes(raw)
                Path(str(p)+'.index').write_text('17\t0\t4\n');Path(str(p)+'.dbtype').write_bytes(struct.pack('<I',2))
                header=('EXF%09d\n'%(i+1)).encode()+b'\0'
                Path(str(p)+'_h').write_bytes(header);Path(str(p)+'_h.index').write_text('17\t0\t%d\n'%len(header))
                Path(str(p)+'_h.dbtype').write_bytes(struct.pack('<I',12))
            self.assertEqual(build.merge_profiles(parts,root/'merged'),2)
            self.assertEqual((root/'merged').read_bytes(),b'\x01\x03\x04\0\x02\x03\x04\0')
            self.assertEqual(build.profile_names(root/'merged'),['EXF000000001','EXF000000002'])
            self.assertEqual((root/'merged.index').read_text(),'0\t0\t4\n1\t4\t4\n')


if __name__=='__main__':unittest.main()
