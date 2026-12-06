import array
from collections import Counter
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import build_ex_variant as variant

class VariantTests(unittest.TestCase):
    def test_family_reassignment_preserves_every_original_identity_field(self):
        con=sqlite3.connect(':memory:')
        con.execute('CREATE TABLE records(nid TEXT PRIMARY KEY,family INTEGER,taxid TEXT,source_key INTEGER UNIQUE,original_header TEXT,sha256 TEXT,offset INTEGER,length INTEGER)')
        rows=[('n%d'%i,20,str(i%2),i,'same_name','sha%d'%i,i*20,20) for i in range(5)]
        con.executemany('INSERT INTO records VALUES(?,?,?,?,?,?,?,?)',rows);con.commit()
        variant.update_families(con,array.array('I',[3,0,3,4,0]))
        actual=list(con.execute('SELECT * FROM records ORDER BY source_key'))
        self.assertEqual([r[1] for r in actual],[3,0,3,4,0])
        self.assertEqual([r[:1]+r[2:] for r in actual],[r[:1]+r[2:] for r in rows]);con.close()

    def test_partition_keeps_redundant_original_genes_and_taxonomy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.faa'
            source.write_text(''.join('>n_123002%012d@@%d\nMALW\n'%(i,t) for i,t in enumerate([2,2,3,3,4])))
            alltax,rec,res=variant.partition_fasta(source,root/'recovered.faa',root/'residual.faa',array.array('I',[1,1,0,0,1]),'123',2)
            self.assertEqual(alltax,Counter({'2':2,'3':2,'4':1}));self.assertEqual(rec+res,alltax)
            self.assertEqual((root/'recovered.faa').read_text().count('>'),3)
            self.assertEqual((root/'residual.faa').read_text().count('>'),2)

    def test_partition_rejects_cross_bucket_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.faa';source.write_text('>n_123001000000000000@@2\nMALW\n')
            with self.assertRaisesRegex(ValueError,'NID order'):
                variant.partition_fasta(source,root/'r',root/'e',array.array('I',[1]),'123',2)

    def test_missing_raw_member_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source.faa';source.write_text('>n_123002000000000000@@2\nMALW\n')
            with self.assertRaisesRegex(ValueError,'lost'):
                variant.partition_fasta(source,root/'r',root/'e',array.array('I',[1,0]),'123',2)

if __name__=='__main__':unittest.main()
