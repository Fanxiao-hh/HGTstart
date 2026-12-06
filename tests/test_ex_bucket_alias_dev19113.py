import gzip
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'lib'))

import ex_reference_protein
import functional_metadata


class ExBucketAliasDev19113Tests(unittest.TestCase):
    def test_ex_reference_protein_resolves_na_parabasalia_viral_archaeal_and_nid2bucket(self):
        with tempfile.TemporaryDirectory() as td:
            db = Path(td)
            ex_sub = db / 'exclude' / 'subdb'
            ex_sub.mkdir(parents=True)

            # 1) NA--Parabasalia bucket (the exact A053 failure case!)
            seq_para = 'MKTLLLTLVVVTIVCLDLGYT'
            faa_para = f'>n_20261031087000005788@@1144522\n{seq_para}\n'.encode()
            (ex_sub / 'sub_NA--Parabasalia.faa').write_bytes(faa_para)

            # 2) Bamfordvirae--Nucleocytoviricota bucket queried as Viruses--Nucleocytoviricota
            seq_vir = 'MGDVEKGKKIFIMKCSQCHTVEK'
            faa_vir = f'>n_990001@@10239\n{seq_vir}\n'.encode()
            (ex_sub / 'sub_Bamfordvirae--Nucleocytoviricota.faa').write_bytes(faa_vir)

            # 3) NA--NA bucket resolved via nid2bucket.tsv.gz fallback
            seq_na = 'ACDEFGHIKLMNPQRSTVWY'
            faa_na = f'>n_880002@@2762\n{seq_na}\n'.encode()
            (ex_sub / 'sub_Archaeplastida--Glaucophyta.faa').write_bytes(faa_na)
            with gzip.open(ex_sub / 'nid2bucket.tsv.gz', 'wt') as gz:
                gz.write('n_880002@@2762\tArchaeplastida--Glaucophyta\n')

            manifest = {
                'status': 'complete',
                'buckets': [
                    {
                        'bucket': 'NA--Parabasalia',
                        'files': {
                            'representatives.faa': {
                                'bytes': len(faa_para),
                                'sha256': hashlib.sha256(faa_para).hexdigest(),
                            }
                        },
                    },
                    {
                        'bucket': 'Bamfordvirae--Nucleocytoviricota',
                        'files': {
                            'representatives.faa': {
                                'bytes': len(faa_vir),
                                'sha256': hashlib.sha256(faa_vir).hexdigest(),
                            }
                        },
                    },
                    {
                        'bucket': 'Archaeplastida--Glaucophyta',
                        'files': {
                            'representatives.faa': {
                                'bytes': len(faa_na),
                                'sha256': hashlib.sha256(faa_na).hexdigest(),
                            }
                        },
                    },
                ],
            }
            (db / 'ex_dataset_manifest.json').write_text(json.dumps(manifest))

            q1 = 'Eukaryota--Parabasalia--Tritrichomonas_foetus.n_20261031087000005788@@1144522'
            q2 = 'Excavata--Parabasalia--Tritrichomonas_foetus.n_20261031087000005788@@1144522'
            q3 = 'Viruses--Nucleocytoviricota--Mimivirus.n_990001@@10239'
            q4 = 'Eukaryota--NA--Cyanophora_paradoxa.n_880002@@2762'

            found = ex_reference_protein.lookup(db, [q1, q2, q3, q4])
            self.assertEqual(found[q1]['protein'], seq_para)
            self.assertEqual(found[q2]['protein'], seq_para)
            self.assertEqual(found[q3]['protein'], seq_vir)
            self.assertEqual(found[q4]['protein'], seq_na)

    def test_functional_metadata_matches_glaucophyta_in_archaeplastida_glaucophyta_bucket(self):
        with tempfile.TemporaryDirectory() as td:
            db = Path(td)
            hog_dir = db / 'subdb' / 'Archaeplastida--Glaucophyta' / 'hog'
            hog_dir.mkdir(parents=True)
            seq = 'MKTLLLTLVVVTIVCLDLGYT'
            (hog_dir / 'HOG:0001.fasta').write_text(f'>p1\n{seq}\n')
            (hog_dir / 'HOG:0001.annot').write_text(
                'p1\tArchaeplastida--Glaucophyta--Cyanophora_paradoxa.g10486.t1@@2762\tPhotosystem II subunit\tK02703\n'
            )
            row = {
                '#GeneName': 'Glaucophyta--Glaucophyta--Cyanophora_paradoxa.A001_g10486.t1@@2762',
                'Shortname': 'A001_g10486.t1',
                'OGFamily': 'HOG:0001',
            }
            buckets = list((db / 'subdb').iterdir())
            res = functional_metadata.main_description(db, row, seq, buckets, stem_prefix='A001_')
            self.assertIsNotNone(res)
            self.assertEqual(res['Description'], 'Photosystem II subunit')


if __name__ == '__main__':
    unittest.main()
