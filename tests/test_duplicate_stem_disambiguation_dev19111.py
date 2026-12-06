import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'lib'))

import caller_steps as cs
import case_commands
import family_flow as flow


class DuplicateStemDisambiguationTests(unittest.TestCase):
    def test_unique_stems_remain_verbatim(self):
        fls = [
            '/data/plant/A001_Viridiplantae--Chlorophyta--Chlamre.faa',
            '/data/plant/A044_Viridiplantae--Tracheophyta--Arabith.faa',
            '/data/plant/A124_Rhodophyta--Florideophyceae--Chondcr.faa',
        ]
        self.assertEqual(
            cs.resolve_fl_stems(fls),
            [
                'A001_Viridiplantae--Chlorophyta--Chlamre',
                'A044_Viridiplantae--Tracheophyta--Arabith',
                'A124_Rhodophyta--Florideophyceae--Chondcr',
            ],
        )

    def test_ncbi_duplicate_proteins_faa_disambiguates_by_parent_dir(self):
        fls = [
            '/data/assemblies/GCF_000500325.1/proteins.faa',
            '/data/assemblies/GCF_000149365.1/proteins.faa',
            '/data/assemblies/GCA_001234565.1/proteins.faa',
            '/data/assemblies/GCA_009876545.1/proteins.faa',
        ]
        stems = cs.resolve_fl_stems(fls)
        self.assertEqual(
            stems,
            ['GCF_000500325.1', 'GCF_000149365.1', 'GCA_001234565.1', 'GCA_009876545.1'],
        )
        pmap = cs.fl_path_to_stem_map(fls)
        for f, expected in zip(fls, stems):
            self.assertEqual(pmap[f], expected)

    def test_nested_duplicate_parent_escalates_to_grandparent_and_index(self):
        fls_gp = [
            '/work/GCF_0001/annot/proteins.faa',
            '/work/GCF_0002/annot/proteins.faa',
        ]
        self.assertEqual(
            cs.resolve_fl_stems(fls_gp),
            ['GCF_0001_annot', 'GCF_0002_annot'],
        )
        # Pathological identical paths still produce strictly distinct stems
        fls_same = ['/work/same/proteins.faa', '/work/same/proteins.faa']
        same_stems = cs.resolve_fl_stems(fls_same)
        self.assertEqual(len(set(same_stems)), 2)

    def test_legacy_prepared_workspace_recovers_coreids_and_routes_per_species(self):
        """Simulate p1_nonfungi4_off: Step 0/1 finished with .../GCF_*/proteins.faa,
        collided prepared/proteins_dir/COREids.txt, and intact coregene/species_00..03/core_ids.txt."""
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            accs = ['GCF_000500325.1', 'GCF_000149365.1', 'GCA_001234565.1', 'GCA_009876545.1']
            tids = ['2850', '556484', '2903', '3702']
            fls = []
            gffs = []
            for acc in accs:
                sp_in = base / 'assemblies' / acc
                sp_in.mkdir(parents=True)
                faa = sp_in / 'proteins.faa'
                gff = sp_in / 'genomic.gff'
                faa.write_text(f'>prot_{acc}_1\nMKTLLLTLVVVTIVCLDLGYT\n>core_{acc}_1\nMGDVEKGKKIFIMKCSQCHTVEK\n')
                gff.write_text('##gff-version 3\n')
                fls.append(str(faa))
                gffs.append(str(gff))

            run_root = base / 'p1_nonfungi4_off'
            state = run_root / '.hgtstart6'
            prepared = state / 'prepared'
            (prepared / 'filesdir').mkdir(parents=True)

            # Collided legacy proteins_dir in prepared/
            (prepared / 'proteins_dir').mkdir(parents=True)
            (prepared / 'proteins_dir' / 'COREids.txt').write_text('LEGACY_COLLIDED_CORE\n')

            # Intact per-species BUSCO outputs in prepared/coregene/species_%02d/core_ids.txt
            qid_rows = []
            for si, (acc, tid, faa) in enumerate(zip(accs, tids, fls)):
                cg_dir = prepared / 'coregene' / ('species_%02d' % si)
                cg_dir.mkdir(parents=True)
                (cg_dir / 'core_ids.txt').write_text(f'core_{acc}_1\n')
                nid = f'n__{si}@@{tid}'
                longname = f'Eukaryota--Phylum{si}--Species{si}.prot_{acc}_1@@{tid}'
                shortname = f'prot_{acc}_1'
                (prepared / 'filesdir' / nid).write_text(f'>{nid} {shortname}\nMKTLLLTLVVVTIVCLDLGYT\n')
                qid_rows.append([nid, longname, shortname, os.path.abspath(faa), shortname, 'multigenomes', 'NA', 'NA', 'NA', 'TARGET'])

            (prepared / 'filesdir' / 'all.faa').write_text('>dummy\nMKT\n')
            (prepared / 'hog.tsv').write_text('qseqid\thog\n')
            cs.write_qid(str(prepared / 'Query_sequences_id.txt'), qid_rows)

            # Minimal completed family 0 checkpoint with _2refseq_merged
            fam0 = state / 'families' / '0'
            (fam0 / 'filesdir').mkdir(parents=True)
            (fam0 / 'groups').mkdir(parents=True)
            cs.write_qid(str(fam0 / 'Query_sequences_id.txt'), qid_rows)
            (fam0 / 'Database_sequences_id.txt').write_text('')
            with (fam0 / 'groups' / 'groups.tsv').open('w') as gf:
                for si, r in enumerate(qid_rows):
                    gf.write(f'{si}\t{r[0]}\t{r[0]}\t0\n')
            outputs_list = []
            for r in qid_rows:
                rel_m = f'filesdir/{r[0]}_2refseq_merged'
                (fam0 / rel_m).write_text(f'{r[0]}\tdb_hit_1\t80.0\t100\t20\t0\t1\t100\t1\t100\t1e-30\t150\n')
                outputs_list.append(rel_m)
            (fam0 / 'outputs.json').write_text(json.dumps({'outputs': outputs_list}))

            args = argparse.Namespace(
                workdir=str(run_root),
                db=str(base / 'dummy_db'),
                fl=','.join(fls),
                fls=fls,
                ids=tids,
                gnm='',
                gnms=[],
                gff=','.join(gffs),
                gffs=gffs,
                gff3='',
                gtf='',
                gff_flag='-gff',
                mode_tag='multigenomes',
                taxonresolution=3,
                th=2,
                pj=1,
                target=None,
                singleseq_mode=False,
            )
            data = {
                'config': {'mode': 'multigenomes', 'parameters': {'fl': args.fl, 'fls': fls}},
                'families': [['g0', [r[0] for r in qid_rows]]],
            }
            dest = state / 'global'
            a, _rows, _qid, multi, merged = flow._prepare_global_dest(args, state, data, dest)
            self.assertTrue(multi)
            # Stale collided proteins_dir must be removed from global dest
            self.assertFalse((dest / 'proteins_dir').exists())
            # Merged blast checkpoints must route to each species' disambiguated <GCF_*>_dir/blastdir/
            merged_targets = {p.parent.parent.name for _, p in merged}
            self.assertEqual(merged_targets, {f'{acc}_dir' for acc in accs})

            # Populate global HGT_final_info.txt, HGTids.txt, HGT_context_filter.tsv, and treefiles
            header = '#GeneName\tShortname\tRole\tDonorNode\tMSMH_OUT\tMSMH_IN\n'
            info_lines = [header]
            id_lines = []
            ctx_lines = ['gene\tannotation\tstatus\treasons\n']
            for acc, gff, r in zip(accs, gffs, qid_rows):
                info_lines.append(f'{r[1]}\t{r[2]}\tReceptor\tBacteria\tBacteria--Proteobacteria--Escherichia_coli.b1@@562\t{r[1]}\n')
                id_lines.append(r[2] + '\n')
                ctx_lines.append(f'{r[2]}\t{gff}\tretained\tpass\n')
                (dest / 'treedir' / f'{r[1]}.treefile').write_text(f'({r[1]}:0.1,b1:0.2);\n')
                (dest / 'filesdir' / f'{r[0]}.phy.txt').write_text(f' 1 21\n{r[0]} MKTLLLTLVVVTIVCLDLGYT\n')

            (dest / 'HGT_final_info.txt').write_text(''.join(info_lines))
            (dest / 'HGTids.txt').write_text(''.join(id_lines))
            (dest / 'HGT_context_filter.tsv').write_text(''.join(ctx_lines))

            # Clear pre-copied COREids in one species to verify distribute_results fallback also restores it
            (dest / f'{accs[2]}_dir' / 'COREids.txt').unlink()

            cs.distribute_results(a)
            cs.step4_collate(a)

            for acc, r in zip(accs, qid_rows):
                sp_dir = dest / f'{acc}_dir'
                self.assertTrue(sp_dir.is_dir())
                self.assertEqual((sp_dir / 'COREids.txt').read_text().strip(), f'core_{acc}_1')
                self.assertEqual((sp_dir / 'HGTids.txt').read_text().strip(), r[2])
                sp_info = (sp_dir / 'HGT_final_info.txt').read_text().splitlines()
                self.assertEqual(len(sp_info), 2)
                self.assertIn(r[2], sp_info[1])
                sp_ctx = (sp_dir / 'HGT_context_filter.tsv').read_text().splitlines()
                self.assertEqual(len(sp_ctx), 2)
                self.assertTrue(sp_ctx[1].startswith(r[2] + '\t'))
                self.assertTrue((sp_dir / 'treedir' / f'{r[1]}.treefile').is_file())
                self.assertTrue((sp_dir / 'alignmentdir' / f'{r[2]}.fas').is_file())

            # Also verify case_commands.verify_prepared works on legacy prepared dir via fallback
            prep_args = argparse.Namespace(workdir=str(prepared), fls=fls, clust='hog')
            rec = case_commands.verify_prepared(prep_args)
            for acc in accs:
                self.assertIn(f'{acc}_dir/COREids.txt', rec)

    def test_timehgt_resolve_alignment_disambiguates_duplicate_proteins_faa(self):
        import importlib.machinery
        import importlib.util

        loader = importlib.machinery.SourceFileLoader('timehgt_mod', str(ROOT / 'blocks' / 'timeHGT'))
        spec = importlib.util.spec_from_loader('timehgt_mod', loader)
        timehgt = importlib.util.module_from_spec(spec)
        loader.exec_module(timehgt)

        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            qid_lines = [
                'n__0@@2850\tStramenopiles--Bacillariophyta--Phatr.protA@@2850\tprotA\t/data/assemblies/GCF_000500325.1/proteins.faa\tprotA\tmultigenomes\tNA\tNA\tNA\tTARGET\n',
                'n__1@@556484\tStramenopiles--Bacillariophyta--Thaps.protB@@556484\tprotB\t/data/assemblies/GCF_000149365.1/proteins.faa\tprotB\tmultigenomes\tNA\tNA\tNA\tTARGET\n',
            ]
            (work / 'Query_sequences_id.txt').write_text(''.join(qid_lines))
            aln_dir = work / 'GCF_000149365.1_dir' / 'alignmentdir'
            aln_dir.mkdir(parents=True)
            (aln_dir / 'protB.fas').write_text(
                '>Stramenopiles--Bacillariophyta--Thaps.protB@@556484\nMKTLLLTLVVVTIVCLDLGYT\n'
                '>Bacteria--Proteobacteria--Ecoli.b1@@562\nMKTLLLTLVVVTIVCLDLGYT\n'
            )
            event = {
                'GeneName': 'Stramenopiles--Bacillariophyta--Thaps.protB@@556484',
                'Shortname': 'protB',
            }
            tips = {
                'Stramenopiles--Bacillariophyta--Thaps.protB@@556484',
                'Bacteria--Proteobacteria--Ecoli.b1@@562',
            }
            sites, resolved_path, mode = timehgt.resolve_alignment(work, event, tips)
            self.assertEqual(mode, 'observed_alignment')
            self.assertIn('GCF_000149365.1_dir/alignmentdir/protB.fas', resolved_path)
            self.assertEqual(sites, 21)


if __name__ == '__main__':
    unittest.main()
