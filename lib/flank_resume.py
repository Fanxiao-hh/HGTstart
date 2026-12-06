"""Import verified per-protein results left by an interrupted flank batch."""
import json
from pathlib import Path

import flanking_cases as fc
from flank_votes import merged_vote
from flank_swissprot import rank_reader

def recover(folder,args,existing):
    saved={}
    rank=None
    for manifest in folder.glob('thin-*/.flanking_cases/*/manifest.json'):
        batch=json.loads(manifest.read_text())
        if batch.get('tools')!={name:fc.sha(fc.ROOT/name) for name in fc.POOL_TOOLS}:
            continue
        if batch['database']!=fc.database_stamp(args.db) or batch['sampling']!=fc.sampling(args):
            continue
        for i,query in enumerate(batch['queries'],1):
            name=query['protein_id']
            if name in existing or name in saved:continue
            if Path(query['proteome']).resolve()!=Path(args.fl).resolve() or str(query['taxid'])!=str(args.id):continue
            receipt=manifest.parent/('case%d.result.json'%i)
            if not receipt.is_file() or json.loads(receipt.read_text()).get('status')!='DONE':continue
            data=fc.verify_case(manifest,query,i)
            out=data['outputs'].get('_2refseq_merged')
            if not out:raise ValueError('Missing merged output in completed flank case')
            rank=rank or rank_reader(args.db,args.txr)
            call=merged_vote(Path(out['path']).parent,query['nid'],args.id,rank)
            saved[name]=([call['bits'],call['taxids']],batch['searchtool'])
    return saved
