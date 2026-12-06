"""Reuse published flank searches by identity, including successful no-hits."""
import json
import os
from pathlib import Path
import uuid

import flanking_cases as fc


def partition_completed(args, flanks, sequences, config):
    config = fc.validate_config(config)
    parent = Path(args.workdir) / '.flanking_cases'
    if not parent.is_dir():
        return flanks
    database = fc.database_stamp(args.database)
    tools = {name: fc.sha(fc.ROOT / name) for name in
             fc.POOL_TOOLS}
    wanted = {nid: {'nid': nid, 'protein_id': protein, 'sequence': sequences[nid],
                   'proteome': os.path.realpath(args.file), 'taxid': str(args.taxid)}
              for protein, nid, relation in flanks}
    cached = {}
    for published in sorted(parent.glob('*/published.json')):
        pub = json.loads(published.read_text())
        mpath = published.parent / 'manifest.json'
        if pub.get('status') != 'DONE' or pub.get('manifest_sha256') != fc.sha(mpath):
            raise ValueError('Invalid flank publication: ' + str(published))
        manifest = json.loads(mpath.read_text())
        if (manifest.get('sampling') != fc.sampling(args) or manifest['database'] != database or manifest['tools'] != tools or
                manifest['searchtool'] != args.searchtool or
                manifest['threads'] != config['threads']):
            continue
        for cid, query in enumerate(manifest['queries'], 1):
            identity = wanted.get(query['nid'])
            if identity is None or any(query.get(k) != v for k, v in identity.items()):
                continue
            record = fc.verify_case(mpath, query, cid)
            if record['outputs'].get('_2refseq_merged') is None:
                raise ValueError('Missing completed flank search output')
            for suffix, item in record['outputs'].items():
                target = Path(args.workdir) / 'filesdir' / (query['nid'] + suffix)
                actual = fc.sha(target) if target.is_file() else None
                expected = item['sha256'] if item is not None else None
                if actual != expected:
                    raise ValueError('Published flank output changed: ' + str(target))
            cached[query['nid']] = {'manifest': str(mpath), 'case_id': cid,
                                    'manifest_sha256': pub['manifest_sha256']}
    remaining = [row for row in flanks if row[1] not in cached]
    fc.cp.save(parent / ('reuse_' + uuid.uuid4().hex + '.json'),
               {'checked': fc.cp.now(), 'reused': cached,
                'remaining': [row[1] for row in remaining]})
    return remaining
