"""Associate target neighborhoods with their query gates and share surviving flank evidence."""
import fcntl
import json
import os
from contextlib import ExitStack
from functools import lru_cache
from pathlib import Path
import sqlite3
from types import SimpleNamespace

from contig_flanks import offset, outward
from flank_hits import consensus_taxid
from flank_swissprot import rank_reader
from genomic_context import read_merged_gene_locations

rank_reader = lru_cache(maxsize=1)(rank_reader)
INDEX = 'flank-neighborhoods-min40-outward-v2.sqlite3'

LEGACY_INDEX = 'flank-neighborhoods.sqlite3'


def existing_index(state):
    """Prefer current neighborhoods; preserve frozen legacy Step0 on resume.

    Legacy resumes retain their original membership. Quality-aware searches
    still apply, but outward short-flank extension requires a fresh Step0.
    Never rename a legacy index to claim it implements the current policy.
    """
    prepared = Path(state) / 'prepared'
    for name in (INDEX, LEGACY_INDEX):
        path = prepared / name
        if path.is_file():
            return path
    return None



def prepare(args, rows, calls):
    annotation = args.gff3 or args.gtf or args.gff
    if not annotation or not getattr(args, 'flank_n', 0):
        return False
    folder = Path(args.workdir)
    loc = read_merged_gene_locations(annotation, 'gtf' if args.gtf else 'gff3')
    from protein_quality import FlankEligibility
    quality = FlankEligibility()
    positions = loc['genelocationt']
    targets = [r for r in rows if r[9] == 'TARGET']
    occupied = {(loc['genechrom'][r[2]], positions[loc['genechrom'][r[2]]][r[2]])
                for r in targets if r[2] in loc['genechrom']}
    by_gene = {(r[3],r[2]):r[0] for r in rows if r[0] in calls}
    path = folder/INDEX
    tmp = path.with_suffix('.building')
    tmp.unlink(missing_ok=True)
    db = sqlite3.connect(tmp)
    try:
        db.execute('create table targets(nid text primary key, sites text)')
        db.execute('create table evidence(nid text primary key, data text)')
        db.executemany('insert into evidence values(?,?)', ((n,json.dumps(c)) for n,c in calls.items()))
        for nid, _, gene, fasta, *_ in targets:
            chrom = loc['genechrom'].get(gene)
            sites = []
            if chrom is not None:
                pos = positions[chrom][gene]
                order = loc.get('contig_by_pos',{}).get(chrom,{}).get(pos)
                if order is None:
                    order = range(1, len(loc['genelocation'][chrom])+1)
                ring = chrom in loc.get('contig_rings', ())
                for side in (-1,1):
                    limit = (len(order)-1)//2 if ring else len(order)
                    count = 0
                    for j in outward(order, offset(loc,chrom,order,pos),side,limit,ring):
                        if (chrom,j) in occupied:
                            break
                        genes, missing = quality.inspect_locus(fasta, loc['position_proteins'][chrom][j])
                        if missing:
                            sites.append([by_gene.get((fasta,p)) for p in genes] + [None for _ in missing])
                            break
                        if not genes:
                            continue
                        sites.append([by_gene.get((fasta,p)) for p in genes])
                        count += 1
                        if count >= args.flank_n:
                            break
            db.execute('insert into targets values(?,?)',(nid,json.dumps(sites)))
        db.commit()
    finally:
        db.close()
    tmp.replace(path)
    return True


def check(state, members, args, threads, jobs=1):
    from prefilter_flanks import thin_search
    from flanking_cases import sampling
    from flank_swissprot import sequences

    prepared = state/'prepared'
    shared = state/'shared/flank-majority-quality-v1'
    shared.mkdir(parents=True,exist_ok=True)
    index = existing_index(state)
    if index is None:
        raise FileNotFoundError('Missing prepared flank neighborhood index: ' + str(prepared))
    if index.name == LEGACY_INDEX:
        print('[flank] resuming frozen legacy Step0 neighborhoods; min40 outward extension requires fresh Step0', flush=True)
    db = sqlite3.connect(index.resolve().as_uri()+'?mode=ro',uri=True)
    try:
        sites = {n:json.loads(db.execute('select sites from targets where nid=?',(n,)).fetchone()[0])
                 for n in members}
        ids = {n for neighborhood in sites.values() for locus in neighborhood for n in locus if n}
        calls = {n:json.loads(db.execute('select data from evidence where nid=?',(n,)).fetchone()[0])
                 for n in ids}
    finally:
        db.close()
    # Old prepared thin calls lack this QC policy; preserve their files, re-evaluate as needed.
    for call in calls.values():
        if call.get('quality_policy') != 'protein-min40-homopolymer-v1':
            call.pop('thin', None)
    needed = {n for neighborhood in sites.values() for locus in neighborhood
              if all(locus) and any(calls[n]['reason']!='same' for n in locus) for n in locus}
    rank = None
    if needed:
        rank = rank_reader(args.db,args.taxonresolution)
    with ExitStack() as stack:
        batches = {}
        for n in sorted(needed):
            c = calls[n]
            if 'thin' in c: continue
            lock = stack.enter_context((shared/(n+'.lock')).open('a'))
            fcntl.flock(lock,fcntl.LOCK_EX)
            path = shared/(n+'.json')
            if path.is_file():
                c['thin'] = json.loads(path.read_text())
            else:
                batches.setdefault((c['proteome'],c['host']),[]).append(n)
        for (fasta,host), group in batches.items():
            proteins = [calls[n]['protein'] for n in group]
            settings = SimpleNamespace(fl=fasta, id=host, db=args.db, th=threads, pj=jobs, txr=args.taxonresolution, vote_paths={calls[n]['protein']:shared/(n+'.votes') for n in group}, **sampling(args))
            hits = thin_search(proteins,sequences(fasta,proteins),settings,shared,rank)
            for n in group:
                result = hits[calls[n]['protein']]
                tmp = shared/(n+'.tmp')
                tmp.write_text(json.dumps(result))
                tmp.replace(shared/(n+'.json'))
                calls[n]['thin'] = result
    decisions = {}
    for member, neighborhood in sites.items():
        verdict = 'same' if len(neighborhood)==2*args.flank_n else 'defer'
        for locus in neighborhood:
            if not locus or not all(locus):
                verdict = 'defer'
                continue
            if all(calls[n]['reason']=='same' for n in locus):
                continue
            evidence = [calls[n]['thin'] for n in locus]
            if any(x[0] is None for x in evidence):
                verdict = 'defer'
                continue
            best = max(x[0] for x in evidence)
            taxa = {t for score,ids in evidence if score==best for t in ids}
            host_rank = rank(calls[locus[0]]['host'])
            witness = consensus_taxid(taxa,host_rank,rank)
            if not witness:
                verdict = 'not_passed'
                break
            elif rank(witness)!=host_rank:
                verdict = 'foreign'
                break
        decisions[member] = verdict
    return decisions
