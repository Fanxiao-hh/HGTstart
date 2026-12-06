"""First-round evidence. Publish these files with their owning family checkpoint."""
import gzip
import io
import json
from pathlib import Path

from early_prefilter import hit_rows
from storage_cleanup import digest


def save(directory, base, rep, gate, ex_expected, main_is_ex):
    directory.mkdir(exist_ok=True)
    sources = ['_2refseq_hmm']
    if ex_expected:
        sources.append('_2refseq_ex')
    files, rows, aliases = {}, {}, {}
    for suffix in sources:
        name = rep + suffix + '.tsv.gz'
        target = directory / name
        count = 0
        with target.open('wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb',
                compresslevel=3, mtime=0) as packed, io.TextIOWrapper(packed, encoding='utf-8') as dst:
            dst.write('subject\tbitscore\tevalue\n')
            for subject, bitscore, evalue in hit_rows(base + suffix):
                dst.write(f'{subject}\t{bitscore}\t{evalue}\n')
                count += 1
        checksum = digest(str(target))
        rows[name] = count
        same = next((k for k, v in files.items() if v == checksum), None)
        if same:
            aliases[name] = same
            target.unlink()
        else:
            files[name] = checksum
    record = dict(schema=2, query=rep, all_bucket_hits=True, files=files, aliases=aliases,
                  rows=rows, missing_ex=not (ex_expected or main_is_ex),
                  decision=gate['decision'] if gate else 'not_screened')
    (directory / (rep + '.json')).write_text(json.dumps(record, sort_keys=True))


def read(directory, rep):
    record = json.loads((directory / (rep + '.json')).read_text())
    ext = '.tsv.gz' if record.get('schema') == 2 else '.gz'
    allowed = {rep+'_2refseq_hmm'+ext, rep+'_2refseq_ex'+ext}
    if record['query'] != rep or not record['all_bucket_hits'] or rep+'_2refseq_hmm'+ext not in record['files']:
        raise ValueError('Invalid first-round archive: ' + rep)
    paths = []
    for name, expected in record['files'].items():
        path = directory / name
        if name not in allowed or digest(str(path)) != expected:
            raise ValueError('First-round evidence checksum mismatch: ' + str(path))
        paths.append(path)
    if record.get('schema') == 2:
        aliases = record['aliases']
        if (set(record['rows']) != set(record['files']) | set(aliases) or
                any(k not in allowed or k in record['files'] or v not in record['files'] for k,v in aliases.items())):
            raise ValueError('Invalid first-round source map: ' + rep)
    return [] if record['missing_ex'] else paths


def publish_queries(prepared_qid, archive, parameters=None):
    """Keep the original query map byte-for-byte, and preserve full input FASTA titles."""
    import csv
    import os
    import shutil
    from collections import defaultdict
    archive.mkdir(parents=True, exist_ok=True)
    qmap = archive / 'Query_sequences_id.txt.gz'
    temp = qmap.with_suffix('.tmp')
    with prepared_qid.open('rb') as src, temp.open('wb') as raw, gzip.GzipFile(
            filename='', fileobj=raw, mode='wb', compresslevel=3, mtime=0) as dst:
        shutil.copyfileobj(src, dst, length=1 << 20)
    os.replace(temp, qmap)
    sources = defaultdict(lambda: defaultdict(list))
    with prepared_qid.open() as stream:
        for r in csv.reader(stream, delimiter='\t'):
            if r and not r[0].startswith('#'):
                sources[r[3]][r[2]].append(r[0])
    headers = archive / 'query-headers.tsv.gz'
    temp = headers.with_suffix('.tmp')
    with gzip.open(temp, 'wt', compresslevel=3) as stream:
        table = csv.writer(stream, delimiter='\t', lineterminator='\n')
        table.writerow(['query','source','protein','fasta_title','title_status'])
        for source, accessions in sources.items():
            titles = defaultdict(set)
            with open(source) as fasta:
                for line in fasta:
                    if line.startswith('>'):
                        title = line[1:].rstrip('\r\n')
                        accession = title.split(None, 1)[0]
                        if accession in accessions:
                            titles[accession].add(title)
            for accession, nids in accessions.items():
                matches = sorted(titles[accession])
                status = 'unique' if len(matches) == 1 else 'ambiguous' if matches else 'missing'
                for nid in nids:
                    for title in matches or ['']:
                        table.writerow([nid,source,accession,title,status])
    os.replace(temp, headers)
    meta = archive / 'query-map.json'
    temp = meta.with_suffix('.tmp')
    temp.write_text(json.dumps({'run_config':parameters, 'version':(Path(__file__).resolve().parents[1]/'VERSION').read_text().strip(),
                                'query_map_uncompressed_sha256':digest(str(prepared_qid)),
                                'files':{p.name:digest(str(p)) for p in (qmap, headers)}}))
    os.replace(temp,meta)


def write_members(directory, groups, hog, rows, args, filesdir):
    import csv
    directory.mkdir(exist_ok=True)
    with gzip.open(directory/'members.tsv.gz', 'wt', compresslevel=3) as stream:
        out = csv.writer(stream, delimiter='\t', lineterminator='\n')
        out.writerow(['member','search_rep','source_HOG','query_type','planned_tree_anchor','prefilter'])
        for rep, members, _ in groups:
            marker = filesdir/(rep+'.prefilter.json')
            meta = directory/(rep+'.json')
            decision = 'not_screened'
            if marker.is_file():
                decision = json.loads(marker.read_text())['decision']
            elif meta.is_file():
                decision = json.loads(meta.read_text())['decision']
            for n in members:
                out.writerow([n,rep,hog,rows[n][9] if len(rows[n])>9 else 'TARGET',
                              getattr(args,'tree_source',{}).get(n,rep),decision])


def freeze_pool(directory, fasta, count):
    """Keep a single selected-sequence FASTA per shared library, without an index."""
    directory.mkdir(exist_ok=True)
    import shutil
    path = directory/'candidates.faa.gz'
    with open(fasta,'rb') as src, path.open('wb') as raw, gzip.GzipFile(
            filename='', mode='wb', fileobj=raw, compresslevel=3, mtime=0) as dst:
        shutil.copyfileobj(src,dst,1<<20)
    (directory/'pool.json').write_text(json.dumps(dict(sequences=count,sha256=digest(str(path)))))
