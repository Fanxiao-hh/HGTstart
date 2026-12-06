#!/usr/bin/env python3
"""fixformat - detect and normalize non-standard GFF / protein FASTA inputs.

Python port of ChangeFormatOfGFF.pl (Perl). When an input annotation file is
not a standard GFF3 (no ##gff-version header and/or no protein_id on CDS
lines) or a protein FASTA has non-standard headers (embedded control chars),
this module writes a normalized copy named '<path>.2' and the caller rewires
its args to that copy. The user's original files are never modified or
deleted.
"""
import os
import sys


def parse_tags(tags):
    """Parse a GFF column-9 attribute string 'k=v;k=v' into a dict."""
    d = {}
    for kv in tags.split(';'):
        kv = kv.strip()
        if not kv:
            continue
        if '=' in kv:
            k, v = kv.split('=', 1)
            d[k] = v
        else:
            d[kv] = ''
    return d


def _has_control_chars(s):
    return any((ord(ch) < 32 and ch not in '\t\n\r') for ch in s)


def detect_pep_standard(path):
    """True if no control chars (e.g. \\x1c) in the FASTA headers."""
    try:
        with open(path, errors='replace') as f:
            for line in f:
                if line.startswith('>') and _has_control_chars(line):
                    return False
    except OSError:
        return True
    return True


def convert_pep(pep_path, out_path):
    """Strip control chars from FASTA headers, write a clean copy."""
    if os.path.isfile(out_path) and os.path.getsize(out_path) > 0:
        return  # already normalized (idempotent under concurrent case workers)
    tmp = out_path + '.tmp.%d' % os.getpid()
    with open(pep_path, errors='replace') as fin, open(tmp, 'w') as fout:
        for line in fin:
            if line.startswith('>') and _has_control_chars(line):
                line = ''.join(ch if (ord(ch) >= 32 or ch == '\t') else ' '
                               for ch in line)
            fout.write(line)
    os.replace(tmp, out_path)


def detect_gff_standard(path):
    """True if the annotation looks standard. GTF files (key "value"
    attributes) are always treated as standard; GFF3 files need a
    ##gff-version header and protein_id on CDS lines."""
    if detect_gff_format(path) == 'gtf':
        return True  # GTF is a standard format, no normalization needed
    has_header = False
    cds_seen = 0
    cds_with_pid = 0
    try:
        with open(path, errors='replace') as f:
            for line in f:
                if line.startswith('##gff-version'):
                    has_header = True
                    continue
                if not line.strip() or line.startswith('#'):
                    continue
                cols = line.rstrip('\n').split('\t')
                if len(cols) >= 9 and cols[2] == 'CDS':
                    cds_seen += 1
                    if 'protein_id' in cols[8]:
                        cds_with_pid += 1
                    if cds_seen >= 100:
                        break
    except OSError:
        return True
    # Standard only if it declares a GFF version AND every sampled CDS has
    # protein_id (an exonerate/legacy GFF lacks one or both).
    return has_header and (cds_seen == 0 or cds_with_pid == cds_seen)


def detect_gff_format(path):
    """Detect the annotation format: 'gtf' (attributes use key "value") vs
    'gff3' (attributes use key=value). Defaults to 'gff3' when undecidable."""
    try:
        with open(path, errors='replace') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                cols = line.rstrip('\n').split('\t')
                if len(cols) < 9:
                    continue
                attr = cols[8]
                if 'gene_id "' in attr or 'transcript_id "' in attr \
                        or 'protein_id "' in attr:
                    return 'gtf'
                if '=' in attr:
                    return 'gff3'
    except OSError:
        pass
    return 'gff3'


def _strip_suffix(s):
    """Drop the last '.xyz' suffix, mirroring Perl s/\\.[^\\.]+$//."""
    i = s.rfind('.')
    return s[:i] if i != -1 else s


def _match_prot(mrna, hashprotid, prots):
    """Resolve the protein id for an mRNA, replicating ChangeFormatOfGFF.pl."""
    if mrna in hashprotid:
        return hashprotid[mrna]
    if mrna in prots:
        return mrna
    short_mrna = _strip_suffix(mrna)
    for p in prots:
        short_p = _strip_suffix(p)
        if short_mrna == short_p:
            return p
        if short_mrna in p or p in short_mrna:
            return p
    return ''


def convert_gff(gff_path, pep_path, out_path):
    """Normalize a non-standard GFF to standard GFF3: add the gene/mRNA/CDS/
    exon ID hierarchy and protein_id (matched against the protein FASTA).

    Ports the three main output branches of ChangeFormatOfGFF.pl:
      (a) gene + mRNA-with-ID/Parent (exonerate-style)
      (b) gene + CDS-with-ID/Parent without mRNA lines
      (c) mRNA-with-ID without gene lines
    """
    if os.path.isfile(out_path) and os.path.getsize(out_path) > 0:
        return  # already normalized (idempotent under concurrent case workers)
    prots = set()
    with open(pep_path, errors='replace') as f:
        for line in f:
            if line.startswith('>'):
                hdr = line[1:].strip()
                if hdr:
                    prots.add(hdr.split()[0])

    hashgene = {}
    hashIPmrna = {}
    hashImrna = {}
    hashIPcds = {}
    hashPcds = {}
    hashIPexon = {}
    hashPexon = {}
    hashprotid = {}

    num = 0
    with open(gff_path, errors='replace') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line or line.startswith('#'):
                continue
            cols = line.split('\t')
            if len(cols) < 9:
                continue
            method = cols[2]
            tag = parse_tags(cols[8])
            content = '\t'.join(cols[:8])  # strip the original attribute column

            if method == 'gene':
                num = 1
                if 'ID' in tag:
                    hashgene[tag['ID']] = content
            elif method in ('mRNA', 'transcript'):
                num = 2
                if 'ID' in tag:
                    mrna = tag['ID']
                    if 'Parent' in tag:
                        hashIPmrna.setdefault(tag['Parent'], {})[mrna] = content
                    else:
                        hashImrna[mrna] = content
                elif 'Parent' in tag:
                    hashPmrna[tag['Parent']] = content
            elif method == 'CDS':
                num += 1
                mrna = None
                if 'ID' in tag:
                    cds = tag['ID']
                    if cds.startswith('cds-'):
                        cds = cds[4:]
                    if 'Parent' in tag:
                        mrna = tag['Parent']
                        hashIPcds.setdefault(mrna, {}).setdefault(cds, {})[num] = content
                elif 'Parent' in tag:
                    mrna = tag['Parent']
                    hashPcds.setdefault(mrna, {})[num] = content
                if tag.get('protein_id'):
                    hashprotid[mrna] = tag['protein_id']
            elif method == 'exon':
                num += 1
                mrna = None
                if 'ID' in tag:
                    exon = tag['ID']
                    if 'Parent' in tag:
                        mrna = tag['Parent']
                        hashIPexon.setdefault(mrna, {}).setdefault(exon, {})[num] = content
                elif 'Parent' in tag:
                    mrna = tag['Parent']
                    hashPexon.setdefault(mrna, {})[num] = content

    def _emit_cds(out, cds_content, mrna, protid, exonnum):
        out.write(cds_content + '\tID=cds-' + mrna + ';Parent=rna-' + mrna
                  + ';protein_id=' + protid + '\n')
        exon_content = cds_content.replace('\tCDS\t', '\texon\t')
        out.write(exon_content + '\tID=exon-' + mrna + '-' + str(exonnum)
                  + ';Parent=rna-' + mrna + '\n')

    tmp = out_path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as out:
        out.write('##gff-version 3\n')

        if hashgene:
            if hashIPmrna:
                for gene in hashIPmrna:
                    if gene not in hashgene:
                        continue
                    for mrna in hashIPmrna[gene]:
                        protid = _match_prot(mrna, hashprotid, prots)
                        out.write(hashgene[gene] + '\tID=gene-' + gene + '\n')
                        out.write(hashIPmrna[gene][mrna] + '\tID=rna-' + mrna
                                  + ';Parent=gene-' + gene + '\n')
                        if mrna in hashIPcds:
                            for cds in hashIPcds[mrna]:
                                for n in sorted(hashIPcds[mrna][cds]):
                                    _emit_cds(out, hashIPcds[mrna][cds][n],
                                              mrna, protid, n - 2)
                        elif mrna in hashPcds:
                            for n in sorted(hashPcds[mrna]):
                                _emit_cds(out, hashPcds[mrna][n], mrna,
                                          protid, n - 2)
                        elif mrna in hashIPexon:
                            for exon in hashIPexon[mrna]:
                                for n in sorted(hashIPexon[mrna][exon]):
                                    c = hashIPexon[mrna][exon][n].replace(
                                        '\texon\t', '\tCDS\t')
                                    _emit_cds(out, c, mrna, protid, n - 2)
                                    out.write(hashIPexon[mrna][exon][n]
                                              + '\tID=exon-' + exon
                                              + ';Parent=rna-' + mrna + '\n')
                        elif mrna in hashPexon:
                            for n in sorted(hashPexon[mrna]):
                                c = hashPexon[mrna][n].replace('\texon\t',
                                                              '\tCDS\t')
                                _emit_cds(out, c, mrna, protid, n - 2)
            elif hashIPcds:
                for gene in hashIPcds:
                    if gene not in hashgene:
                        continue
                    protid = _match_prot(gene, hashprotid, prots)
                    out.write(hashgene[gene] + '\tID=gene-' + gene + '\n')
                    mrna_line = hashgene[gene].replace('\tgene\t', '\tmRNA\t')
                    out.write(mrna_line + '\tID=rna-' + gene
                              + ';Parent=gene-' + gene + '\n')
                    for cds in hashIPcds[gene]:
                        for n in sorted(hashIPcds[gene][cds]):
                            _emit_cds(out, hashIPcds[gene][cds][n], gene,
                                      protid, n - 2)

        elif hashImrna:
            for mrna in hashImrna:
                protid = _match_prot(mrna, hashprotid, prots)
                out.write(hashImrna[mrna] + '\tID=rna-' + mrna + ';\n')
                if mrna in hashIPcds:
                    for cds in hashIPcds[mrna]:
                        for n in sorted(hashIPcds[mrna][cds]):
                            _emit_cds(out, hashIPcds[mrna][cds][n], mrna,
                                      protid, n - 2)
                elif mrna in hashPcds:
                    for n in sorted(hashPcds[mrna]):
                        _emit_cds(out, hashPcds[mrna][n], mrna, protid, n - 2)

    os.replace(tmp, out_path)


def expand_list_files(args):
    """-fl/-gnm/-gff3|-gtf|-gff/-id 支持"每行一项"的列表文件 (hgtstart2 传统布局:
    peplist_1 / fnalist_1 / gfflist_1 / taxlist_1, 每行一个绝对路径或 taxid)。

    规则 (不破坏任何现有行为):
    - 值含逗号 -> 原样 (逗号列表优先, 不展开);
    - 值是文件且首数据行像"清单项" -> 读行展开, 回写逗号连接;
    - 否则 (单个数据文件 / 单个 taxid) -> 不动。
    判定: -fl/-gnm 首数据行含 '/' 视为路径清单; -gff* 首数据行不含制表符且含 '/'
    视为路径清单; -id 首数据行是纯整数视为 taxid 清单。单个 FASTA/GFF 数据文件
    不会被误展开 (fasta 以 '>' 开头、gff 含制表符、序列行不含 '/')。
    """
    def first_data_line(path):
        try:
            with open(path) as stream:
                for line in stream:
                    line = line.strip()
                    if line and not line.startswith('#'):
                        return line
        except OSError:
            return None
        return None

    def expand(value, kind):
        if not value or ',' in value:
            return value
        if not os.path.isfile(value):
            return value
        head = first_data_line(value)
        if not head:
            return value
        is_list = False
        if kind in ('fasta', 'gff'):
            is_list = '/' in head and not head.startswith('>') \
                      and (kind == 'fasta' or '\t' not in head)
        elif kind == 'id':
            # 单行逗号串 (taxlist_1 实测: "1330330,160798,...") 或每行一个 taxid 都算清单
            is_list = all(part.isdigit() for part in head.split(','))
        if not is_list:
            return value
        try:
            with open(value) as stream:
                items = [line.strip() for line in stream
                         if line.strip() and not line.strip().startswith('#')]
        except OSError:
            return value
        if not items:
            return value
        if len(items) == 1 and ',' in items[0]:
            return items[0]  # 单行逗号串 -> 原样交给下游逗号拆分
        return ','.join(items)

    for attr in ('fl', 'gnm'):
        v = getattr(args, attr, None)
        if v:
            setattr(args, attr, expand(v, 'fasta'))
    for flag in ('gff3', 'gtf', 'gff'):
        v = getattr(args, flag, None)
        if v:
            setattr(args, flag, expand(v, 'gff'))
    v = getattr(args, 'id', None)
    if v:
        setattr(args, 'id', expand(v, 'id'))


def ensure_standard(args):
    """Detect non-standard -fl (protein) / -gff3|-gtf|-gff inputs and rewire
    args to normalized '<path>.2' copies. Accepts single paths or
    comma-separated lists (multiseqs/multigenomes), where the i-th GFF is
    matched against the i-th protein FASTA. Never deletes or modifies the
    user's original files.

    Returns the list of converted paths (for logging).
    """
    converted = []

    # 1. Protein FASTA (-fl) first: the GFF conversion matches protein ids
    #    against a clean pep.
    fl = getattr(args, 'fl', None)
    if fl:
        parts = [p for p in fl.split(',') if p]
        new_parts = []
        for p in parts:
            if not detect_pep_standard(p):
                out = p + '.2'
                convert_pep(p, out)
                new_parts.append(out)
                converted.append(out)
                print('[fixformat] protein FASTA normalized: %s -> %s'
                      % (p, out), file=sys.stderr)
            else:
                new_parts.append(p)
        args.fl = ','.join(new_parts)

    # 2. Annotation (-gff3|-gtf|-gff): normalize against the (possibly cleaned)
    #    protein FASTA, positionally paired when both are lists.
    gff_flag = None
    for flag in ('gff3', 'gtf', 'gff'):
        if getattr(args, flag, None):
            gff_flag = flag
            break
    if gff_flag:
        gff = getattr(args, gff_flag)
        gff_parts = [p for p in gff.split(',') if p]
        fl_parts = [p for p in (args.fl or '').split(',') if p]
        new_parts = []
        for i, p in enumerate(gff_parts):
            if not detect_gff_standard(p):
                out = p + '.2'
                pep = fl_parts[i] if i < len(fl_parts) else (fl_parts[0] if fl_parts else p)
                convert_gff(p, pep, out)
                new_parts.append(out)
                converted.append(out)
                print('[fixformat] GFF normalized: %s -> %s' % (p, out),
                      file=sys.stderr)
            else:
                new_parts.append(p)
        setattr(args, gff_flag, ','.join(new_parts))
        # Auto-detect the actual annotation format (gtf vs gff3) and rewire the
        # file into the correct attribute so downstream (inferHGT) gets the
        # right flag regardless of which -gff3/-gtf/-gff the user passed.
        first = new_parts[0] if new_parts else (gff_parts[0] if gff_parts else '')
        if first:
            fmt = detect_gff_format(first)  # 'gtf' or 'gff3'
            args.gff_flag = fmt
            if fmt != gff_flag:
                val = getattr(args, gff_flag)
                for f in ('gff3', 'gtf', 'gff'):
                    if f != fmt:
                        setattr(args, f, None)
                setattr(args, fmt, val)
        else:
            args.gff_flag = gff_flag

    return converted


if __name__ == '__main__':
    ap = None
    import argparse
    p = argparse.ArgumentParser(description='fixformat - normalize non-standard GFF/pep')
    p.add_argument('-gff')
    p.add_argument('-pf', '--proteinfile')
    p.add_argument('-o', '--out')
    a = p.parse_args()
    if a.gff and a.proteinfile:
        out = a.out or (a.gff + '.2')
        convert_gff(a.gff, a.proteinfile, out)
        print('wrote %s' % out)
    elif a.proteinfile:
        out = a.out or (a.proteinfile + '.2')
        convert_pep(a.proteinfile, out)
        print('wrote %s' % out)
