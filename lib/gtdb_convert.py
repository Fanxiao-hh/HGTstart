"""GTDB phylum annotation for HGT results.

Provides `add_gtdb_donor_column`, called by inferHGT after writing
HGT_final_info.txt, to append a "DonorNodeGTDB" column: for prokaryotic
donors it re-renders DonorNode ("Kingdom.Phylum.XXX") with the phylum segment
replaced by the GTDB phylum name (NCBI taxid -> GTDB phylum via a map table
under routinedatabase/gtdb_phylum_map.tsv). Eukaryotic donors are left empty.

The map table is a two-column TSV (header `ncbi_taxid\\tgtdb_phylum`) generated
from the GTDB release metadata (bac120/ar53_metadata_r220.tsv.gz). One map row
per NCBI taxid; taxids spanning multiple GTDB phyla are resolved to the
majority phylum.
"""
import json
import os


def load_map(path):
    m = {}
    with open(path) as f:
        next(f, None)  # skip header
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                m[parts[0]] = parts[1]
    return m


def donor_taxid(msmh_out):
    """Extract taxid from 'longname@@<taxid>'; '' if absent."""
    if msmh_out and '@@' in msmh_out:
        return msmh_out.rsplit('@@', 1)[1].strip()
    return ''


def gtdb_donor_node(donor_node, gtdb_phylum):
    """Replace the phylum segment of 'Kingdom.Phylum.XXX' with gtdb_phylum."""
    parts = donor_node.split('.')
    if len(parts) >= 2:
        parts[1] = gtdb_phylum
        return '.'.join(parts)
    return donor_node  # malformed; leave untouched


def add_gtdb_donor_column(hgt_final_file, map_file, out_file=None):
    """Append DonorNodeGTDB column to HGT_final_info.txt (in place by default).

    Returns (n_total, n_prok). If map_file is missing, returns (0, 0) and does
    not modify the file (NCBI-only database -> no GTDB column).
    """
    if not os.path.isfile(map_file):
        return 0, 0
    taxid_gtdb = load_map(map_file)
    if not taxid_gtdb:
        return 0, 0

    out_path = out_file or hgt_final_file
    tmp = out_path + '.gtdb_tmp'

    n_total = 0
    n_prok = 0
    with open(hgt_final_file) as fin, open(tmp, 'w') as fout:
        header = fin.readline().rstrip('\n')
        cols = header.split('\t')

        def col_idx(name):
            for i, c in enumerate(cols):
                if c.lstrip('#').strip() == name:
                    return i
            return None

        i_donor = col_idx('DonorNode')
        i_msmh = col_idx('MSMH_OUT')
        i_method = col_idx('DirectionMethod')
        i_taxid = col_idx('DonorTaxid')
        i_evidence = col_idx('DirectionEvidence')
        if i_donor is None or i_msmh is None:
            os.remove(tmp)
            return 0, 0

        fout.write(header + '\tDonorNodeGTDB\n')
        for line in fin:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            while len(parts) <= max(i_donor, i_msmh):
                parts.append('')
            donor = parts[i_donor]
            taxid = donor_taxid(parts[i_msmh])
            new_method = (i_method is not None and i_method < len(parts) and
                          parts[i_method].startswith(('ncbi-', 'native-')))
            if new_method:
                # MSMH_OUT remains a candidate-screening metric. It is not
                # necessarily the donor under the topology assessment.
                taxid = parts[i_taxid] if i_taxid is not None and i_taxid < len(parts) else ''
            gtdb_phy = taxid_gtdb.get(taxid, '')
            n_total += 1
            if new_method:
                # Only annotate an explicitly mapped donor lineage, and locate
                # its actual NCBI phylum; domain/kingdom prefixes vary by taxon.
                gt = ''
                if gtdb_phy and donor not in ('', '.', 'NA') and i_evidence is not None and i_evidence < len(parts):
                    rel = parts[i_evidence]
                    if rel.startswith('HGT_direction/') and '..' not in rel.split('/'):
                        try:
                            with open(os.path.join(os.path.dirname(hgt_final_file), rel)) as f:
                                evidence = json.load(f)
                            phyla = {v['name'].replace(' ', '_') for v in evidence.get('reference_nodes', {}).values()
                                     if v.get('rank') == 'phylum' and v.get('name')}
                            segments = donor.split('.')
                            positions = [i for i, value in enumerate(segments) if value in phyla]
                            if len(positions) == 1:
                                segments[positions[0]] = gtdb_phy
                                gt = '.'.join(segments)
                                n_prok += 1
                        except (OSError, ValueError, TypeError, KeyError):
                            pass
            elif gtdb_phy and donor and donor not in ('.', 'NA'):
                gt = gtdb_donor_node(donor, gtdb_phy)
                n_prok += 1
            else:
                gt = ''
            fout.write(line + '\t' + gt + '\n')

    os.replace(tmp, out_path)
    return n_total, n_prok
