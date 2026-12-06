"""Built-in donor boundaries and explicit Step3 policy identity."""
import json
import os
from pathlib import Path

try:
    from .taxonomy_canonical import canonical_clade
except ImportError:
    from taxonomy_canonical import canonical_clade

POLICY = 'canonical-clade-equivalence-v3'
DEFAULT_DONOR_CATEGORIES = (
    'Bacteria', 'Archaea',
    'Fungi', 'Metazoa',
    'Viridiplantae', 'Rhodophyta', 'Glaucophyta',
    'Stramenopiles', 'Alveolata', 'Cryptophyta', 'Haptophyta', 'Rhizaria',
    'Amoebozoa', 'Excavata', 'Apusozoa',
    'Choanoflagellata', 'Ichthyosporea', 'Filasterea', 'Rotosphaerida', 'Aphelida',
    'Viruses', 'NA',
)


def recipient_keyword(kingdom, phylum=None, taxid=None, parent_map=None, merged_map=None):
    """Resolve a tree-label category into its canonical recipient clade boundary."""
    return canonical_clade(kingdom, phylum, taxid=taxid, parent_map=parent_map, merged_map=merged_map)


def signature(args):
    donor = getattr(args, 'donor', None)
    return {'policy': POLICY,
            'donors': [d.strip() for d in donor.split(',') if d.strip()] if donor else list(DEFAULT_DONOR_CATEGORIES),
            'optional': getattr(args, 'optional', None) or 'self',
            'cutoff': float(getattr(args, 'cutoff', 70.0)),
            'ignore': getattr(args, 'ignore', '') or '',
            'ssnode': int(getattr(args, 'ssnode', 2)),
            'asnode': int(getattr(args, 'asnode', 2)),
            'outgroupsize': int(getattr(args, 'outgroupsize', 3)),
            'minimalReceptorNumber': int(getattr(args, 'minimalReceptorNumber', 2)),
            'minimalDonorNumber': int(getattr(args, 'minimalDonorNumber', 2)),
            'root_method': getattr(args, 'root_method', 'mad'),
            'root_window': float(getattr(args, 'root_window', 0.05)),
            'root_outgroup': getattr(args, 'root_outgroup', None)}


def record_case(args):
    cid = getattr(args, 'case_id', 0) or 0
    path = Path(args.workdir)/'.progress/step3'/('case%d.policy.json' % cid)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp.' + str(os.getpid()))
    tmp.write_text(json.dumps(signature(args), sort_keys=True) + '\n')
    os.replace(tmp, path)


def require_cases(args, count):
    expected = signature(args)
    for cid in range(1, count + 1):
        path = Path(args.workdir)/'.progress/step3'/('case%d.policy.json' % cid)
        if not path.is_file() or json.loads(path.read_text()) != expected:
            raise RuntimeError('Step3 donor/recipient policy differs or is unverified for case%d. '
                               'Preserve previous results and re-screen the existing trees in an audited attempt; '
                               'Step0/1/2 need not be recomputed.' % cid)
