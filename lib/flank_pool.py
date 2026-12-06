"""Build the ordinary family round-two pool for one on-demand flank."""
from types import SimpleNamespace


def prepare(attempt, nid, database, threads, searchtool, sampling,
            case_ex_lookup=None, case_vog_lookup=None):
    import caller_steps as cs
    import round1_pool
    import protein_quality

    groups = attempt / 'groups'
    qid = attempt / 'Query_sequences_id.txt'
    qid.write_text(nid + '\n')
    args = SimpleNamespace(db=database, workdir=str(attempt), scandb_dir=str(groups),
                           qid_file=str(qid), th=threads, sst=searchtool, pool_quality=protein_quality.POLICY, **sampling)
    if case_ex_lookup is not None:
        args.case_ex_lookup = case_ex_lookup
    if case_vog_lookup is not None:
        args.case_vog_lookup = case_vog_lookup
    round1_pool.prepare(args, [(nid, [nid])], [0], str(attempt / '.round1'))
    quality = protein_quality.validate_pool(groups / 'g0/round2/round2.faa', 0, nid)
    if quality and quality['status'] == 'unassessed':
        return dict(mode='quality_unassessed', quality=quality)
    outcome = cs._round2_input(str(groups / 'g0'), 0, nid)
    if quality: outcome['quality'] = quality
    return outcome
