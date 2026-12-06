"""Select N evidence-bearing physical loci beyond each candidate block.

The resolver must finish unknown searches or raise. Successful zero hits and
unclassifiable hits are skipped; unknown/error never count as no-hit evidence.
Original scaffold density and candidate-block membership are unchanged.
"""
if __package__:
    from .contig_flanks import offset
else:
    from contig_flanks import offset

FLANK_HIT_POLICY = 'round2-top5-majority-min40-outward-v2'


def select_flanks(locations, contexts, flank_n, status, resolve):
    if flank_n < 1:raise ValueError('flank_n must be positive')
    ordered={c:sorted(v) for c,v in locations.get('genelocation',{}).items()}
    fronts={};selected={};skipped={}
    # A block's isoforms/candidates share one frontier and one search request.
    for ctx in contexts.values():
        if ctx['chrom'] is None:continue
        c=ctx['chrom'];key=(c,ctx['block_start'],ctx['block_end'])
        if key in fronts:continue
        ps=locations.get('contig_by_pos',{}).get(c,{}).get(key[1],ordered[c])
        ring=c in locations.get('contig_rings',())
        up=offset(locations,c,ps,key[1])-1;down=offset(locations,c,ps,key[2])+1
        budget=(len(ps)-ctx['block_genes'])//2 if ring else len(ps)
        fronts[key]={'up':up,'down':down,'remaining_up':budget,'remaining_down':budget,'ring':ring}
        selected[key]={'up':[],'down':[]};skipped[key]={'up':[],'down':[]}
    while True:
        pending=set();active=False
        for key,front in fronts.items():
            c=key[0];ps=locations.get('contig_by_pos',{}).get(c,{}).get(key[1],ordered[c])
            for side,step in [('up',-1),('down',1)]:
                chosen=selected[key][side]
                while len(chosen)<flank_n and front['remaining_'+side] and (front['ring'] or 0<=front[side]<len(ps)):
                    active=True;pos=ps[front[side]%len(ps)];state=status(c,pos)
                    if state=='unknown':pending.add((c,pos));break
                    if state=='unassessed':
                        skipped[key][side].append({'position':pos,'reason':'quality_unassessed'})
                        front['remaining_'+side]=0
                        break
                    if state=='hit':chosen.append(pos)
                    elif state in ('no_hit','unclassifiable_hit','excluded_short'):
                        skipped[key][side].append({'position':pos,'reason':state})
                    else:raise RuntimeError('Unusable flank search status: '+str(state))
                    front[side]+=step
                    front['remaining_'+side]-=1
        if pending:
            resolve(sorted(pending))
            if any(status(*key)=='unknown' for key in pending):
                raise RuntimeError('Flank search returned without complete evidence')
        elif not active:break
    for ctx in contexts.values():
        if ctx['chrom'] is None:continue
        key=(ctx['chrom'],ctx['block_start'],ctx['block_end'])
        ctx['flank_hit_policy']=FLANK_HIT_POLICY
        for side in ('up','down'):
            ctx[side+'_positions']=selected[key][side]
            ctx[side+'_skipped']=skipped[key][side]
            ctx[side+'_hit_genes']=len(selected[key][side])
            if any(x['reason']=='quality_unassessed' for x in skipped[key][side]):
                ctx['flank_assessment']='unassessed'
                reason='unassessed_'+side+'stream_flank_quality'
                if reason not in ctx['reasons']:ctx['reasons'].append(reason)
            elif len(selected[key][side])<flank_n:
                reason='insufficient_'+side+'stream_hit_genes'
                if reason not in ctx['reasons']:ctx['reasons'].append(reason)
    return contexts
