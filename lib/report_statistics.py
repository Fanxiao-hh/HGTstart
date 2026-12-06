"""Exploratory gene-level pairwise comparisons; no invented missing values."""
import itertools
import math

NOTE = ('Points and displayed n count protein IDs (MMSH: unique outside homologs). Where the locus map is present, tests average transcript isoforms per physical locus; loci shared across cohorts are excluded from tests. Two-sided tests, Holm adjustment across all estimable pairs within each feature; '
        'alpha=0.05. Different letters indicate a rejected pairwise null; shared letters '
        'mean not rejected, not equivalence. n<3: no test. Exploratory comparisons do not '
        'correct for phylogenetic dependence. Reused outside homologs are counted once; '
        'matched query values are averaged per outside homolog for paired tests.')

def finite(values):
    return [float(x) for x in values if math.isfinite(float(x))]

def pairwise(groups, paired=None):
    from scipy.stats import mannwhitneyu, wilcoxon
    groups={k:finite(v) for k,v in groups.items() if v}
    rows=[]
    for a,b in itertools.combinations(groups,2):
        x,y=groups[a],groups[b]; method='Mann-Whitney U'; p=None
        if paired is not None and frozenset((a,b)) in paired:
            pairs=paired[frozenset((a,b))]
            x=[v[0] for v in pairs];y=[v[1] for v in pairs];method='Wilcoxon signed-rank'
        if min(len(x),len(y))>=3:
            if method.startswith('Wilcoxon'):
                p=1.0 if all(u==v for u,v in zip(x,y)) else float(wilcoxon(x,y,alternative='two-sided').pvalue)
            else:p=float(mannwhitneyu(x,y,alternative='two-sided').pvalue)
        rows.append({'a':a,'b':b,'n_a':len(x),'n_b':len(y),'method':method,'p':p,'p_holm':None})
    valid=sorted((r for r in rows if r['p'] is not None),key=lambda r:r['p'])
    previous=0.0
    for i,r in enumerate(valid):
        previous=max(previous,min(1.0,(len(valid)-i)*r['p']));r['p_holm']=previous
    # Exact maximal cliques of the non-rejection graph, small report cohorts only.
    eligible=[g for g in groups if all(r['p_holm'] is not None for r in rows if g in (r['a'],r['b']))]
    nonsig={frozenset((r['a'],r['b'])) for r in rows if r['p_holm'] is not None and r['p_holm']>=.05}
    cliques=[]
    for size in range(len(eligible),0,-1):
        for subset in itertools.combinations(eligible,size):
            s=set(subset)
            if all(frozenset(p) in nonsig for p in itertools.combinations(s,2)) and not any(s<=c for c in cliques):cliques.append(s)
    letters={g:'' for g in groups}
    for i,c in enumerate(cliques):
        for g in c:letters[g]+=chr(97+i)
    if len(groups)<2:letters={g:'' for g in groups}
    return rows,letters

def describe(rows):
    return '; '.join('%s/%s: %s, n=%d/%d, Holm p=%s' %
        (r['a'],r['b'],r['method'],r['n_a'],r['n_b'],
         'not tested' if r['p_holm'] is None else '%.3g'%r['p_holm']) for r in rows)
