"""Vector, source-linked enrichment figures. Statistics live in the sidecar."""
import html,json,math,os,sys,textwrap
from pathlib import Path
from urllib.parse import quote
from functional_enrichment import NAMES, tsv, sha

def plot_namespace(ns,result,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans'],'font.size':7,'axes.labelsize':7,'xtick.labelsize':6.5,
        'ytick.labelsize':7,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.6,'savefig.facecolor':'white'})
    all_rows=result['tests'][ns]
    rows=sorted([r for r in all_rows if r['hgt_count']>0],key=lambda r:(r['q_value'],r['p_value'],-r['hgt_count'],r['term']))[:12]
    if not rows:return None
    out=Path(out);name='enrichment_'+ns;num=len(rows)
    height=max(100,38+num*10)/25.4
    fig,axes=plt.subplots(1,2,figsize=(183/25.4,height),sharey=True)
    fig.subplots_adjust(left=.41,right=.965,top=.83,bottom=.16,wspace=.32)
    a,b=axes;y=np.arange(num)
    hf=np.array([r['hgt_fraction']*100 for r in rows]);cf=np.array([r['core_fraction']*100 for r in rows])
    for yy,x1,x2 in zip(y,hf,cf):a.plot([x1,x2],[yy,yy],color='#CAD1D7',lw=1.2,zorder=1)
    a.scatter(cf,y,s=19,marker='s',color='#7A8690',label='CORE',zorder=3)
    a.scatter(hf,y,s=23,color='#197F83',label='HGT candidates',zorder=4)
    a.set_yticks(y);a.set_yticklabels(['\n'.join(textwrap.wrap(r['name']+' ['+r['term']+']',43)) for r in rows])
    a.set_xlabel('Annotated loci (%)');a.set_xlim(-2,min(104,max(max(hf),max(cf))*1.18+3))
    # Non-positive underflow is bounded at 1e-300 for the display only; raw P/Q are retained.
    qs=np.array([-math.log10(max(r['q_value'],1e-300)) for r in rows]);sig=np.array([r['significant'] for r in rows])
    sizes=np.array([15+4*r['hgt_count'] for r in rows])
    b.scatter(qs[~sig],y[~sig],s=sizes[~sig],facecolor='white',edgecolor='#7A8690',lw=.9)
    b.scatter(qs[sig],y[sig],s=sizes[sig],facecolor='#B77928',edgecolor='#B77928',lw=.9)
    b.axvline(-math.log10(.05),color='#A8AFB5',lw=.8,ls='--',zorder=0)
    b.set_xlabel('-log10(BH-adjusted P)');b.set_xlim(-.18,max(1.7,max(qs)*1.15+.1))
    for label,ax in zip('ab',axes):
        ax.set_ylim(num-.5,-.5);ax.grid(axis='x',color='#EBEEF0',lw=.5);ax.set_axisbelow(True)
        ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0,pad=7)
        ax.annotate(label,(0,1),xycoords='axes fraction',xytext=(0,32),textcoords='offset points',weight='bold',fontsize=9)
    a.legend(loc='lower left',bbox_to_anchor=(0,1.01),ncol=1,frameon=False,fontsize=6.5,handletextpad=.3,borderaxespad=0)
    b.set_title('Filled: FDR < 0.05\nPoint area: HGT locus count',fontsize=6.5,loc='left',pad=5)
    fig.suptitle(NAMES[ns]+' | HGT relative to CORE',x=.04,ha='left',fontsize=10,weight='bold',y=.975)
    first=rows[0]
    fig.text(.04,.025,f"Annotated loci: HGT {first['hgt_total']}/{first['hgt_all_loci']}; CORE {first['core_total']}/{first['core_all_loci']}.  "
             f"{len(all_rows)} terms tested; {sum(r['significant'] for r in all_rows)} at FDR < 0.05.",fontsize=6.5)
    fig.canvas.draw()
    # An invariant for every runtime, plus the external publication QA gate
    # when requested by the figure build (never a plotting dependency).
    boxes=[ax.get_position() for ax in axes]
    assert abs(boxes[0].y0-boxes[1].y0)<1e-8 and abs(boxes[0].height-boxes[1].height)<1e-8
    qa=os.environ.get('HGTSTART_FIGURE_QA_DIR')
    if qa:
        sys.path.insert(0,qa)
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig,json_out=str(out/(name+'.alignment.json')),
            overlay_svg=str(out/(name+'.alignment.svg')),tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=True,strict=True)
    fig.savefig(out/(name+'.pdf'))
    fig.savefig(out/(name+'.svg'))
    fig.savefig(out/(name+'.png'),dpi=300)
    plt.close(fig)
    points=[]
    for r,x in zip(rows,qs):
        for group in ('HGT','CORE'):
            prefix=group.lower();points.append(dict(figure=name,term=r['term'],name=r['name'],group=group,
                count=r[prefix+'_count'],denominator=r[prefix+'_total'],fraction=r[prefix+'_fraction'],
                q_value=r['q_value'],negative_log10_q=x,significant=r['significant'],
                loci=r[prefix+'_loci'],hgt_dot_area=15+4*r['hgt_count'],selection='Top 12 HGT-observed terms by adjusted P, P, count and ID; all tests retained.'))
    tsv(out/(name+'.points.tsv'),points,list(points[0]))
    return name

def _find_enrichment_dir(workdir):
    for rel in ('compare/functional_enrichment', 'Functional_enrichment'):
        cand = Path(workdir) / rel
        if cand.is_dir():
            return cand, rel
    return Path(workdir) / 'Functional_enrichment', 'Functional_enrichment'

def render(workdir,outdir):
    workdir=Path(workdir);out=Path(outdir)
    enr_dir, enr_rel = _find_enrichment_dir(workdir)
    source = enr_dir / 'enrichment.json'
    status = enr_dir / 'status.json'
    if status.exists() and json.loads(status.read_text()).get('status')!='DONE':
        return '<p>Functional enrichment is unavailable. Required verified annotation resources were not available; no significance was computed.</p>'
    if not source.exists():
        if status.exists():return '<p>Functional enrichment is unavailable. Required verified annotation resources were not available; no significance was computed.</p>'
        return ''
    r=json.loads(source.read_text())
    if r.get('status')!='DONE':raise ValueError('Incomplete enrichment')
    for relative,value in r.get('input_sha256',{}).items():
        target_p = workdir / relative
        if not target_p.is_file() and relative.startswith('Compare/'):
            alt_p = workdir / ('compare/' + relative[len('Compare/'):])
            if alt_p.is_file():
                target_p = alt_p
        if sha(target_p)!=value:raise ValueError('Enrichment input changed: '+relative)
    names=[]
    for ns in NAMES:
        name=plot_namespace(ns,r,out)
        if name:names.append((ns,name))
    cov=['<div class="scroll-table"><table><thead><tr><th>Annotation</th><th>HGT loci</th><th>CORE loci</th><th>Tests</th><th>FDR &lt; 0.05</th></tr></thead><tbody>']
    for ns in NAMES:
        c={x['cohort']:x for x in r['coverage'] if x['namespace']==ns}
        cov.append('<tr><td>%s</td><td>%s/%s</td><td>%s/%s</td><td>%d</td><td>%d</td></tr>'%(html.escape(NAMES[ns]),c['HGT']['annotated_loci'],c['HGT']['total_loci'],c['CORE']['annotated_loci'],c['CORE']['total_loci'],len(r['tests'][ns]),r['significant_terms'][ns]))
    cov.append('</tbody></table></div>')
    body=''.join(cov)
    for ns,status in r.get('namespace_status',{}).items():
        if status!='COMPLETE':
            body+='<p>'+html.escape(NAMES[ns])+': the pathway mapping cache is incomplete. No enrichment P values were computed for this namespace. Public KEGG cross-reference lookups may be retried when the KEGG service is reachable.</p>'
    method=' '.join(r['methods'].values())
    rel_to_out = os.path.relpath(enr_dir, out).replace(os.sep, '/')
    for ns,name in names:
        svg=(out/(name+'.svg')).read_text();svg=svg[svg.index('<svg'):]
        links=[(name+'.pdf','PDF'),(name+'.svg','SVG'),(name+'.points.tsv','Plot data (TSV)'),
               (rel_to_out+'/'+ns+'.tests.tsv','All enrichment tests'),
               (rel_to_out+'/term_genes.tsv','Contributing genes')]
        body+='<div class="enrichment-figure"><h3>'+html.escape(NAMES[ns])+'</h3>'+svg+'<div class="figure-downloads">'
        body+=' · '.join('<a download href="%s">%s</a>'%(quote(p,safe='/._-'),label) for p,label in links)+'</div>'
        body+='<details class="figure-notes"><summary>Methods and interpretation</summary><p>'+html.escape(method)+'</p><p>Point coordinates and exact counts are supplied for every displayed term. The contributor file links each term to coding loci and protein identifiers. Unfilled points are not significant; there is no forced enrichment.</p></details></div>'
    body+='<details class="figure-notes"><summary>Annotation coverage and provenance</summary><p>HGT and CORE proteins were searched together with the same Swiss-Prot index, accession map, DIAMOND and parameters. These enrichment annotations are a separate matched comparison; the main candidate table is unchanged.</p>'
    for f,label in [('annotation_coverage.tsv','Coverage'),('protein_annotations.tsv','Per-protein evidence'),('enrichment.json','Methods, resources and all results')]:
        body+='<a download href="'+quote(rel_to_out+'/'+f,safe='/._-')+'">'+label+'</a> '
    body+='</details>'
    return body
