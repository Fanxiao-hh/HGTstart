import {newickParser} from 'phylotree';
import {select, hierarchy, cluster, zoom, zoomIdentity} from 'd3';

const data = JSON.parse(document.getElementById('hgt-data').textContent);
const $ = id => document.getElementById(id);
const el = (tag, text, cls) => {const e=document.createElement(tag); if(text!=null)e.textContent=text; if(cls)e.className=cls; return e;};
const present = v => v != null && !['', 'NA', '.', 'None'].includes(String(v));
const state = {gene:null, root:null, selected:null, layout:'rect', scale:'length', font:12, spacing:22, fullLabels:false, nwk:'', dimensions:null};
const colours={query:'#c24134',inside:'#087f77',outside:'#8054b6',other:'#66758c'};
let viewer, layer, zoomer, previousFocus;

function openDialog(id) {
  previousFocus=document.activeElement;
  const d=$(id); d.hidden=false; d.setAttribute('aria-modal','true'); document.body.classList.add('modal-open');
  d.querySelector('button').focus();
}
function closeDialog(id) { $(id).hidden=true; document.body.classList.remove('modal-open'); if(previousFocus)previousFocus.focus(); }
for(const b of document.querySelectorAll('[data-close]'))b.onclick=()=>closeDialog(b.dataset.close);
document.addEventListener('keydown', e=>{
  if(e.key==='Escape'){for(const id of ['gene-dialog','tree-dialog'])if(!$(id).hidden)closeDialog(id);}
  if(e.key==='Tab'){
    const d=[...document.querySelectorAll('.modal:not([hidden])')][0]; if(!d)return;
    const items=[...d.querySelectorAll('button,input,select,a[href]')].filter(x=>!x.disabled);
    if(e.shiftKey&&document.activeElement===items[0]){e.preventDefault();items.at(-1).focus();}
    else if(!e.shiftKey&&document.activeElement===items.at(-1)){e.preventDefault();items[0].focus();}
  }
});

function linkValue(key,value){
  const f=document.createDocumentFragment();
  const terms = ['GOTerm','EGGNOGTerm','KEGGTerm','PfamTerm','PANTHERTerm','InterproscanTerm','SuperFamilyTerm','KO','DescriptionEvidence','KOEvidence'];
  if(terms.includes(key)&&present(value)){
    const ids=String(value).split(/;\s*/);
    for(let i=0;i<ids.length;i++){
      if(i)f.append(document.createTextNode('; '));
      const t=ids[i], id=t.trim().split(/\s/)[0]; let url=null;
      if(key==='KO'&&/^K\d{5}$/.test(id))url='https://www.kegg.jp/entry/ko:'+id;
      if(['DescriptionEvidence','KOEvidence'].includes(key)&&/^https:\/\//.test(t.trim()))url=t.trim();
      if(key==='KEGGTerm'&&/^[a-z0-9]+:[A-Za-z0-9_.-]+$/.test(id))url='https://www.kegg.jp/entry/'+id;
      if(key==='GOTerm'&&/^GO:\d+$/.test(id))url='https://amigo.geneontology.org/amigo/term/'+id;
      if(key==='InterproscanTerm'&&/^IPR\d+$/.test(id))url='https://www.ebi.ac.uk/interpro/entry/InterPro/'+id+'/';
      if(key==='PfamTerm'&&/^PF\d+$/.test(id))url='https://www.ebi.ac.uk/interpro/entry/pfam/'+id+'/';
      if(key==='SwissProtAccession')url='https://www.uniprot.org/uniprotkb/'+id+'/entry';
      if(url){const a=el('a',t);a.href=url;a.target='_blank';a.rel='noopener noreferrer';f.append(a);}else f.append(document.createTextNode(t));
    }
  } else if(present(value)&&key==='SwissProtAccession'){
    const a=el('a',value);a.href='https://www.uniprot.org/uniprotkb/'+encodeURIComponent(value)+'/entry';a.target='_blank';a.rel='noopener noreferrer';f.append(a);
  } else f.append(document.createTextNode(present(value)?String(value):'NA'));
  return f;
}

function details(gene){
  const r=data.rows.find(r=>r.Shortname===gene); if(!r)return;
  $('gene-title').textContent=gene;
  const dest=$('gene-content');dest.replaceChildren();
  const keys=[['Functional annotation', ['Description','DescriptionSource','DescriptionEvidence','SwissProtStatus','SwissProtAccession','OGFamily','FamilySource','EXFamilyStatus','EXEvidence','EGGNOGTerm','GOTerm','KEGGTerm','InterproscanTerm','PANTHERTerm','SuperFamilyTerm','PfamTerm','KO','KOSource','KOStatus','KOEvidence']],
    ['Direction, boundaries and dating', ['Role','DirectionScore','DirectionStatus','DirectionReason','INnode','OUTnode','INnodeAge','OUTnodeAge','RootStatus','RootScenarios','InformativeRoots','DirectionPreference','BoundaryExpansion','BoundaryStopReason','QueryBoundaryDepth','PartnerBoundaryDepth','timeHGT','DatingStatus','AgeBoundStatus','RecipientAgeCeiling(Mya)']],
    ['All result fields', Object.keys(r)]];
  const note=el('p','Annotations are read directly from HGT_final_info.txt. NA is retained when no supported mapping is available. KOStatus distinguishes direct gene mappings from Swiss-Prot homology transfers. Descriptions retain the source annotation, including uncharacterized proteins.','notice');dest.append(note);
  for(const [title,columns] of keys){
    const group=el('details');group.open=title==='Functional annotation';group.append(el('summary',title));
    const dl=el('dl',null,'detail-card');
    for(const k of columns){
      if(!(k in r))continue;
      dl.append(el('dt',k)); const dd=el('dd');
      const path=data.evidenceLinks[gene]?.[k];
      if(path){const a=el('a','Download '+k);a.href=path;a.download='';dd.append(a);}
      else dd.append(linkValue(k,r[k]));
      dd.dataset.field=k;dl.append(dd);
    }
    group.append(dl);dest.append(group);
  }
  openDialog('gene-dialog');
}
const fields=[['Shortname','Gene'],['_detail','Details'],['_tree','Tree'],['OGFamily','OGFamily'],['Description','Description'],['Role','Direction'],['RootStatus','Root status'],['SwissProtStatus','Swiss-Prot'],['EGGNOGTerm','eggNOG'],['GOTerm','GO'],['KEGGTerm','KEGG'],['KO','KO'],['AI(CHE)','AI (CHE)'],['hU(CHS)','hU (CHS)'],['hBL(CHBL)','hBL (CHBL)']];
const head=$('summary-head');for(const [k,label] of fields){const th=el('th',label);th.scope='col';if(k==='Shortname')th.className='sticky-gene';head.append(th);}
function summary(){
  const q=$('summary-search').value.toLowerCase(), filter=$('annotation-filter').value;
  const rows=data.rows.filter(r=>(Object.values(r).join(' ').toLowerCase().includes(q))&&(filter==='all'||(filter==='mapped'&&r.SwissProtStatus==='mapped_hit')||(filter==='missing'&&r.SwissProtStatus==='no_hit')));
  const body=$('summary-body');body.replaceChildren();
  for(const r of rows){
    const tr=el('tr');tr.dataset.gene=r.Shortname;
    for(const [k] of fields){
      const td=el('td');
      if(k==='Shortname'){td.className='sticky-gene';const b=el('button',r[k],'text-button');b.onclick=()=>details(r.Shortname);td.append(b);}
      else if(k==='_detail'||k==='_tree'){
        const b=el('button',k==='_detail'?'Details':'Open tree','small-button');b.dataset.action=k==='_detail'?'details':'tree';b.onclick=()=>k==='_detail'?details(r.Shortname):openTree(r.Shortname);td.append(b);
      }else if(k==='SwissProtStatus'){
        const accession=r.SwissProtAccession;
        const display=r.SwissProtDisplay||(r.SwissProtStatus==='mapped_hit'?(present(accession)?accession:'Mapped'):'-');
        if(present(accession)){
          const link=el('a',display);
          link.href='https://www.uniprot.org/uniprotkb/'+encodeURIComponent(accession)+'/entry';
          link.target='_blank';link.rel='noopener noreferrer';td.append(link);
        }else td.textContent=display;
        td.title=display;td.dataset.field=k;
      }else if(['GOTerm','KEGGTerm','EGGNOGTerm'].includes(k)&&present(r[k])){
        const n=String(r[k]).split(';').length;
        const text=k==='GOTerm'?`${n} GO terms`:String(r[k]).split(';')[0].split(/\s/)[0]+(n>1?` +${n-1}`:'');
        const b=el('button',text,'text-button annotation-value');b.title=r[k];b.dataset.field=k;b.onclick=()=>details(r.Shortname);td.append(b);
      }else{td.textContent=r[k]||'NA';td.title=r[k]||'NA';td.dataset.field=k;}
      tr.append(td);
    }
    body.append(tr);
  }
  $('row-count').textContent=`${rows.length} of ${data.rows.length} candidates`;
}
$('summary-search').oninput=summary;$('annotation-filter').onchange=summary;summary();

function assignTipRoles(root, row, entry){
  // Accessions can be shared by different taxa. Match the full saved tip label.
  const query=[entry?.query,row?.GeneNameOriginal,row?.GeneName,row?.['#GeneName']].find(present);
  const inside=new Set((row?.MSMH_IN||'').split(','));
  const outside=new Set((row?.MSMH_OUT||'').split(','));
  root.queryCount=0;
  // Assign once in Newick order, before focus, collapse or rotation changes the view.
  root.eachBefore(node=>{
    if(node.children)return;
    const name=nameOf(node);
    node.matchesQuery=!!query && name===query;
    if(node.matchesQuery){
      root.queryCount++;
      node.tipRole=root.queryCount===1?'query':'other';
    }else{
      node.tipRole=inside.has(name)?'inside':outside.has(name)?'outside':'other';
    }
  });
}
function queryNotice(count){
  if(count===0)return ' No exact query label was found. No tip is highlighted as the query.';
  if(count===1)return '';
  return ` The full query label occurs ${count} times. Red marks the first matching tip in this Newick file for display only. All copies are retained.`;
}
function nameOf(n){return n.data.name||'';}
function shortName(name){
  if(state.fullLabels)return name;
  const bits=name.split('--'),last=(bits.at(-1)||name).split('@@')[0];
  const match=last.match(/^(.*)\.([A-Z]{1,5}_?[A-Za-z0-9]+(?:\.\d+)?)$/);
  return match?match[1].replaceAll('_',' ')+' | '+match[2]:last.replaceAll('_',' ');
}
function parseTree(text){
  const parsed=newickParser(text);if(parsed.error||!parsed.json)throw Error(parsed.error||'Invalid Newick');
  const root=hierarchy(parsed.json);let counter=0;
  root.eachBefore(n=>{n.uid=++counter;n._childrenAll=n.children?[...n.children]:null;n.distance=(n.parent?n.parent.distance:0)+(n.parent?Math.max(0,+n.data.attribute||0):0);});
  assignTipRoles(root,data.rows.find(row=>row.Shortname===state.gene),data.trees[state.gene]);
  root.eachAfter(n=>{
    const kids=n._childrenAll;
    n.tipCount=kids?kids.reduce((s,x)=>s+x.tipCount,0):1;
    n.hasQuery=kids?kids.some(x=>x.hasQuery):n.matchesQuery;
    n.hasPartner=kids?kids.some(x=>x.hasPartner):n.tipRole==='outside';
    n.groups=kids?new Set(kids.flatMap(x=>[...x.groups])):new Set([nameOf(n).split('--')[0]||'Unclassified']);
    n.maxDistance=kids?Math.max(...kids.map(x=>x.maxDistance)):n.distance;
  });
  return root;
}
function walkAll(n,fn){fn(n);for(const c of n._childrenAll||[])walkAll(c,fn);}
function expandAll(){walkAll(state.root,n=>{n.children=n._childrenAll;});}
function focusQuery(){
  expandAll();walkAll(state.root,n=>{if(n.parent&&!n.hasQuery&&!n.hasPartner&&n.tipCount>=4)n.children=null;});
}
function toggleNode(n){if(n._childrenAll){n.children=n.children?null:n._childrenAll;render(true);}}
function nodeDescription(n){return n._childrenAll?`${n.tipCount} descendant tips; support: ${n.data.bootstrap_values||n.data.name||'not supplied'}; branch length: ${n.data.attribute||'0'}`:nameOf(n);}
function nodeLabel(n){return n._childrenAll&&!n.children?`${n.groups.size===1?[...n.groups][0]:'Mixed: '+[...n.groups].slice(0,2).join(' / ')+(n.groups.size>2?' / ...':'')} [${n.tipCount} tips]`:n._childrenAll?'':shortName(nameOf(n));}
function changeRoot(){
  const entry=data.trees[state.gene],i=+$('root-choice').value;
  state.nwk=i<0?entry.newick:entry.alternatives[i];state.root=parseTree(state.nwk);state.selected=null;
  const row=data.rows.find(r=>r.Shortname===state.gene);
  const chosen=i<0?'Saved analysis root':'Alternative root '+(i+1)+' — display only';
  $('root-note').textContent=`${chosen}. ${row.RootStatus==='mad_unique'?'Unique MAD root under the recorded window.':row.RootStatus==='mad_ambiguous'?`Root is ambiguous: ${row.RootScenarios} evaluated candidates.`:'No validated unique root recorded.'} Display controls do not recompute direction or dates.`+queryNotice(state.root.queryCount);
  focusQuery();render(false);fit();
}
function openTree(gene){
  state.gene=gene;state.selected=null;$('tree-title').textContent=gene;
  openDialog('tree-dialog');
  const entry=data.trees[gene];
  if(!entry||!entry.newick){$('tree-canvas').replaceChildren(el('p','No rooted tree is available for this candidate.'));return;}
  const choice=$('root-choice');choice.replaceChildren();choice.append(new Option('Saved analysis root','-1'));
  if(entry.alternatives.length>1)entry.alternatives.forEach((_,i)=>choice.append(new Option('Alternative '+(i+1),String(i))));
  choice.value='-1';choice.disabled=entry.alternatives.length<2;
  $('tree-canvas').replaceChildren();
  viewer=select('#tree-canvas').append('svg').attr('role','img').attr('aria-label','Interactive phylogenetic tree').attr('width','100%').attr('height','100%');
  layer=viewer.append('g');
  zoomer=zoom().extent(()=>[[0,0],[canvasWidth(),canvasHeight()]]).scaleExtent([0.02,30]).on('zoom',event=>layer.attr('transform',event.transform));
  viewer.call(zoomer).on('dblclick.zoom',null);
  try{changeRoot();}catch(error){$('tree-canvas').replaceChildren(el('p','Tree display error: '+error.message));throw error;}
}
function canvasWidth(){return $('tree-canvas').clientWidth||1100;}
function canvasHeight(){return $('tree-canvas').clientHeight||580;}
function render(preserveView){
  const root=state.root;if(!root)return;
  const visible=root.leaves().length, width=920,height=Math.max(260,visible*state.spacing);
  cluster().size([height,width]).separation(()=>1)(root);
  const denom=Math.max(root.maxDistance,1e-12);
  const radial=state.layout==='radial';
  root.each(n=>{
    n.px=state.scale==='length'?n.distance/denom*width:n.y;
    if(radial){const a=n.x/height*2*Math.PI-Math.PI/2,rad=n.px/2;n.angle=a;n.vx=Math.cos(a)*rad;n.vy=Math.sin(a)*rad;}
    else{n.vx=n.px;n.vy=n.x;}
  });
  layer.selectAll('*').remove();
  layer.selectAll('path.branch').data(root.links()).join('path').attr('class','branch').attr('d',d=>{
    if(!radial)return `M${d.source.vx},${d.source.vy}V${d.target.vy}H${d.target.vx}`;
    const r=d.source.px/2,angle=d.target.angle-d.source.angle;
    return `M${d.source.vx},${d.source.vy}A${r},${r} 0 ${Math.abs(angle)>Math.PI?1:0} ${angle>0?1:0} ${Math.cos(d.target.angle)*r},${Math.sin(d.target.angle)*r}L${d.target.vx},${d.target.vy}`;
  }).attr('stroke','#8498ad').attr('stroke-width',1.4).attr('fill','none');
  const nodes=layer.selectAll('g.tree-node').data(root.descendants()).join('g').attr('class','tree-node').attr('data-node',d=>d.uid).attr('transform',d=>`translate(${d.vx},${d.vy})`);
  nodes.append('circle').attr('r',d=>d._childrenAll&&!d.children?5:d.tipRole==='query'?4.4:2.8)
    .attr('fill',d=>d._childrenAll?(d.children?'#fff':'#385b78'):colours[d.tipRole]).attr('stroke',d=>d===state.selected?'#e39a24':'#67819a').attr('stroke-width',1.4)
    .attr('tabindex',0).attr('role','button').attr('aria-label',d=>nodeDescription(d))
    .on('click',(event,d)=>{event.stopPropagation();state.selected=d;$('node-status').textContent=nodeDescription(d);if(d._childrenAll)toggleNode(d);})
    .on('keydown',(event,d)=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();state.selected=d;toggleNode(d);}})
    .append('title').text(d=>nodeDescription(d));
  nodes.append('text').attr('x',7).attr('dy','.32em').attr('font-family','Arial,sans-serif').attr('font-size',state.font)
    .attr('font-weight',d=>!d._childrenAll&&d.tipRole!=='other'?650:400)
    .attr('fill',d=>d._childrenAll?'#385b78':colours[d.tipRole]).text(nodeLabel).append('title').text(nodeDescription);
  if($('show-support').checked)nodes.filter(d=>d._childrenAll&&d.children&&d.parent).append('text').attr('y',-6).attr('font-size',9).attr('fill','#68788b').text(d=>d.data.bootstrap_values||'');
  const visibleNodes=root.descendants();
  const minX=Math.min(...visibleNodes.map(n=>n.vx)),minY=Math.min(...visibleNodes.map(n=>n.vy));
  const maxX=Math.max(...visibleNodes.map(n=>n.vx+nodeLabel(n).length*state.font*.62+18)),maxY=Math.max(...visibleNodes.map(n=>n.vy));
  state.dimensions={x:minX-25,y:minY-25,w:maxX-minX+50,h:maxY-minY+50};
  $('tree-count').textContent=`${root.tipCount} tips · ${root.leaves().length} visible endpoints · ${root.descendants().filter(n=>n._childrenAll&&!n.children).length} collapsed clades`;
  if(!preserveView)viewer.call(zoomer.transform,zoomIdentity);
}
function fit(){const d=state.dimensions;if(!d)return;const w=canvasWidth(),h=canvasHeight();const k=Math.min((w-40)/d.w,(h-40)/d.h,1.5);viewer.call(zoomer.transform,zoomIdentity.translate((w-d.w*k)/2-d.x*k,(h-d.h*k)/2-d.y*k).scale(k));}
function download(name,content,mime){const url=URL.createObjectURL(new Blob([content],{type:mime}));const a=el('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
$('root-choice').onchange=changeRoot;
$('tree-layout').onchange=e=>{state.layout=e.target.value;render(false);fit();};
$('tree-scale').onchange=e=>{state.scale=e.target.value;render(false);fit();};
$('tree-font').oninput=e=>{state.font=+e.target.value;render(true);};
$('tree-spacing').oninput=e=>{state.spacing=+e.target.value;render(true);};
$('full-labels').onchange=e=>{state.fullLabels=e.target.checked;render(false);fit();};
$('show-support').onchange=()=>render(true);
$('tree-fit').onclick=fit;
$('tree-plus').onclick=()=>viewer.call(zoomer.scaleBy,1.4);
$('tree-minus').onclick=()=>viewer.call(zoomer.scaleBy,1/1.4);
$('tree-expand').onclick=()=>{expandAll();render(false);fit();};
$('tree-focus').onclick=()=>{focusQuery();render(false);fit();};
$('tree-rotate').onclick=()=>{const n=state.selected;if(n?._childrenAll){n._childrenAll.reverse();if(n.children)n.children=n._childrenAll;render(true);}else $('node-status').textContent='Select an internal node first.';};
$('tree-reset').onclick=()=>{$('root-choice').value='-1';changeRoot();};
function findTip(){
  const q=$('tip-search').value.toLowerCase();if(!q)return;let hit=null;
  walkAll(state.root,n=>{if(!hit&&!n._childrenAll&&nameOf(n).toLowerCase().includes(q))hit=n;});
  if(!hit){$('node-status').textContent='No matching tip.';return;}
  for(let n=hit.parent;n;n=n.parent)n.children=n._childrenAll;
  state.selected=hit;render(true);const k=1.1;
  viewer.call(zoomer.transform,zoomIdentity.translate(canvasWidth()/2-hit.vx*k,canvasHeight()/2-hit.vy*k).scale(k));
  $('node-status').textContent=nameOf(hit);
}
$('tree-find').onclick=findTip;$('tip-search').onkeydown=e=>{if(e.key==='Enter')findTip();};
$('tree-newick').onclick=()=>download(state.gene+'.view.newick',state.nwk,'text/plain');
$('tree-svg').onclick=()=>{
  const svg=viewer.node().cloneNode(true),d=state.dimensions;svg.setAttribute('xmlns','http://www.w3.org/2000/svg');svg.setAttribute('viewBox',`${d.x} ${d.y} ${d.w} ${d.h}`);svg.setAttribute('width',d.w);svg.setAttribute('height',d.h);svg.querySelector('g').removeAttribute('transform');
  download(state.gene+'.view.svg',new XMLSerializer().serializeToString(svg),'image/svg+xml');
};

// Scientific inputs remain immutable. The inspector only changes in-memory layout.
window.HGTReport={data,details,openTree,parseTree,get state(){return state;},fit};
