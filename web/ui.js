'use strict';
const $ = id => document.getElementById(id);
const paths = {
  live:'M2 12h4l4-9 4 18 4-9h4',
  alignments:'M3 5h18M3 12h18M3 19h18M8 3v4M14 10v4M10 17v4',
  experiments:'M9 3h6M10 3v7L4 19q-1 2 2 2h12q3 0 2-2l-6-9V3M8 14h8',
  down:'M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5',
  play:'M6 4l13 8-13 8z', next:'M9 6l6 6-6 6',prev:'M15 6l-6 6 6 6'
};
function icon(k) {
  return `<svg width="17" height="17" viewBox="0 0 24 24" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" stroke-width="1.8" fill="${k==='play'?'currentColor':'none'}" aria-hidden="true"><path d="${paths[k]}"/></svg>`;
}
const pages = {
  live:['Live Analysis','Live COX1 analysis','Choose from 87 distinct COX1 sequences in three species and inspect BLASTN hits.'],
  alignments:['Sequence Alignments','Sequence alignments','Explore matches, substitutions and gaps in global and local alignments.'],
  experiments:['Experiments','Parameter experiments','Change one setting at a time and compare the results across your selected samples.']
};
const names={human:'Human',chimpanzee:'Chimpanzee',gorilla:'Gorilla'};
const view = {sample:'0',chart:'global',mode:'global',offset:0,experiment:'global',sweep:'gap'};
let data, results=[], activePair=0;
const pairLabel=r=>r.inputs.map(s=>names[s.group]).join(' – ');
const trio=()=>results.length===3;
const selectedInputs=()=>trio()?[...results[0].inputs,results[1].inputs[1]]:data.inputs;
const pairColors=['#6249cc','#118775','#cb6824'];

function comparisonTable(pairs,active){
  const rows=pairs.map((r,i)=>{
    const h=r.hits[0];
    const values=[pct(r.global.identity_percent,3),pct(r.local.identity_percent,3),pct(h?.identity_percent,3),r.global.gap_columns,r.global.mismatches];
    return `<tr class="${active===i?'chosen':''}" data-pick="${i}">
      <td><button type="button" aria-pressed="${active===i}"><i class="dot" style="background:${pairColors[i]}"></i>${pairLabel(r)}</button></td>
      ${values.map(v=>`<td>${v}</td>`).join('')}<td>${r.blastError?'Error':r.hits.length}</td></tr>`;
  }).join('');
  const columns=['Global identity','Local identity','BLASTN identity','Global gaps','Mismatches'];
  return panel('All three comparisons',downloadButton('all','Summary CSV'),
    `<div class="scroll comparison"><table><thead><tr><th>Pair · select for details</th>${columns.map(k=>`<th>${k}</th>`).join('')}<th>HSPs</th></tr></thead><tbody>${rows}</tbody></table></div>`);
}
function pairPicker(){
  if(!trio())return '';
  return `<div class="segment pairPicker" aria-label="Alignment pair">${results.map((r,i)=>`<button type="button" data-pick="${i}" class="${i===activePair?'on':''}" aria-pressed="${i===activePair}">${pairLabel(r)}</button>`).join('')}</div>`;
}
function tab() {
  const hash = location.hash.slice(1);
  // Keep existing demo bookmarks working.
  const aliases = {sources:'live',overview:'live',blast:'live',genel:'live', hizalama:'alignments', deney:'experiments'};
  if (Object.hasOwn(aliases, hash)) return aliases[hash];
  return Object.hasOwn(pages, hash) ? hash : 'live';
}
const num = (n,d=2) => n==='' || n==null ? '—' : (+n).toFixed(d);
const pct = (n,d=2) => n==='' || n==null ? '—' : num(n,d)+'%';
const escapeHTML = s => String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const sampleName = i => liveDemo.name(data.inputs[i].id);
const downloadButton = (id,title) => `<button class="textLink" data-save="${id}">${icon('down')}${title}</button>`;
function segment(field,values) {
  return `<div class="segment">${Object.entries(values).map(([k,v])=>`<button data-field="${field}" data-value="${k}" aria-pressed="${view[field]===k}" class="${view[field]===k?'on':''}">${v}</button>`).join('')}</div>`;
}
const modes = {global:'Global',local:'Local'};
function panel(title,controls,body) {
  return `<section class="panel"><div class="panelTitle"><h2>${title}</h2><div class="tools">${controls}</div></div>${body}</section>`;
}
function metrics(items) {
  return '<div class="metrics">'+Object.entries(items).map(([k,v])=>`<div class="metric">${k}<b>${v}</b></div>`).join('')+'</div>';
}
function table(headers,rows,highlight=-1) {
  return `<div class="scroll"><table><thead><tr>${headers.map(h=>'<th>'+h+'</th>').join('')}</tr></thead><tbody>${rows.map((row,i)=>`<tr class="${i===highlight?'chosen':''}">${row.map(t=>'<td>'+escapeHTML(t)+'</td>').join('')}</tr>`).join('')}</tbody></table></div>`;
}
function animals() {
  return `<div class="species ${trio()?'three':''}">`+selectedInputs().map((r,i)=>`<article class="animal ${r.group}">
    <h2>${trio()?'':(i?'Subject · ':'Query · ')}${names[r.group]}</h2><em>${escapeHTML(liveDemo.source(r.id).organism)}</em>
    <span class="ref" title="${escapeHTML(r.id)}">${escapeHTML(trio()?liveDemo.name(r.id).split(' · ')[1]:r.id)}</span>
    <div class="facts"><span><b>${r.length}</b> bp</span><span><b>${pct(r.gc)}</b> GC</span></div>
    <div class="portrait"><svg viewBox="0 0 190 160" aria-hidden="true"><use href="/portraits.svg#${r.group}"/></svg></div>
  </article>`).join('')+'</div>';
}
function chart() {
  if(trio()){
    const bars=results.map((r,i)=>{
      const val=(view.chart==='blast'?r.hits[0]:r[view.chart])?.identity_percent;
      return `<div class="bar"><div class="row">${pairLabel(r)}<b>${pct(val,3)}</b></div>
        <div class="track"><div style="width:${val??0}%;background:${pairColors[i]}"></div></div></div>`;
    }).join('');
    return panel('Sequence identity',segment('chart',{...modes,blast:'BLASTN'}),'<div class="chart">'+bars+'</div>');
  }
  const bars=[data.global,data.local,data.hits[0]].map((r,i)=>{
    const val=r?.identity_percent;
    return `<div class="bar"><div class="row">${['Global','Local','BLASTN · top HSP'][i]}<b>${pct(val,3)}</b></div>
      <div class="track"><div style="width:${val??0}%"></div></div></div>`;
  }).join('');
  return panel('Sequence identity','<span class="tag">Selected pair</span>','<div class="chart">'+bars+'</div>'+
    (data.hits.length?'':'<p class="tiny">'+(data.blastError?'BLASTN unavailable.':'No BLASTN hits.')+'</p>'));
}
function donut() {
  const r=selectedInputs()[view.sample];
  const bases=[['A','Adenine',r.counts.A,'#7057df'],['T','Thymine',r.counts.T,'#2db49e'],['G','Guanine',r.counts.G,'#f2aa57'],['C','Cytosine',r.counts.C,'#6b9ce3']];
  let pos=0;
  const arcs=bases.map(([,,n,color])=>{
    const len=n*100/r.length;
    const item=`<circle cx="50" cy="50" r="42" stroke="${color}" pathLength="100" stroke-width="13" fill="none" stroke-dasharray="${len-.5} ${100.5-len}" stroke-dashoffset="${-pos}"/>`;
    pos+=len;
    return item;
  }).join('');
  const legend=bases.map(([a,b,n,color])=>`<div class="row" title="${pct(n*100/r.length)}"><i class="dot" style="background:${color}"></i>${a}<span class="dim">${b}</span><b>${+n}</b></div>`).join('');
  return panel('Base composition',segment('sample',trio()?Object.values(names):['Query','Subject']),`<div class="donutBox"><div class="donut"><svg viewBox="0 0 100 100">${arcs}</svg><div class="center"><strong>${pct(r.gc)}</strong>GC content</div></div><div class="legend">${legend}</div></div>`);
}
function sequence(full) {
  const a=data[view.mode];
  const len=a.Query.length, size=window.innerWidth<=680?Math.max(10,Math.min(30,Math.floor((window.innerWidth*0.93-136)/14))):window.innerWidth<1230?36:60;
  const start=Math.floor(Math.min(view.offset,len-1)/size)*size, end=Math.min(start+size,len);
  const nums=[],q=[],s=[];
  for(let i=start;i<end;i++){
    const x=a.Query[i], y=a.Subject[i];
    const css=x===y?'':(x==='-'||y==='-'?'gap':'diff');
    nums.push(`<span class="num">${(i+1)%10===0||i===start?i+1:''}</span>`);
    const base=v=>`<span title="Column ${i+1} · ${x} / ${y}" class="${css}">${v}</span>`;
    q.push(base(x));s.push(base(y));
  }
  const line=(title,row)=>`<div>${title}</div><div class="bases" style="--count:${size}">${row.join('')}</div>`;
  const details=metrics({'Identity':pct(a.identity_percent,4),'Score':+num(a.alignment_score,5),'Matches':+a.matches,'Mismatches':+a.mismatches,'Gap columns':+a.gap_columns,'Gap openings':+a.gap_openings});
  const role=i=>`<span title="${escapeHTML(data.inputs[i].id)}">${i?'Subject':'Query'}<small>${names[data.inputs[i].group]}</small></span>`;
  const body=`<div class="seq">${line('<small>Column</small>',nums)}${line(role(0),q)}${line(role(1),s)}</div>
    <div class="row seqFoot tiny"><div><span class="key">Mismatch</span><span class="key" style="--key:#eae3ff">Gap</span></div>
    <div class="pager">${start+1}–${end} / ${len}<button data-move="${start-size}" aria-label="Previous columns" ${start===0?'disabled':''}>${icon('prev')}</button><button data-move="${end}" aria-label="Next columns" ${end===len?'disabled':''}>${icon('next')}</button></div></div>`;
  const pair=`<p class="pairNames"><strong>Query</strong> ${escapeHTML(sampleName(0))} <strong>Subject</strong> ${escapeHTML(sampleName(1))}</p>`;
  const top=panel('Sequence alignment',segment('mode',modes),pairPicker()+pair+(full?details:'')+body);
  if(!full) return top;
  const d=a.summary;
  return top+panel(escapeHTML(a.algorithm_name),downloadButton(view.mode,'Download alignment'),
    table(['Sample','Sequence length','Start','End','Coverage'],['query','subject'].map((k,i)=>[sampleName(i),a[k+'_length'],a[k+'_start'],a[k+'_end'],pct(a[k+'_coverage_percent'],4)]))
    +metrics({'Substitutions':+d.substitution_count,'Insertions':+d.insertion_count,'Deletions':+d.deletion_count,'Total differences':+d.total_differences})
    +'<p>Differences are relative to the first sequence. Each gap column counts separately.</p>');
}

function blastDetails(){
  const h=data.hits, r=h[0];
  const summary=r?metrics({'Identity':pct(r.identity_percent,4),'Bit score':r.bit_score,'E-value':r.evalue,
    'Query coverage':pct(r.query_coverage_percent),'Subject coverage':pct(r.subject_coverage_percent),'HSP count':h.length})
    :'<p>'+escapeHTML(data.blastError||'No hits. Try a smaller word size or a less restrictive E-value threshold.')+'</p>';
  const rows=h.map((x,i)=>[i===0?'✓ Selected':i+1,x.alignment_length,pct(x.identity_percent,4),x.matches,x.mismatches,
    x.gap_columns,x.bit_score,x.evalue,x.raw_score,x.query_start+'–'+x.query_end,x.subject_start+'–'+x.subject_end]);
  const note=!r?'':`<p class="fine">The highest-scoring HSP differs from the local alignment by <b>${num(Math.abs(r.identity_percent-data.local.identity_percent),6)} percentage points</b> in identity.</p>`;
  return panel('BLASTN · '+pairLabel(data),h.length?downloadButton('hits','Download TSV'):'',
    summary+(r?table(['HSP','Length','Identity','Matches','Mismatches','Gaps','Bit score','E-value','Raw score','Query range','Subject range'],rows,0):'')+note+
    '<details class="fold"><summary>BLASTN parameters</summary>'+table(['Parameter','Value'],Object.entries(data.blastOptions))+'</details>');
}

function composition(){
  return animals()+'<details id="composition" class="panel fold"><summary>Base composition and identity charts</summary><div class="grid">'+donut()+chart()+'</div></details>';
}

function applyResult(batch,index){
  results=batch;
  activePair=index;
  data=batch[index];
  if(data && view.sample>=selectedInputs().length)view.sample='0';
  view.offset=0;
  if(data){
    const opened=$('composition')?.open;
    $('sampleSummary').innerHTML=composition();
    $('composition').open=!!opened;
    $('liveBlast').innerHTML=blastDetails();
  }
  showPairTab();
}
function showPairTab(){
  const k=tab();
  $('export').disabled=!data;
  if($('livePanels'))$('livePanels').hidden=k!=='live'||!data;
  $('pairTab').hidden=k==='live'||!data;
  $('source').textContent=data?selectedInputs().map(s=>liveDemo.name(s.id)).join(' × '):'';
  if(!data||k==='live'){$('pairTab').replaceChildren();return;}
  $('pairTab').innerHTML=k==='alignments'?sequence(true):experiments.render();
}
function render(){
  const k=tab();
  document.querySelector('h1').textContent=pages[k][1];
  $('subtitle').textContent=pages[k][2];
  $('tabs').innerHTML=Object.entries(pages).map(([id,[title]])=>`<a href="#${id}" ${id===k?'aria-current="page" class="active"':''}>${icon(id)}${title}</a>`).join('');
  liveDemo.mount();
  showPairTab();
}

function methodRows(){
  return [data.global,data.local,data.hits[0]].flatMap((r,i)=>r?[{
    method:['Global','Local','BLASTN'][i],identity_percent:r.identity_percent,alignment_length:r.alignment_length,
    matches:r.matches,mismatches:r.mismatches,gap_columns:r.gap_columns,
    query_coverage_percent:r.query_coverage_percent,subject_coverage_percent:r.subject_coverage_percent
  }]:[]);
}
function saveBlob(blob,filename){
  const url=URL.createObjectURL(blob);
  const a=document.createElement('a');
  a.href=url;a.download=filename;a.click();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
}
function save(id){
  if(!data)return;
  const p=data.settings;
  const combined=trio()&&['all','allExperiments','plot'].includes(id);
  const prefix=(combined?`COX1_three_species_${p.window}_`:`${p.a}_vs_${p.b}_${p.window}_`).replace(/[^a-zA-Z0-9_.-]/g,'_');
  if(id==='trialCSV'){experiments.saveCSV();return;}
  if(id==='plot'){
    const svg=$('experimentPlot');
    const img=new Image(), canvas=document.createElement('canvas');
    canvas.width=svg.width.baseVal.value*2;canvas.height=svg.height.baseVal.value*2;
    img.onload=()=>{
      canvas.getContext('2d').drawImage(img,0,0,canvas.width,canvas.height);
      canvas.toBlob(b=>saveBlob(b,prefix+mode+'.png'));
    };
    const mode=experiments.fileTag();
    img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(new XMLSerializer().serializeToString(svg));
    return;
  }
  if(id==='global'||id==='local'){
    const r=data[id];
    const lines=[r.algorithm_name,`Query   ${p.a}  ${r.query_start}–${r.query_end}`,`Subject ${p.b}  ${r.subject_start}–${r.subject_end}`,
      `Region ${p.window}   Match ${p.match}   Mismatch ${p.mismatch}   Gap ${p.gap}`,
      `Identity ${pct(r.identity_percent,6)}   Score ${+num(r.alignment_score,5)}`];
    for(let i=0;i<r.Query.length;i+=60){
      const a=r.Query.slice(i,i+60),b=r.Subject.slice(i,i+60);
      const marker=[...a].map((x,j)=>x===b[j]?'|':x==='-'||b[j]==='-'?' ':'.').join('');
      lines.push('',`Columns ${i+1}–${i+a.length}`,'Query   '+a,'        '+marker,'Subject '+b);
    }
    saveBlob(new Blob([lines.join('\n')],{type:'text/plain;charset=utf-8'}),prefix+id+'.txt');
    return;
  }
  const sources={
    all:()=>results.map(r=>({query:r.settings.a,subject:r.settings.b,
      global_identity:r.global.identity_percent,local_identity:r.local.identity_percent,
      blast_identity:r.hits[0]?.identity_percent??'',global_gaps:r.global.gap_columns,
      global_mismatches:r.global.mismatches,hsps:r.blastError?'':r.hits.length,blast_error:r.blastError??''})),
    allExperiments:()=>results.flatMap(r=>r.experiments),
    inputs:()=>data.inputs.map(({id,group,length,gc,counts})=>({id,group,length,gc_percent:gc,...counts})),
    methods:methodRows,
    alignments:()=>[data.global,data.local].map(({Query,Subject,summary,...row})=>({...row,...summary})),
    differences:()=>data.differences,
    experiments:()=>data.experiments,
    hits:()=>data.hits
  };
  const rows=sources[id]();
  const keys=rows.length?Object.keys(rows[0]):['species_1','species_2','alignment_method','alignment_position','species_1_sequence_position','species_2_sequence_position','species_1_nucleotide','species_2_nucleotide','difference_type'];
  const tsv=id==='hits', sep=tsv?'\t':',';
  const settings={...(combined?{}:{query:p.a,subject:p.b}),region:p.window,match:p.match,mismatch:p.mismatch,selected_gap:p.gap,word_size:p.word,evalue_threshold:p.evalue};
  const clean=v=>/[",\r\n\t]/.test(String(v))?'"'+String(v).replaceAll('"','""')+'"':String(v);
  const lines=[[...Object.keys(settings),...keys],...rows.map(row=>[...Object.values(settings),...keys.map(k=>row[k])])];
  saveBlob(new Blob([lines.map(row=>row.map(clean).join(sep)).join('\r\n')+'\r\n'],{type:tsv?'text/tab-separated-values':'text/csv'}),prefix+id+(tsv?'.tsv':'.csv'));
}
function downloads(){
  if(!data)return;
  const files={inputs:'Base composition · CSV',alignments:'Alignment summary · CSV',global:'Global alignment · TXT',local:'Local alignment · TXT',differences:'Nucleotide differences · CSV',methods:'Method comparison · CSV',experiments:'Gap penalty experiments · CSV'};
  if(data.hits.length)files.hits='BLASTN segments · TSV';
  $('files').innerHTML=(trio()?'<h3>All three pairs</h3>'+downloadButton('all','Comparison summary · CSV')+downloadButton('allExperiments','All gap trials · CSV')+'<h3>Selected pair</h3>':'')+`<p>${escapeHTML(sampleName(0))} × ${escapeHTML(sampleName(1))}</p>`+
    Object.entries(files).map(([k,v])=>downloadButton(k,v)).join('');
  $('files').innerHTML+='<h3>Study data</h3><a href="/study/records.csv" download class="row">Source records and checks · CSV'+icon('down')+'</a><a href="/study/COX1.fasta" download class="row">All 87 COX1 sequences · FASTA'+icon('down')+'</a>';
  document.querySelector('dialog').showModal();
}
$('export').innerHTML=icon('down')+'Export';
$('export').onclick=downloads;
$('close').onclick=()=>document.querySelector('dialog').close();
document.addEventListener('click',e=>{
  const row=e.target.closest('[data-pick]');
  if(row && data)liveDemo.selectPair(+row.dataset.pick);
});
$('content').addEventListener('click',e=>{
  const b=e.target.closest('[data-save]');
  if(b)save(b.dataset.save);
  const control=e.target.closest('#composition [data-field]');
  if(control){
    const {field,value}=control.dataset;
    view[field]=value;
    $('composition').querySelector('.grid').innerHTML=donut()+chart();
    $('composition').querySelector('[data-field="'+field+'"].on').focus({preventScroll:true});
  }
});
$('files').onclick=e=>{
  const b=e.target.closest('[data-save]');
  if(b)save(b.dataset.save);
};
$('pairTab').onclick=e=>{
  const b=e.target.closest('button');
  if(b?.dataset.retry){experiments.retry();return;}
  if(!b||b.closest('[data-pick]'))return;
  const {field,value,move}=b.dataset;
  if(b.dataset.save){save(b.dataset.save);return;}
  if(field){
    view[field]=value;
    if(field==='mode')view.offset=0;
  }else if(move!=null)view.offset=+move;
  showPairTab();
  if(field)$('pairTab').querySelector('[data-field="'+field+'"].on')?.focus({preventScroll:true});
};
window.addEventListener('hashchange',()=>{render();window.scrollTo(0,0)});
let resize;
window.addEventListener('resize',()=>{
  clearTimeout(resize);
  resize=setTimeout(showPairTab,130);
});
render();
