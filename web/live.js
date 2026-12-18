'use strict';
// One persistent form and one applied comparison for all tabs.
const liveDemo = (() => {
  const root = document.createElement('div');
  root.id = 'live';
  const node = id => root.querySelector('#'+id);
  let samples, auth, current, previous, timer, revision=0;
  let triple=true, active=0, batch=[];
  const historyByMode=new Map();
  const startIds={human:'AP008299.1',chimpanzee:'HM068570.1',gorilla:'KF914214.1'};
  const defaults = {match:2,mismatch:-1,gap:-2,word:11,evalue:10};
  const field = (id,label,lo,hi,step='any') =>
    `<label>${label}<input type="number" name="${id}" min="${lo}" max="${hi}" step="${step}" required value="${defaults[id]}"></label>`;
  const option = s => `<option value="${escapeHTML(s.id)}">${names[s.group]} · ${escapeHTML(s.id)}</option>`;
  const name = id => {
    const s=samples.find(item=>item.id===id);
    return names[s.group]+' · '+(s.id);
  };
  const source=id=>samples.find(s=>s.id===id);
  const supplement='/study/Jackson2020_SupplementaryMaterial.pdf';
  const paper='https://pubmed.ncbi.nlm.nih.gov/33196455/';
  const link=(href,label)=>`<a class="textLink" href="${escapeHTML(href)}" target="_blank" rel="noopener">${escapeHTML(label)} ↗</a>`;
  function sourceRow(input){
    const s=source(input.id);
    const pageLink=supplement+'#page='+s.page+'&search='+s.published_id;
    // The excerpt shows three source rows in a 43.2-point slice of the PDF.
    const offset=(s.row_top-s.excerpt_top)*100/43.2;
    const height=(s.row_bottom-s.row_top)*100/43.2;
    return `<div class="sourceRecord" data-accession="${s.id}">
      <span>${names[s.group]}</span>
      ${link(s.source,s.id)}
      <span class="intervalText">${s.start}–${s.start+input.length-1}</span>
      <span class="citation">
        ${link(pageLink,'p. '+s.page+' · row '+s.page_row)}
        <span class="excerpt" style="--offset:${offset}%;--height:${height}%">
          <img src="/study/page${s.page}.png" alt="${s.published_id}, ${s.genome_bp} bp, ${s.published_date}" style="transform:translateY(-${s.excerpt_top*100/842}%)">
        </span>
      </span>
    </div>`;
  }
  function formHTML(){
    const bySpecies=Object.keys(names).map(group=>[group,samples.filter(s=>s.group===group)]);
    const groups=bySpecies.map(([g,list])=>`<optgroup label="${names[g]} (${list.length})">${list.map(option).join('')}</optgroup>`).join('');
    return `<form id="liveForm" class="panel">
      <div class="modeRow">
        <div class="segment" role="group" aria-label="Comparison mode">
          <button type="button" data-mode="trio" aria-pressed="true" class="on">Three-species comparison</button>
          <button type="button" data-mode="pair" aria-pressed="false">Pairwise comparison</button>
        </div>
        <span class="fine" id="modeHelp">Choose one sample per species to compare all three pairs.</span>
      </div>
      <div class="pairFields triple">
        ${bySpecies.map(([g,list])=>`<label class="trioOnly">${names[g]} (${list.length})<select name="${g}">${list.map(s=>`<option value="${s.id}">${s.id}</option>`).join('')}</select></label>`).join('')}
        <label class="pairOnly">Query<select name="a">${groups}</select></label>
        <label class="pairOnly">Subject<select name="b">${groups}</select></label>
        <label>COX1 region<select name="window"><option value="full">Full interval</option><option value="651">First 651 bp</option><option value="1500">First 1,500 bp</option></select></label>
      </div>
      <div class="scoreFields">
        <fieldset><legend>Global &amp; local alignment</legend>
          ${field('match','Match',0.01,100)}${field('mismatch','Mismatch',-100,0)}${field('gap','Gap penalty',-100,-0.01)}
        </fieldset>
        <fieldset><legend>BLASTn</legend>${field('word','Word size',4,100,1)}${field('evalue','E-value threshold',1e-300,1e6)}</fieldset>
        <button type="submit" class="primary">${icon('play')}Run comparison</button>
      </div>
      <div class="liveTools"><label><input id="autoRun" type="checkbox" checked> Auto-run</label>
        <button type="button" id="resetLive">Reset</button><span role="status" id="state"></span></div>
      <details id="guide"><summary>How do the settings affect the results?</summary>
        <p>Match rewards identical bases. Mismatch and gap scores subtract points. A more negative gap score makes each gap column more expensive. These three settings update both alignments.</p>
        <p>Word size sets the length of the initial exact BLASTn match. A smaller E-value threshold filters out weaker segments. These two settings only affect BLASTn. Try changing word size from 11 to 17, then reset and change the gap from −2 to −4.</p>
        <p>Every tab uses the same samples and region. Each pair is aligned separately.</p>
      </details></form>
      <div id="livePanels" hidden><div id="sampleSummary"></div><div id="allPairs"></div><div class="duo"><div class="panel" id="pairResult">Calculating the selected pair…</div>
      <div class="panel" id="research"></div></div>
      <div id="liveBlast"></div><div id="details"></div></div>`;
  }
  function configureMode(){
    const form=node('liveForm');
    form.querySelector('.pairFields').classList.toggle('triple',triple);
    form.querySelectorAll('.trioOnly,.pairOnly').forEach(label=>{
      label.hidden=label.classList.contains('trioOnly')!==triple;
      const select=label.querySelector('select');
      if(select)select.disabled=label.hidden;
    });
    form.querySelectorAll('[data-mode]').forEach(b=>{
      const on=(b.dataset.mode==='trio')===triple;
      b.setAttribute('aria-pressed',on);b.classList.toggle('on',on);
    });
    node('modeHelp').textContent=triple?'Choose one sample per species to compare all three pairs.':'Choose two samples from the same or different species.';
    form.querySelector('button[type=submit]').innerHTML=icon('play')+(triple?'Run all pairs':'Run comparison');
  }
  function read(){
    const form=node('liveForm'), fields=form.elements;
    const options={window:fields.window.value};
    for(const key of Object.keys(defaults)) options[key]=Number(fields[key].value);
    const pairs=triple?[['human','chimpanzee'],['human','gorilla'],['chimpanzee','gorilla']]:[['a','b']];
    const id=key=>fields[key].value;
    return pairs.map(([a,b])=>({...options,a:id(a),b:id(b)}));
  }
  const windowName = q => q.window==='full'?'Full interval':'First '+q.window+' bp';
  const scoring = q => `Match ${q.match} · Mismatch ${q.mismatch} · Gap ${q.gap}`;
  const describe = q => escapeHTML([name(q.a)+' × '+name(q.b),windowName(q),scoring(q),'Word '+q.word,'E ≤ '+q.evalue].join(' · '));
  function status(message, error=false){
    node('state').textContent=message;
    node('state').classList.toggle('warning',error);
  }
  async function post(path, values){
    const response=await fetch('/api/'+path,{method:'POST',headers:{'X-COX1-Token':auth,'Content-Type':'application/json'},body:JSON.stringify(values)});
    const data=await response.json();
    if(!response.ok)throw Error(data.error || 'Unable to calculate results.');
    return data;
  }
  function plot(label,value,old){
    const peak=Math.max(value??0,old??0,1);
    const unit=10**Math.floor(Math.log10(peak));
    const max=peak<=5?5:Math.ceil(peak/(unit/2))*(unit/2);
    const bar=(n,cls)=>`<div class="barLine ${cls}"><span style="width:${100*n/max}%"></span></div>`;
    return `<div class="countPlot" title="Scale 0 to ${max}"><span>${label}</span><div>${bar(value,'new')}${previous?bar(old,'old'):''}</div>
      <b>${value??'—'}</b>${previous?`<span class="was">${old??'—'}</span>`:''}</div>`;
  }
  function pairView(result){
    const g=result.global, l=result.local, best=result.hits[0];
    const hitCount = r => !r || r.blastError ? null : r.hits.length;
    const stats = [['Global',g],['Local',l],['Top HSP',best]].map(([title,row])=>
      `<div class="metric">${title} identity<b>${pct(row?.identity_percent,3)}</b></div>`).join('');
    node('pairResult').innerHTML=`<div class="row"><h2>Selected pair</h2><span class="livePill">${g.query_length} × ${g.subject_length} bp</span></div>
      <p class="fine">${escapeHTML(name(result.settings.a))} × ${escapeHTML(name(result.settings.b))}</p>
      <div class="metrics">${stats}</div>
      <div class="row"><strong>Counts</strong><span class="fine"><i class="keyNew"></i>Current ${previous?'<i class="keyOld"></i>Previous':''}</span></div>
      ${plot('Global gaps',g.gap_columns,previous?.global.gap_columns)}
      ${plot('Mismatches',g.mismatches,previous?.global.mismatches)}
      ${plot('Local gaps',l.gap_columns,previous?.local.gap_columns)}
      ${plot('BLAST HSPs',hitCount(result),hitCount(previous))}
      <p class="fine">Each row has its own scale. Gap counts include every gap column.</p>
      ${previous?`<p class="fine"><b>Previous</b> · ${describe(previous.settings)}</p>`:''}
      ${result.blastError?`<p class="warning">BLAST unavailable. ${escapeHTML(result.blastError)}</p>`:!best?'<p class="fine">No HSP met these BLAST settings.</p>':''}`;
    const alignments=[['Global',g],['Local',l],['Top HSP',best]].filter(([,r])=>r).map(([label,r])=>[
      label,pct(r.identity_percent,3),r.matches,r.mismatches,r.gap_columns,r.alignment_length,
      pct(r.query_coverage_percent),pct(r.subject_coverage_percent),num(r.alignment_score??r.raw_score,2)
    ]);
    node('details').innerHTML=panel('Alignment details',downloadButton('methods','Download CSV'),
      table(['Method','Identity','Matches','Mismatches','Gaps','Columns','Query cover','Subject cover','Raw score'],alignments)
      +'<p class="fine">Identity includes gaps in the denominator. Global and local use the first optimal alignment and a linear gap score. BLASTn uses +2/−3 with gap costs 5/2. Raw scores use different scales.</p>');
  }
  function researchView(result){
    const q=result.settings;
    const inputs=triple?[...batch[0].inputs,batch[1].inputs[1]]:result.inputs;
    node('research').innerHTML=`<div class="row"><h2>Literature vs. our results</h2>${link(paper,'Read paper')}</div>
      <div class="paper"><strong>Jackson &amp; Nijman (2020)</strong>
      <p>Of 12 genes compared across 279 mitochondrial genomes, ND5 and COII showed the largest barcoding gaps at genus and family level.</p></div>
      <div class="row"><strong>Our COX1 comparison</strong><span class="livePill">${windowName(q)}</span></div>
      <div id="sourceRows">
        <div class="sourceRecord sourceHead"><span>Species</span><span>NCBI</span><span>COX1 (bp)</span>
          ${link(samples[0].supplement.split('#')[0],'Supplement 1')}
        </div>
        ${inputs.map(sourceRow).join('')}
      </div>
      <p class="finding">${result.inputs[0].group===result.inputs[1].group?'These two '+names[result.inputs[0].group].toLowerCase()+' samples':names[result.inputs[0].group]+' and '+names[result.inputs[1].group]} share ${pct(result.global.identity_percent,3)} global identity at these settings.</p>
      <p class="fine">The paper used K2P distances. We report identity for the selected pair.</p>`;
  }
  function selectPair(index){
    if(!batch[index])return;
    active=index;
    current=batch[active];
    previous=historyByMode.get(triple)?.previous?.[active];
    node('allPairs').innerHTML=triple?comparisonTable(batch,active):'';
    pairView(current);
    researchView(current);
    applyResult(batch,active);
  }
  async function calculate(){
    clearTimeout(timer);
    const id=++revision;
    invalidate();
    if(!validate())return;
    const requests=read();
    status(triple?'Calculating all three pairs…':'Calculating the selected pair…');
    try{
      const results=await Promise.all(requests.map(settings=>post('compare',settings)));
      if(id!==revision)return;
      const old=historyByMode.get(triple);
      const key=JSON.stringify(requests);
      batch=results;
      historyByMode.set(triple,{key,batch,previous:old?.key===key?old.previous:old?.batch});
      selectPair(active);
      const q=batch[0].settings;
      status('Results · '+windowName(q)+' · '+scoring(q)+' · Word '+q.word+' · E ≤ '+q.evalue);
    }catch(e){
      if(id===revision)status('No new results. '+e.message,true);
    }
  }
  function validate(){
    const form=node('liveForm');
    const invalid=form.querySelector('input:invalid');
    if(invalid){
      const field=invalid.closest('label')?.textContent;
      status((field||'Value')+' must be '+(invalid.name==='word'?'an integer ':'')+'between '+invalid.min+' and '+invalid.max+'. Results have not updated.',true);
      return false;
    }
    if(!triple && form.elements.a.value===form.elements.b.value){
      status('Choose two different samples. Results have not updated.',true);
      return false;
    }
    return true;
  }
  function openSourceLink(){
    const section=node('research');
    if(location.hash!=='#sources'||!section)return;
    requestAnimationFrame(()=>{
      if(location.hash==='#sources')section.scrollIntoView({block:'center'});
    });
  }
  async function init(){
    root.innerHTML='<p>Loading study samples…</p>';
    try{
      const response=await fetch('/api/study');
      const obj=await response.json();
      if(!response.ok)throw Error(obj.error);
      samples=obj.samples;auth=obj.token;
      root.innerHTML=formHTML();
      const form=node('liveForm');
      for(const [key,id] of Object.entries({...startIds,a:startIds.human,b:startIds.chimpanzee})){
        const option=[...form.elements[key].options].find(o=>o.value===id);
        option.defaultSelected=true;
      }
      form.reset();
      configureMode();
      form.querySelectorAll('[data-mode]').forEach(b=>b.onclick=()=>{
        const next=b.dataset.mode==='trio';
        if(next===triple)return;
        if(!next && batch[active]){
          form.elements.a.value=batch[active].settings.a;
          form.elements.b.value=batch[active].settings.b;
        }
        triple=next;
        active=0;
        configureMode();
        form.dispatchEvent(new Event('input'));
      });
      form.onsubmit=e=>{e.preventDefault();calculate();};
      form.oninput=e=>{
        if(e.target===node('autoRun') && !e.target.checked){
          clearTimeout(timer);
          status('Manual mode. Run comparison to apply settings.');
          return;
        }
        clearTimeout(timer);
        revision++;
        invalidate();
        if(!validate())return;
        if(node('autoRun').checked){
          status('Waiting for input…');
          timer=setTimeout(calculate,500);
        }else status('Manual mode. Run comparison to apply settings.');
      };
      node('resetLive').onclick=()=>{form.reset();active=0;configureMode();calculate();};
      await calculate();
      openSourceLink();
    }catch(e){root.textContent='Unable to load the dataset. '+e.message;}
  }
  function invalidate(){
    node('livePanels').hidden=true;
    batch=[];
    applyResult([],0);
  }
  return {name, source, selectPair, sweep:settings=>post("experiments",settings), mount(){
    if($('content').firstElementChild!==root)$('content').replaceChildren(root);
    if(!root.childNodes.length)init();
    else openSourceLink();
  }};
})();
