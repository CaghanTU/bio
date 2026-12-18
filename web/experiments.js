'use strict';
// Keep trials with the exact result batch that produced them. A later selection
// can finish first without inheriting an earlier request's charts.
const experiments=(()=>{
  const titles={gap:'Gap penalty',word:'Word size',evalue:'E-value threshold',window:'Sequence length'};
  const cache=new WeakMap();
  const isBlast=()=>['word','evalue'].includes(view.sweep);
  const fileTag=()=>view.sweep+'_'+(isBlast()?'blastn':view.experiment);
  const valueLabel=v=>v==='full'?'Full':String(v);
  const number=v=>v==null?'—':String(v);
  const region=v=>v==='full'?'full intervals':'first '+v+' bp';
  const pairName=r=>trio()?pairLabel(r):r.inputs.map(s=>liveDemo.name(s.id)).join(' × ');
  function load(batch){
    if(!cache.has(batch)){
      const state={};
      cache.set(batch,state);
      Promise.all(batch.map(r=>liveDemo.sweep(r.settings)))
        .then(rows=>{state.rows=rows;})
        .catch(e=>{state.error=e.message;})
        .finally(()=>{
          if(results===batch && tab()==='experiments' && view.sweep!=='gap')showPairTab();
        });
    }
    return cache.get(batch);
  }
  function retry(){cache.delete(results);showPairTab();}
  function trials(){
    const key=view.sweep;
    return results.map((result,i)=>{
      if(key==='gap')return result.experiments.filter(r=>r.alignment_method===view.experiment);
      return cache.get(results).rows[i][key].map(row=>{
        if(key!=='window')return row;
        const {global,local,...common}=row;
        return {...common,...row[view.experiment]};
      });
    });
  }
  function description(){
    const p=data.settings;
    const alignment=`match ${p.match}, mismatch ${p.mismatch}`;
    const by={
      gap:`Opening and extending a gap have the same score. Fixed settings · ${alignment}, ${region(p.window)}.`,
      word:`Longer words require a longer exact match to start a BLASTN hit. Fixed settings · E ≤ ${p.evalue}, ${region(p.window)}.`,
      evalue:`Lower thresholds exclude weaker BLASTN hits. Fixed settings · word size ${p.word}, ${region(p.window)}.`,
      window:`Each interval starts at the first mapped base. Fixed settings · ${alignment}, gap ${p.gap}, word size ${p.word}, E ≤ ${p.evalue}.`
    };
    return by[view.sweep];
  }
  function chart(runs){
    const key=view.sweep, current=data.settings[key], blast=isBlast();
    const xs=runs[0].map(r=>r[key]);
    const stacked=window.innerWidth<800;
    const width=stacked?520:1040, height=stacked?646:342;
    const shift=left=>stacked?`0,${left?314:50}`:`${left},0`;
    const fullLabel=key==='window'?'Interval (bp)':titles[key];
    const fmt=(n,percent)=>percent?pct(n,2):String(+num(n,3));
    function axis(left,title,field,percent=false){
      const values=runs.flatMap(rows=>rows.map(r=>r[field])).filter(Number.isFinite);
      if(!values.length)return `<g transform="translate(${shift(left)})"><text x="24" y="104" font-size="18">${title}</text><text x="155" y="198">No measurements available</text></g>`;
      const min=percent?Math.max(0,Math.min(...values)-0.05):0;
      const max=percent?Math.min(100,Math.max(...values)+0.05):Math.max(1,Math.ceil(Math.max(...values)/4))*4;
      const x=i=>92+i*378/(xs.length-1), y=n=>275-154*(n-min)/(max-min);
      const grid=Array.from({length:5},(_,i)=>{
        const n=min+i*(max-min)/4;
        return `<path stroke="#e2e5ee" d="M84 ${y(n)}h398"/><text text-anchor="end" x="74" y="${y(n)+5}">${fmt(n,percent)}</text>`;
      }).join('');
      const labels=xs.map((v,i)=>`<text text-anchor="middle" x="${x(i)}" y="301" font-weight="${v===current?700:400}">${escapeHTML(valueLabel(v))}</text>`).join('');
      const series=runs.map((rows,i)=>{
        const marks=rows.map((r,j)=>{
          const n=r[field];
          if(!Number.isFinite(n))return '';
          const link=j>0&&Number.isFinite(rows[j-1][field])?`<path d="M${x(j-1)} ${y(rows[j-1][field])}L${x(j)} ${y(n)}" stroke-width="2.5"/>`:'';
          return link+`<circle cx="${x(j)}" cy="${y(n)}" r="${6-i}" stroke-width="2" fill="white"><title>${escapeHTML(pairName(results[i]))} · ${percent?pct(n,5):n}</title></circle>`;
        }).join('');
        return `<g stroke="${pairColors[i]}" fill="none">${marks}</g>`;
      }).join('');
      return `<g transform="translate(${shift(left)})"><text x="20" y="95" font-weight="bold" font-size="18">${title}</text>
        <rect x="${x(xs.indexOf(current))-13}" y="112" width="26" height="172" rx="6" fill="#eeeaff"/>
        ${grid}${labels}${series}<text text-anchor="middle" x="278" y="326">${fullLabel}</text></g>`;
    }
    const legend=stacked?results.map((r,i)=>`<circle cx="21" cy="${64+i*23}" fill="${pairColors[i]}" r="5"/><text x="33" y="${69+i*23}">${pairLabel(r)}</text>`).join(''):results.map((r,i)=>`<circle cx="${25+320*i}" cy="64" fill="${pairColors[i]}" r="5"/><text x="${38+320*i}" y="69">${escapeHTML(pairName(r))}</text>`).join('');
    const labels=selectedInputs().map(s=>liveDemo.name(s.id)).join(' / ');
    const plots=blast?axis(0,'Reported HSPs','hsps')+axis(520,'Shortest HSP (bp)','shortest'):
      axis(0,'Identity · detail scale','identity_percent',true)+
      (key==='gap'?axis(520,'Gap columns','gap_columns'):axis(520,'Mismatches','mismatches'));
    return `<svg id="experimentPlot" xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" font-family="Arial, sans-serif" font-size="14" fill="#19203a" role="img" aria-label="${fullLabel} comparison">
      <rect width="100%" height="100%" fill="white"/>
      <text x="20" y="17" font-size="13">${blast?'BLASTN':modes[view.experiment]} · ${stacked?titles[key]:escapeHTML(labels)}</text>
      <text x="20" y="39" font-size="${stacked?11:13}" fill="#54647d">${escapeHTML(description().split('Fixed settings · ')[1])} Selected ${titles[key].toLowerCase()} · ${valueLabel(current)}</text>
      ${legend}${plots}</svg>`;
  }
  function details(runs){
    const blast=isBlast(), length=view.sweep==='window';
    const columns=blast?['HSPs','Shortest (bp)','Top length','Identity','Bit score','Top E-value','Query cover']:
      ['Identity','Matches','Mismatches','Gaps','Score',...(length?['Input lengths','BLASTN identity','HSPs']:['Gap openings'])];
    const header=['Pair',titles[view.sweep],...columns];
    const rows=runs.flatMap((group,i)=>group.map(r=>{
      const values=blast?[number(r.hsps),number(r.shortest),number(r.top_length),pct(r.top_identity,4),number(r.bit_score),number(r.top_evalue),pct(r.coverage,2)]:
        [pct(r.identity_percent,5),r.matches,r.mismatches,r.gap_columns,+num(r.alignment_score,5),
          ...(length?[r.query_length+' / '+r.subject_length,pct(r.top_identity,4),number(r.hsps)]:[r.gap_openings])];
      const active=r[view.sweep]===data.settings[view.sweep];
      const cells=[pairLabel(results[i]),(active?'✓ ':'')+valueLabel(r[view.sweep]),...values];
      return `<tr class="${active?'chosen':''}">${cells.map(cell=>`<td>${escapeHTML(cell)}</td>`).join('')}</tr>`;
    }));
    return `<div class="scroll"><table><thead><tr>${header.map(v=>`<th>${v}</th>`).join('')}</tr></thead><tbody>${rows.join('')}</tbody></table></div>`;
  }
  function render(){
    const controls=`<div class="sweepControls">${segment('sweep',titles)}${isBlast()?'<span class="tag">BLASTN</span>':segment('experiment',modes)}</div>`;
    const intro=`<div class="panel sweepHeader">${controls}<p>${description()}</p></div>`;
    if(view.sweep!=='gap'){
      const state=load(results);
      if(state.error)return intro+panel('Experiment unavailable','<button data-retry="yes">Retry</button>',escapeHTML(state.error));
      if(!state.rows)return intro+'<p role="status">Running BLASTN and comparing sequence lengths…</p>';
    }
    const runs=trials();
    const errors=[...new Set(runs.flat().map(r=>r.error).filter(Boolean))];
    const warn=errors.length?`<p class="warning">BLASTN failed for some settings. Missing results are marked with a dash. ${escapeHTML(errors[0])}</p>`:'';
    const help=isBlast()?'HSPs are local matching segments. Zero means no hit passed the settings. A dash marks an unavailable measurement.':'The identity axis is zoomed in. Counts refer to alignment columns.';
    return intro+panel(titles[view.sweep]+' comparison',downloadButton('plot','Download PNG'),
      warn+'<div class="scroll">'+chart(runs)+'</div><p class="tiny">Shading marks the current setting. Steps are equally spaced and lines may overlap. '+help+'</p>')+
      panel('Trial results',downloadButton('trialCSV','Download CSV'),details(runs));
  }
  function saveCSV(){
    const rows=trials().flatMap((group,i)=>group.map(r=>{
      const p=results[i].settings;
      return {trial:view.sweep,selected:r[view.sweep]===p[view.sweep],query:p.a,subject:p.b,
        window:p.window,match:p.match,mismatch:p.mismatch,gap:p.gap,word:p.word,evalue:p.evalue,...r};
    }));
    const fields=Object.keys(rows[0]);
    const quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';
    const csv=[fields.join(','),...rows.map(row=>fields.map(k=>quote(row[k])).join(','))].join('\r\n');
    saveBlob(new Blob([csv+'\r\n'],{type:'text/csv;charset=utf-8'}),'COX1_'+fileTag()+'_trials.csv');
  }
  return {render,retry,saveCSV,fileTag};
})();
