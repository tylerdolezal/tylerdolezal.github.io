'use strict';
const $ = id => document.getElementById(id);
const format = (n, digits = 5) => new Intl.NumberFormat(undefined, {maximumSignificantDigits:digits}).format(n);
const SVG = 'http://www.w3.org/2000/svg';
let turn = 0;

async function importFiles(files) {
  const request = ++turn;
  $('output').hidden = true;
  SFCustomView.clear();
  SFResearchView.clear();
  $('status').className = '';
  $('status').textContent = 'Reading results…';
  try {
    const [{study,error:studyError},{sets=[],error:genericError}] = await Promise.all([
      SFResearchResults.importStudy(files).then(study=>({study}),error=>({error})),
      SFCustomResults.discoverWithBatches(files).then(sets=>({sets}),error=>({error}))
    ]);
    if (request !== turn) return;
    if (study) SFResearchView.render(study);
    if(genericError){
      if(!study)throw genericError;
      $('status').textContent='Recognized research study metadata. Individual traces could not be listed: '+genericError.message;
      $('status').className='warn';return;
    }
    if (studyError && !sets.length && !files.some(f => f.name === QuickStart.MANIFEST_NAME)) throw studyError;
    const studyNote = study ? 'Recognized research study metadata. ' : studyError ? 'Research study metadata could not be read: '+studyError.message+' ' : '';
    if (sets.length) {
      if (request !== turn) return;
      $('status').textContent = studyNote + 'Found ' + sets.length + (sets.length === 1 ? ' supported result set.' : ' supported result sets.');
      await SFCustomView.display(sets);
      return;
    }
    if (study) { $('status').textContent = studyNote.trim(); return; }
    if (!files.some(f => f.name === QuickStart.MANIFEST_NAME)) throw Error('No supported results found. Choose a research study or guided results folder, an MC moves.csv and summary.json, an SGC-MC calibration.json, a NEB batch results folder, or a NEB profile and summary.');
    const result = await SFResults.importFolder(files);
    if (request !== turn) return;
    render(result);
    if (result.complete) {
      try {
        const key = 'simsforge:quickstart-progress:' + result.project.projectId;
        const saved = JSON.parse(localStorage.getItem(key) || 'null');
        const next = SFResults.analyzedProgress(result.project, saved);
        if (next) localStorage.setItem(key, JSON.stringify(next));
      } catch { /* Analysis also works without browser progress storage. */ }
    }
    $('status').textContent = studyNote + 'Imported ' + result.logPath + '.';
  } catch (error) {
    if (request !== turn) return;
    $('status').textContent = error.message || 'Unable to import those files.';
    $('status').className = 'error';
  }
}

function render(result) {
  const { project, rows, complete, warning, recordedSteps } = result;
  const steps = project.conditions.steps;
  const target = project.conditions.temperatureK;
  const current = rows.at(-1), initial = rows[0].step;
  $('runStatus').textContent = complete ? 'The logged equilibration stage reached all planned steps.' : warning;
  $('runStatus').className = complete ? '' : 'warn';
  $('metrics').replaceChildren();
  const metrics = [
    ['Stage progress', format(recordedSteps, 12) + ' of ' + format(steps, 12) + ' steps'],
    ['Logged samples', format(rows.length, 12)],
    ['Target temperature', format(target) + ' K'],
    ['Last temperature', format(current.temperature) + ' K']
  ];
  if (current.potentialEnergy !== null) metrics.push(['Last potential energy', format(current.potentialEnergy) + ' eV/atom']);
  for (const [key, value] of metrics) {
    const div = document.createElement('div'), dt = document.createElement('dt'), dd = document.createElement('dd');
    dt.textContent = key; dd.textContent = value;
    div.append(dt, dd); $('metrics').append(div);
  }
  $('charts').replaceChildren(
    plot(rows, 'temperature', 'Temperature (K)', initial, steps, target)
  );
  if (current.potentialEnergy !== null) $('charts').append(plot(rows, 'potentialEnergy', 'Potential energy (eV/atom)', initial, steps));
  $('output').hidden = false;
}

function plot(rows, key, title, start, steps, target) {
  const fig = document.createElement('figure'), caption = document.createElement('figcaption');
  caption.textContent = title + ' vs. elapsed stage timestep';
  fig.append(caption);
  const el = (tag, props = {}, value) => {
    const node = document.createElementNS(SVG, tag);
    for (const [k,v] of Object.entries(props)) node.setAttribute(k, v);
    if (value != null) node.textContent = value;
    return node;
  };
  const svg = el('svg', { viewBox:'0 0 720 245', role:'img', 'aria-label':caption.textContent });
  const x0 = 100, x1 = 680, y0 = 20, y1 = 190;
  let min = Number.isFinite(target) ? target : rows[0][key], max = min;
  for (const r of rows) { min = Math.min(min, r[key]); max = Math.max(max, r[key]); }
  if (min === max) { const pad = Math.abs(min)*0.02 || 1; min -= pad; max += pad; }
  // Scale in normalized magnitude to avoid overflows for invalid but finite source extremes.
  const mag = Math.max(1, Math.abs(min), Math.abs(max));
  const px = n => x0 + Math.min(1, n / Math.max(steps, rows.at(-1).step-start, 1)) * (x1-x0);
  const py = n => y1 - (n/mag-min/mag) / (max/mag-min/mag) * (y1-y0);
  svg.append(el('path',{class:'axis',d:`M${x0} ${y0}V${y1}H${x1}`,fill:'none'}),
    el('text',{x:x0-8,y:y0+6,'text-anchor':'end'},format(max,4)),
    el('text',{x:x0-8,y:y1+5,'text-anchor':'end'},format(min,4)),
    el('text',{x:x0,y:y1+25,'text-anchor':'middle'},'0'),
    el('text',{x:x1,y:y1+25,'text-anchor':'end'},format(Math.max(steps, rows.at(-1).step-start),12)));
  if (target != null) {
    svg.append(el('line',{class:'target',x1:x0,x2:x1,y1:py(target),y2:py(target)}));
    const legend = document.createElement('div');
    legend.className='legend'; legend.textContent='Dashed line: target temperature (' + format(target) + ' K)';
    fig.append(legend);
  }
  // Preserve minima and maxima per bucket so spikes remain visible in long traces.
  const stride = Math.ceil(rows.length/600);
  const selected = [];
  for (let i=0;i<rows.length;i+=stride) {
    let lo=i,hi=i,end=Math.min(i+stride,rows.length);
    for(let j=i+1;j<end;j++) {
      if(rows[j][key]<rows[lo][key])lo=j;
      if(rows[j][key]>rows[hi][key])hi=j;
    }
    for(const k of [...new Set([i,lo,hi,end-1])].sort((a,b)=>a-b))selected.push(rows[k]);
  }
  if (selected.length === 1) svg.append(el('circle',{cx:px(0),cy:py(selected[0][key]),r:4,fill:'#2d7375'}));
  else svg.append(el('polyline',{class:'trace',points:selected.map(r=>px(r.step-start).toFixed(1)+','+py(r[key]).toFixed(1)).join(' ')}));
  fig.append(svg);
  return fig;
}

async function droppedFiles(event) {
  const items = Array.from(event.dataTransfer.items || []);
  const entries = items.map(i => i.webkitGetAsEntry?.()).filter(Boolean);
  if (!entries.length) return Array.from(event.dataTransfer.files || []);
  const paths=[];
  async function walk(entry,dir,depth){
    if(depth>16)throw Error('The selected folder is nested too deeply.');
    if(entry.isFile){
      if(paths.length>=12000)throw Error('This folder has more than 12,000 files. Choose a smaller result folder.');
      const file=await new Promise((ok,no)=>entry.file(ok,no));
      Object.defineProperty(file,'resultsRelativePath',{value:dir+file.name});
      paths.push(file);return;
    }
    if(!entry.isDirectory)return;
    const reader=entry.createReader();
    for(;;){
      const files=await new Promise((ok,no)=>reader.readEntries(ok,no));
      if(!files.length)break;
      for(const child of files)await walk(child,dir+entry.name+'/',depth+1);
    }
  }
  for(const entry of entries)await walk(entry,'',0);
  return paths;
}

const drop = $('drop');
drop.addEventListener('dragover', e => { e.preventDefault(); drop.classList.add('over'); });
drop.addEventListener('dragleave', () => drop.classList.remove('over'));
drop.addEventListener('drop', async e => {
  e.preventDefault(); drop.classList.remove('over');
  const request = ++turn;
  try {
    const files = await droppedFiles(e);
    if(request === turn) await importFiles(files);
  } catch (error) {
    if (request !== turn) return;
    $('output').hidden=true;
    SFCustomView.clear();
    SFResearchView.clear();
    $('status').className='error';
    $('status').textContent=error.message || 'Folder drop is unavailable; use Choose results folder.';
  }
});
for (const input of [$('folder'),$('resultFiles')]) input.addEventListener('change', e => { const files = [...e.target.files]; e.target.value = ''; if (files.length) importFiles(files); });
