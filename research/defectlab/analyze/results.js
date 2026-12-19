/* Read-only, metadata-directed import of one SimsForge results folder. */
(function (root) {
  'use strict';
  const NUMBER = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i;
  const MAX_MANIFEST = 128 * 1024;
  const MAX_LOG = 32 * 1024 * 1024;
  const MAX_ROWS = 250000;

  function parseThermo(text, expectedSteps) {
    let columns, rows = [], isReading = false, footer, warning, tables = 0;
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim();
      if (!line) continue;
      if (/^ERROR(?:\b|:)/i.test(line)) { warning = 'LAMMPS reported an error in this stage.'; continue; }
      if (/^WARNING:\s+Lost atoms/i.test(line)) { warning = 'LAMMPS reported lost atoms in this stage.'; continue; }
      const fields = line.split(/\s+/);
      if (fields[0] === 'Step') {
        if (!fields.includes('Temp')) throw Error('The LAMMPS table is missing its Temp column.');
        if (++tables > 1) throw Error('The stage log contains more than one thermodynamic table. Select a clean results folder from a single run.');
        if (new Set(fields).size !== fields.length) throw Error('The LAMMPS table has duplicate columns.');
        columns = { step: 0, temperature: fields.indexOf('Temp'), energy: fields.indexOf('v_dl_pepa'), n: fields.length };
        isReading = true;
        continue;
      }
      if (!isReading) continue;
      const end = /^Loop time of .*?\bfor (\d+) steps? with\b/.exec(line);
      if (end) { footer = Number(end[1]); isReading = false; continue; }
      if (/^(?:WARNING|Dangerous builds|Last command)\b/.test(line)) continue;
      if (fields.length !== columns.n || !fields.every(x => NUMBER.test(x) && Number.isFinite(Number(x)))) {
        warning ||= 'An incomplete or unsupported row appears in the thermodynamic table.';
        isReading = false;
        continue;
      }
      const step = Number(fields[columns.step]), temperature = Number(fields[columns.temperature]);
      const potentialEnergy = columns.energy < 0 ? null : Number(fields[columns.energy]);
      if (!Number.isSafeInteger(step) || step < 0 || temperature < 0 || (rows.length && step <= rows.at(-1).step)) {
        throw Error('The thermodynamic table has invalid or out-of-order step or temperature values.');
      }
      if (rows.length >= MAX_ROWS) throw Error('The thermodynamic table is too large for this preview. Export with less frequent logging.');
      rows.push({ step, temperature, potentialEnergy });
    }
    if (!rows.length) throw Error(warning || 'No thermodynamic samples were found. The stage may not have started.');
    const recordedSteps = rows.at(-1).step - rows[0].step;
    const complete = !warning && footer === expectedSteps && recordedSteps === expectedSteps;
    return { rows, complete, recordedSteps, warning: warning || (complete ? '' : 'The stage log does not confirm all planned steps. The samples shown may be partial.') };
  }

  async function importFolder(files, quickStart = root.QuickStart) {
    if (!quickStart?.validateProject) throw Error('Quick Start metadata validation is unavailable.');
    const paths = new Map();
    for (const file of files) {
      const path = file.webkitRelativePath || file.resultsRelativePath || file.name;
      if (!path || path.includes('\\') || path.split('/').some(part => !part || part === '.' || part === '..')) {
        throw Error('The results folder contains an invalid path.');
      }
      if (paths.has(path)) throw Error('The selection contains duplicate paths. Select one results folder.');
      paths.set(path, file);
    }
    const matches = [...paths.keys()].filter(path => path.split('/').at(-1) === quickStart.MANIFEST_NAME);
    if (matches.length !== 1) throw Error(matches.length > 1
      ? 'Found multiple project manifests. Select a single results folder.'
      : 'Project manifest not found. Select the results folder from a guided Quick Start package.');
    const manifestPath = matches[0], prefix = manifestPath.slice(0, -quickStart.MANIFEST_NAME.length);
    if (prefix.split('/').filter(Boolean).length > 1) throw Error('Select the results folder itself, not its parent.');
    const manifest = paths.get(manifestPath);
    if (manifest.size > MAX_MANIFEST) throw Error('Project manifest is too large.');
    let project;
    try { project = JSON.parse(await manifest.text()); } catch { throw Error('The project manifest is not valid JSON.'); }
    const errors = quickStart.validateProject(project);
    if (errors.length) throw Error('Invalid or unsupported project manifest: ' + errors.join(' '));
    if (project.workflowId !== 'bulk-equilibration') throw Error('This workflow does not have a supported analysis yet.');
    const logPath = project.analysis.requiredFiles[0];
    const log = paths.get(prefix + logPath);
    if (!log) throw Error('The planned stage log (' + logPath + ') is missing. Check whether the job reached the equilibration stage.');
    if (log.size > MAX_LOG) throw Error('The stage log exceeds the 32 MiB browser analysis limit.');
    const result = parseThermo(await log.text(), project.conditions.steps);
    return { project, logPath, ...result };
  }
  function analyzedProgress(project, saved) {
    const exportId = project?.exportMetadata?.exportId;
    if (typeof exportId !== 'string' || !/^[a-zA-Z0-9_-]{1,120}$/.test(exportId) ||
        !saved || typeof saved !== 'object' || Array.isArray(saved) ||
        saved.packaged !== true || saved.exportId !== exportId) return null;
    return {...saved, analyzed:true};
  }

  root.SFResults = { parseThermo, importFolder, analyzedProgress };
  if (typeof module !== 'undefined') module.exports = root.SFResults;
})(globalThis);
