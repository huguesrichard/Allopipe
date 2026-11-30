'use strict';
const $ = (id) => document.getElementById(id);
const state = {
  runs: new Map(),
  run: null,
  table: null,
  headers: [],
  rows: [],
  filtered: [],
  page: 0,
  filters: {},
  columns: [],
  request: 0,
  cohortRequest: 0,
  cohortPair: null,
  cohortRange: null,
  cohortData: null,
  clinicalData: null,
  heatRequest: 0,
  heatmapLoads: new Map(),
  heatData: null,
  heatPages: { windows: 0, genes: 0 },
  runLogRequest: 0,
  runLogUrl: null,
  runLogs: [],
  rareThresholdDirty: false,
  peptideRequest: 0,
  peptideDetails: null,
  peptideSummary: null,
  peptideFilters: { hla: null, rank: null },
  mismatchRequest: 0,
  mismatchData: null,
  mismatchChrom: null,
  distribUrl: null,
  module: 'count',
};
$('backToTop').addEventListener('click', () =>
  window.scrollTo({
    top: 0,
    behavior: window.matchMedia('(prefers-reduced-motion: reduce)').matches ? 'instant' : 'smooth',
  })
);
const PAGE_SIZE = 50;
const esc = (value) =>
  String(value ?? '').replace(
    /[&<>"']/g,
    (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c])
  );
const fmt = (n) => n.toLocaleString('en-US');
function number(value) {
  if (value == null || !String(value).trim()) return null;
  const n = Number(value);
  return Number.isFinite(n) ? n : null;
}
const displayMetric = (value) =>
  ({ ams_raw: 'AMS', ams_giab: 'AMS', ams: 'AMS', ams_norm: 'AMS normalized' }[
    String(value).trim().toLowerCase()
  ] || value);

// Parse quoted CSV/TSV fields, including embedded delimiters, quotes and newlines.
function parseDelimited(text, delimiter) {
  text = text.replace(/^\uFEFF/, '');
  const rows = [];
  let row = [],
    field = '',
    quoted = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (quoted) {
      if (c === '"' && text[i + 1] === '"') {
        field += '"';
        i++;
      } else if (c === '"') quoted = false;
      else field += c;
    } else if (c === '"' && field === '') quoted = true;
    else if (c === delimiter) {
      row.push(field);
      field = '';
    } else if (c === '\n' || c === '\r') {
      if (c === '\r' && text[i + 1] === '\n') i++;
      row.push(field);
      if (row.some((v) => v !== '')) rows.push(row);
      row = [];
      field = '';
    } else field += c;
  }
  if (quoted) throw new Error('Unterminated quoted field.');
  if (field !== '' || row.length) {
    row.push(field);
    if (row.some((v) => v !== '')) rows.push(row);
  }
  return rows;
}
function detectDelimiter(text, path) {
  const header = text.replace(/^\uFEFF/, '').split(/\r?\n/, 1)[0];
  const tabs = parseDelimited(header, '\t')[0]?.length || 0,
    commas = parseDelimited(header, ',')[0]?.length || 0;
  return tabs === commas ? (/\.tsv$/i.test(path) ? '\t' : ',') : tabs > commas ? '\t' : ',';
}
function runName(path) {
  const parts = path.split('/');
  const i = parts.lastIndexOf('runs');
  return i >= 0 && parts[i + 1] && i + 1 < parts.length - 1 ? parts[i + 1] : parts[0];
}
function addFiles(files) {
  let count = 0;
  const importedRuns = new Set();
  for (const file of files) {
    if (
      !/\.(csv|tsv)$/i.test(file.name) &&
      !/(?:vep.*summary|summary.*vep).*\.html?$/i.test(file.name) &&
      !/^distrib\.png$/i.test(file.name) &&
      !/_run\.log$/i.test(file.name)
    )
      continue;
    const path = file.webkitRelativePath || file.name,
      name = runName(path);
    if (!state.runs.has(name)) state.runs.set(name, new Map());
    state.runs.get(name).set(path, file);
    importedRuns.add(name);
    count++;
  }
  if (!count) {
    alert('No supported tables, VEP reports or distribution plots found in this folder.');
    return;
  }
  selectRun(importedRuns.values().next().value);
}
function renderRuns() {
  const runLabel = $('activeRunLabel');
  runLabel.hidden = !state.run;
  $('activeRunName').textContent = state.run || '';
  runLabel.title = state.run ? 'Current run: ' + state.run : '';
  $('runCount').textContent = state.runs.size;
  $('clear').hidden = !state.runs.size;
  $('exportRun').hidden = !state.runs.size;
  $('runs').innerHTML =
    [...state.runs]
      .map(
        ([name, files]) =>
          `<div class="run-item"><button class="run ${
            name === state.run ? 'active' : ''
          }" data-run="${esc(name)}">${esc(name)}<small>${files.size} file${
            files.size > 1 ? 's' : ''
          }</small></button><button type="button" class="remove-run" data-remove-run="${esc(
            name
          )}" aria-label="Remove ${esc(name)}" title="Remove run">×</button></div>`
      )
      .join('') || '<div class="empty-list">No folders added</div>';
  document
    .querySelectorAll('[data-run]')
    .forEach((button) => button.addEventListener('click', () => selectRun(button.dataset.run)));
  document
    .querySelectorAll('[data-remove-run]')
    .forEach((button) =>
      button.addEventListener('click', () => removeRun(button.dataset.removeRun))
    );
}
function removeRun(name) {
  const active = state.run === name;
  state.runs.delete(name);
  if (!state.runs.size) {
    $('clear').click();
    return;
  }
  if (active) selectRun(state.runs.keys().next().value);
  else renderRuns();
  rememberFiles();
}
function selectRun(name, savedView = null) {
  state.heatmapLoads.clear();
  renderHeatmapLoadingBanner();
  const viewRequest = (state.viewRequest = (state.viewRequest || 0) + 1);
  if (savedView) restoreHeatmapSizes(savedView.heatmaps);
  if (state.run !== name && state.clinicalData?.source === 'synthetic') {
    state.clinicalData = null;
    $('clinicalSource').hidden = true;
    $('clinicalControls').hidden = true;
    $('clinicalChart').innerHTML = '';
    $('clinicalCorrelations').innerHTML = '';
    $('clinicalPreview').innerHTML = '';
    $('clinicalStatus').textContent = 'Generate or import metadata for this run.';
  }
  state.run = name;
  showDistrib(name);
  state.cohortPair = null;
  state.cohortRange = null;
  renderRuns();
  const cohortReady = setupCohort(name);
  $('welcome').hidden = true;
  $('workspace').hidden = false;
  state.aamsRange = null;
  state.aamsPair = null;
  const ready = [
    cohortReady,
    setupRunSummary(name),
    setupVepReport(name),
    setupMismatches(name),
    setupPeptides(name),
  ];
  refreshSectionNav();
  if (savedView) {
    if (!$('distribFigure').hidden) ready.push($('distribImage').decode());
    trackDashboardRestore(
      savedView,
      ready,
      () => viewRequest === state.viewRequest && state.run === name
    );
  }
}

function showDistrib(name) {
  if (state.distribUrl) {
    URL.revokeObjectURL(state.distribUrl);
    state.distribUrl = null;
  }
  $('distribImage').removeAttribute('src');
  const files = state.runs.get(name);
  const path = [...files.keys()].find((p) => /(^|\/)plots\/distrib\.png$/i.test(p));
  $('distribFigure').hidden = !path;
  if (path) {
    state.distribUrl = URL.createObjectURL(files.get(path));
    $('distribImage').src = state.distribUrl;
  }
}
document.querySelectorAll('#files,.file-mirror').forEach((el) => {
  el.addEventListener('click', (event) => {
    if (!window.showDirectoryPicker || directoryPickerUnavailable) return;
    event.preventDefault();
    pickRunFolder();
  });
  el.addEventListener('change', () => {
    const files = [...el.files];
    if (files.length) {
      addFiles(files);
      rememberFiles(files);
    }
    el.value = '';
  });
});
$('clear').addEventListener('click', () => {
  state.heatmapLoads.clear();
  renderHeatmapLoadingBanner();
  state.peptideHeatRequest = (state.peptideHeatRequest || 0) + 1;
  state.peptideHeatData = null;
  state.clinicalData = null;
  $('stratifiedSection').hidden = true;
  $('clinicalControls').hidden = true;
  $('clinicalPatientControls').hidden = true;
  $('clinicalSource').hidden = true;
  $('clinicalChart').innerHTML = '';
  $('clinicalCorrelations').innerHTML = '';
  $('clinicalPreview').innerHTML = '';
  $('clinicalStatus').textContent = 'No metadata imported. The example contains synthetic data.';
  state.heatRequest++;
  state.heatData = null;
  $('sectionNav').hidden = true;
  state.peptideRequest++;
  state.runLogRequest++;
  state.runLogs = [];
  if (state.runLogUrl) {
    URL.revokeObjectURL(state.runLogUrl);
    state.runLogUrl = null;
  }
  directorySelectionVersion++;
  state.mismatchRequest++;
  state.mismatchData = null;
  if (window.indexedDB) clearSavedSession();
  $('restoreRun').hidden = true;
  $('restoreStatus').textContent = '';
  if (state.distribUrl) {
    URL.revokeObjectURL(state.distribUrl);
    state.distribUrl = null;
  }
  $('distribImage').removeAttribute('src');
  $('distribFigure').hidden = true;
  state.request++;
  state.cohortRequest++;
  state.cohortData = null;
  state.runs.clear();
  state.run = null;
  state.rows = [];
  renderRuns();
  $('workspace').hidden = true;
  $('welcome').hidden = false;
});

function setupCohort(name) {
  resetColumnTable('ams');
  resetColumnTable('aams');
  resetColumnTable('peptides');
  state.normalizationZoom = null;
  const paths = [...state.runs.get(name).keys()];
  const ams = paths.filter((p) => /(^|\/)AMS_df\.tsv$/i.test(p)).sort();
  const aams = paths.filter((p) => /(^|\/)AAMS_df\.tsv$/i.test(p)).sort();
  $('cohort').hidden = !ams.length && !aams.length;
  $('cohortUnavailable').hidden = ams.length > 0 || aams.length > 0;
  state.cohortData = null;
  state.cohortRequest++;
  state.heatRequest++;
  state.heatData = null;
  $('heatStatus').textContent = 'Select an AMS cohort table to load mismatch heatmaps.';
  setHeatPlaceholders(false, 'Select an AMS cohort table.');
  state.histHistory = null;
  state.scatterHistory = null;
  state.scatterGeometry = null;
  state.scatterSeries = null;
  $('affinityComparison').innerHTML = '';
  $('countCharts').innerHTML = '';
  $('amsNormalizationChart').innerHTML = '';
  $('affinityCharts').innerHTML = '';
  $('amsScoreTable').innerHTML = '';
  $('amsPairFields').hidden = true;
  renderCohortSummary(null);
  updateClinicalControls();
  if ($('cohort').hidden) return;
  for (const [id, items] of [
    ['cohortAms', ams],
    ['cohortAams', aams],
  ]) {
    $(id).innerHTML =
      '<option value="">Not selected</option>' +
      items
        .map(
          (p) => `<option value="${esc(p)}">${esc(p.split('/').slice(1).join('/') || p)}</option>`
        )
        .join('');
    // Avoid silently comparing profiles when several tables of a type exist.
    $(id).value = items.length === 1 ? items[0] : '';
    $(id === 'cohortAms' ? 'amsControl' : 'aamsControl').hidden = items.length <= 1;
  }
  return loadCohort();
}
function rawAmsMetric(columns) {
  return ['ams_raw', 'ams_giab', 'ams'].find((name) => columns?.includes(name));
}
function scoreRows(text, kind) {
  const parsed = parseDelimited(text, '\t');
  if (!parsed.length) throw new Error(`The ${kind} table is empty.`);
  const headers = parsed.shift(),
    pairIndex = headers.findIndex((h) => h.trim().toLowerCase() === 'pair');
  if (pairIndex < 0) throw new Error(`The ${kind} table has no pair column.`);
  const metrics = kind === 'AMS' ? ['ams_raw', 'ams_giab', 'ams_norm', 'ams'] : ['aams'];
  const indices = metrics
    .map((metric) => ({
      name: metric,
      index: headers.findIndex((h) => h.trim().toLowerCase() === metric),
    }))
    .filter((x) => x.index >= 0);
  if (!indices.length) throw new Error(`No recognized score column in the ${kind} table.`);
  const rows = parsed
    .map((row) => ({
      pair: (row[pairIndex] || '').trim(),
      scores: Object.fromEntries(indices.map(({ name, index }) => [name, number(row[index])])),
    }))
    .filter((row) => row.pair);
  return { rows, metrics: indices.map((x) => x.name), headers, rawRows: parsed };
}
async function loadCohort() {
  const request = ++state.cohortRequest,
    run = state.runs.get(state.run),
    amsPath = $('cohortAms').value,
    aamsPath = $('cohortAams').value;
  const loading = amsPath ? startHeatmapLoad('mismatch', 'Reading AMS scores…') : null;
  if (!loading) cancelHeatmapLoad('mismatch');
  state.heatRequest++;
  state.heatData = null;
  setHeatPlaceholders(true);
  $('heatStatus').textContent = '';
  $('cohortStatus').textContent = 'Loading scores…';
  $('cohortSummaryStatus').textContent = 'Loading cohort results…';
  $('cohortSummary').innerHTML = '';
  try {
    const [amsText, aamsText] = await Promise.all([
      amsPath ? run.get(amsPath).text() : null,
      aamsPath ? run.get(aamsPath).text() : null,
    ]);
    if (request !== state.cohortRequest) return;
    const ams = amsText !== null ? scoreRows(amsText, 'AMS') : null,
      aams = aamsText !== null ? scoreRows(aamsText, 'AAMS') : null;
    state.cohortData = { ams, aams };
    renderCohortSummary(state.cohortData);
    updateClinicalControls();
    const heatmapsReady = loadHeatmaps(ams, loading?.update).catch((error) => {
      if (state.cohortData?.ams !== ams) return;
      $('heatStatus').textContent = 'Could not load mismatch heatmaps: ' + error.message;
      setHeatPlaceholders(false, 'Could not load mismatch heatmaps.');
    });
    const prior = $('cohortMetric').value,
      metrics = ams ? ams.metrics : [];
    $('cohortMetric').innerHTML = metrics
      .map((m) => `<option value="${esc(m)}">${esc(displayMetric(m))}</option>`)
      .join('');
    if (metrics.includes(prior)) $('cohortMetric').value = prior;
    $('cohortMetric').disabled = !metrics.length;
    const messages = [];
    if (!amsPath && !aamsPath) messages.push('Select a score table.');
    else if (!amsPath || !aamsPath)
      messages.push('Both tables are required to compare AMS and AAMS.');
    if (
      (ams && ams.rows.some((r) => r.scores[$('cohortMetric').value] === null)) ||
      (aams && aams.rows.some((r) => r.scores.aams === null))
    )
      messages.push('Missing or non-numeric scores are excluded from the charts.');
    $('cohortStatus').textContent = messages.join(' ');
    renderCohort();
    await heatmapsReady;
  } catch (error) {
    if (request !== state.cohortRequest) return;
    state.cohortData = null;
    updateClinicalControls();
    state.heatRequest++;
    $('heatStatus').textContent = 'Could not load mismatch heatmaps.';
    setHeatPlaceholders(false, 'Could not load mismatch heatmaps.');
    renderCohortSummary(null);
    $('countCharts').innerHTML = '';
    $('amsNormalizationChart').innerHTML = '';
    $('affinityCharts').innerHTML = '';
    $('amsScoreTable').innerHTML = '';
    $('cohortStatus').textContent = 'Could not read scores: ' + error.message;
  } finally {
    loading?.finish();
  }
}
function scoreSummary(data, metric) {
  if (!data || !metric || !data.metrics.includes(metric)) return null;
  const valid = data.rows.filter(
    (row) => row.scores[metric] !== null && Number.isFinite(row.scores[metric])
  );
  const values = valid.map((row) => row.scores[metric]);
  if (!values.length) return null;
  let min = Infinity,
    max = -Infinity,
    sum = 0;
  for (const value of values) {
    min = Math.min(min, value);
    max = Math.max(max, value);
    sum += value;
  }
  return {
    count: values.length,
    pairs: new Set(valid.map((row) => row.pair)),
    min,
    max,
    mean: sum / values.length,
  };
}
function summaryBoxplot(data, metric, title) {
  const rows = (data?.rows || []).filter((row) => Number.isFinite(row.scores[metric]));
  if (!rows.length) return '';
  const values = rows.map((row) => row.scores[metric]).sort((a, b) => a - b),
    min = values[0],
    max = values[values.length - 1],
    q1 = percentile(values, 0.25),
    median = percentile(values, 0.5),
    q3 = percentile(values, 0.75);
  const x = (value) => (min === max ? 100 : 12 + ((value - min) / (max - min)) * 176);
  const points = rows
    .map(
      (row, i) =>
        `<circle cx="${x(row.scores[metric])}" cy="${
          48 + (i % 4) * 5
        }" r="3" tabindex="0" data-tooltip="${esc(row.pair)}: ${esc(
          row.scores[metric]
        )}" aria-label="${esc(row.pair)}: ${esc(row.scores[metric])}"></circle>`
    )
    .join('');
  return `<svg class="summary-boxplot" viewBox="0 0 200 72" role="group" aria-label="${esc(
    title
  )} distribution: box from first to third quartile, median, minimum and maximum; one point per score"><line x1="${x(
    min
  )}" y1="22" x2="${x(max)}" y2="22"/><line x1="${x(min)}" y1="15" x2="${x(
    min
  )}" y2="29"/><line x1="${x(max)}" y1="15" x2="${x(max)}" y2="29"/><rect x="${x(
    q1
  )}" y="13" width="${Math.max(
    1,
    x(q3) - x(q1)
  )}" height="18"/><line class="summary-median" x1="${x(median)}" y1="13" x2="${x(
    median
  )}" y2="31"/>${points}</svg>`;
}
function renderCohortSummary(data) {
  const format = (n) => n.toLocaleString('en-US', { maximumFractionDigits: 2 });
  const ams = data?.ams || null,
    aams = data?.aams || null,
    amsMetric = rawAmsMetric(ams?.metrics);
  const pairs = new Set([...(ams?.rows || []), ...(aams?.rows || [])].map((row) => row.pair));
  const card = (title, summary, scoreData, metric) =>
    `<div class="summary-score"><h4>${esc(title)}</h4>${
      summary
        ? `<dl><div><dt>Min</dt><dd>${format(summary.min)}</dd></div><div><dt>Max</dt><dd>${format(
            summary.max
          )}</dd></div><div><dt>Mean</dt><dd>${format(
            summary.mean
          )}</dd></div></dl>${summaryBoxplot(scoreData, metric, title)}${
            summary.count === pairs.size &&
            summary.pairs.size === pairs.size &&
            [...pairs].every((pair) => summary.pairs.has(pair))
              ? ''
              : `<small>${fmt(summary.count)} numeric score(s)</small>`
          }`
        : '<p>Not available</p>'
    }</div>`;
  $('cohortSummaryStatus').textContent = data ? '' : 'No cohort score table selected.';
  $('cohortSummary').innerHTML = `<div class="summary-pairs"><span>PAIR NUMBERS</span><strong>${
    data ? fmt(pairs.size) : '—'
  }</strong></div>${card('AMS', scoreSummary(ams, amsMetric), ams, amsMetric)}${card(
    'AMS normalized',
    scoreSummary(ams, 'ams_norm'),
    ams,
    'ams_norm'
  )}${card('AAMS', scoreSummary(aams, 'aams'), aams, 'aams')}`;
}
function setCohortPair(pair, kind = 'ams') {
  if (state.cohortRange && (state.cohortRange.kind === 'aams' ? 'aams' : 'ams') !== kind) {
    histogramHistory(state.cohortRange.kind).index = 0;
    state.cohortRange = null;
  }
  state.cohortPair = state.cohortPair === pair ? null : pair;
  state.page = 0;
  renderCohort('ams');
}

function scoreBins(rows, metric) {
  const valid = rows.filter((r) => r.scores[metric] !== null);
  if (!valid.length) return [];
  const scores = valid.map((r) => r.scores[metric]);
  let min = Infinity,
    max = -Infinity;
  for (const n of scores) {
    if (n < min) min = n;
    if (n > max) max = n;
  }
  if (min === max)
    return [{ label: min.toLocaleString('en-US', { maximumFractionDigits: 3 }), rows: valid }];
  const count = Math.min(20, Math.max(2, Math.ceil(Math.sqrt(valid.length)))),
    width = (max - min) / count;
  const format = (n) => n.toLocaleString('en-US', { maximumSignificantDigits: 5 });
  const bins = Array.from({ length: count }, (_, i) => ({
    label: `${format(min + i * width)} – ${format(min + (i + 1) * width)}${
      i === count - 1 ? ' (inclusive)' : ''
    }`,
    rows: [],
  }));
  valid.forEach((r) =>
    bins[Math.min(count - 1, Math.floor((r.scores[metric] - min) / width))].rows.push(r)
  );
  return bins;
}
function scoreHistogram(title, rows, metric, kind) {
  const activeRange = scoreRange(kind);
  const originalBins = scoreBins(rows, metric);
  const normalizationSelection =
    state.cohortRange?.kind === 'normalization' && kind !== 'aams'
      ? new Set(state.cohortRange.pairs)
      : null;
  const bins = originalBins.map((bin) => ({
    ...bin,
    rows: normalizationSelection
      ? bin.rows.filter((row) => normalizationSelection.has(row.pair))
      : bin.rows,
  }));
  if (!bins.length)
    return `<div class="cohort-chart"><h4>Distribution ${esc(
      title
    )}</h4><p class="cohort-empty">No numeric scores available.</p></div>`;
  const max = Math.max(1, ...bins.map((b) => b.rows.length));
  const range = activeRange ? new Set(activeRange.pairs) : null;
  return `<div class="cohort-chart"><h4>Distribution ${esc(title)}</h4>${histogramControls(
    kind
  )}<div class="histogram" data-histogram="${kind}" aria-label="Distribution ${esc(title)}">${bins
    .map(
      (b, i) =>
        `<button class="hist-bin ${
          activeRange &&
          activeRange.kind === kind &&
          i >= activeRange.startBin &&
          i <= activeRange.endBin
            ? 'active'
            : ''
        }" data-kind="${kind}" data-bin="${i}" data-tooltip="${esc(b.label)} : ${
          b.rows.length
        } pairs" aria-label="${esc(b.label)} : ${b.rows.length} pairs" ${
          b.rows.length ? '' : 'disabled'
        }><span class="hist-count">${b.rows.length}</span><span class="hist-bar" style="height:${
          (b.rows.length / max) * 100
        }%"></span>${
          range && ['scatter', 'pairs', 'heatmap'].includes(activeRange.source)
            ? `<span class="hist-scatter-selected" style="height:${
                ((range.size === 1
                  ? b.rows.some((row) => range.has(row.pair))
                    ? b.rows.length
                    : 0
                  : b.rows.filter((row) => range.has(row.pair)).length) /
                  max) *
                100
              }%" aria-hidden="true"></span>`
            : ''
        }</button>`
    )
    .join('')}<span class="hist-brush" hidden></span></div><div class="hist-axis"><span>${esc(
    bins[0].label.split(' – ')[0]
  )}</span><span>Score ${esc(title)} →</span><span>${esc(
    bins[bins.length - 1].label.split(' – ').pop().replace(' (inclusive)', '')
  )}</span>
    </div>
    <p class="cohort-note">Drag across intervals to select a range, or click an interval. The adjacent pair chart and score tables are filtered.</p>
    </div>`;
}
function scoreBars(title, rows, metric, kind) {
  const valid = rows
    .filter((r) => r.scores[metric] !== null)
    .sort((a, b) => b.scores[metric] - a.scores[metric] || a.pair.localeCompare(b.pair));
  const selected = scoreSelectionPairs(kind);
  if (!valid.length)
    return `<div class="cohort-chart"><h4>${esc(
      title
    )}</h4><p class="cohort-empty">No matching pairs.</p></div>`;
  const max = Math.max(1, ...valid.map((r) => Math.abs(r.scores[metric])));
  return `<div class="cohort-chart"><h4>${esc(
    title
  )}</h4><div class="bars score-bars" data-score-pair-bars="${kind}">${valid
    .map(
      (r) =>
        `<div class="bar-row"><span class="bar-label" title="${esc(r.pair)}">${esc(
          r.pair
        )}</span><button class="track ${
          selected && !selected.has(r.pair) ? 'aams-unselected' : ''
        } ${r.pair === scorePair(kind) ? 'active' : ''}" data-pair="${esc(
          r.pair
        )}" data-pair-source="${kind}" data-tooltip="${esc(r.pair)}: ${esc(
          r.scores[metric]
        )}" aria-label="Select ${esc(r.pair)} : ${esc(
          r.scores[metric]
        )}"><span class="fill" style="width:${
          (Math.abs(r.scores[metric]) / max) * 100
        }%"></span></button><span class="bar-value">${esc(
          r.scores[metric].toLocaleString('en-US', { maximumFractionDigits: 3 })
        )}</span></div>`
    )
    .join('')}</div>
      <p class="cohort-note">Click a pair to select it; Ctrl / Cmd + click to add or remove. Drag across rows to select several pairs.</p>
      </div>`;
}
function uniquePairs(rows) {
  const grouped = new Map();
  for (const row of rows) {
    if (!grouped.has(row.pair)) grouped.set(row.pair, []);
    grouped.get(row.pair).push(row);
  }
  return {
    map: new Map(
      [...grouped].filter(([, rs]) => rs.length === 1).map(([pair, rs]) => [pair, rs[0]])
    ),
    duplicates: [...grouped].filter(([, rs]) => rs.length > 1).map(([pair]) => pair),
  };
}
function scatter(ams, aams) {
  const left = uniquePairs(ams.rows),
    right = uniquePairs(aams.rows),
    raw = rawAmsMetric(ams.metrics);
  const series = [
    ...(raw ? [{ metric: raw, label: 'AMS', color: 'raw' }] : []),
    ...(ams.metrics.includes('ams_norm')
      ? [{ metric: 'ams_norm', label: 'AMS normalized', color: 'normalized' }]
      : []),
  ];
  if (!state.scatterSeries) state.scatterSeries = { raw: true, normalized: true };
  const legend = `<div class="scatter-series" role="group" aria-label="Choose score series"><strong>Show scores</strong>${series
    .map(
      (item) =>
        `<label><input type="checkbox" data-scatter-series="${item.color}" ${
          state.scatterSeries[item.color] ? 'checked' : ''
        }><span class="scatter-series-swatch ${item.color}"></span>${item.label}</label>`
    )
    .join('')}</div>`;
  const allPoints = series
    .filter((item) => state.scatterSeries[item.color])
    .flatMap((item) =>
      [...left.map]
        .filter(
          ([pair, r]) =>
            right.map.has(pair) &&
            Number.isFinite(r.scores[item.metric]) &&
            Number.isFinite(right.map.get(pair).scores.aams)
        )
        .map(([pair, r]) => ({
          pair,
          x: r.scores[item.metric],
          y: right.map.get(pair).scores.aams,
          ...item,
        }))
    );
  const history = scatterZoomHistory(),
    selected = history.items[history.index],
    duplicateCount = new Set([...left.duplicates, ...right.duplicates]).size;
  if (!allPoints.length) {
    state.scatterGeometry = null;
    return `<div class="cohort-chart scatter"><h4>Relation AMS / AAMS</h4>${legend}<p class="cohort-empty">No matching points for the selected series.</p></div>`;
  }
  const xs = allPoints.map((p) => p.x),
    ys = allPoints.map((p) => p.y);
  let xmin = Math.min(...xs),
    xmax = Math.max(...xs),
    ymin = Math.min(...ys),
    ymax = Math.max(...ys);
  if (xmin === xmax) {
    const pad = Math.max(Math.abs(xmin) * 0.05, 0.5);
    xmin -= pad;
    xmax += pad;
  }
  if (ymin === ymax) {
    const pad = Math.max(Math.abs(ymin) * 0.05, 0.5);
    ymin -= pad;
    ymax += pad;
  }
  if (selected) ({ xmin, xmax, ymin, ymax } = selected);
  const points = allPoints.filter((p) => p.x >= xmin && p.x <= xmax && p.y >= ymin && p.y <= ymax),
    shown = new Set(points.map((p) => p.pair)).size,
    total = new Set(allPoints.map((p) => p.pair)).size;
  const note = duplicateCount
    ? `${duplicateCount} duplicate identifiers excluded from the comparison. `
    : '';
  const x = (p) => 70 + ((p.x - xmin) / (xmax - xmin)) * 500,
    y = (p) => 215 - ((p.y - ymin) / (ymax - ymin)) * 175;
  state.scatterGeometry = points.map((p) => ({ pair: p.pair, x: x(p), y: y(p) }));
  state.scatterBounds = { xmin, xmax, ymin, ymax };
  return `<div class="cohort-chart scatter"><h4>Relation AMS / AAMS</h4>${legend}${scatterZoomControls()}<svg id="amsAamsScatter" viewBox="0 0 640 270" role="group" aria-label="Scatter plot of AMS and normalized AMS versus AAMS">
    <line x1="70" y1="215" x2="570" y2="215"/>
    <line x1="70" y1="40" x2="70" y2="215"/>
    <text x="70" y="233">${esc(
      xmin.toLocaleString('en-US', { maximumSignificantDigits: 8 })
    )}</text><text x="570" y="233" text-anchor="end">${esc(
    xmax.toLocaleString('en-US', { maximumSignificantDigits: 8 })
  )}</text><text x="60" y="215" text-anchor="end">${esc(
    ymin.toLocaleString('en-US', { maximumSignificantDigits: 8 })
  )}</text><text x="60" y="44" text-anchor="end">${esc(
    ymax.toLocaleString('en-US', { maximumSignificantDigits: 8 })
  )}</text><text x="320" y="259" text-anchor="middle">AMS score</text><text x="10" y="24">AAMS</text>${points
    .map(
      (p) =>
        `<circle cx="${x(p)}" cy="${y(p)}" r="${p.color === 'normalized' ? 4 : 7}" class="series-${
          p.color
        } ${p.pair === state.cohortPair ? 'selected' : ''}" data-pair="${esc(
          p.pair
        )}" data-pair-source="aams" tabindex="0" role="button" data-tooltip="${esc(p.pair)} · ${esc(
          p.label
        )}: ${p.x} · AAMS: ${p.y}" aria-label="${esc(p.pair)} : ${esc(p.label)} ${p.x}, AAMS ${
          p.y
        }"></circle>`
    )
    .join(
      ''
    )}<rect id="scatterBrush" class="scatter-brush" visibility="hidden" x="0" y="0" width="0" height="0">
      </rect>
      </svg>
      <p id="scatterStatus" class="cohort-note" role="status">${esc(
        note
      )} Click a point to select its pair, or drag a rectangle to zoom.</p></div>`;
}
const columnTables = {
  ams: { filters: {}, page: 0 },
  aams: { filters: {}, page: 0 },
  peptides: { filters: {}, page: 0 },
  metadata: { filters: {}, page: 0 },
};
function resetColumnTable(key) {
  columnTables[key] = { filters: {}, page: 0 };
}
function matchesColumnFilters(key, values) {
  return Object.entries(columnTables[key].filters).every(
    ([index, query]) =>
      !query.trim() ||
      String(values[index] ?? '')
        .toLocaleLowerCase()
        .includes(query.trim().toLocaleLowerCase())
  );
}
function columnFilterHeader(key, index, label) {
  const sort = columnTables[key].sort,
    active = sort?.index === index,
    desc = active && sort.direction === -1;
  return `<th scope="col"${
    active ? ` aria-sort="${desc ? 'descending' : 'ascending'}"` : ''
  }><div class="column-heading"><span title="${esc(label)}">${esc(
    label
  )}</span><span class="column-sort"><button type="button" data-column-sort="${key}" data-column-index="${index}" aria-label="Sort ${esc(
    label
  )} ${active && !desc ? 'descending' : 'ascending'}" aria-pressed="${!!active}">${
    desc ? '▼' : '▲'
  }</button></span></div><div class="filter-input"><input class="column-filter" type="search" data-column-filter="${key}" data-column-index="${index}" value="${esc(
    columnTables[key].filters[index] || ''
  )}" placeholder="Filter" aria-label="Filter ${esc(label)}"><button type="button" data-clear-text-filter aria-label="Clear ${esc(
    label
  )} filter">×</button></div></th>`;
}
function sortColumnRows(key, rows, values) {
  const sort = columnTables[key].sort;
  if (!sort) return rows;
  const get = (row) => String(values(row)[sort.index] ?? '').trim();
  return rows.slice().sort((a, b) => {
    const x = get(a),
      y = get(b);
    if (!x || !y) return !x && !y ? 0 : !x ? 1 : -1;
    const numeric = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i;
    return (
      (numeric.test(x) && numeric.test(y)
        ? Number(x) - Number(y)
        : x.localeCompare(y, undefined, { numeric: true, sensitivity: 'base' })) * sort.direction
    );
  });
}
function tablePagination(key, count) {
  const page = columnTables[key].page,
    pages = Math.max(1, Math.ceil(count / 50));
  return `<div class="pagination"><span>${
    count
      ? `${fmt(page * 50 + 1)}–${fmt(Math.min((page + 1) * 50, count))} of ${fmt(count)} rows`
      : 'No matching rows'
  }</span><div><button type="button" data-column-page="${key}" data-direction="-1" ${
    page === 0 ? 'disabled' : ''
  }>← Previous</button><button type="button" data-column-page="${key}" data-direction="1" ${
    page >= pages - 1 ? 'disabled' : ''
  }>Next →</button></div></div>`;
}
function renderColumnTable(key) {
  if (key === 'ams') renderScoreTable('amsScoreTable', state.cohortData?.ams, 'AMS scores');
  else if (key === 'peptides') refreshPeptideCohort(true);
  else if (key === 'metadata') renderClinicalPreview();
}
document.addEventListener('input', (event) => {
  const input = event.target;
  if (!input.matches?.('[data-column-filter]')) return;
  const key = input.dataset.columnFilter,
    index = input.dataset.columnIndex,
    root = input.closest('.score-table, #peptideDetails, #clinicalPreview'),
    scroll = root?.querySelector('.table-scroll'),
    left = scroll?.scrollLeft || 0,
    top = scroll?.scrollTop || 0,
    start = input.selectionStart,
    end = input.selectionEnd,
    inputTop = input.getBoundingClientRect().top;
  columnTables[key].filters[index] = input.value;
  columnTables[key].page = 0;
  if (key === 'peptides' && index === '1') {
    $('peptideHeatSearch').value = input.value;
    $('peptideHeatLocalSearch').value = input.value;
    state.peptideHeatHistory = [null];
    state.peptideHeatIndex = 0;
  }
  if (key === 'peptides' && state.peptideDetails) state.peptideDetails.page = 0;
  const pagePosition = { left: window.scrollX, top: window.scrollY };
  if (key === 'ams') renderCohort('ams');
  else if (key === 'peptides') renderCohort('aams', { refreshPeptides: true });
  else renderColumnTable(key);
  window.scrollTo({ ...pagePosition, behavior: 'instant' });
  const fresh = root?.querySelector(`[data-column-filter="${key}"][data-column-index="${index}"]`),
    newScroll = root?.querySelector('.table-scroll');
  if (newScroll) {
    newScroll.scrollLeft = left;
    newScroll.scrollTop = top;
  }
  if (fresh) {
    fresh.focus({ preventScroll: true });
    if (start !== null) fresh.setSelectionRange(start, end);
    if (key === 'ams' || key === 'peptides')
      window.scrollBy({
        top: fresh.getBoundingClientRect().top - inputTop,
        left: 0,
        behavior: 'instant',
      });
  }
});
document.addEventListener('click', (event) => {
  const clearFilter = event.target.closest('[data-clear-text-filter]');
  if (clearFilter) {
    const input = clearFilter.previousElementSibling;
    input.focus({ preventScroll: true });
    input.value = '';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    return;
  }
  const sort = event.target.closest('[data-column-sort]');
  if (sort) {
    const key = sort.dataset.columnSort,
      index = Number(sort.dataset.columnIndex),
      previous = columnTables[key].sort,
      root = sort.closest('.score-table, #peptideDetails, #clinicalPreview'),
      scroll = root?.querySelector('.table-scroll'),
      left = scroll?.scrollLeft || 0,
      top = scroll?.scrollTop || 0;
    columnTables[key].sort = {
      index,
      direction: previous?.index === index ? -previous.direction : 1,
    };
    columnTables[key].page = 0;
    if (key === 'peptides' && state.peptideDetails) state.peptideDetails.page = 0;
    renderColumnTable(key);
    const newScroll = root?.querySelector('.table-scroll');
    if (newScroll) {
      newScroll.scrollLeft = left;
      newScroll.scrollTop = top;
    }
    root
      ?.querySelector(`[data-column-sort="${key}"][data-column-index="${index}"]`)
      ?.focus({ preventScroll: true });
    return;
  }
  const amsPair = event.target.closest('[data-select-ams-pair]');
  if (amsPair) {
    keepViewportPosition($('amsScoreTable'), () =>
      selectScorePairClick(amsPair.dataset.selectAmsPair, 'ams', event)
    );
    return;
  }
  const pair = event.target.closest('[data-open-pair]');
  if (pair) {
    openPairDetails(pair.dataset.openPair, pair.dataset.pairSource);
    return;
  }
  const clear = event.target.closest('[data-clear-score-selection]');
  if (clear) {
    const kind = clear.dataset.clearScoreSelection || 'ams';
    const anchor = clear.closest('#amsScoreTable');
    if (anchor) {
      columnTables.ams.filters = {};
      columnTables.ams.page = 0;
      keepViewportPosition(anchor, () => clearHistogramSelection(kind));
    } else clearHistogramSelection(kind);
    return;
  }
  const button = event.target.closest('[data-column-page]');
  if (button) {
    const key = button.dataset.columnPage;
    columnTables[key].page += Number(button.dataset.direction);
    renderColumnTable(key);
  }
});
function scoreTableRows(data, kind) {
  if (kind !== 'ams') return { rows: data.rawRows, deltaIndex: -1, normalizedIndex: -1 };
  const headers = data.headers.map((h) => h.trim().toLowerCase()),
    rawIndex = headers.indexOf(rawAmsMetric(headers)),
    normalizedIndex = headers.indexOf('ams_norm');
  if (rawIndex < 0 || normalizedIndex < 0)
    return { rows: data.rawRows, deltaIndex: -1, normalizedIndex };
  const deltaIndex = data.headers.length,
    rows = data.rawRows.map((row) => {
      const raw = number(row[rawIndex]),
        normalized = number(row[normalizedIndex]),
        copy = row.slice(0, deltaIndex);
      while (copy.length < deltaIndex) copy.push('');
      copy[deltaIndex] = raw === null || normalized === null ? '' : String(raw - normalized);
      return copy;
    });
  return { rows, deltaIndex, normalizedIndex };
}
function amsColumnPairs(data) {
  if (!data || !Object.values(columnTables.ams.filters).some((value) => value.trim())) return null;
  const pair = data.headers.findIndex((name) => name.trim().toLowerCase() === 'pair');
  return new Set(
    scoreTableRows(data, 'ams')
      .rows.filter((row) => matchesColumnFilters('ams', row))
      .map((row) => String(row[pair] || '').trim())
  );
}
function csvExportButton() {
  return `<button type="button" class="peptide-export" data-table-csv>
    <svg class="download-icon" aria-hidden="true"><use href="#downloadIcon" /></svg>
    Export filtered table (CSV)
  </button>`;
}

function bindCsvExport(target, name, headers, readRows) {
  const button = target.querySelector('[data-table-csv]');
  if (!button) return;
  button.addEventListener('click', () => {
    const quote = (value) => '"' + String(value ?? '').replace(/"/g, '""') + '"';
    const lines = [headers, ...readRows()].map((row) => row.map(quote).join(','));
    const blob = new Blob(['\ufeff', lines.join('\r\n')], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');
    const run = (state.run || 'run').replace(/[^a-z0-9._-]+/gi, '_');
    link.href = url;
    link.download = run + '-' + name + '.csv';
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 60000);
  });
}

function renderScoreTable(target, data, title) {
  if (!data) {
    $(target).innerHTML = '';
    return;
  }
  const kind = target === 'amsScoreTable' ? 'ams' : 'aams';
  const hidden =
    kind === 'ams'
      ? new Set(['orientation', 'donor_table', 'recipient_table', 'mismatches_table'])
      : new Set();
  const columns = data.headers
    .map((name, index) => ({ name, index }))
    .filter((column) => !hidden.has(column.name.trim().toLowerCase()));
  const tableData = scoreTableRows(data, kind);
  if (tableData.deltaIndex >= 0) {
    const at = columns.findIndex((column) => column.index === tableData.normalizedIndex);
    columns.splice(at + 1, 0, { name: 'Δ AMS − AMS normalized', index: tableData.deltaIndex });
  }
  const pairIndex = data.headers.findIndex((h) => h.trim().toLowerCase() === 'pair');
  const selected = scoreSelectionPairs(kind),
    activePair = scorePair(kind);
  const rows = tableData.rows.filter((row) => {
    const pair = (row[pairIndex] || '').trim();
    return (
      (!activePair || pair === activePair) &&
      (!selected || selected.has(pair)) &&
      matchesColumnFilters(kind, row)
    );
  });
  const table = columnTables[kind];
  const filtered =
    !!activePair || !!selected || Object.values(table.filters).some((value) => value.trim());
  table.page = Math.min(table.page, Math.max(0, Math.ceil(rows.length / 50) - 1));
  const visible = sortColumnRows(kind, rows, (row) => row).slice(
    table.page * 50,
    (table.page + 1) * 50
  );
  $(target).innerHTML = `<div class="table-heading"><h3>${esc(
    title
  )}</h3>${csvExportButton()}</div>${
    filtered
      ? `<p class="cohort-note">Showing ${fmt(rows.length)} of ${fmt(
          data.rawRows.length
        )} rows. <button type="button" class="text-btn" data-clear-score-selection="${kind}">Show all pairs</button></p>`
      : ''
  }<div class="table-scroll"><table><thead><tr>${columns
    .map(({ name, index }) => columnFilterHeader(kind, index, displayMetric(name)))
    .join('')}</tr></thead><tbody>${visible
    .map(
      (row) =>
        `<tr>${columns
          .map(({ index }) => {
            const value = row[index] ?? '';
            return index === pairIndex && String(value).trim()
              ? `<td><button type="button" class="pair-link" ${
                  kind === 'ams' ? 'data-select-ams-pair' : 'data-open-pair'
                }="${esc(String(value).trim())}" data-pair-source="${kind}">${esc(
                  value
                )}</button></td>`
              : `<td title="${esc(value)}">${esc(value)}</td>`;
          })
          .join('')}</tr>`
    )
    .join('')}</tbody></table></div>${tablePagination(kind, rows.length)}`;
  bindCsvExport(
    $(target),
    'ams-scores',
    columns.map(({ name }) => displayMetric(name)),
    () =>
      sortColumnRows(kind, rows, (row) => row).map((row) => columns.map(({ index }) => row[index]))
  );
}
function pairDetailOption(select, pair) {
  const prefix = pair.toLowerCase() + '_';
  const matches = [...select.options].filter(
    (option) => option.value && option.value.split('/').pop().toLowerCase().startsWith(prefix)
  );
  return matches.length === 1 ? matches[0].value : null;
}
function openPairDetails(pair, kind) {
  if (kind === 'aams') {
    state.peptideFilters = { hla: null, rank: null };
    resetColumnTable('peptides');
    selectAamsPairs([pair]);
    refreshPeptideCohort(false);
    renderPeptidePairOptions();
    $('peptideSection').scrollIntoView({ behavior: 'smooth', block: 'start' });
    return;
  }
  const select = $('mismatchTable'),
    path = pairDetailOption(select, pair);
  if (path) {
    select.value = path;
    loadMismatches();
  } else {
    select.value = '';
    state.mismatchRequest++;
    clearRare();
    $('mismatchStatus').textContent = `No unique mismatch table found for ${pair}.`;
  }
  $('mismatchSection').scrollIntoView({ behavior: 'smooth', block: 'start' });
}

function normalizationRegression(data, rawMetric) {
  const headers = data.headers.map((header) => header.trim().toLowerCase()),
    common = headers.indexOf('common_ref'),
    total = headers.indexOf('total_ref'),
    raw = headers.indexOf(rawMetric);
  if (common < 0 || total < 0 || raw < 0 || !data.rawRows.length) return null;
  const points = data.rawRows.map((row) => ({
    common: number(row[common]),
    total: number(row[total]),
    ams: number(row[raw]),
  }));
  if (points.some((p) => p.common === null || p.total === null || p.total <= 0 || p.ams === null))
    return null;
  const n = points.length;
  for (const point of points) point.ratio = point.common / point.total;
  const meanX = points.reduce((sum, p) => sum + p.ratio, 0) / n,
    meanY = points.reduce((sum, p) => sum + p.ams, 0) / n;
  let xx = 0,
    xy = 0,
    yy = 0;
  for (const p of points) {
    const dx = p.ratio - meanX,
      dy = p.ams - meanY;
    xx += dx * dx;
    xy += dx * dy;
    yy += dy * dy;
  }
  const slope = xx === 0 ? 0 : xy / xx,
    intercept = meanY - slope * meanX,
    r2 = yy === 0 ? null : Math.max(0, Math.min(1, (xy * xy) / (xx * yy || 1)));
  return { n, meanX, slope, intercept, r2 };
}
function normalizationDeltaColor(delta, maxDelta) {
  if (!maxDelta) return '#a6a6a6';
  const ratio = Math.min(1, Math.abs(delta) / maxDelta),
    neutral = [166, 166, 166],
    end = delta < 0 ? [44, 103, 171] : [224, 130, 20];
  return `rgb(${neutral
    .map((value, i) => Math.round(value + (end[i] - value) * ratio))
    .join(',')})`;
}
function normalizationSelectionSignature() {
  return JSON.stringify([
    state.cohortPair,
    state.cohortRange?.kind,
    state.cohortRange?.pairs,
    columnTables.ams.filters,
  ]);
}
function normalizationChart(data) {
  const raw = rawAmsMetric(data?.metrics);
  if (!raw || !data.metrics.includes('ams_norm')) return '';
  const allRows = data.rows
    .filter((row) => Number.isFinite(row.scores[raw]) && Number.isFinite(row.scores.ams_norm))
    .map((row) => ({
      pair: row.pair,
      raw: row.scores[raw],
      normalized: row.scores.ams_norm,
      delta: row.scores.ams_norm - row.scores[raw],
    }));
  if (!allRows.length) return '';
  const selection = state.cohortRange ? new Set(state.cohortRange.pairs) : null;
  const columnPairs = amsColumnPairs(data);
  const baseRows = allRows.filter(
    (row) =>
      (!columnPairs || columnPairs.has(row.pair)) &&
      (!state.cohortPair || row.pair === state.cohortPair) &&
      (!selection || selection.has(row.pair))
  );
  const signature = normalizationSelectionSignature();
  if (!state.normalizationZoom || state.normalizationZoom.signature !== signature)
    state.normalizationZoom = {
      signature,
      items: [null],
      index: 0,
      baseSelection: { pair: state.cohortPair, range: state.cohortRange },
    };
  const history = state.normalizationZoom,
    bounds = history.items[history.index];
  state.normalizationBaseRows = baseRows;
  const rows = baseRows.filter(
    (row) =>
      !bounds ||
      (row.raw >= bounds.xmin &&
        row.raw <= bounds.xmax &&
        row.normalized >= bounds.ymin &&
        row.normalized <= bounds.ymax)
  );
  const selectionInfo = `<div class="heat-zoom-controls" aria-label="Normalization plot zoom"><button type="button" data-normalization-nav="back" ${
    history.index === 0 ? 'disabled' : ''
  } aria-label="Previous zoom">←</button><button type="button" data-normalization-nav="forward" ${
    history.index >= history.items.length - 1 ? 'disabled' : ''
  } aria-label="Next zoom">→</button><button type="button" data-normalization-nav="home" ${
    history.index === 0 && !state.cohortPair && !selection ? 'disabled' : ''
  }>Full view</button></div>`;
  const values = (baseRows.length ? baseRows : allRows).flatMap((row) => [row.raw, row.normalized]);
  const min = Math.min(...values),
    max = Math.max(...values),
    lo = min === max ? min - 0.5 : min,
    hi = min === max ? max + 0.5 : max;
  let { xmin, xmax, ymin, ymax } = bounds || { xmin: lo, xmax: hi, ymin: lo, ymax: hi };
  const singlePair = new Set(rows.map((row) => row.pair)).size === 1;
  const xpad = Math.max((xmax - xmin) * (singlePair ? 0.15 : 0.06), singlePair ? 0.5 : 0),
    ypad = Math.max((ymax - ymin) * (singlePair ? 0.15 : 0.06), singlePair ? 0.5 : 0);
  xmin -= xpad;
  xmax += xpad;
  ymin -= ypad;
  ymax += ypad;
  state.normalizationBounds = { xmin, xmax, ymin, ymax };
  const x = (value) => 70 + ((value - xmin) / (xmax - xmin)) * 460,
    y = (value) => 260 - ((value - ymin) / (ymax - ymin)) * 220,
    format = (value) => value.toLocaleString('en-US', { maximumFractionDigits: 3 });
  const maxDelta = Math.max(...allRows.map((row) => Math.abs(row.delta)));
  const points = rows
    .map((row) => {
      const delta = row.delta > 0 ? '+' + format(row.delta) : format(row.delta),
        description = `${row.pair} · AMS: ${format(row.raw)} · AMS normalized: ${format(
          row.normalized
        )} · Δ: ${delta}`;
      return `<g class="normalization-point" data-tooltip="${esc(
        description
      )}" tabindex="0" role="img" aria-label="${esc(
        description
      )}"><line class="normalization-correction" x1="${x(row.raw)}" x2="${x(row.raw)}" y1="${y(
        row.raw
      )}" y2="${y(row.normalized)}"/><circle cx="${x(row.raw)}" cy="${y(
        row.normalized
      )}" r="5" style="fill:${normalizationDeltaColor(row.delta, maxDelta)}"/></g>`;
    })
    .join('');
  const regression = normalizationRegression(data, raw),
    regFormat = (n) =>
      Number(n.toPrecision(5)).toLocaleString('en-US', { maximumFractionDigits: 6 });
  const regressionInfo = regression
    ? `<div class="normalization-regression"><strong>Normalization regression</strong><p>AMS = ${esc(
        regFormat(regression.intercept)
      )} + (${esc(regFormat(regression.slope))} × reference ratio) · ${fmt(regression.n)} pairs${
        regression.r2 === null ? '' : ` · R² ${esc(regFormat(regression.r2))}`
      }</p><p>Mean reference ratio: ${esc(
        regFormat(regression.meanX)
      )}. Normalized AMS = AMS + slope × (mean ratio − pair ratio), truncated to an integer.</p>
        <p>The regression is reconstructed from common_ref / total_ref for all rows, before the ratio is rounded for display.</p>
        </div>`
    : '<p class="cohort-note">Regression unavailable: complete common_ref, total_ref and AMS values are required.</p>';
  return `<section class="normalization-chart"><h3>AMS / AMS normalized</h3>${selectionInfo}<p class="cohort-note">Drag a box to zoom independently; double-click or use Full view to reset this plot. Each point represents a pair. The dotted segment shows the correction from AMS to normalized AMS; points on the diagonal are unchanged.</p>
    <svg id="normalizationScatter" class="normalization-scatter" viewBox="0 0 600 310" role="group" aria-label="AMS versus normalized AMS, with a dotted correction for each pair">
    <defs>
    <clipPath id="normalizationClip">
    <rect x="70" y="40" width="460" height="220"/>
    </clipPath>
    </defs>
    <g clip-path="url(#normalizationClip)">
    <line class="normalization-reference" x1="${x(lo)}" y1="${y(lo)}" x2="${x(hi)}" y2="${y(
    hi
  )}"/>${points}</g>
    ${
      rows.length
        ? ''
        : '<text x="300" y="150" text-anchor="middle">No matching pairs in this view</text>'
    }
    <line class="normalization-axis-line" x1="70" y1="260" x2="530" y2="260"/>
    <line class="normalization-axis-line" x1="70" y1="260" x2="70" y2="40"/>
    <text x="70" y="278">${esc(format(xmin))}</text><text x="530" y="278" text-anchor="end">${esc(
    format(xmax)
  )}</text><text x="60" y="264" text-anchor="end">${esc(
    format(ymin)
  )}</text><text x="60" y="44" text-anchor="end">${esc(format(ymax))}</text>
    <text x="300" y="302" text-anchor="middle">AMS</text>
    <text x="8" y="22">AMS normalized</text>
    <rect id="normalizationBrush" class="scatter-brush" visibility="hidden"/>
    </svg>
    <div class="normalization-delta-legend" aria-label="Color scale for normalized AMS minus AMS">
    <span>Δ AMS normalized − AMS</span>${
      maxDelta
        ? `<span>${esc(
            format(-maxDelta)
          )}</span><span class="normalization-delta-gradient" aria-hidden="true"></span><span>${esc(
            format(maxDelta)
          )}</span><span>0 at center</span>`
        : '<span class="normalization-delta-zero" aria-hidden="true"></span><span>0 for all pairs</span>'
    }</div>${regressionInfo}</section>`;
}
function keepViewportPosition(anchor, action) {
  const top = anchor.getBoundingClientRect().top;
  const left = window.scrollX;
  action();
  window.scrollTo({
    top: window.scrollY + anchor.getBoundingClientRect().top - top,
    left,
    behavior: 'instant',
  });
}

function resetNormalizationView() {
  clearHistogramSelection('ams', $('amsNormalizationChart'));
}
function applyNormalizationZoom(index) {
  const history = state.normalizationZoom;
  if (!history || index < 0 || index >= history.items.length) return;
  history.index = index;
  const view = history.items[index];
  if (view) {
    state.cohortPair = null;
    state.cohortRange = view.selection;
  } else {
    state.cohortPair = history.baseSelection.pair;
    state.cohortRange = history.baseSelection.range;
  }
  history.signature = normalizationSelectionSignature();
  keepViewportPosition($('amsNormalizationChart'), () => renderCohort('ams'));
}
function renderNormalizationView() {
  const target = $('amsNormalizationChart');
  target.innerHTML = normalizationChart(state.cohortData?.ams);
  const history = state.normalizationZoom;
  if (!history) return;
  function navigate(index) {
    applyNormalizationZoom(index);
  }
  target.querySelectorAll('[data-normalization-nav]').forEach((button) =>
    button.addEventListener('click', () => {
      if (button.dataset.normalizationNav === 'home') resetNormalizationView();
      else navigate(history.index + (button.dataset.normalizationNav === 'back' ? -1 : 1));
    })
  );
  const svg = $('normalizationScatter');
  if (!svg) return;
  const brush = $('normalizationBrush'),
    bounds = state.normalizationBounds;
  let start = null;
  const point = (event) => {
    const r = svg.getBoundingClientRect();
    return {
      x: Math.max(70, Math.min(530, ((event.clientX - r.left) * 600) / r.width)),
      y: Math.max(40, Math.min(260, ((event.clientY - r.top) * 310) / r.height)),
    };
  };
  svg.addEventListener('pointerdown', (event) => {
    if (event.button !== 0) return;
    const r = svg.getBoundingClientRect(),
      x = ((event.clientX - r.left) * 600) / r.width,
      y = ((event.clientY - r.top) * 310) / r.height;
    if (x < 70 || x > 530 || y < 40 || y > 260) return;
    start = point(event);
    svg.setPointerCapture(event.pointerId);
    event.preventDefault();
  });
  svg.addEventListener('pointermove', (event) => {
    if (!start) return;
    const p = point(event);
    brush.setAttribute('visibility', 'visible');
    for (const [key, value] of Object.entries({
      x: Math.min(start.x, p.x),
      y: Math.min(start.y, p.y),
      width: Math.abs(start.x - p.x),
      height: Math.abs(start.y - p.y),
    }))
      brush.setAttribute(key, String(value));
    hideChartTooltip();
  });
  svg.addEventListener('pointerup', (event) => {
    if (!start) return;
    const p = point(event),
      origin = start;
    start = null;
    brush.setAttribute('visibility', 'hidden');
    if (Math.abs(p.x - origin.x) < 3 || Math.abs(p.y - origin.y) < 3) return;
    const view = {
      xmin: bounds.xmin + ((Math.min(origin.x, p.x) - 70) / 460) * (bounds.xmax - bounds.xmin),
      xmax: bounds.xmin + ((Math.max(origin.x, p.x) - 70) / 460) * (bounds.xmax - bounds.xmin),
      ymin: bounds.ymin + ((260 - Math.max(origin.y, p.y)) / 220) * (bounds.ymax - bounds.ymin),
      ymax: bounds.ymin + ((260 - Math.min(origin.y, p.y)) / 220) * (bounds.ymax - bounds.ymin),
    };
    const pairs = [
      ...new Set(
        state.normalizationBaseRows
          .filter(
            (row) =>
              row.raw >= view.xmin &&
              row.raw <= view.xmax &&
              row.normalized >= view.ymin &&
              row.normalized <= view.ymax
          )
          .map((row) => row.pair)
      ),
    ];
    view.selection = {
      kind: 'normalization',
      pairs,
      label: 'AMS / AMS normalized rectangular selection',
    };
    history.items = history.items.slice(0, history.index + 1);
    history.items.push(view);
    navigate(history.items.length - 1);
  });
  svg.addEventListener('pointercancel', () => {
    start = null;
    brush.setAttribute('visibility', 'hidden');
  });
  svg.addEventListener('dblclick', resetNormalizationView);
}
function applyScatterSelection() {
  const history = scatterZoomHistory(),
    zoomed = history.index > 0;
  const pairs = [...new Set((state.scatterGeometry || []).map((point) => point.pair))];
  for (const kind of ['ams', 'aams']) {
    if (zoomed)
      setScoreRange(kind, { kind, source: 'scatter', pairs, label: 'Relation AMS / AAMS zoom' });
    else if (scoreRange(kind)?.source === 'scatter') setScoreRange(kind, null);
  }
  state.page = 0;
  renderCohort('both');
}
function renderAffinityComparison() {
  const data = state.cohortData,
    metric = $('cohortMetric').value,
    target = $('affinityComparison');
  target.innerHTML = data?.ams && data.aams && metric ? scatter(data.ams, data.aams, metric) : '';
  state.scatterHighlightedPair = state.cohortPair;
  if (Array.isArray(state.scatterGeometry) && target.querySelector('#amsAamsScatter'))
    bindScatterZoom();
  target.querySelectorAll('[data-scatter-series]').forEach((el) =>
    el.addEventListener('change', () => {
      state.scatterSeries[el.dataset.scatterSeries] = el.checked;
      updateScatterView();
    })
  );
  target.querySelectorAll('[data-pair]').forEach((el) => {
    el.addEventListener('click', (event) => {
      if (!state.aamsBarDragging)
        selectScorePairClick(el.dataset.pair, el.dataset.pairSource, event);
    });
    el.addEventListener('keydown', (event) => {
      if (event.key === 'Enter' || event.key === ' ') {
        event.preventDefault();
        selectScorePairClick(el.dataset.pair, el.dataset.pairSource, event);
      }
    });
  });
}
function bindCohortCharts(target, data, metric) {
  target
    .querySelectorAll('[data-histogram]')
    .forEach((el) => attachHistogramBrush(el, data, metric));
  target.querySelectorAll('[data-bin]').forEach((el) =>
    el.addEventListener('click', (event) => {
      if (event.detail !== 0 || state.histogramDragging) return;
      selectHistogramBins(
        el.dataset.kind,
        Number(el.dataset.bin),
        Number(el.dataset.bin),
        data,
        metric
      );
    })
  );
  target.querySelectorAll('[data-pair]').forEach((el) =>
    el.addEventListener('click', (event) => {
      if (!state.aamsBarDragging)
        selectScorePairClick(el.dataset.pair, el.dataset.pairSource, event);
    })
  );
  target.querySelectorAll('[data-score-pair-bars]').forEach(bindScorePairBrush);
  target
    .querySelectorAll('[data-hist-nav]')
    .forEach((el) =>
      el.addEventListener('click', () => navigateHistogram(el.dataset.kind, el.dataset.histNav))
    );
}
function intersectPairFilters(selection, columnPairs) {
  if (!selection) return columnPairs;
  if (!columnPairs) return selection;
  return new Set([...selection].filter((pair) => columnPairs.has(pair)));
}

function visibleAmsPairs() {
  return intersectPairFilters(scoreSelectionPairs('ams'), state.amsColumnPairFilter);
}

function visibleAamsPairs() {
  return intersectPairFilters(state.peptidePairs, state.aamsColumnPairFilter);
}

function cohortViewportAnchor(scope) {
  const ids = [];
  if (scope !== 'aams')
    ids.push('countCharts', 'amsScoreTable', 'amsNormalizationChart', 'heatWindows', 'heatGenes');
  if (scope !== 'ams')
    ids.push(
      'affinityComparison',
      'affinityCharts',
      'peptideSection',
      'peptideCharts',
      'peptideDetails',
      'peptideHeatmapSection'
    );
  const elements = ids.map((id) => $(id)).filter(Boolean);
  const active = document.activeElement;
  const focused = elements.findLast((element) => element.contains(active));
  if (focused) return focused;

  const offset = $('dashboardHeader').getBoundingClientRect().bottom + 16;
  return elements.find((element) => {
    const rect = element.getBoundingClientRect();
    return rect.height > 0 && rect.bottom > offset && rect.top < window.innerHeight;
  });
}

function renderCohort(
  scope = 'all',
  { preservePeptideZoom = false, refreshPeptides = false } = {}
) {
  const data = state.cohortData;
  if (!data) return;
  const pagePosition = { left: window.scrollX, top: window.scrollY };
  const anchor = cohortViewportAnchor(scope);
  const anchorTop = anchor?.getBoundingClientRect().top;
  const metric = $('cohortMetric').value;
  const filteredRows = (rows, kind) => scorePairBarRows(rows, kind);
  if (scope === 'all' || state.cohortPair !== state.scatterHighlightedPair)
    renderAffinityComparison();
  if (scope !== 'aams') {
    const columnPairs = amsColumnPairs(data.ams);
    state.amsColumnPairFilter = columnPairs;
    const selectedAms = visibleAmsPairs(),
      amsSignature = selectedAms ? JSON.stringify([...selectedAms].sort()) : '';
    const amsSelectionChanged = amsSignature !== state.amsSelectionSignature;
    state.amsSelectionSignature = amsSignature;
    const amsPairs = [...new Set((data.ams?.rows || []).map((row) => row.pair))];
    $('amsPairFields').hidden = $('amsPairHint').hidden = !data.ams;
    renderPairCounter(
      'ams',
      amsPairs.length,
      selectedAms ? amsPairs.filter((pair) => selectedAms.has(pair)).length : null
    );
    $('amsPairsAll').hidden = !selectedAms;
    const amsSelect = $('amsPairSearch');
    amsSelect.innerHTML =
      '<option value="">Select a pair</option>' +
      amsPairs
        .filter((pair) => !columnPairs || columnPairs.has(pair))
        .map((pair) => `<option value="${esc(pair)}">${esc(pair)}</option>`)
        .join('');
    amsSelect.value = selectedAms?.size === 1 ? [...selectedAms][0] : '';
    const amsRows = data.ams
      ? data.ams.rows.filter((row) => !columnPairs || columnPairs.has(row.pair))
      : [];
    let countHtml = '';
    if (data.ams) {
      const raw = rawAmsMetric(data.ams.metrics),
        series = [
          ...(raw ? [{ metric: raw, kind: 'ams' }] : []),
          ...(data.ams.metrics.includes('ams_norm')
            ? [{ metric: 'ams_norm', kind: 'ams_norm' }]
            : []),
        ];
      countHtml =
        series
          .map(({ metric, kind }) => scoreHistogram(displayMetric(metric), amsRows, metric, kind))
          .join('') +
        series
          .map(({ metric, kind }) =>
            scoreBars(
              displayMetric(metric) + ' per pair',
              filteredRows(amsRows, kind),
              metric,
              kind
            )
          )
          .join('');
    }
    renderScoreTable('amsScoreTable', data.ams, 'AMS scores');
    const charts = $('countCharts');
    charts.innerHTML = countHtml || '<p class="cohort-empty">No AMS table selected.</p>';
    bindCohortCharts(charts, data, metric);
    renderNormalizationView();
    $('cohortSelection').textContent = state.cohortPair
      ? 'Selected pair: ' + state.cohortPair + ''
      : state.cohortRange
      ? 'Selected interval: ' +
        state.cohortRange.label +
        ' · ' +
        state.cohortRange.pairs.length +
        ' pairs'
      : '';
    $('cohortReset').hidden = !state.cohortPair && !state.cohortRange;
    if (amsSelectionChanged && state.heatData) {
      renderGenomeHeatmap();
      renderGeneHeatmap();
    }
  }
  if (scope !== 'ams') {
    const aamsSelection = state.aamsRange?.pairs || null;
    const signature = aamsSelection ? JSON.stringify([...aamsSelection].sort()) : '';
    const peptideSelectionChanged = signature !== state.aamsPairSignature;
    if (peptideSelectionChanged) {
      state.peptidePairs = aamsSelection ? new Set(aamsSelection) : null;
      state.aamsPairSignature = signature;
      if (state.peptideHeatHistory && !preservePeptideZoom)
        state.peptideHeatHistory = state.peptideHeatHistory.map((view) =>
          view ? { ...view, pairs: undefined } : null
        );
      if (state.peptideDetails) state.peptideDetails.page = 0;
    }
    const textPairs = peptideColumnPairs();
    const textSignature = textPairs ? JSON.stringify([...textPairs].sort()) : '';
    const textPairsChanged = state.aamsColumnPairSignature !== textSignature;
    state.aamsColumnPairSignature = textSignature;
    state.aamsColumnPairFilter = textPairs;

    const aamsRows = (data.aams?.rows || []).filter((row) => !textPairs || textPairs.has(row.pair));
    let affinityHtml = '';
    if (data.aams)
      affinityHtml +=
        scoreHistogram('AAMS', aamsRows, 'aams', 'aams') +
        scoreBars('AAMS per pair', filteredRows(aamsRows, 'aams'), 'aams', 'aams');
    const charts = $('affinityCharts');
    charts.innerHTML = affinityHtml || '<p class="cohort-empty">No AAMS table selected.</p>';
    bindCohortCharts(charts, data, metric);
    renderPeptidePairOptions();
    const updatePeptides = peptideSelectionChanged || textPairsChanged || refreshPeptides;
    if (updatePeptides || scope === 'all') refreshPeptideCohort(false);
    if (updatePeptides && state.peptideHeatData) renderPeptideHeatmap();
  }
  const top = anchor
    ? window.scrollY + anchor.getBoundingClientRect().top - anchorTop
    : pagePosition.top;
  window.scrollTo({ left: pagePosition.left, top, behavior: 'instant' });
}
function changeCohortTables() {
  resetColumnTable('ams');
  resetColumnTable('aams');
  state.cohortPair = null;
  state.cohortRange = null;
  state.histHistory = null;
  state.scatterHistory = null;
  state.scatterGeometry = null;
  state.page = 0;
  loadCohort();
}
$('cohortAms').addEventListener('change', changeCohortTables);
$('cohortAams').addEventListener('change', changeCohortTables);
$('cohortMetric').addEventListener('change', () => {
  state.cohortPair = null;
  state.cohortRange = null;
  state.histHistory = null;
  state.scatterHistory = null;
  state.scatterGeometry = null;
  state.page = 0;
  renderCohort();
});
$('cohortReset').addEventListener('click', () => clearHistogramSelection('ams'));

function parseVepReport(html) {
  const totalMatch = html.match(
    /<td[^>]*>\s*Variants processed\s*<\/td>\s*<td[^>]*>\s*([\d,\s]+)\s*<\/td>/i
  );
  function chart(id, optional = false) {
    const match = html.match(
      new RegExp(
        'drawTable\\(\\s*[\'"]' +
          id +
          '[\'"][\\s\\S]*?arrayToDataTable\\(\\s*\\[([\\s\\S]*?)\\]\\s*\\)'
      )
    );
    if (!match) {
      if (optional) return new Map();
      throw new Error('Table “' + id + '” is missing from the report.');
    }
    const values = new Map();
    const re = /\[\s*['"]([^'"]+)['"]\s*,\s*(\d+)\s*\]/g;
    let item;
    while ((item = re.exec(match[1]))) values.set(item[1], Number(item[2]));
    if (!values.size) throw new Error('No readable data in “' + id + '”.');
    return values;
  }
  if (!totalMatch) throw new Error('Number of processed variants is missing from the report.');
  const metadata = new Map();
  for (const row of html.matchAll(/<tr\b[^>]*>([\s\S]*?)<\/tr>/gi)) {
    const cells = [...row[1].matchAll(/<td\b[^>]*>([\s\S]*?)<\/td>/gi)].map((cell) =>
      cell[1]
        .replace(/<[^>]*>/g, '')
        .replace(/&nbsp;|&#160;/g, ' ')
        .trim()
    );
    if (cells.length >= 2) metadata.set(cells[0].toLowerCase(), cells[1]);
  }
  const version = metadata.get('vep version (api)') || null,
    assembly = metadata.get('assembly') || null;
  const sourceText = metadata.get('annotation sources') || '',
    cacheMatch = sourceText.match(/Cache:\s*([^\s;]+)/i),
    annotationSource = cacheMatch ? cacheMatch[1].replace(/\/+$/, '').split('/').pop() : null;
  const classes = chart('var_class_table'),
    consequences = chart('var_cons_table'),
    chromosomes = chart('chr_table', true);
  // VEP specifies some slice colours; unspecified slices use the Google Charts palette in report order.
  function pieColors(id, values) {
    const defaults = [
      '#3366cc',
      '#dc3912',
      '#ff9900',
      '#109618',
      '#990099',
      '#0099c6',
      '#dd4477',
      '#66aa00',
      '#b82e2e',
      '#316395',
      '#994499',
      '#22aa99',
      '#aaaa11',
      '#6633cc',
      '#e67300',
      '#8b0707',
      '#651067',
      '#329262',
      '#5574a6',
      '#3b3eac',
    ];
    const call = html.match(new RegExp('drawPie\\(\\s*[\'"]' + id + '[\'"][\\s\\S]*?\\);'));
    const match = call?.[0].match(/slices\s*:\s*\[([\s\S]*?)\]/);
    const slices = match
      ? [...match[1].matchAll(/\{([^}]*)\}/g)].map((item) => {
          const color = item[1].match(/color\s*:\s*['\"](#[0-9a-f]{3,8}|[a-z]+)['\"]/i);
          return color ? color[1] : null;
        })
      : [];
    return new Map(
      [...values.keys()].map((key, i) => [key, slices[i] || defaults[i % defaults.length]])
    );
  }
  const classColors = pieColors('var_class_pie', classes),
    consequenceColors = pieColors('var_cons_pie', consequences);
  const displayColors = {
    classes: {
      'SNP (SNV)': classColors.get(classes.has('SNV') ? 'SNV' : 'SNP'),
      Deletion: classColors.get('deletion'),
      Insertion: classColors.get('insertion'),
      'Sequence alteration': classColors.get('sequence_alteration'),
      Indel: classColors.get('indel'),
      Other: '#999999',
    },
    consequences: {
      'Stop gained': consequenceColors.get('stop_gained'),
      'Missense variants': consequenceColors.get('missense_variant'),
      'Synonymous variants': consequenceColors.get('synonymous_variant'),
      Others: '#999999',
    },
  };

  const get = (map, ...keys) => keys.reduce((sum, key) => sum + (map.get(key) || 0), 0);
  const stop = get(consequences, 'stop_gained');
  const missense = get(consequences, 'missense_variant'),
    synonymous = get(consequences, 'synonymous_variant');
  const totalConsequences = [...consequences.values()].reduce((a, b) => a + b, 0);
  return {
    version,
    annotationSource,
    assembly,
    chromosomes,
    displayColors,
    total: Number(totalMatch[1].replace(/[\s,]/g, '')),
    classes: new Map([
      ['SNP (SNV)', get(classes, 'SNV', 'SNP')],
      ['Deletion', get(classes, 'deletion')],
      ['Insertion', get(classes, 'insertion')],
      ['Sequence alteration', get(classes, 'sequence_alteration')],
      ['Indel', get(classes, 'indel')],
    ]),
    otherClasses: [...classes]
      .filter(
        ([k]) =>
          !['SNV', 'SNP', 'deletion', 'insertion', 'sequence_alteration', 'indel'].includes(k)
      )
      .reduce((s, [, n]) => s + n, 0),
    consequences: new Map([
      ['Stop gained', stop],
      ['Missense variants', missense],
      ['Synonymous variants', synonymous],
      ['Others', totalConsequences - missense - synonymous - stop],
    ]),
    totalConsequences,
  };
}
function vepChromosomeChart(values) {
  if (!values?.size)
    return '<p class="cohort-note">Variants by chromosome is unavailable in this VEP report.</p>';
  const chromosome = (name) => String(name).replace(/^chr/i, ''),
    rank = (name) => {
      const id = chromosome(name).toUpperCase();
      return /^\d+$/.test(id) ? Number(id) : { X: 23, Y: 24, M: 25, MT: 25 }[id] ?? Infinity;
    };
  const entries = [...values].sort(
      (a, b) => rank(a[0]) - rank(b[0]) || a[0].localeCompare(b[0], undefined, { numeric: true })
    ),
    max = Math.max(1, ...entries.map(([, n]) => n)),
    total = entries.reduce((sum, [, n]) => sum + n, 0),
    width = Math.max(640, entries.length * 36 + 90),
    left = 70,
    top = 30,
    height = 300,
    plotWidth = width - left - 20,
    plotHeight = 190,
    step = plotWidth / entries.length;
  const bars = entries
    .map(([name, count], i) => {
      const x = left + i * step + step * 0.15,
        h = (count / max) * plotHeight,
        label = 'Chr ' + chromosome(name),
        description = `${label}: ${fmt(count)} variants${
          total ? ' (' + ((count / total) * 100).toFixed(1) + '%)' : ''
        }`;
      return `<rect x="${x}" y="${top + plotHeight - h}" width="${
        step * 0.7
      }" height="${h}" tabindex="0" role="img" data-tooltip="${esc(description)}" aria-label="${esc(
        description
      )}"/><text transform="translate(${left + (i + 0.5) * step},${
        top + plotHeight + 14
      }) rotate(-45)" text-anchor="end">${esc(label)}</text>`;
    })
    .join('');
  return `<div id="vepChromosomes" class="cohort-chart vep-chromosomes">
    <h4>Variants by chromosome</h4>
    <div class="vep-chromosome-scroll">
    <svg viewBox="0 0 ${width} ${height}" style="min-width:${width}px" role="group" aria-label="Variant counts by chromosome from the VEP report">${[
    0, 0.5, 1,
  ]
    .map(
      (f) =>
        `<line x1="${left}" x2="${width - 20}" y1="${top + plotHeight * (1 - f)}" y2="${
          top + plotHeight * (1 - f)
        }"/><text x="${left - 8}" y="${top + plotHeight * (1 - f) + 4}" text-anchor="end">${fmt(
          Math.round(max * f)
        )}</text>`
    )
    .join('')}${bars}</svg></div></div>`;
}
function reportBars(title, values) {
  const max = Math.max(1, ...values.values());
  return `<div class="cohort-chart"><h4>${esc(title)}</h4><div class="bars">${[...values]
    .map(
      ([label, count]) =>
        `<div class="bar-row"><span class="bar-label" title="${esc(label)}">${esc(
          label
        )}</span><span class="vep-track"><span class="fill" style="width:${
          (count / max) * 100
        }%"></span></span><span class="bar-value">${fmt(count)}</span></div>`
    )
    .join('')}</div></div>`;
}
function reportPie(title, values, reportColors = {}) {
  const palettes = {
    'Variant classes': {
      'SNP (SNV)': '#327963',
      Deletion: '#719cb7',
      Insertion: '#d5a14c',
      'Sequence alteration': '#ad799e',
      Indel: '#c4786c',
      Other: '#889b92',
    },
    'Most severe consequences': {
      'Stop gained': '#b65d5d',
      'Missense variants': '#bf8d42',
      'Synonymous variants': '#76a885',
      Others: '#6a8cac',
    },
  };
  const entries = [...values].sort((a, b) => b[1] - a[1]),
    total = entries.reduce((sum, [, count]) => sum + count, 0);
  const colorFor = (label) => reportColors[label] || (palettes[title] || {})[label] || '#889b92';
  let angle = -Math.PI / 2;
  const slices = entries
    .map(([label, count], i) => {
      if (!count || !total) return '';
      const fraction = count / total,
        start = angle;
      angle += fraction * 2 * Math.PI;
      const description = `${label}: ${fmt(count)} (${(fraction * 100).toLocaleString('en-US', {
        maximumFractionDigits: 1,
      })}%)`;
      if (fraction === 1)
        return `<circle cx="100" cy="100" r="88" fill="${colorFor(
          label
        )}" tabindex="0" role="img" aria-label="${esc(description)}" data-tooltip="${esc(
          description
        )}"></circle>`;
      const x1 = 100 + 88 * Math.cos(start),
        y1 = 100 + 88 * Math.sin(start),
        x2 = 100 + 88 * Math.cos(angle),
        y2 = 100 + 88 * Math.sin(angle);
      return `<path d="M 100 100 L ${x1} ${y1} A 88 88 0 ${
        fraction > 0.5 ? 1 : 0
      } 1 ${x2} ${y2} Z" fill="${colorFor(
        label
      )}" stroke="#fff" stroke-width="1" tabindex="0" role="img" aria-label="${esc(
        description
      )}" data-tooltip="${esc(description)}"></path>`;
    })
    .join('');
  const legend = entries
    .map(
      ([label, count], i) =>
        `<li><span class="pie-swatch" style="background:${colorFor(label)}"></span><span>${esc(
          label
        )}</span><strong>${fmt(count)}${
          total
            ? ' · ' +
              ((count / total) * 100).toLocaleString('en-US', { maximumFractionDigits: 1 }) +
              '%'
            : ''
        }</strong></li>`
    )
    .join('');
  return `<div class="cohort-chart vep-pie-card ${
    title === 'Variant classes' ? 'variant-pie' : 'consequence-pie'
  }"><h4>${esc(title)}</h4>${
    total
      ? `<div class="vep-pie-layout"><svg viewBox="0 0 200 200" role="img" aria-label="${esc(
          title
        )}; counts and percentages are listed alongside">${slices}</svg><ul class="pie-legend">${legend}</ul></div>`
      : '<p class="cohort-empty">No variant classes available.</p>'
  }</div>`;
}
function setupVepReport(name) {
  const paths = [...state.runs.get(name).keys()]
    .filter((p) => /(?:vep.*summary|summary.*vep).*\.html?$/i.test(p))
    .sort();
  state.vepPath = paths[0] || '';
  $('vepStatus').textContent = paths.length
    ? 'Loading VEP report…'
    : 'No VEP report found in this run.';
  $('vepReportStats').innerHTML = '';
  if (paths.length) return loadVepReport();
}
async function loadVepReport() {
  const path = state.vepPath,
    run = state.run;
  $('vepReportStats').innerHTML = '';
  if (!path) return;
  try {
    const html = await state.runs.get(run).get(path).text();
    if (state.run !== run || state.vepPath !== path) return;
    const report = parseVepReport(html);
    if (report.otherClasses) report.classes.set('Other', report.otherClasses);
    $('vepStatus').textContent = '';
    $(
      'vepReportStats'
    ).innerHTML = `<div class="vep-totals"><div><span>VARIANTS PROCESSED</span><strong>${fmt(
      report.total
    )}</strong></div><div class="vep-metadata"><span>VEP VERSION (API)</span><strong>${esc(
      report.version || 'Not recorded'
    )}</strong></div><div class="vep-metadata"><span>ANNOTATION SOURCES</span><strong>${esc(
      report.annotationSource || 'Not recorded'
    )}</strong></div><div class="vep-metadata"><span>ASSEMBLY</span><strong>${esc(
      report.assembly || 'Not recorded'
    )}</strong></div></div><div class="cohort-charts">${reportPie(
      'Variant classes',
      report.classes,
      report.displayColors.classes
    )}${reportPie(
      'Most severe consequences',
      report.consequences,
      report.displayColors.consequences
    )}</div>${vepChromosomeChart(
      report.chromosomes
    )}<p class="cohort-note">SNP corresponds to the SNV class in the report. Stop gained corresponds to stop_gained. Others includes all remaining most severe consequences, including stop_lost and stop_retained_variant. These values come only from the VEP report and describe the VCF analyzed by VEP.</p>`;
  } catch (error) {
    if (state.run !== run) return;
    $('vepStatus').textContent = 'Could not read this VEP report: ' + error.message;
  }
}

// Directory handles are saved only on browsers that support the File System Access API.
const LAST_RUN_DB = 'allopipe-dashboard',
  LAST_RUN_STORE = 'directories';
let directorySelectionVersion = 0,
  directoryPickerUnavailable = false;
function directoryDatabase() {
  return new Promise((resolve, reject) => {
    const req = indexedDB.open(LAST_RUN_DB, 1);
    req.onupgradeneeded = () => req.result.createObjectStore(LAST_RUN_STORE);
    req.onsuccess = () => resolve(req.result);
    req.onerror = () => reject(req.error);
  });
}
async function savedDirectory(mode, handle) {
  const db = await directoryDatabase();
  try {
    return await new Promise((resolve, reject) => {
      const tx = db.transaction(LAST_RUN_STORE, mode === 'read' ? 'readonly' : 'readwrite');
      const store = tx.objectStore(LAST_RUN_STORE);
      const req =
        mode === 'read'
          ? store.get('last')
          : mode === 'delete'
          ? store.delete('last')
          : store.put(handle, 'last');
      let value;
      req.onsuccess = () => {
        value = req.result;
      };
      req.onerror = () => reject(req.error);
      tx.oncomplete = () => resolve(value);
      tx.onerror = () => reject(tx.error);
      tx.onabort = () => reject(tx.error);
    });
  } finally {
    db.close();
  }
}
async function collectDirectory(handle, prefix = handle.name) {
  const files = [];
  for await (const entry of handle.values()) {
    const path = prefix + '/' + entry.name;
    if (entry.kind === 'directory') files.push(...(await collectDirectory(entry, path)));
    else if (
      /\.(csv|tsv)$/i.test(entry.name) ||
      /(?:vep.*summary|summary.*vep).*\.html?$/i.test(entry.name) ||
      /^distrib\.png$/i.test(entry.name) ||
      /_run\.log$/i.test(entry.name)
    ) {
      const file = await entry.getFile();
      Object.defineProperty(file, 'webkitRelativePath', { value: path });
      files.push(file);
    }
  }
  return files;
}
let sessionSaveQueue = Promise.resolve();
function savedSessionSnapshot() {
  return {
    kind: 'session',
    active: state.run,
    runs: [...state.runs].map(([name, files]) => ({
      name,
      files: [...files].map(([path, file]) => ({ path, file })),
    })),
  };
}
async function rememberFiles() {
  const version = ++directorySelectionVersion,
    snapshot = savedSessionSnapshot();
  sessionSaveQueue = sessionSaveQueue
    .catch(() => {})
    .then(async () => {
      if (version !== directorySelectionVersion) return;
      try {
        await savedDirectory('write', snapshot);
        if (version === directorySelectionVersion)
          $('restoreStatus').textContent = `${snapshot.runs.length} run(s) saved in this browser.`;
      } catch (error) {
        if (version === directorySelectionVersion)
          $('restoreStatus').textContent =
            'Could not save all runs in this browser. Check available browser storage.';
      }
    });
  return sessionSaveQueue;
}
function clearSavedSession() {
  sessionSaveQueue = sessionSaveQueue
    .catch(() => {})
    .then(() => savedDirectory('delete'))
    .catch(() => {
      $('restoreStatus').textContent = 'Could not clear saved runs.';
    });
}
function restoreSession(snapshot) {
  for (const run of snapshot.runs) {
    const files = new Map();
    for (const item of run.files) {
      Object.defineProperty(item.file, 'webkitRelativePath', {
        value: item.path,
        configurable: true,
      });
      files.set(item.path, item.file);
    }
    state.runs.set(run.name, files);
  }
  const view = readDashboardView();
  const preferred = state.runs.has(view?.run) ? view.run : snapshot.active;
  const active = state.runs.has(preferred) ? preferred : state.runs.keys().next().value;
  if (active) {
    selectRun(active, active === view?.run ? view : null);
    $('restoreStatus').textContent = `${state.runs.size} run(s) restored from this browser.`;
  }
}
async function openSavedDirectory(handle) {
  $('restoreStatus').textContent = 'Loading folder…';
  try {
    const files = await collectDirectory(handle);
    addFiles(files);
    $('restoreStatus').textContent = 'Last folder: ' + handle.name;
    $('restoreRun').hidden = true;
  } catch (error) {
    $('restoreStatus').textContent = 'Could not read the folder: ' + error.message;
  }
}
async function pickRunFolder() {
  try {
    const handle = await window.showDirectoryPicker({ mode: 'read' });
    const files = await collectDirectory(handle);
    addFiles(files);
    await rememberFiles();
  } catch (error) {
    if (error.name !== 'AbortError') {
      directoryPickerUnavailable = true;
      $('restoreStatus').textContent =
        'Folder picker unavailable. Click Add a run folder again to use the standard picker.';
    }
  }
}
async function restoreLastRun() {
  if (!window.indexedDB) return;
  const version = directorySelectionVersion;
  try {
    const handle = await savedDirectory('read');
    if (!handle || version !== directorySelectionVersion) return;
    if (handle.kind === 'session') {
      restoreSession(handle);
      return;
    }
    if (handle.kind === 'files') {
      const files = handle.files.map(({ file, path }) => {
        Object.defineProperty(file, 'webkitRelativePath', { value: path, configurable: true });
        return file;
      });
      if (files.length) {
        addFiles(files);
        $('restoreStatus').textContent = 'Saved folder restored from this browser.';
      }
      return;
    }
    if (!window.showDirectoryPicker) {
      $('restoreStatus').textContent =
        'This browser cannot restore the saved folder access. Select it again.';
      return;
    }
    const permission = await handle.queryPermission({ mode: 'read' });
    if (version !== directorySelectionVersion) return;
    if (permission === 'granted') {
      await openSavedDirectory(handle);
      await rememberFiles();
    } else {
      $('restoreRun').hidden = false;
      $('restoreStatus').textContent = 'Access required: ' + handle.name;
    }
  } catch (error) {
    $('restoreStatus').textContent = 'Could not restore the last folder. Select it again.';
  }
}
$('restoreRun').addEventListener('click', async () => {
  try {
    const handle = await savedDirectory('read');
    if (!handle) return;
    const permission = await handle.requestPermission({ mode: 'read' });
    if (permission === 'granted') {
      await openSavedDirectory(handle);
      await rememberFiles();
    } else $('restoreStatus').textContent = 'Folder access was not granted.';
  } catch (error) {
    $('restoreStatus').textContent = 'Could not restore the folder: ' + error.message;
  }
});
if ('scrollRestoration' in window.history) window.history.scrollRestoration = 'manual';
restoreLastRun();

function setupMismatches(name) {
  state.rareThresholdDirty = false;
  state.mismatchRequest++;
  state.mismatchData = null;
  state.mismatchChrom = null;
  const paths = [...state.runs.get(name).keys()]
    .filter(
      (p) => /(^|\/)run_tables\//i.test(p) && /mismatches/i.test(p) && /\.(tsv|csv)$/i.test(p)
    )
    .sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
  $('mismatchTable').innerHTML =
    '<option value="">Select a mismatch table</option>' +
    paths.map((p) => `<option value="${esc(p)}">${esc(p)}</option>`).join('');
  clearRare();
  $('mismatchStatus').textContent = paths.length
    ? 'Select a pair-specific mismatch table. Statistics describe the selected table.'
    : 'No mismatch table found in this run.';
  $('mismatchTable').value = paths[0] || '';
  syncRarePairSlider();
  if (paths.length) return loadMismatches();
}
function setRareLoading(loading) {
  state.rareLoading = loading;
  for (const id of ['rareStats', 'rareCharts']) {
    $(id).setAttribute('aria-busy', String(loading));
    $(id).classList.toggle('rare-loading', loading);
  }
}
async function loadMismatches() {
  syncRarePairSlider();
  const request = ++state.mismatchRequest,
    run = state.run,
    path = $('mismatchTable').value;
  if (!path) {
    setRareLoading(false);
    clearRare();
    $('mismatchStatus').textContent = 'Select a pair-specific mismatch table.';
    return;
  }
  setRareLoading(true);
  if (!state.rareThresholdDirty) applyRunRareThreshold();
  $('mismatchStatus').textContent = 'Loading mismatch table…';
  try {
    const text = await state.runs.get(run).get(path).text();
    if (request !== state.mismatchRequest) return;
    state.rareData = parseRareFrequencies(text, path);
    setRareLoading(false);
    $('mismatchStatus').textContent = 'Selected table: ' + path;
    renderRare();
  } catch (error) {
    if (request === state.mismatchRequest) {
      setRareLoading(false);
      clearRare();
      $('mismatchStatus').textContent = 'Could not read mismatch table: ' + error.message;
    }
  }
}
function syncRarePairSlider() {
  const paths = [...$('mismatchTable').options].filter((option) => option.value),
    index = paths.findIndex((option) => option.value === $('mismatchTable').value),
    slider = $('rarePairSlider');
  slider.max = String(Math.max(0, paths.length - 1));
  slider.value = String(Math.max(0, index));
  slider.disabled = paths.length < 2;
  const path = index >= 0 ? paths[index].value : '',
    filename = path.split('/').pop() || '',
    pair = filename.match(/^(P\d+)(?:_|\.)/i)?.[1] || filename.replace(/\.(tsv|csv)$/i, '');
  $('rarePairValue').textContent = path
    ? `${pair} · ${index + 1} / ${paths.length}`
    : 'No pair selected';
  $('rarePairValue').title = path;
}
$('rarePairSlider').addEventListener('input', (event) => {
  const options = [...$('mismatchTable').options].filter((option) => option.value),
    option = options[Number(event.target.value)];
  if (option) {
    $('mismatchTable').value = option.value;
    loadMismatches();
  }
});
$('mismatchTable').addEventListener('change', loadMismatches);

function parseRunLog(text) {
  const fields = {};
  for (const line of text.split(/\r?\n/)) {
    const match = line.match(/^([A-Za-z][A-Za-z0-9_]*)\s*:\s*(.*)$/);
    if (match) fields[match[1].toLowerCase()] = match[2].trim();
  }
  return fields;
}
async function setupRunSummary(name) {
  const request = ++state.runLogRequest,
    files = state.runs.get(name),
    paths = [...files.keys()]
      .filter((p) => /(^|\/)logs\/[^/]*_run\.log$/i.test(p))
      .sort((a, b) => a.localeCompare(b));
  state.runLogs = [];
  state.rareThresholdDirty = false;
  if (state.runLogUrl) {
    URL.revokeObjectURL(state.runLogUrl);
    state.runLogUrl = null;
  }
  $('runSummaryStats').innerHTML = '';
  if (!paths.length) {
    $('runSummaryStatus').textContent = 'No pair logs found in this run.';
    return;
  }
  $('runSummaryStatus').textContent = 'Loading pair logs…';
  const results = await Promise.all(
    paths.map(async (p) => {
      try {
        const text = await files.get(p).text();
        return { path: p, text, fields: parseRunLog(text) };
      } catch (error) {
        return null;
      }
    })
  );
  if (request !== state.runLogRequest) return;
  state.runLogs = results.filter(Boolean);
  if (!state.rareThresholdDirty) applyRunRareThreshold();
  if (!state.runLogs.length) {
    $('runSummaryStatus').textContent = 'Could not read the pair logs.';
    return;
  }
  const shared = (key) => {
    const vals = [...new Set(state.runLogs.map((l) => l.fields[key] || ''))];
    return vals.length === 1 ? vals[0] || 'Not recorded' : 'Varies or missing';
  };
  const amsStarts = state.runLogs
    .map((log) => log.fields.ams_timestamp)
    .filter(Boolean)
    .sort();
  const firstAms = amsStarts.length ? amsStarts[0] : 'Not recorded';
  const items = [
    ['ALLOPIPE VERSION', shared('allopipe_version')],
    ['RUN NAME', shared('run_name')],
    ['ORIENTATION', shared('orientation')],
    ['IMPUTATION', shared('imputation')],
    ['RUN DATE', firstAms],
  ];
  $('runSummaryStats').innerHTML = items
    .map(([label, value]) => `<div><span>${esc(label)}</span><strong>${esc(value)}</strong></div>`)
    .join('');
  const missing = paths.length - state.runLogs.length;
  $('runSummaryStatus').textContent =
    'Values are read from the available pair logs. Run date is the earliest Allo-Count start in the pair logs; it may be later than the workflow launch.' +
    (missing ? ` ${missing} log(s) could not be read.` : '');
}
function setupPeptides(name) {
  state.peptideRequest++;
  resetColumnTable('peptides');
  state.peptidePairs = null;
  state.peptideCohortRows = null;
  state.aamsColumnPairFilter = null;
  state.peptideDetails = null;
  state.peptideSummary = null;
  state.peptideFilters = { hla: null, rank: null };
  for (const id of ['peptideStats', 'peptideCharts', 'peptideDetails']) $(id).innerHTML = '';
  $('peptideStatus').textContent = 'Loading cohort peptide tables…';
  renderPeptidePairOptions();
  const loading = startHeatmapLoad('peptide', 'Finding peptide tables…');
  return loadPeptideHeatmap(name, loading.update).finally(loading.finish);
}
function peptideStatistics(text, path) {
  const rows = parseDelimited(text, detectDelimiter(text, path));
  if (!rows.length) throw new Error('Empty table.');
  const headers = rows.shift(),
    get = (name) => headers.findIndex((h) => h.trim().toLowerCase() === name);
  const peptide = get('hla_peptides'),
    hla = get('hla'),
    rank = get('el_rank');
  if (peptide < 0) throw new Error('The hla_peptides column is missing.');
  const unique = new Set(),
    perHla = new Map(),
    ranks = [];
  for (const row of rows) {
    const seq = (row[peptide] || '').trim(),
      allele = hla < 0 ? '' : (row[hla] || '').trim();
    if (seq && !/^(nan|na|none|null)$/i.test(seq)) {
      unique.add(seq);
      if (allele && !/^(nan|na|none|null)$/i.test(allele)) {
        if (!perHla.has(allele)) perHla.set(allele, new Set());
        perHla.get(allele).add(seq);
      }
    }
    const n = rank < 0 ? null : number(row[rank]);
    if (n !== null) ranks.push(n);
  }
  const lengths = new Map();
  for (const seq of unique) lengths.set(seq.length, (lengths.get(seq.length) || 0) + 1);
  return { rows: rows.length, unique: unique.size, perHla, lengths, ranks };
}
function peptideBars(title, values) {
  const entries = [...values];
  if (!entries.length) return '';
  const max = Math.max(1, ...entries.map(([, n]) => n));
  return `<div class="cohort-chart"><h4>${esc(title)}</h4><div class="bars">${entries
    .map(
      ([label, n]) =>
        `<div class="bar-row"><span class="bar-label" title="${esc(label)}">${esc(
          label
        )}</span><span class="vep-track"><span class="fill" style="width:${
          (n / max) * 100
        }%"></span></span><span class="bar-value">${fmt(n)}</span></div>`
    )
    .join('')}</div></div>`;
}

function refreshSectionNav() {
  $('sectionNav').hidden = $('workspace').hidden;
  const clinical = $('clinicalSection');
  document.querySelectorAll('[data-section]').forEach((button) => {
    const target = $(button.dataset.section);
    button.hidden =
      !target ||
      !!target.closest('[hidden]') ||
      (!state.clinicalData && target !== clinical && clinical.contains(target));
  });
  document.querySelectorAll('#sectionNav details').forEach((group) => {
    group.hidden = [...group.querySelectorAll('[data-section]')].every((button) => button.hidden);
  });
  scheduleSectionHighlight();
}
document.querySelectorAll('[data-section]').forEach((button) =>
  button.addEventListener('click', (event) => {
    if (button.matches('a')) {
      event.preventDefault();
      event.stopPropagation();
    }
    const target = $(button.dataset.section);
    if (target && !target.closest('[hidden]')) {
      if (target.id === 'clinicalPreview') {
        const preview = target.querySelector('details');
        if (preview) preview.open = true;
      }
      const headerBottom = $('dashboardHeader').getBoundingClientRect().bottom;
      window.scrollTo({
        top: window.scrollY + target.getBoundingClientRect().top - headerBottom - 16,
        behavior: 'smooth',
      });
    }
  })
);

let sectionHighlightFrame = null;
function updateSectionHighlight() {
  const nav = $('sectionNav');
  if (nav.hidden || $('workspace').hidden) return;
  const offset = $('dashboardHeader').getBoundingClientRect().bottom + 32;
  const sections = [...nav.querySelectorAll('[data-section]')]
    .map((button) => ({ button, target: $(button.dataset.section) }))
    .filter(
      (item) =>
        item.target &&
        !item.button.hidden &&
        !item.target.closest('[hidden]') &&
        item.target.getBoundingClientRect().height > 0
    )
    .map((item) => ({ ...item, top: item.target.getBoundingClientRect().top }))
    .sort((a, b) => a.top - b.top);
  const last = sections.at(-1);
  const atBottom = window.scrollY + window.innerHeight >= document.documentElement.scrollHeight - 2;
  const active =
    atBottom && last?.top < window.innerHeight
      ? last
      : sections.filter((item) => item.top <= offset).at(-1) || sections[0];
  nav.querySelectorAll('[data-section]').forEach((button) => {
    if (button === active?.button) button.setAttribute('aria-current', 'location');
    else button.removeAttribute('aria-current');
  });
  nav
    .querySelectorAll('details')
    .forEach((group) =>
      group.classList.toggle('has-current-section', !!active && group.contains(active.button))
    );
}
function scheduleSectionHighlight() {
  if (sectionHighlightFrame !== null) return;
  sectionHighlightFrame = requestAnimationFrame(() => {
    sectionHighlightFrame = null;
    updateSectionHighlight();
  });
}
window.addEventListener('scroll', scheduleSectionHighlight, { passive: true });
window.addEventListener('resize', scheduleSectionHighlight);
if (typeof ResizeObserver !== 'undefined')
  new ResizeObserver(scheduleSectionHighlight).observe($('workspace'));

function parseRareFrequencies(text, path) {
  const parsed = parseDelimited(text, detectDelimiter(text, path));
  if (!parsed.length) return { columns: [], values: [], missing: 0, conflicts: 0 };
  const headers = parsed.shift(),
    columns = headers
      .map((h, i) => (/^gnomade_af(?:_[xy])?$/i.test(h.trim()) ? i : -1))
      .filter((i) => i >= 0);
  let missing = 0,
    conflicts = 0;
  const values = [];
  if (!columns.length) return { columns: [], values, missing: 0, conflicts: 0 };
  for (const row of parsed) {
    const nums = columns.map((i) => number(row[i])).filter((n) => n !== null && n >= 0 && n <= 1);
    if (!nums.length) {
      missing++;
      continue;
    }
    if (nums.some((n) => Math.abs(n - nums[0]) > 1e-9)) {
      conflicts++;
      continue;
    }
    values.push(nums[0]);
  }
  return { columns: columns.map((i) => headers[i]), values, missing, conflicts };
}
function clearRare() {
  setRareLoading(false);
  state.rareData = null;
  $('rareStats').innerHTML = '';
  $('rareCharts').innerHTML = '';
  $('rareStatus').textContent = 'Select a mismatch table.';
}
function renderRare() {
  $('rareThresholdValue').textContent = String(Number($('rareThreshold').value));
  if (document.activeElement !== $('rareThresholdNumber'))
    $('rareThresholdNumber').value = String(Number($('rareThreshold').value));
  const data = state.rareData;
  if (!data || state.rareLoading) return;
  $('rareStats').innerHTML = '';
  $('rareCharts').innerHTML = '';
  if (!data.columns.length) {
    $('rareStatus').textContent = 'No gnomAD exome allele frequency columns in this table.';
    return;
  }
  const threshold = number($('rareThreshold').value);
  if (threshold === null || threshold < 0 || threshold > 1) {
    $('rareStatus').textContent = 'Enter a threshold between 0 and 1.';
    return;
  }
  const rare = data.values.filter((v) => v < threshold).length,
    common = data.values.length - rare;
  $('rareStatus').textContent = `Based on ${data.columns.join(
    ', '
  )} in the selected mismatch table. Counts are rows, not unique variants. Only rows with valid, consistent frequencies are classified. Threshold uses AF < ${threshold}.`;
  $('rareStats').innerHTML = `<div class="mismatch-totals"><div><span>RARE · AF &lt; ${esc(
    threshold
  )}</span><strong>${fmt(rare)}</strong></div><div><span>AT OR ABOVE THRESHOLD</span><strong>${fmt(
    common
  )}</strong></div></div>`;
  if (
    threshold > 0 &&
    state.rareInitialThreshold !== undefined &&
    Math.abs(threshold - state.rareInitialThreshold) > 1e-9
  )
    $('rareCharts').innerHTML = reportBars(
      'gnomAD exome AF · table rows',
      new Map([
        ['Below threshold', rare],
        ['At or above threshold', common],
      ])
    );
}

$('rareThreshold').addEventListener('input', () => {
  state.rareThresholdDirty = true;
  renderRare();
});
$('rareThresholdReset').addEventListener('click', () => {
  $('rareThreshold').value = '0.01';
  state.rareThresholdDirty = true;
  renderRare();
});
$('rareThresholdNumber').addEventListener('input', (event) => {
  const value = event.target.valueAsNumber;
  if (!Number.isFinite(value) || value < 0 || value > 1) return;
  // Allow a typed value finer than the slider's regular keyboard increment.
  const slider = $('rareThreshold');
  slider.step = Math.abs(value * 100 - Math.round(value * 100)) < 1e-8 ? '0.01' : 'any';
  slider.value = String(value);
  state.rareThresholdDirty = true;
  renderRare();
});
$('rareThresholdNumber').addEventListener('change', (event) => {
  const value = event.target.valueAsNumber;
  if (!Number.isFinite(value) || value < 0 || value > 1)
    event.target.value = $('rareThreshold').value;
});

// Event delegation keeps tooltips working when charts are redrawn.
const chartTooltip = document.createElement('div');
chartTooltip.className = 'chart-tooltip';
chartTooltip.setAttribute('role', 'tooltip');
chartTooltip.hidden = true;
document.body.appendChild(chartTooltip);
let tooltipTarget = null;
function positionChartTooltip(x, y) {
  const gap = 12,
    rect = chartTooltip.getBoundingClientRect();
  chartTooltip.style.left =
    Math.max(8, Math.min(x + gap, window.innerWidth - rect.width - 8)) + 'px';
  chartTooltip.style.top =
    Math.max(8, Math.min(y + gap, window.innerHeight - rect.height - 8)) + 'px';
}
function showChartTooltip(target, x, y) {
  tooltipTarget = target;
  chartTooltip.textContent = target.getAttribute('data-tooltip');
  chartTooltip.hidden = false;
  positionChartTooltip(x, y);
}
function hideChartTooltip() {
  tooltipTarget = null;
  chartTooltip.hidden = true;
}
document.addEventListener('pointerover', (event) => {
  const target = event.target.closest('[data-tooltip]');
  if (target) showChartTooltip(target, event.clientX, event.clientY);
});
document.addEventListener('pointermove', (event) => {
  if (tooltipTarget) positionChartTooltip(event.clientX, event.clientY);
});
document.addEventListener('pointerout', (event) => {
  if (tooltipTarget && !tooltipTarget.contains(event.relatedTarget)) hideChartTooltip();
});
document.addEventListener('focusin', (event) => {
  const target = event.target.closest('[data-tooltip]');
  if (target) {
    const rect = target.getBoundingClientRect();
    showChartTooltip(target, rect.left + rect.width / 2, rect.bottom);
  }
});
document.addEventListener('focusout', (event) => {
  if (tooltipTarget === event.target) hideChartTooltip();
});
document.addEventListener('keydown', (event) => {
  if (event.key === 'Escape') hideChartTooltip();
});
window.addEventListener('scroll', hideChartTooltip, { passive: true });
document.addEventListener('click', hideChartTooltip);

function updateDashboardHeaderHeight() {
  document.documentElement.style.setProperty(
    '--dashboard-header-height',
    $('dashboardHeader').getBoundingClientRect().height + 'px'
  );
}
updateDashboardHeaderHeight();
if (typeof ResizeObserver !== 'undefined') {
  new ResizeObserver(updateDashboardHeaderHeight).observe($('dashboardHeader'));
} else {
  window.addEventListener('resize', updateDashboardHeaderHeight);
}

function renderHeatmapLoadingBanner() {
  const loads = state.heatmapLoads;
  const progress = ['mismatch', 'peptide']
    .filter((kind) => loads.has(kind))
    .map((kind) => loads.get(kind).percent);
  $('heatmapLoadingPercent').textContent = progress.length ? ` ${Math.min(...progress)}%` : '';
  $('heatmapLoadingBanner').hidden = !loads.size;
  $('heatmapLoadingProgress').textContent = [...loads.values()]
    .map((load) => load.message)
    .join(' · ');
  if (typeof ResizeObserver === 'undefined') updateDashboardHeaderHeight();
}
function cancelHeatmapLoad(kind) {
  if (state.heatmapLoads.delete(kind)) renderHeatmapLoadingBanner();
}
function startHeatmapLoad(kind, message) {
  const load = { message, percent: 0 };
  state.heatmapLoads.set(kind, load);
  renderHeatmapLoadingBanner();
  return {
    update(message, completed = 0, total = 0) {
      if (state.heatmapLoads.get(kind) !== load) return;
      // Keep the percentage below 100 until drawing is finished.
      const percent = total > 0 ? Math.min(99, Math.floor((100 * completed) / total)) : load.percent;
      if (load.message === message && load.percent === percent) return;
      load.message = message;
      load.percent = percent;
      renderHeatmapLoadingBanner();
    },
    finish() {
      if (state.heatmapLoads.get(kind) === load) cancelHeatmapLoad(kind);
    },
  };
}

function heatProgressMarkup() {
  return `<span class="heat-progress" aria-hidden="true"><span>0%</span></span>`;
}

function updateHeatProgress(target, completed, total, text) {
  const progress = target.querySelector('.heat-progress');
  const label = target.querySelector('.heat-loading-text');
  if (!progress || !label) return;
  const reading = total > 0 && completed < total;
  progress.classList.toggle('is-working', !reading);
  const percent = reading ? Math.floor((100 * completed) / total) : 0;
  progress.style.setProperty('--heat-progress', percent + '%');
  progress.firstElementChild.textContent = reading ? percent + '%' : '…';
  label.textContent = text;
}

function heatLoadCheckpoint() {
  let lastPause = performance.now();
  return async (update, force = false) => {
    if (!force && performance.now() - lastPause < 16) return;
    update();
    await new Promise((resolve) => setTimeout(resolve, 0));
    lastPause = performance.now();
  };
}

function setHeatPlaceholders(loading, message = 'Loading mismatch tables…') {
  $('genomeWindowCount').textContent = '';
  $('geneShownCount').textContent = '';
  $('geneExplanation').textContent = '';
  $('genomeExplanation').textContent = '';
  resetGeneMismatchView();
  for (const [id, title] of [
    ['heatWindows', 'Genomic windows'],
    ['heatGenes', 'Genes with AMS count > 0'],
  ]) {
    $(id).style.minHeight = '';
    $(id).innerHTML = `<div class="heat-block heat-placeholder" ${
      loading ? 'aria-busy="true"' : ''
    }><h4>${esc(title)}</h4><div class="heat-placeholder-content" role="status">${
      loading ? heatProgressMarkup() : ''
    }<span class="heat-loading-text">${esc(message)}</span></div></div>`;
  }
}
function updateHeatLoading(completed, total, mismatches) {
  const text =
    completed === total
      ? 'Preparing genomic windows and genes…'
      : `Reading mismatch tables… ${fmt(completed)} / ${fmt(total)} · ${fmt(
          mismatches
        )} mismatches`;
  for (const id of ['heatWindows', 'heatGenes']) {
    updateHeatProgress($(id), completed, total, text);
  }
}
function heatmapCounts(text, path) {
  const rows = parseDelimited(text, detectDelimiter(text, path));
  if (!rows.length) throw new Error('Empty mismatch table.');
  const headers = rows.shift().map((h) => h.trim().toLowerCase()),
    chrom = headers.indexOf('chrom'),
    pos = headers.indexOf('pos'),
    weight = headers.indexOf('mismatch');
  if ([chrom, pos, weight].some((i) => i < 0))
    throw new Error('CHROM, POS and mismatch are required.');
  const geneColumns = headers
    .map((h, i) => (/^(genes(?:_[xy])?|gene_id)$/i.test(h) ? i : -1))
    .filter((i) => i >= 0);
  const windows = new Map(),
    genes = new Map(),
    baseWindowGenes = new Map();
  let excluded = 0,
    missingGenes = 0;
  for (const row of rows) {
    const chromosome = (row[chrom] || '').trim(),
      position = number(row[pos]),
      count = number(row[weight]);
    if (
      !chromosome ||
      position === null ||
      !Number.isSafeInteger(position) ||
      position < 1 ||
      count === null ||
      count < 0
    ) {
      excluded++;
      continue;
    }
    if (count === 0) continue;
    const start = Math.floor((position - 1) / 50000) * 50000 + 1,
      key = JSON.stringify([chromosome, start]);
    windows.set(key, (windows.get(key) || 0) + count);
    const rowGenes = new Set();
    for (const i of geneColumns)
      for (const gene of (row[i] || '').match(/ENSG\d+(?:\.\d+)?/g) || [])
        rowGenes.add(gene.split('.')[0]);
    if (!rowGenes.size) missingGenes++;
    if (!baseWindowGenes.has(key)) baseWindowGenes.set(key, new Set());
    for (const gene of rowGenes) {
      genes.set(gene, (genes.get(gene) || 0) + count);
      baseWindowGenes.get(key).add(gene);
    }
  }
  return {
    windows,
    genes,
    baseWindowGenes,
    excluded,
    missingGenes,
    hasGeneColumns: geneColumns.length > 0,
  };
}
async function loadHeatmaps(ams, report) {
  const request = ++state.heatRequest,
    run = state.run;
  state.heatAllPairs = {};
  state.heatViewSync = false;
  state.heatPlotHeights = {};
  state.heatColorMaxCache = new Map();
  state.heatData = null;
  state.genomeFocus = null;
  state.genomePairFocus = null;
  state.geneFocus = null;
  state.genePairFocus = null;
  state.heatHistory = null;
  state.heatPages = { windows: 0, genes: 0 };
  if (!ams) {
    $('heatStatus').textContent = 'Select an AMS cohort table to load mismatch heatmaps.';
    setHeatPlaceholders(false, 'Select an AMS cohort table.');
    return;
  }
  setHeatPlaceholders(true);
  const headers = ams.headers.map((h) => h.trim().toLowerCase()),
    pairIndex = headers.indexOf('pair'),
    pathIndex = headers.indexOf('mismatches_table');
  if (pairIndex < 0 || pathIndex < 0) {
    $('heatStatus').textContent = 'The AMS table must contain pair and mismatches_table columns.';
    setHeatPlaceholders(false, 'The AMS table is missing required columns.');
    return;
  }
  const grouped = new Map();
  for (const row of ams.rawRows) {
    const pair = (row[pairIndex] || '').trim();
    if (!pair) continue;
    if (!grouped.has(pair)) grouped.set(pair, []);
    grouped.get(pair).push(row);
  }
  const files = state.runs.get(run),
    byName = new Map();
  for (const [path, file] of files) {
    if (!/(^|\/)run_tables\/[^/]*mismatches[^/]*\.(?:tsv|csv)$/i.test(path)) continue;
    const name = path.split('/').pop();
    if (!byName.has(name)) byName.set(name, []);
    byName.get(name).push({ path, file });
  }
  const pairs = [];
  let skipped = 0,
    excluded = 0,
    missingGenes = 0,
    mismatches = 0;
  const entries = [...grouped].sort((a, b) =>
    a[0].localeCompare(b[0], undefined, { numeric: true })
  );
  const checkpoint = heatLoadCheckpoint();
  const updateProgress = (completed) => {
    updateHeatLoading(completed, entries.length, mismatches);
    report(
      completed === entries.length
        ? 'Preparing mismatch heatmaps…'
        : `Mismatch tables ${fmt(completed)} / ${fmt(entries.length)}`,
      completed,
      entries.length
    );
  };
  updateProgress(0);
  for (let i = 0; i < entries.length; i++) {
    if (request !== state.heatRequest) return;
    const [pair, records] = entries[i];
    if (records.length !== 1) {
      pairs.push({ pair, data: null });
      skipped++;
    } else {
      const name = (records[0][pathIndex] || '').trim().split(/[\\/]/).pop(),
        candidates = byName.get(name);
      if (!name || !candidates || candidates.length !== 1) {
        pairs.push({ pair, data: null });
        skipped++;
      } else
        try {
          const { file, path } = candidates[0];
          const content = await file.text();
          if (request !== state.heatRequest) return;
          const data = heatmapCounts(content, path);
          data.sourceFile = file;
          data.sourcePath = path;
          pairs.push({ pair, data });
          excluded += data.excluded;
          missingGenes += data.missingGenes;
          for (const count of data.windows.values()) mismatches += count;
        } catch (error) {
          pairs.push({ pair, data: null });
          skipped++;
        }
    }
    await checkpoint(
      () => updateProgress(i + 1),
      i + 1 === entries.length
    );
  }
  if (request !== state.heatRequest) return;
  const genes = new Set();
  for (const pair of pairs)
    if (pair.data) for (const gene of pair.data.genes.keys()) genes.add(gene);
  const geneKeys = [...genes].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
  resetGeneMismatchView();
  state.heatData = { pairs, windows: [], genes: geneKeys, totalMismatches: mismatches };
  for (const pair of pairs) if (pair.data) pair.data.baseWindows = pair.data.windows;
  updateHeatWindowCounts(Number($('heatWindowSize').value) * 1000);
  $('heatStatus').textContent = `${pairs.length - skipped} / ${
    pairs.length
  } pair tables loaded. ${skipped} unavailable or ambiguous; ${excluded} invalid rows excluded; ${missingGenes} rows lack Ensembl gene IDs. Missing tables are shown as unavailable, not zero. Gene counts are not additive when a row maps to multiple genes.`;
  for (const [kind, id] of [
    ['windows', 'heatWindows'],
    ['genes', 'heatGenes'],
  ]) {
    await checkpoint(() => {
      const message = kind === 'windows' ? 'Drawing genomic windows…' : 'Drawing gene heatmap…';
      updateHeatProgress($(id), 0, 0, message);
      report(message);
    }, true);
    if (request !== state.heatRequest) return;
    try {
      renderHeatmap(kind);
    } catch (error) {
      $(
        id
      ).innerHTML = `<div class="heat-block"><p class="cohort-empty">Could not display this heatmap: ${esc(
        error.message
      )}</p></div>`;
    }
  }
}
function selectedWindowRegions(keys, size) {
  const byChrom = new Map();
  for (const key of keys) {
    const [chrom, start] = JSON.parse(key);
    if (!byChrom.has(chrom)) byChrom.set(chrom, []);
    byChrom.get(chrom).push({ start, end: start + size - 1 });
  }
  for (const [chrom, ranges] of byChrom) {
    ranges.sort((a, b) => a.start - b.start);
    const merged = [];
    for (const range of ranges) {
      const last = merged[merged.length - 1];
      if (last && range.start <= last.end + 1) last.end = Math.max(last.end, range.end);
      else merged.push({ ...range });
    }
    byChrom.set(chrom, merged);
  }
  return byChrom;
}
function windowKeysInRegions(keys, size, regions) {
  return keys.filter((key) => {
    const [chrom, start] = JSON.parse(key),
      ranges = regions.get(chrom);
    if (!ranges) return false;
    let low = 0,
      high = ranges.length;
    const end = start + size - 1;
    while (low < high) {
      const mid = (low + high) >> 1;
      if (ranges[mid].start <= end) low = mid + 1;
      else high = mid;
    }
    return low > 0 && ranges[low - 1].end >= start;
  });
}
function updateHeatWindowCounts(size) {
  const data = state.heatData;
  if (!data) return;
  const oldSize = data.windowSize || 50000,
    history = state.heatHistory?.windows;
  if (history)
    for (const view of history.items)
      if (view.keys && !view.regions) view.regions = selectedWindowRegions(view.keys, oldSize);
  const currentRegions =
    !history && state.genomeFocus ? selectedWindowRegions(state.genomeFocus, oldSize) : null;
  const keys = new Map();
  const binByBaseWindow = new Map();
  for (const pair of data.pairs) {
    if (!pair.data) continue;
    const windows = new Map(),
      windowGenes = new Map();
    for (const [key, count] of pair.data.baseWindows) {
      let windowKey = binByBaseWindow.get(key);
      if (windowKey === undefined) {
        const [chrom, start] = JSON.parse(key);
        const windowStart = Math.floor((start - 1) / size) * size + 1;
        windowKey = JSON.stringify([chrom, windowStart]);
        binByBaseWindow.set(key, windowKey);
        keys.set(windowKey, [chrom, windowStart]);
      }
      windows.set(windowKey, (windows.get(windowKey) || 0) + count);
      if (!windowGenes.has(windowKey)) windowGenes.set(windowKey, new Set());
      for (const gene of pair.data.baseWindowGenes?.get(key) || [])
        windowGenes.get(windowKey).add(gene);
    }
    pair.data.windows = windows;
    pair.data.windowGenes = windowGenes;
  }
  data.windows = [...keys.keys()].sort((a, b) => {
    const [ac, ap] = keys.get(a),
      [bc, bp] = keys.get(b);
    return ac.localeCompare(bc, undefined, { numeric: true }) || ap - bp;
  });
  data.windowSize = size;
  if (history) {
    for (const view of history.items)
      if (view.regions) view.keys = windowKeysInRegions(data.windows, size, view.regions);
    state.genomeFocus = history.items[history.index].keys;
    state.genomePairFocus = null;
  } else if (currentRegions)
    state.genomeFocus = windowKeysInRegions(data.windows, size, currentRegions);
}
let heatWindowFrame = null;
function applyHeatWindowSize() {
  const size = Number($('heatWindowSize').value);
  $('heatWindowSizeValue').textContent = fmt(size) + ' kb';
  if (!state.heatData) return;
  updateHeatWindowCounts(size * 1000);
  renderGenomeHeatmap();
}
$('heatWindowSize').addEventListener('input', () => {
  $('heatWindowSizeValue').textContent = fmt(Number($('heatWindowSize').value)) + ' kb';
  if (heatWindowFrame !== null) cancelAnimationFrame(heatWindowFrame);
  heatWindowFrame = requestAnimationFrame(() => {
    heatWindowFrame = null;
    applyHeatWindowSize();
  });
});
$('heatWindowSize').addEventListener('change', () => {
  if (heatWindowFrame !== null) {
    cancelAnimationFrame(heatWindowFrame);
    heatWindowFrame = null;
  }
  applyHeatWindowSize();
});
// Browsers can restore form values after reload; align the label and bins with that value.
window.addEventListener('pageshow', applyHeatWindowSize);
function heatMinimum(kind) {
  return state.heatMinimums?.[kind] || 1;
}
function heatMinimumInputs(kind) {
  return kind === 'genes'
    ? ['geneHeatMinSlider', 'geneHeatMinValue']
    : ['heatMinSlider', 'heatMinValue'];
}
function applyHeatMinimum(value, kind) {
  if (!Number.isFinite(value) || value < 1 || !Number.isInteger(value)) return;
  const anchor = document.activeElement?.closest('.heat-window-size')
      ? document.activeElement
      : $(heatMinimumInputs(kind)[1]),
    anchorTop = anchor.getBoundingClientRect().top;
  const slider = $(heatMinimumInputs(kind)[0]);
  value = Math.max(Number(slider.min), Math.min(Number(slider.max), value));
  if (!state.heatMinimums) state.heatMinimums = { windows: 1, genes: 1 };
  const kinds = $('heatThresholdSync').checked ? ['windows', 'genes'] : [kind];
  for (const key of kinds) {
    state.heatMinimums[key] = value;
    const [sliderId, valueId] = heatMinimumInputs(key),
      slider = $(sliderId);
    slider.max = String(Math.max(Number(slider.max), value));
    slider.value = String(value);
    $(valueId).value = String(value);
  }
  if (state.heatData) for (const key of kinds) renderHeatmap(key);
  window.scrollBy({
    top: anchor.getBoundingClientRect().top - anchorTop,
    left: 0,
    behavior: 'instant',
  });
}
for (const kind of ['windows', 'genes']) {
  const [sliderId, valueId] = heatMinimumInputs(kind);
  $(sliderId).addEventListener('input', (event) =>
    applyHeatMinimum(Number(event.target.value), kind)
  );
  $(valueId).addEventListener('input', (event) => {
    if (event.target.value !== '') applyHeatMinimum(Number(event.target.value), kind);
  });
  $(valueId).addEventListener('change', () => {
    if (!$(valueId).validity.valid || !$(valueId).value)
      $(valueId).value = String(heatMinimum(kind));
  });
}
for (const id of ['heatThresholdSync', 'heatThresholdSyncGenes'])
  $(id).addEventListener('change', (event) => {
    const checked = event.target.checked;
    $('heatThresholdSync').checked = checked;
    $('heatThresholdSyncGenes').checked = checked;
    if (checked) {
      const kind = id === 'heatThresholdSyncGenes' ? 'genes' : 'windows';
      applyHeatMinimum(heatMinimum(kind), kind);
    } else if (state.heatData) {
      renderGenomeHeatmap();
      renderGeneHeatmap();
    }
  });
function renderHeatmap(kind) {
  if (!state.heatData) return;
  if (kind === 'windows') renderGenomeHeatmap();
  else if (kind === 'genes') renderGeneHeatmap();
}

function genomeBands(keys, maxBands = 900) {
  const chunk = Math.max(1, Math.ceil(keys.length / maxBands)),
    bands = [];
  let current = null;
  for (const key of keys) {
    const [chrom, start] = JSON.parse(key);
    if (!current || current.chrom !== chrom || current.keys.length >= chunk) {
      current = { chrom, first: start, last: start, keys: [] };
      bands.push(current);
    }
    current.last = start;
    current.keys.push(key);
  }
  return bands;
}
function heatColor(value, max, kind) {
  if (value === null) return '#c7ccd0';
  const min = heatMinimum(kind);
  if (value < min) return '#ffffff';
  const scaleMin = (state.heatColorScales?.[kind] || 'dynamic') === 'fixed' ? 1 : min;
  const ratio =
    max <= scaleMin ? 0 : Math.max(0, Math.min(1, (value - scaleMin) / (max - scaleMin)));
  return ['#edf8e9', '#bae4b3', '#74c476', '#238443'][Math.min(3, Math.floor(ratio * 4))];
}
function heatColorScaleControl(kind) {
  const mode = state.heatColorScales?.[kind] || 'dynamic';
  return `<div class="heat-color-scale" role="group" aria-label="Heatmap color scale">
    <span>COLOR SCALE</span>
    <button type="button" data-heat-color-scale="dynamic" data-heat-kind="${kind}" aria-pressed="${
    mode === 'dynamic'
  }" class="${
    mode === 'dynamic' ? 'active' : ''
  }">Dynamic</button><button type="button" data-heat-color-scale="fixed" data-heat-kind="${kind}" aria-pressed="${
    mode === 'fixed'
  }" class="${mode === 'fixed' ? 'active' : ''}">Fixed</button></div>`;
}
function heatFixedMaximum(kind) {
  const data = state.heatData;
  if (!data) return 0;
  let max = 0;
  for (const pair of data.pairs) {
    if (!pair.data || (kind === 'genes' && !pair.data.hasGeneColumns)) continue;
    for (const value of pair.data[kind].values()) if (value > max) max = value;
  }
  return max;
}
function heatDisplayMaximum(kind, visibleMaximum) {
  return (state.heatColorScales?.[kind] || 'dynamic') === 'fixed'
    ? heatFixedMaximum(kind)
    : visibleMaximum;
}
document.addEventListener('click', (event) => {
  const button = event.target.closest('[data-heat-color-scale]');
  if (!button) return;
  const kind = button.dataset.heatKind;
  if (!state.heatColorScales) state.heatColorScales = { windows: 'dynamic', genes: 'dynamic' };
  state.heatColorScales[kind] = button.dataset.heatColorScale;
  renderHeatmap(kind);
});
function heatLegend(max, hasUnavailable, kind) {
  const mode = state.heatColorScales?.[kind] || 'dynamic';
  return `<div class="heat-legend" aria-label="Heatmap legend">${heatColorScaleControl(
    kind
  )}<span>Mismatch count per displayed cell</span><span class="heat-legend-swatch heat-zero"></span><span>&lt; ${fmt(
    heatMinimum(kind)
  )}</span><span class="heat-gradient"></span><span>${
    mode === 'fixed'
      ? `1 to ${fmt(max)}`
      : max >= heatMinimum(kind)
      ? `${fmt(heatMinimum(kind))} to ${fmt(max)}`
      : 'No values at or above threshold'
  } · ${
    mode === 'fixed' ? 'fixed across the full heatmap' : 'dynamic for the current view'
  }</span>${
    hasUnavailable
      ? '<span class="heat-legend-swatch heat-unavailable"></span><span>Unavailable</span>'
      : ''
  }</div>`;
}
function zoomHistory(kind) {
  if (!state.heatHistory) state.heatHistory = {};
  return (
    state.heatHistory[kind] ||
    (state.heatHistory[kind] = { items: [{ keys: null, pairs: null }], index: 0 })
  );
}
function currentAmsHeatPairs() {
  const selected = scoreSelectionPairs('ams');
  return selected ? [...selected] : null;
}
function displayedHeatPairs(kind) {
  const pairs = state.heatData.pairs,
    selected = state.heatAllPairs?.[kind] ? null : visibleAmsPairs();
  return selected ? pairs.filter((pair) => selected.has(pair.pair)) : pairs;
}
function applyHeatZoom(kind, index) {
  const history = zoomHistory(kind);
  if (index < 0 || index >= history.items.length) return;
  history.index = index;
  const view = history.items[index];
  if (kind === 'windows') {
    state.genomeFocus = view.keys;
    state.genomePairFocus = null;
  } else {
    state.geneFocus = view.keys;
    state.genePairFocus = null;
  }
  const current = currentAmsHeatPairs(),
    wanted = view.pairs;
  const signature = (items) => (items === null ? '' : JSON.stringify([...items].sort()));
  const pairsChanged = signature(current) !== signature(wanted);
  if (pairsChanged) {
    setScoreRange(
      'ams',
      wanted === null
        ? null
        : { kind: 'ams', source: 'heatmap', pairs: wanted, label: 'Heatmap pair selection' }
    );
    state.page = 0;
  }
  const linked = syncHeatViews(kind);
  const visible = visibleAmsPairs();
  const chartsWillUpdate =
    pairsChanged && signature(visible ? [...visible] : null) !== state.amsSelectionSignature;
  const anchor = $(kind === 'windows' ? 'heatWindows' : 'heatGenes');
  keepViewportPosition(anchor, () => {
    if (pairsChanged) renderCohort('ams');
    if (!chartsWillUpdate) {
      renderHeatmap(kind);
      if (linked) renderHeatmap(linked);
    }
  });
}
function pushHeatZoom(kind, keys, pairs) {
  const history = zoomHistory(kind),
    current = history.items[history.index],
    selected = currentAmsHeatPairs();
  current.pairs = selected;
  let wanted = selected;
  if (!state.heatAllPairs?.[kind] && pairs) {
    const visible = displayedHeatPairs(kind);
    const ids = pairs.map((pair) => pair.pair),
      visibleIds = new Set(visible.map((pair) => pair.pair));
    if (ids.length !== visible.length || ids.some((id) => !visibleIds.has(id)))
      wanted = ids.length === state.heatData.pairs.length ? null : ids;
  }
  history.items = history.items.slice(0, history.index + 1);
  history.items.push({ keys, pairs: wanted });
  applyHeatZoom(kind, history.items.length - 1);
}
function resetHeatZoom(kind) {
  applyHeatZoom(kind, 0);
}
function sortHeatPairs(pairs, bands, kind) {
  if (!state.amsHeatSortMean) return pairs;
  const keys = kind === 'genes' ? bands.flat() : bands.flatMap((band) => band.keys);
  const mean = (pair) => {
    if (!pair.data || (kind === 'genes' && !pair.data.hasGeneColumns)) return null;
    const counts = pair.data[kind];
    return keys.reduce((sum, key) => sum + (counts.get(key) || 0), 0) / bands.length;
  };
  return pairs
    .map((pair, index) => ({ pair, index, mean: mean(pair) }))
    .sort((a, b) =>
      a.mean === null
        ? b.mean === null
          ? a.index - b.index
          : 1
        : b.mean === null
        ? -1
        : b.mean - a.mean || a.index - b.index
    )
    .map((item) => item.pair);
}
function syncHeatViews(kind) {
  if (!state.heatViewSync || !state.heatData) return;
  const data = state.heatData,
    target = kind === 'windows' ? 'genes' : 'windows',
    pairs = displayedHeatPairs(kind);
  const sourceKeys = filteredHeatKeys(
      (kind === 'windows' ? state.genomeFocus : state.geneFocus) || data[kind],
      pairs,
      kind,
      heatMinimum(kind)
    ),
    selected = new Set(sourceKeys),
    matched = new Set();
  for (const pair of pairs) {
    if (!pair.data) continue;
    for (const [window, genes] of pair.data.windowGenes || []) {
      if (kind === 'windows') {
        if (selected.has(window)) for (const gene of genes) matched.add(gene);
      } else if ([...genes].some((gene) => selected.has(gene))) matched.add(window);
    }
  }
  const keys = data[target].filter((key) => matched.has(key)),
    history = zoomHistory(target);
  history.items = history.items.slice(0, history.index + 1);
  history.items.push({ keys, pairs: currentAmsHeatPairs() });
  if (!state.heatAllPairs) state.heatAllPairs = {};
  state.heatAllPairs[target] = !!state.heatAllPairs[kind];
  history.index = history.items.length - 1;
  if (target === 'windows') state.genomeFocus = keys;
  else state.geneFocus = keys;
  return target;
}
function scaleHeatmapDomain(all, current, factor) {
  if (!current.length) return current;
  const selected = new Set(current),
    first = all.findIndex((item) => selected.has(item));
  let last = all.length - 1;
  while (last >= first && !selected.has(all[last])) last--;
  if (first < 0) return current;
  const size = Math.min(all.length, Math.max(1, Math.round(current.length * factor)));
  const center = (first + last) / 2,
    start = Math.max(0, Math.min(all.length - size, Math.round(center - (size - 1) / 2)));
  return all.slice(start, start + size);
}
function scaleHeatmapZoom(kind, factor) {
  const data = state.heatData;
  if (!data) return;
  const allKeys = data[kind],
    currentPairs = displayedHeatPairs(kind),
    currentKeys = filteredHeatKeys(
      (kind === 'windows' ? state.genomeFocus : state.geneFocus) || allKeys,
      currentPairs,
      kind,
      heatMinimum(kind)
    );
  pushHeatZoom(
    kind,
    scaleHeatmapDomain(allKeys, currentKeys, factor),
    scaleHeatmapDomain(data.pairs, currentPairs, factor)
  );
}
function toggleHeatAllPairs(kind, enabled) {
  if (!state.heatAllPairs) state.heatAllPairs = {};
  const other = kind === 'windows' ? 'genes' : 'windows';
  state.heatAllPairs[kind] = enabled;
  if (state.heatViewSync) state.heatAllPairs[other] = enabled;
  const anchor = $(kind === 'windows' ? 'heatWindows' : 'heatGenes');
  keepViewportPosition(anchor, () => {
    const otherMinimum = heatMinimum(other);
    renderHeatmap(kind);
    if (state.heatViewSync || heatMinimum(other) !== otherMinimum) renderHeatmap(other);
  });
}
function genomeRegionCoordinates(keys, windowSize) {
  const ranges = new Map();
  for (const key of keys) {
    const [chrom, start] = JSON.parse(key),
      range = ranges.get(chrom) || { min: start, max: start + windowSize - 1 };
    range.min = Math.min(range.min, start);
    range.max = Math.max(range.max, start + windowSize - 1);
    ranges.set(chrom, range);
  }
  return [...ranges]
    .map(
      ([chrom, range]) =>
        `Chr ${String(chrom).replace(/^chr/i, '')}: ${fmt(range.min)}–${fmt(range.max)}`
    )
    .join(' · ');
}
function heatZoomControls(kind) {
  const history = zoomHistory(kind);
  return `<div class="heat-zoom-controls" aria-label="Heatmap zoom navigation">
    <div class="heat-fixed-navigation">
    <button type="button" data-zoom-back ${
      history.index === 0 ? 'disabled' : ''
    } aria-label="Previous zoom">←</button><button type="button" data-zoom-forward ${
    history.index >= history.items.length - 1 ? 'disabled' : ''
  } aria-label="Next zoom">→</button><button type="button" data-zoom-home title="Reset unlocked axes" ${
    history.index === 0 ? 'disabled' : ''
  }>Full view</button>
    <button type="button" data-heat-scale="2" aria-label="Zoom out ×2" title="Zoom out ×2">
    <svg class="zoom-magnifier" viewBox="0 0 16 16" aria-hidden="true">
    <circle cx="6.5" cy="6.5" r="4.5"/>
    <path d="m10 10 4 4"/>
    </svg>
    <span>−</span>
    </button>
    <button type="button" data-heat-scale="0.5" aria-label="Zoom in ×2" title="Zoom in ×2">
    <svg class="zoom-magnifier" viewBox="0 0 16 16" aria-hidden="true">
    <circle cx="6.5" cy="6.5" r="4.5"/>
    <path d="m10 10 4 4"/>
    </svg>
    <span>+</span>
    </button>
    </div>
    <label class="heat-axis-lock">
    <input type="checkbox" data-zoom-all-pairs ${
      state.heatAllPairs?.[kind] ? 'checked' : ''
    }>All pairs</label><label class="heat-axis-lock"><input type="checkbox" data-heat-sort-mean ${
    state.amsHeatSortMean ? 'checked' : ''
  }>Sort by mean mismatches per pair ↓</label><label class="heat-axis-lock"><input type="checkbox" data-sync-views ${
    state.heatViewSync ? 'checked' : ''
  }>Synchronize genomic and gene views</label></div>`;
}
function bindHeatZoomControls(target, kind) {
  const history = zoomHistory(kind);
  target.querySelector('[data-sync-views]').addEventListener('change', (event) => {
    state.heatViewSync = event.target.checked;
    const linked = syncHeatViews(kind);
    if (linked) renderHeatmap(linked);
    for (const input of document.querySelectorAll('[data-sync-views]'))
      input.checked = !!state.heatViewSync;
  });
  target
    .querySelector('[data-zoom-back]')
    .addEventListener('click', () => applyHeatZoom(kind, history.index - 1));
  target
    .querySelector('[data-zoom-forward]')
    .addEventListener('click', () => applyHeatZoom(kind, history.index + 1));
  target.querySelector('[data-zoom-home]').addEventListener('click', () => resetHeatZoom(kind));
  target
    .querySelector('[data-zoom-all-pairs]')
    .addEventListener('change', (event) => toggleHeatAllPairs(kind, event.target.checked));
  target
    .querySelectorAll('[data-heat-scale]')
    .forEach((button) =>
      button.addEventListener('click', () =>
        scaleHeatmapZoom(kind, Number(button.dataset.heatScale))
      )
    );
  target.querySelector('[data-heat-sort-mean]').addEventListener('change', (event) => {
    setAmsHeatSortMean(event.target.checked, target);
  });
}
function setAmsHeatSortMean(checked, anchor) {
  state.amsHeatSortMean = checked;
  if (!state.heatData) return;
  keepViewportPosition(anchor, () => {
    const views = [
      [$('heatWindows'), $('genomeEnsembl'), $('genomeSelection'), renderGenomeHeatmap],
      [$('heatGenes'), $('geneEnsembl'), $('geneSelection'), renderGeneHeatmap],
    ];
    for (const [target, links, inspection, render] of views) {
      const previous = target.querySelector('.genome-scroll');
      const left = previous?.scrollLeft || 0;
      const top = previous?.scrollTop || 0;
      render();
      const scroll = target.querySelector('.genome-scroll');
      if (scroll) {
        scroll.scrollLeft = left;
        scroll.scrollTop = top;
      }
      if (links) $(links.id)?.replaceChildren(...links.childNodes);
      if (inspection) $(inspection.id)?.replaceChildren(...inspection.childNodes);
    }
  });
}

function localHeatBounds(kind) {
  const data = state.heatData,
    keys = (kind === 'windows' ? state.genomeFocus : state.geneFocus) || data[kind],
    pairs = displayedHeatPairs(kind);
  let min = Infinity,
    max = 0;
  for (const pair of pairs) {
    if (!pair.data || (kind === 'genes' && !pair.data.hasGeneColumns)) continue;
    for (const key of keys) {
      const value = pair.data[kind].get(key) || 0;
      if (value > 0) {
        min = Math.min(min, value);
        max = Math.max(max, value);
      }
    }
  }
  return { min: Number.isFinite(min) ? min : 1, max: max || 1 };
}
function updateHeatThresholdBounds() {
  const bounds = { windows: localHeatBounds('windows'), genes: localHeatBounds('genes') },
    sync = $('heatThresholdSync').checked;
  if (sync) {
    const common = {
      min: Math.min(bounds.windows.min, bounds.genes.min),
      max: Math.max(bounds.windows.max, bounds.genes.max),
    };
    bounds.windows = common;
    bounds.genes = common;
  }
  if (!state.heatMinimums) state.heatMinimums = { windows: 1, genes: 1 };
  for (const kind of ['windows', 'genes']) {
    const { min, max } = bounds[kind],
      value = Math.max(min, Math.min(max, heatMinimum(kind))),
      [sliderId, inputId] = heatMinimumInputs(kind);
    state.heatMinimums[kind] = value;
    for (const id of [sliderId, inputId]) {
      const input = $(id);
      input.min = String(min);
      input.max = String(max);
      input.value = String(value);
    }
    $(kind === 'windows' ? 'heatMinBounds' : 'geneHeatMinBounds').textContent = `${
      sync ? 'Shared' : 'Local'
    } range: ${fmt(min)}–${fmt(max)}`;
  }
}
function filteredHeatKeys(keys, pairs, kind, minimum) {
  return keys.filter((key) =>
    pairs.some(
      (pair) =>
        pair.data &&
        (kind !== 'genes' || pair.data.hasGeneColumns) &&
        (pair.data[kind].get(key) || 0) >= minimum
    )
  );
}
function ensemblRegionUrl(chrom, start, end) {
  return (
    'https://www.ensembl.org/Homo_sapiens/Location/View?r=' +
    encodeURIComponent(String(chrom).replace(/^chr/i, '') + ':' + start + '-' + end)
  );
}
function ensemblGeneUrl(gene) {
  return 'https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=' + encodeURIComponent(gene);
}
function heatmapRowHeight(kind, count) {
  if (kind === 'windows' && ($('genomeCompact').checked || heatmapManual.genome))
    return Math.max(120, (window.innerHeight * heatmapHeights.genome) / 100) / Math.max(1, count);
  if (kind === 'genes' && ($('geneCompact').checked || heatmapManual.gene))
    return Math.max(120, (window.innerHeight * heatmapHeights.gene) / 100) / Math.max(1, count);
  if (!state.heatPlotHeights) state.heatPlotHeights = {};
  const keys = kind === 'windows' ? state.genomeFocus : state.geneFocus,
    pairs = kind === 'windows' ? state.genomePairFocus : state.genePairFocus,
    size = kind === 'windows' ? state.heatData?.windowSize : null;
  let saved = state.heatPlotHeights[kind];
  if (!saved || saved.keys !== keys || saved.pairs !== pairs || saved.size !== size) {
    saved = {
      keys,
      pairs,
      size,
      height: Math.max(240, Math.min(1200, count * (kind === 'genes' ? 24 : 12))),
    };
    state.heatPlotHeights[kind] = saved;
  }
  return saved.height / Math.max(1, count);
}
const heatmapWidths = { genome: 100, gene: 100, geneDetail: 100, peptide: 100 };
const heatmapHeights = { genome: 50, gene: 50, geneDetail: 50, peptide: 50 };
const heatmapManual = { genome: false, gene: false, geneDetail: false, peptide: false };

function heatmapPlotWidth(target, left, pairCount, name) {
  const padding = name === 'genome' ? 36 : 4;
  const available = Math.max(1, target.clientWidth - padding);
  const percent = heatmapWidths[name];
  const requested = Math.floor((available * percent) / 100);
  if ($(name + 'Compact').checked || heatmapManual[name] || percent !== 100) {
    return Math.max(left + 13, requested);
  }
  const columnWidth = name === 'peptide' ? 12 : 8;
  return Math.max(left + pairCount * columnWidth + 12, requested);
}

function drawHeatmapPairLabels(ctx, labels, left, top, cellWidth) {
  const gap = 6 * textScale();
  if (labels.every((label) => ctx.measureText(label).width + gap <= cellWidth)) {
    ctx.save();
    ctx.textAlign = 'center';
    ctx.textBaseline = 'bottom';
    labels.forEach((label, index) => {
      ctx.fillText(label, left + (index + 0.5) * cellWidth, top - 6);
    });
    ctx.restore();
    return;
  }
  const labelSpacing = 14 * textScale();
  const fittingLabels = Math.floor((labels.length * cellWidth) / labelSpacing);
  const groupCount =
    fittingLabels >= labels.length
      ? labels.length
      : Math.max(1, Math.min(fittingLabels, Math.floor(labels.length / 2)));
  for (let group = 0; group < groupCount; group++) {
    const first = Math.floor((group * labels.length) / groupCount);
    const end = Math.floor(((group + 1) * labels.length) / groupCount);
    const label = end - first === 1 ? labels[first] : labels[first] + '–' + labels[end - 1];
    ctx.save();
    ctx.translate(left + ((first + end) * cellWidth) / 2, top - 6);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'left';
    ctx.textBaseline = 'middle';
    ctx.fillText(label, 0, 0, top - 9);
    ctx.restore();
  }
}

function updateHeatSizeControls(name) {
  if (name === 'geneDetail') {
    const section = $('geneMismatchSection');
    const sized = $('geneDetailCompact').checked || heatmapManual[name];
    if (sized) {
      section.style.setProperty('--gene-detail-height', heatmapHeights[name] + 'vh');
    } else {
      section.style.removeProperty('--gene-detail-height');
    }
    section.style.setProperty('--gene-detail-width', heatmapWidths[name] + '%');
    updateGeneDetailPairLabels();
  }

  for (const [axis, values, low, high] of [
    ['Height', heatmapHeights, 20, 100],
    ['Width', heatmapWidths, 50, 200],
  ]) {
    const value = values[name];
    $(name + axis + 'Value').textContent = value + '%';
    $(name + axis + 'Decrease').disabled = value <= low;
    $(name + axis + 'Increase').disabled = value >= high;
  }
}

const heatmapNames = ['genome', 'gene', 'geneDetail', 'peptide'];
for (const name of heatmapNames) {
  const compact = $(name + 'Compact');
  const coupled = name === 'genome' || name === 'gene' ? ['genome', 'gene'] : [name];
  const controls = compact.closest('.heat-view-mode');
  const redraw = () => {
    if (name === 'geneDetail') return;
    if (name === 'peptide') renderPeptideHeatmap();
    else if (state.heatData) {
      renderGenomeHeatmap();
      renderGeneHeatmap();
    }
  };
  compact.addEventListener('change', () => {
    keepViewportPosition(controls, () => {
      for (const other of coupled) {
        $(other + 'Compact').checked = compact.checked;
        heatmapManual[other] = false;
        if (compact.checked || other === 'geneDetail') {
          heatmapHeights[other] = 50;
          heatmapWidths[other] = 100;
        }
        updateHeatSizeControls(other);
      }
      redraw();
    });
  });
  for (const [axis, values, low, high] of [
    ['Height', heatmapHeights, 20, 100],
    ['Width', heatmapWidths, 50, 200],
  ]) {
    for (const [direction, step] of [
      ['Decrease', -10],
      ['Increase', 10],
    ]) {
      $(name + axis + direction).addEventListener('click', () => {
        keepViewportPosition(controls, () => {
          const value = Math.max(low, Math.min(high, values[name] + step));
          for (const other of coupled) {
            $(other + 'Compact').checked = false;
            heatmapManual[other] = true;
            if (axis === 'Height' || other === name) values[other] = value;
            updateHeatSizeControls(other);
          }
          redraw();
        });
      });
    }
  }
  updateHeatSizeControls(name);
}

function keepEmptyHeatmapHeight(target, empty) {
  if (empty) {
    const currentHeight = target.offsetHeight;
    if (currentHeight > 0) target.style.minHeight = currentHeight + 'px';
  } else {
    target.style.minHeight = '';
  }
}

function bindPairAxis(canvas, kind, pairs, keys, left, top, cellWidth) {
  function axis(event) {
    const r = canvas.getBoundingClientRect(),
      x = ((event.clientX - r.left) * canvas.width) / r.width,
      y = ((event.clientY - r.top) * canvas.height) / r.height,
      i = Math.floor((x - left) / cellWidth);
    return y >= 0 && y < top && i >= 0 && i < pairs.length ? i : -1;
  }
  canvas.addEventListener('pointermove', (event) => {
    canvas.style.cursor = axis(event) >= 0 ? 'pointer' : 'crosshair';
  });
  canvas.addEventListener('pointerleave', () => {
    canvas.style.cursor = 'crosshair';
  });
  canvas.addEventListener('click', (event) => {
    const i = axis(event);
    if (i < 0) return;
    if (state.heatAllPairs) state.heatAllPairs[kind] = false;
    pushHeatZoom(kind, keys, [pairs[i]]);
  });
}
function renderGenomeHeatmap() {
  const data = state.heatData,
    target = $('heatWindows');
  if (!data) return;
  const windowSize = Number($('heatWindowSize').value) * 1000,
    windowLabel = fmt(windowSize / 1000) + ' kb';
  const candidates = state.genomeFocus || data.windows;
  let pairs = displayedHeatPairs('windows');
  updateHeatThresholdBounds();
  const minimum = heatMinimum('windows'),
    keys = filteredHeatKeys(candidates, pairs, 'windows', minimum);
  const chromosomesShown = new Set(keys.map((key) => JSON.parse(key)[0])).size,
    chromosomesTotal = new Set(data.windows.map((key) => JSON.parse(key)[0])).size;
  const totalMismatches = data.totalMismatches;
  let shownMismatches = 0;
  for (const pair of pairs)
    if (pair.data)
      for (const key of keys) {
        const count = pair.data.windows.get(key) || 0;
        if (count >= minimum) shownMismatches += count;
      }
  $('genomeWindowCount').textContent = `Shown: ${fmt(keys.length)} of ${fmt(
    data.windows.length
  )} genomic windows · ${fmt(chromosomesShown)} of ${fmt(chromosomesTotal)} chromosomes · ${fmt(
    shownMismatches
  )} of ${fmt(totalMismatches)} mismatches`;
  $('genomeExplanation').textContent = '';
  keepEmptyHeatmapHeight(target, !keys.length);
  if (!keys.length) {
    target.innerHTML = `<div class="heat-block">${heatZoomControls(
      'windows'
    )}<p class="cohort-empty">No windows reach ${fmt(
      minimum
    )} mismatches in the displayed pairs.</p></div>`;
    bindHeatZoomControls(target, 'windows');
    return;
  }
  const bands = genomeBands(keys, 900);
  pairs = sortHeatPairs(pairs, bands, 'windows');
  const pairCount = pairs.length;
  const left = 76,
    width = heatmapPlotWidth(target, left, pairCount, 'genome'),
    cellWidth = (width - left - 12) / Math.max(1, pairCount),
    top = Math.max(
      70,
      Math.min(220, Math.max(...pairs.map((pair) => pair.pair.length)) * 7 * textScale() + 16)
    ),
    rowHeight = heatmapRowHeight('windows', bands.length),
    height = top + bands.length * rowHeight + 20;
  const aggregated = bands.some((b) => b.keys.length > 1),
    matrix = bands.map((b) =>
      pairs.map((pair) =>
        pair.data
          ? b.keys.reduce((max, key) => Math.max(max, pair.data.windows.get(key) || 0), 0)
          : null
      )
    );
  const hasUnavailable = pairs.some((pair) => !pair.data);
  let max = 0;
  for (const row of matrix) for (const val of row) if (val !== null && val > max) max = val;
  max = heatDisplayMaximum('windows', max);
  $(
    'genomeExplanation'
  ).textContent = `All chromosomes in one graph; pairs are columns. Only windows reaching ${fmt(
    minimum
  )} mismatches in at least one displayed pair are included. Cells below the minimum are white. Pairs are identified by column; lighter green indicates lower positive counts and darker green indicates higher counts.${
    hasUnavailable ? ' Gray means unavailable.' : ''
  }${
    aggregated
      ? ' For display, adjacent observed windows within a chromosome are grouped; each cell shows the maximum window count in its group. Draw a box to inspect a region.'
      : ''
  } Click a chromosome or pair label to select it.${
    state.genomeFocus || state.genomePairFocus ? ' Showing the selected region.' : ''
  }`;
  target.innerHTML = `<div class="heat-block">${heatZoomControls('windows')}${
    state.genomeFocus && new Set(keys.map((key) => JSON.parse(key)[0])).size === 1
      ? `<p class="genome-coordinates">${esc(genomeRegionCoordinates(keys, windowSize))}</p>`
      : ''
  }${heatLegend(max, hasUnavailable, 'windows')}
    <div class="genome-scroll">
      <div class="heat-canvas-wrap">
        <canvas id="genomeCanvas" width="${width}" height="${height}" tabindex="0" role="img"
          aria-label="Genome mismatch heatmap. Use arrow keys to inspect cells.
          Press Enter to inspect a grouped band. Click a cell or press Space for Ensembl links.
          Drag to select a rectangle. Escape returns to the full graph.">
    </canvas>
    <div class="heat-selection" hidden>
    </div>
    </div>
    </div>
    <div id="genomeEnsembl" class="heat-ensembl">Click a cell to show its Ensembl region link (GRCh38).</div>
    <p id="genomeSelection" class="cohort-note" aria-live="polite">Hover over a cell or use arrow keys to inspect it.</p>
    </div>`;
  bindHeatZoomControls(target, 'windows');
  const canvas = $('genomeCanvas'),
    ctx = canvas.getContext('2d');
  ctx.fillStyle = '#fff';
  ctx.fillRect(0, 0, width, height);
  ctx.font = `${11 * textScale()}px sans-serif`;
  ctx.fillStyle = '#446154';
  drawHeatmapPairLabels(
    ctx,
    pairs.map((pair) => pair.pair),
    left,
    top,
    cellWidth
  );
  const chromLabels = [];
  let prior = null;
  bands.forEach((band, j) => {
    const y = top + j * rowHeight;
    if (band.chrom !== prior) {
      const labelY = Math.min(top + bands.length * rowHeight - 1, y + Math.max(9, rowHeight));
      chromLabels.push({ chrom: band.chrom, y: labelY });
      ctx.fillStyle = '#446154';
      ctx.textAlign = 'right';
      ctx.fillText('Chr ' + String(band.chrom).replace(/^chr/i, ''), left - 8, labelY);
      prior = band.chrom;
    }
    matrix[j].forEach((value, i) => {
      ctx.fillStyle = heatColor(value, max, 'windows');
      ctx.fillRect(left + i * cellWidth, y, cellWidth, rowHeight);
    });
  });
  bindPairAxis(canvas, 'windows', pairs, state.genomeFocus, left, top, cellWidth);
  function chromosomeAt(event) {
    const rect = canvas.getBoundingClientRect(),
      x = ((event.clientX - rect.left) * width) / rect.width,
      y = ((event.clientY - rect.top) * height) / rect.height;
    if (x >= left || x < 0) return null;
    const closest = chromLabels.reduce(
      (best, label) =>
        !best || Math.abs(label.y - 5 - y) < Math.abs(best.y - 5 - y) ? label : best,
      null
    );
    return closest && Math.abs(closest.y - 5 - y) <= 8 ? closest.chrom : null;
  }
  canvas.addEventListener('pointermove', (event) => {
    if (chromosomeAt(event) !== null) canvas.style.cursor = 'pointer';
  });
  canvas.addEventListener('click', (event) => {
    const chrom = chromosomeAt(event);
    if (chrom !== null)
      pushHeatZoom(
        'windows',
        keys.filter((key) => JSON.parse(key)[0] === chrom),
        pairs
      );
  });
  ctx.strokeStyle = 'rgba(25,60,43,.5)';
  ctx.lineWidth = 0.75;
  ctx.beginPath();
  for (let i = 0; i <= pairCount; i++) {
    const x = left + i * cellWidth;
    ctx.moveTo(x, top - 4);
    ctx.lineTo(x, top);
  }
  ctx.stroke();
  let focusRow = 0,
    focusColumn = 0;
  function describe(row, col) {
    const b = bands[row],
      p = pairs[col],
      v = matrix[row][col];
    return `${p.pair} · ${b.chrom}:${fmt(b.first)}–${fmt(b.last + windowSize - 1)} · ${
      b.keys.length
    } observed ${windowLabel} window(s) · ${v === null ? 'unavailable' : fmt(v) + ' mismatches'}`;
  }
  function coords(event) {
    const rect = canvas.getBoundingClientRect(),
      x = ((event.clientX - rect.left) * width) / rect.width,
      y = ((event.clientY - rect.top) * height) / rect.height,
      col = Math.floor((x - left) / cellWidth),
      row = Math.floor((y - top) / rowHeight);
    return row >= 0 && row < bands.length && col >= 0 && col < pairCount ? { row, col } : null;
  }
  canvas.addEventListener('pointermove', (event) => {
    const cell = coords(event);
    if (!cell) {
      hideChartTooltip();
      return;
    }
    focusRow = cell.row;
    focusColumn = cell.col;
    const message = describe(cell.row, cell.col);
    canvas.setAttribute('data-tooltip', message);
    $('genomeSelection').textContent = message;
    showChartTooltip(canvas, event.clientX, event.clientY);
  });
  canvas.addEventListener('pointerleave', () => {
    canvas.removeAttribute('data-tooltip');
    hideChartTooltip();
  });
  function inspect(row, col) {
    const band = bands[row],
      end = band.last + windowSize - 1;
    $('genomeEnsembl').innerHTML = `<strong>${esc(pairs[col].pair)}</strong> · <a href="${esc(
      ensemblRegionUrl(band.chrom, band.first, end)
    )}" target="_blank" rel="noopener noreferrer">Ensembl GRCh38: ${esc(band.chrom)}:${fmt(
      band.first
    )}–${fmt(end)} ↗</a>${
      band.keys.length > 1 ? ' · Full span of this grouped band (including gaps).' : ''
    }`;
  }
  function zoom(row) {
    if (bands[row].keys.length > 1) pushHeatZoom('windows', bands[row].keys, pairs);
  }
  attachHeatmapBox(
    canvas,
    { left, top, cellWidth, rowHeight, rows: bands.length, columns: pairCount, snapBottom: true },
    (box) =>
      pushHeatZoom(
        'windows',
        bands.slice(box.rowStart, box.rowEnd + 1).flatMap((b) => b.keys),
        pairs.slice(box.colStart, box.colEnd + 1)
      ),
    (cell) => inspect(cell.row, cell.col)
  );
  canvas.addEventListener('keydown', (event) => {
    if (event.key === 'ArrowDown') focusRow = Math.min(bands.length - 1, focusRow + 1);
    else if (event.key === 'ArrowUp') focusRow = Math.max(0, focusRow - 1);
    else if (event.key === 'ArrowRight') focusColumn = Math.min(pairCount - 1, focusColumn + 1);
    else if (event.key === 'ArrowLeft') focusColumn = Math.max(0, focusColumn - 1);
    else if (event.key === ' ') {
      inspect(focusRow, focusColumn);
      event.preventDefault();
      return;
    } else if (event.key === 'Enter') {
      zoom(focusRow);
      event.preventDefault();
      return;
    } else if (event.key === 'Escape' && (state.genomeFocus || state.genomePairFocus)) {
      resetHeatZoom('windows');
      return;
    } else return;
    event.preventDefault();
    $('genomeSelection').textContent = describe(focusRow, focusColumn);
  });
}

function geneBands(keys, maxBands = 900) {
  const size = Math.max(1, Math.ceil(keys.length / maxBands)),
    bands = [];
  for (let i = 0; i < keys.length; i += size) bands.push(keys.slice(i, i + size));
  return bands;
}
function renderGeneHeatmap() {
  const data = state.heatData,
    target = $('heatGenes');
  if (!data) return;
  updateHeatThresholdBounds();
  let pairs = displayedHeatPairs('genes');
  const candidates = state.geneFocus || data.genes;
  const minimum = heatMinimum('genes');
  const keys = filteredHeatKeys(candidates, pairs, 'genes', minimum);
  $('geneShownCount').textContent = `Shown: ${fmt(keys.length)} of ${fmt(data.genes.length)} genes`;
  $('geneExplanation').textContent = '';
  keepEmptyHeatmapHeight(target, !keys.length);
  if (!keys.length) {
    target.innerHTML = `<div class="heat-block"><h4>Genes with AMS count &gt; 0</h4>${heatZoomControls(
      'genes'
    )}<p class="cohort-empty">No genes reach the minimum of ${fmt(
      minimum
    )} mismatches in any displayed pair.</p></div>`;
    bindHeatZoomControls(target, 'genes');
    return;
  }
  const bands = geneBands(keys, 900);
  pairs = sortHeatPairs(pairs, bands, 'genes');
  const pairCount = pairs.length;
  const left = 150,
    width = heatmapPlotWidth(target, left, pairCount, 'gene'),
    cellWidth = (width - left - 12) / Math.max(1, pairCount),
    top = Math.max(
      70,
      Math.min(220, Math.max(...pairs.map((pair) => pair.pair.length)) * 7 * textScale() + 16)
    ),
    rowHeight = heatmapRowHeight('genes', bands.length),
    height = top + bands.length * rowHeight + 20;
  const matrix = bands.map((band) =>
    pairs.map((pair) =>
      pair.data && pair.data.hasGeneColumns
        ? band.reduce((max, key) => Math.max(max, pair.data.genes.get(key) || 0), 0)
        : null
    )
  );
  let max = 0;
  for (const row of matrix) for (const value of row) if (value !== null && value > max) max = value;
  max = heatDisplayMaximum('genes', max);
  const aggregated = bands.some((band) => band.length > 1),
    hasUnavailable = pairs.some((pair) => !pair.data || !pair.data.hasGeneColumns);
  $('geneExplanation').textContent = `Only genes reaching the minimum of ${fmt(
    minimum
  )} mismatches in at least one displayed pair are shown; pairs are columns. A gene can have a count of zero in other pairs. Cells below the minimum are white. Pairs are identified by column; lighter green indicates lower positive counts and darker green indicates higher counts.${
    hasUnavailable ? ' Gray means unavailable.' : ''
  } Counts can include the same mismatch for multiple genes.${
    aggregated
      ? ' Rows group multiple genes and show the maximum gene count in each cell. Y-axis labels show gene index ranges, not individual ENSG IDs. Click a label to zoom in.'
      : ''
  } ENSG labels appear only when one label represents one gene; otherwise, labels show gene index ranges.${
    state.geneFocus || state.genePairFocus ? ' Showing the selected region.' : ''
  }`;
  target.innerHTML = `<div class="heat-block">${heatZoomControls('genes')}${heatLegend(
    max,
    hasUnavailable,
    'genes'
  )}
    <div class="genome-scroll">
      <div class="heat-canvas-wrap">
        <canvas id="geneCanvas" width="${width}" height="${height}" tabindex="0" role="img"
          aria-label="Gene mismatch heatmap. Use arrow keys to inspect cells.
          Press Enter to inspect a grouped band. Click a cell or press Space for Ensembl links.
          Drag to select a rectangle. Escape returns to the full graph.">
    </canvas>
    <div class="heat-selection" hidden>
    </div>
    </div>
    </div>
    <div id="geneEnsembl" class="heat-ensembl">Click a cell to list its ENSG links.</div>
    <p id="geneSelection" class="cohort-note" aria-live="polite">Hover over a cell or use arrow keys to inspect it.</p>
    </div>`;
  bindHeatZoomControls(target, 'genes');
  const canvas = $('geneCanvas'),
    ctx = canvas.getContext('2d');
  ctx.fillStyle = '#fff';
  ctx.fillRect(0, 0, width, height);
  ctx.font = `${11 * textScale()}px sans-serif`;
  ctx.fillStyle = '#446154';
  drawHeatmapPairLabels(
    ctx,
    pairs.map((pair) => pair.pair),
    left,
    top,
    cellWidth
  );
  bindPairAxis(canvas, 'genes', pairs, state.geneFocus, left, top, cellWidth);
  const rowLabelEvery = Math.max(1, Math.ceil(18 / rowHeight));
  bands.forEach((band, j) => {
    const y = top + j * rowHeight;
    if (j % rowLabelEvery === 0) {
      ctx.fillStyle = '#446154';
      ctx.textAlign = 'right';
      const first = j * bands[0].length + 1,
        last = Math.min(keys.length, (j + rowLabelEvery) * bands[0].length);
      ctx.fillText(
        band.length === 1 && rowLabelEvery === 1 ? band[0] : `Genes ${first}–${last}`,
        left - 8,
        y + Math.max(9, rowHeight)
      );
    }
    matrix[j].forEach((value, i) => {
      ctx.fillStyle = heatColor(value, max, 'genes');
      ctx.fillRect(left + i * cellWidth, y, cellWidth, rowHeight);
    });
  });
  function geneAxisLabel(event) {
    const rect = canvas.getBoundingClientRect(),
      x = ((event.clientX - rect.left) * canvas.width) / rect.width,
      y = ((event.clientY - rect.top) * canvas.height) / rect.height;
    if (x < 0 || x >= left) return null;
    let best = null;
    for (let j = 0; j < bands.length; j += rowLabelEvery) {
      const labelY = top + j * rowHeight + Math.max(9, rowHeight),
        distance = Math.abs(y - (labelY - 5));
      if (!best || distance < best.distance) best = { row: j, distance };
    }
    return best && best.distance <= 8 ? best.row : null;
  }
  canvas.addEventListener('pointermove', (event) => {
    if (geneAxisLabel(event) !== null) canvas.style.cursor = 'pointer';
  });
  canvas.addEventListener('click', (event) => {
    const row = geneAxisLabel(event);
    if (row !== null) pushHeatZoom('genes', bands.slice(row, row + rowLabelEvery).flat(), pairs);
  });
  ctx.strokeStyle = 'rgba(25,60,43,.5)';
  ctx.lineWidth = 0.75;
  ctx.beginPath();
  for (let i = 0; i <= pairCount; i++) {
    const x = left + i * cellWidth;
    ctx.moveTo(x, top - 4);
    ctx.lineTo(x, top);
  }
  const tickEvery = Math.max(1, Math.ceil(6 / rowHeight));
  for (let j = 0; j <= bands.length; j += tickEvery) {
    const y = top + j * rowHeight;
    ctx.moveTo(left - 4, y);
    ctx.lineTo(left, y);
  }
  ctx.stroke();
  let focusRow = 0,
    focusColumn = 0;
  function describe(row, col) {
    const band = bands[row],
      pair = pairs[col],
      value = matrix[row][col],
      label =
        band.length === 1
          ? band[0]
          : `${band[0]} – ${band[band.length - 1]} · ${band.length} genes`;
    return `${pair.pair} · ${label} · ${
      value === null ? 'unavailable' : fmt(value) + ' mismatches'
    }`;
  }
  function coords(event) {
    const rect = canvas.getBoundingClientRect(),
      x = ((event.clientX - rect.left) * width) / rect.width,
      y = ((event.clientY - rect.top) * height) / rect.height,
      col = Math.floor((x - left) / cellWidth),
      row = Math.floor((y - top) / rowHeight);
    return row >= 0 && row < bands.length && col >= 0 && col < pairCount ? { row, col } : null;
  }
  canvas.addEventListener('pointermove', (event) => {
    const cell = coords(event);
    if (!cell) {
      hideChartTooltip();
      return;
    }
    focusRow = cell.row;
    focusColumn = cell.col;
    const message = describe(cell.row, cell.col);
    canvas.setAttribute('data-tooltip', message);
    $('geneSelection').textContent = message;
    showChartTooltip(canvas, event.clientX, event.clientY);
  });
  canvas.addEventListener('pointerleave', () => {
    canvas.removeAttribute('data-tooltip');
    hideChartTooltip();
  });
  function inspect(row, col) {
    const band = bands[row];
    selectMismatchGenes(band);
    $('geneEnsembl').innerHTML = `<strong>${esc(pairs[col].pair)} · ${fmt(
      band.length
    )} gene(s) in this band</strong><div class="heat-gene-links">${band
      .map(
        (gene) =>
          `<a href="${esc(ensemblGeneUrl(gene))}" target="_blank" rel="noopener noreferrer">${esc(
            gene
          )} ↗</a>`
      )
      .join('')}</div>`;
  }
  function zoom(row) {
    if (bands[row].length > 1) pushHeatZoom('genes', bands[row], pairs);
  }
  attachHeatmapBox(
    canvas,
    { left, top, cellWidth, rowHeight, rows: bands.length, columns: pairCount },
    (box) =>
      pushHeatZoom(
        'genes',
        bands.slice(box.rowStart, box.rowEnd + 1).flat(),
        pairs.slice(box.colStart, box.colEnd + 1)
      ),
    (cell) => inspect(cell.row, cell.col)
  );
  canvas.addEventListener('keydown', (event) => {
    if (event.key === 'ArrowDown') focusRow = Math.min(bands.length - 1, focusRow + 1);
    else if (event.key === 'ArrowUp') focusRow = Math.max(0, focusRow - 1);
    else if (event.key === 'ArrowRight') focusColumn = Math.min(pairCount - 1, focusColumn + 1);
    else if (event.key === 'ArrowLeft') focusColumn = Math.max(0, focusColumn - 1);
    else if (event.key === ' ') {
      inspect(focusRow, focusColumn);
      event.preventDefault();
      return;
    } else if (event.key === 'Enter') {
      zoom(focusRow);
      event.preventDefault();
      return;
    } else if (event.key === 'Escape' && (state.geneFocus || state.genePairFocus)) {
      resetHeatZoom('genes');
      return;
    } else return;
    event.preventDefault();
    $('geneSelection').textContent = describe(focusRow, focusColumn);
  });
}

function loggedGnomadThreshold(command) {
  if (!command) return null;
  const match = command.match(
    /(?:^|\s)--gnomad_af(?:=|\s+)([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)(?=\s|$)/i
  );
  if (!match) return null;
  const value = Number(match[1]);
  return Number.isFinite(value) && value >= 0 && value <= 1 ? value : null;
}
function applyRunRareThreshold() {
  const selected = $('mismatchTable').value.split('/').pop() || '';
  const pair = selected.match(/^(P\d+)_/i)?.[1]?.toLowerCase();
  const matching = state.runLogs.filter(
    (log) =>
      log.path
        .split('/')
        .pop()
        .replace(/_run\.log$/i, '')
        .toLowerCase() === pair
  );
  const log =
    matching.length === 1 ? matching[0] : state.runLogs.length === 1 ? state.runLogs[0] : null;
  const threshold = loggedGnomadThreshold(log?.fields.ams_command);
  const slider = $('rareThreshold');
  if (threshold !== null) {
    slider.step = Math.abs(threshold * 100 - Math.round(threshold * 100)) < 1e-8 ? '0.01' : 'any';
    slider.value = String(threshold);
    $('rareThresholdSource').textContent =
      'Initial value from --gnomad_af in the selected pair log. Allo-Count retains AF strictly above its minimum; lower-frequency variants may already be absent.';
  } else {
    slider.step = '0.01';
    slider.value = '0.01';
    $('rareThresholdSource').textContent =
      'The run threshold is not explicit in the selected pair log. Initial value: 0.01 (current pipeline default; not verified for this run). Allo-Count filters low-frequency variants before this table is produced.';
  }
  state.rareInitialThreshold = Number(slider.value);
  $('rareThresholdNumber').value = slider.value;
  $('rareThresholdValue').textContent = String(Number(slider.value));
  if (state.rareData) renderRare();
}
$('rareThreshold').addEventListener('keydown', (event) => {
  if (
    $('rareThreshold').step !== 'any' ||
    !['ArrowLeft', 'ArrowDown', 'ArrowRight', 'ArrowUp'].includes(event.key)
  )
    return;
  event.preventDefault();
  const direction = ['ArrowRight', 'ArrowUp'].includes(event.key) ? 1 : -1;
  $('rareThreshold').value = String(
    Math.max(0, Math.min(1, Number($('rareThreshold').value) + direction * 0.01))
  );
  state.rareThresholdDirty = true;
  renderRare();
});

function attachHeatmapBox(canvas, grid, onSelect, onClick) {
  const box = canvas.parentElement.querySelector('.heat-selection');
  let start = null;
  const clamp = (n, min, max) => Math.max(min, Math.min(max, n));
  function point(event) {
    const rect = canvas.getBoundingClientRect();
    return {
      x: ((event.clientX - rect.left) * canvas.width) / rect.width,
      y: ((event.clientY - rect.top) * canvas.height) / rect.height,
      clientX: event.clientX,
      clientY: event.clientY,
    };
  }
  function bounded(p) {
    const bottom = grid.top + grid.rowHeight * grid.rows,
      nearBottom = grid.snapBottom && p.y >= bottom - 6;
    return {
      x: clamp(p.x, grid.left, grid.left + grid.cellWidth * grid.columns - 0.0001),
      y: nearBottom
        ? bottom - Math.min(grid.rowHeight / 2, 0.0001)
        : clamp(p.y, grid.top, bottom - 0.0001),
    };
  }
  function clear() {
    start = null;
    box.hidden = true;
  }
  canvas.addEventListener('pointerdown', (event) => {
    if (event.button !== 0) return;
    const p = point(event);
    if (
      p.x < grid.left ||
      p.x >= grid.left + grid.cellWidth * grid.columns ||
      p.y < grid.top ||
      p.y >= grid.top + grid.rowHeight * grid.rows
    )
      return;
    start = { ...bounded(p), clientX: p.clientX, clientY: p.clientY };
    canvas.setPointerCapture(event.pointerId);
    event.preventDefault();
  });
  canvas.addEventListener('pointermove', (event) => {
    if (!start) return;
    const p = bounded(point(event)),
      rect = canvas.getBoundingClientRect(),
      sx = rect.width / canvas.width,
      sy = rect.height / canvas.height;
    box.hidden = false;
    box.style.left = Math.min(start.x, p.x) * sx + 'px';
    box.style.top = Math.min(start.y, p.y) * sy + 'px';
    box.style.width = Math.abs(p.x - start.x) * sx + 'px';
    box.style.height = Math.abs(p.y - start.y) * sy + 'px';
    hideChartTooltip();
  });
  canvas.addEventListener('pointerup', (event) => {
    if (!start) return;
    const p = point(event),
      end = bounded(p),
      origin = start,
      moved = Math.hypot(p.clientX - origin.clientX, p.clientY - origin.clientY) >= 4;
    clear();
    if (!moved) {
      if (onClick)
        onClick({
          row: Math.floor((origin.y - grid.top) / grid.rowHeight),
          col: Math.floor((origin.x - grid.left) / grid.cellWidth),
        });
      return;
    }
    onSelect({
      rowStart: Math.floor((Math.min(origin.y, end.y) - grid.top) / grid.rowHeight),
      rowEnd:
        grid.snapBottom && Math.max(origin.y, p.y) >= grid.top + grid.rowHeight * grid.rows - 20
          ? grid.rows - 1
          : Math.floor((Math.max(origin.y, end.y) - grid.top) / grid.rowHeight),
      colStart: Math.floor((Math.min(origin.x, end.x) - grid.left) / grid.cellWidth),
      colEnd: Math.floor((Math.max(origin.x, end.x) - grid.left) / grid.cellWidth),
    });
  });
  canvas.addEventListener('pointercancel', clear);
}

function clinicalMissing(value) {
  return !String(value ?? '').trim() || /^(na|n\/a|nan|null|none|\.)$/i.test(String(value).trim());
}
function parseClinicalMetadata(text, path) {
  const rows = parseDelimited(text, detectDelimiter(text, path));
  if (!rows.length) throw new Error('The metadata file is empty.');
  const headers = rows.shift().map((h) => h.trim());
  if (
    new Set(headers.map((h) => h.toLowerCase())).size !== headers.length ||
    headers.some((h) => !h)
  )
    throw new Error('Column names must be non-empty and unique.');
  const pairIndex = headers.findIndex((h) => h.toLowerCase() === 'pairid'),
    patientIndex = headers.findIndex((h) => h.toLowerCase() === 'patientid');
  if (pairIndex < 0 || patientIndex < 0)
    throw new Error('The columns patientID and pairID are required.');
  const grouped = new Map();
  let incomplete = 0;
  for (const row of rows) {
    const pair = (row[pairIndex] || '').trim(),
      patient = (row[patientIndex] || '').trim();
    if (clinicalMissing(pair) || clinicalMissing(patient)) {
      incomplete++;
      continue;
    }
    if (!grouped.has(pair)) grouped.set(pair, []);
    grouped.get(pair).push(row);
  }
  const unique = new Map(
    [...grouped]
      .filter(([, values]) => values.length === 1)
      .map(([pair, values]) => [pair, values[0]])
  );
  const duplicates = [...grouped].filter(([, values]) => values.length > 1).map(([pair]) => pair);
  const fields = headers
    .map((name, index) => ({ name, index }))
    .filter((f) => f.index !== pairIndex && f.index !== patientIndex)
    .map((f) => {
      const values = [...unique.values()]
        .map((row) => row[f.index] ?? '')
        .filter((v) => !clinicalMissing(v));
      return {
        ...f,
        type: values.length && values.every((v) => number(v) !== null) ? 'numeric' : 'categorical',
      };
    });
  return {
    headers,
    patientIndex,
    pairIndex,
    unique,
    duplicates,
    incomplete,
    fields,
    rows: rows.length,
  };
}
function updateClinicalControls() {
  const data = state.clinicalData;
  if (!data) {
    $('clinicalControls').hidden = true;
    $('clinicalPatientControls').hidden = true;
    $('stratifiedSection').hidden = true;
    refreshSectionNav();
    return;
  }
  const previousX = $('clinicalX').value,
    previousY = $('clinicalY').value,
    previousColor = $('clinicalColor').value,
    newData = state.clinicalDefaultsData !== data;
  const scores = [],
    ams = state.cohortData?.ams,
    aams = state.cohortData?.aams;
  if (ams) {
    const raw = rawAmsMetric(ams.metrics);
    if (raw) scores.push([raw, 'AMS']);
    if (ams.metrics.includes('ams_norm')) scores.push(['ams_norm', 'AMS normalized']);
  }
  if (aams && aams.metrics.includes('aams')) scores.push(['aams', 'AAMS']);
  $('clinicalX').innerHTML = data.fields
    .map((f) => `<option value="${f.index}">${esc(f.name)} (${f.type})</option>`)
    .join('');
  $('clinicalY').innerHTML = scores
    .map(([key, label]) => `<option value="${esc(key)}">${esc(label)}</option>`)
    .join('');
  $('clinicalColor').innerHTML =
    '<option value="">None</option>' +
    data.fields
      .filter((f) => f.type === 'categorical')
      .map((f) => `<option value="${f.index}">${esc(f.name)}</option>`)
      .join('');
  if (data.fields.some((f) => String(f.index) === previousX)) $('clinicalX').value = previousX;
  if (scores.some(([key]) => key === previousY)) $('clinicalY').value = previousY;
  if (newData) {
    const graft = data.fields.find(
      (f) =>
        f.type === 'categorical' && f.name.toLowerCase().replace(/[^a-z0-9]/g, '') === 'graftstatus'
    );
    $('clinicalColor').value = graft ? String(graft.index) : '';
    state.clinicalDefaultsData = data;
  } else if (
    previousColor === '' ||
    data.fields.some((f) => f.type === 'categorical' && String(f.index) === previousColor)
  )
    $('clinicalColor').value = previousColor;
  $('clinicalControls').hidden = false;
  updateClinicalPatients();
  renderClinical();
  renderClinicalCorrelations();
  renderClinicalPreview();
  updateStrataControls(scores);
  refreshSectionNav();
}
function clinicalPoints(data, scoreData, metric, xField, colorField) {
  const scores = uniquePairs(scoreData.rows),
    points = [];
  let missing = 0;
  for (const [pair, row] of data.unique) {
    const score = scores.map.get(pair)?.scores[metric],
      x = row[xField.index] ?? '',
      color = colorField ? (row[colorField.index] ?? '').trim() : '';
    if (
      score == null ||
      !Number.isFinite(score) ||
      clinicalMissing(x) ||
      (colorField && clinicalMissing(color))
    ) {
      missing++;
      continue;
    }
    points.push({
      pair,
      patient: row[data.patientIndex],
      x: xField.type === 'numeric' ? number(x) : String(x).trim(),
      score,
      color,
    });
  }
  return { points, missing, duplicateScores: scores.duplicates.length };
}
function renderClinical() {
  const data = state.clinicalData;
  if (!data) return;
  const xField = data.fields.find((f) => String(f.index) === $('clinicalX').value),
    metric = $('clinicalY').value,
    colorField = data.fields.find(
      (f) => String(f.index) === $('clinicalColor').value && f.type === 'categorical'
    );
  const scoreData = metric === 'aams' ? state.cohortData?.aams : state.cohortData?.ams;
  $('clinicalChart').innerHTML = '';
  if (!data.fields.length || !xField) {
    $('clinicalStatus').textContent =
      'Add at least one metadata column beyond patientID and pairID.';
    return;
  }
  if (!scoreData || !metric) {
    $('clinicalStatus').textContent = 'Select a cohort score table to plot metadata.';
    return;
  }
  const result = clinicalPoints(data, scoreData, metric, xField, colorField),
    points = result.points;
  const categories =
    xField.type === 'categorical'
      ? [...new Set(points.map((p) => p.x))].sort((a, b) =>
          a.localeCompare(b, undefined, { numeric: true })
        )
      : [];
  const colors = colorField ? [...new Set(points.map((p) => p.color))].sort() : [];
  $(
    'clinicalStatus'
  ).textContent = `${points.length} pair(s) plotted; ${result.missing} metadata pair(s) without a usable match or value; ${data.duplicates.length} duplicate metadata pair ID(s) and ${result.duplicateScores} duplicate score pair ID(s) excluded; ${data.incomplete} row(s) missing patientID or pairID.`;
  if (!points.length) {
    $('clinicalChart').innerHTML = '<p class="cohort-note">No matching data to plot.</p>';
    return;
  }
  if (categories.length > 30 || colors.length > 12) {
    $('clinicalChart').innerHTML =
      '<p class="cohort-note">Select an X variable with at most 30 categories and a color variable with at most 12 categories.</p>';
    return;
  }
  $('clinicalChart').innerHTML = clinicalScatter(
    points,
    xField,
    metric,
    colorField,
    categories,
    colors
  );
  $('clinicalChart')
    .querySelectorAll('[data-clinical-pair]')
    .forEach((el) => {
      el.addEventListener('click', () => selectClinicalPatient(el.dataset.clinicalPair));
      el.addEventListener('keydown', (event) => {
        if (event.key === 'Enter' || event.key === ' ') {
          event.preventDefault();
          selectClinicalPatient(el.dataset.clinicalPair);
        }
      });
    });
}
function clinicalScatter(points, xField, metric, colorField, categories, colors) {
  const palette = [
    '#287c67',
    '#b6554f',
    '#547eb0',
    '#b28737',
    '#8d71a9',
    '#ba6e9c',
    '#547f83',
    '#8a713d',
    '#6f8855',
    '#835b68',
    '#55749b',
    '#b07143',
  ];
  const minmax = (values) =>
    values.reduce(([min, max], v) => [Math.min(min, v), Math.max(max, v)], [Infinity, -Infinity]);
  const [xmin, xmax] =
      xField.type === 'numeric'
        ? minmax(points.map((p) => p.x))
        : [0, Math.max(0, categories.length - 1)],
    [ymin, ymax] = minmax(points.map((p) => p.score));
  const x = (p) =>
    xField.type === 'numeric'
      ? xmin === xmax
        ? 330
        : 100 + ((p.x - xmin) / (xmax - xmin)) * 500
      : categories.length === 1
      ? 330
      : 100 + (categories.indexOf(p.x) / (categories.length - 1)) * 500;
  const y = (p) => (ymin === ymax ? 190 : 310 - ((p.score - ymin) / (ymax - ymin)) * 250);
  const scoreLabel = metric === 'aams' ? 'AAMS' : metric === 'ams_norm' ? 'AMS normalized' : 'AMS';
  const axis =
    xField.type === 'numeric'
      ? `<text x="100" y="330">${esc(
          fmt(xmin)
        )}</text><text x="600" y="330" text-anchor="end">${esc(fmt(xmax))}</text>`
      : categories
          .map(
            (v, i) =>
              `<text x="${
                categories.length === 1 ? 330 : 100 + (i / (categories.length - 1)) * 500
              }" y="330" text-anchor="end" transform="rotate(-35 ${
                categories.length === 1 ? 330 : 100 + (i / (categories.length - 1)) * 500
              } 330)"><title>${esc(v)}</title>${esc(
                v.length > 18 ? v.slice(0, 17) + '…' : v
              )}</text>`
          )
          .join('');
  const dots = points
    .map((p, i) => {
      const jitter = xField.type === 'categorical' ? ((i * 37) % 17) - 8 : 0,
        fill = colorField ? palette[colors.indexOf(p.color) % palette.length] : palette[0];
      const details =
        `${p.pair} · ${p.patient} · ${xField.name}: ${p.x} · ${scoreLabel}: ${p.score}` +
        (colorField ? ` · ${colorField.name}: ${p.color}` : '');
      return `<circle cx="${x(p) + jitter}" cy="${y(
        p
      )}" r="6" fill="${fill}" tabindex="0" role="button" data-clinical-pair="${esc(
        p.pair
      )}" aria-label="${esc(details)}. Open peptide details" data-tooltip="${esc(
        details
      )}"></circle>`;
    })
    .join('');
  const legend = colorField
    ? `<div class="clinical-legend">${colors
        .map(
          (v, i) =>
            `<span><i class="clinical-dot" style="background:${
              palette[i % palette.length]
            }"></i>${esc(v)}</span>`
        )
        .join('')}</div>`
    : '';
  return `<div class="cohort-chart clinical-chart"><h4>${esc(scoreLabel)} by ${esc(
    xField.name
  )}</h4><svg viewBox="0 0 700 430" role="group" aria-label="${esc(scoreLabel)} by ${esc(
    xField.name
  )}"><line x1="100" y1="310" x2="600" y2="310"/><line x1="100" y1="60" x2="100" y2="310"/><text x="90" y="310" text-anchor="end">${esc(
    fmt(ymin)
  )}</text><text x="90" y="65" text-anchor="end">${esc(fmt(ymax))}</text><text x="12" y="38">${esc(
    scoreLabel
  )}</text>${axis}<text x="350" y="420" text-anchor="middle">${esc(
    xField.name
  )}</text>${dots}</svg>${legend}<p class="cohort-note">${
    xField.type === 'categorical'
      ? 'Points are slightly offset horizontally to improve visibility. '
      : ''
  }Hover over a point or focus it to see the pair and patient identifiers; click or press Enter to open peptide details.</p></div>`;
}
$('clinicalFile').addEventListener('change', async (event) => {
  const file = event.target.files[0];
  if (!file) return;
  try {
    resetColumnTable('metadata');
    state.clinicalData = parseClinicalMetadata(await file.text(), file.name);
    state.clinicalData.source = 'imported';
    $('clinicalSource').hidden = false;
    $('clinicalSource').textContent = 'Imported metadata: ' + file.name;
    updateClinicalControls();
  } catch (error) {
    state.clinicalData = null;
    $('stratifiedSection').hidden = true;
    $('clinicalControls').hidden = true;
    $('clinicalPatientControls').hidden = true;
    $('clinicalSource').hidden = true;
    $('clinicalChart').innerHTML = '';
    $('clinicalCorrelations').innerHTML = '';
    $('clinicalPreview').innerHTML = '';
    $('clinicalStatus').textContent = 'Could not read metadata: ' + error.message;
    refreshSectionNav();
  }
  event.target.value = '';
});
for (const id of ['clinicalX', 'clinicalY', 'clinicalColor'])
  $(id).addEventListener('change', renderClinical);

function syntheticUnit(seed) {
  let hash = 2166136261;
  for (let i = 0; i < seed.length; i++) {
    hash ^= seed.charCodeAt(i);
    hash = Math.imul(hash, 16777619);
  }
  hash ^= hash >>> 16;
  hash = Math.imul(hash, 0x7feb352d);
  hash ^= hash >>> 15;
  hash = Math.imul(hash, 0x846ca68b);
  hash ^= hash >>> 16;
  return (hash >>> 0) / 4294967296;
}
function generateSyntheticMetadata(cohort) {
  const pairs = [
    ...new Set(
      [...(cohort?.ams?.rows || []), ...(cohort?.aams?.rows || [])]
        .map((row) => row.pair)
        .filter(Boolean)
    ),
  ].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
  const headers = [
      'patientID',
      'pairID',
      'graft_status',
      'egfr',
      'sex',
      'age',
      'cohort',
      'relationship',
    ],
    unique = new Map();
  pairs.forEach((pair, i) => {
    const patient = `SYNTHETIC_${String(i + 1).padStart(4, '0')}`;
    unique.set(pair, [
      patient,
      pair,
      syntheticUnit(pair + '|graft') < 0.3 ? 'bad' : 'good',
      String(Math.round((20 + syntheticUnit(pair + '|egfr') * 80) * 10) / 10),
      syntheticUnit(pair + '|sex') < 0.5 ? 'female' : 'male',
      String(20 + Math.floor(syntheticUnit(pair + '|age') * 66)),
      syntheticUnit(pair + '|cohort') < 0.5 ? 'Cohort A' : 'Cohort B',
      syntheticUnit(pair + '|relationship') < 0.5 ? 'related' : 'unrelated',
    ]);
  });
  return {
    headers,
    patientIndex: 0,
    pairIndex: 1,
    unique,
    duplicates: [],
    incomplete: 0,
    fields: [
      { name: 'graft_status', index: 2, type: 'categorical' },
      { name: 'egfr', index: 3, type: 'numeric' },
      { name: 'sex', index: 4, type: 'categorical' },
      { name: 'age', index: 5, type: 'numeric' },
      { name: 'cohort', index: 6, type: 'categorical' },
      { name: 'relationship', index: 7, type: 'categorical' },
    ],
    rows: pairs.length,
    source: 'synthetic',
  };
}
function pearsonCorrelation(points) {
  const n = points.length;
  if (n < 3) return { n, r: null };
  const meanX = points.reduce((sum, p) => sum + p.x, 0) / n,
    meanY = points.reduce((sum, p) => sum + p.score, 0) / n;
  let xx = 0,
    yy = 0,
    xy = 0;
  for (const p of points) {
    const x = p.x - meanX,
      y = p.score - meanY;
    xx += x * x;
    yy += y * y;
    xy += x * y;
  }
  return { n, r: xx > 0 && yy > 0 ? Math.max(-1, Math.min(1, xy / Math.sqrt(xx * yy))) : null };
}
function renderClinicalCorrelations() {
  const data = state.clinicalData,
    cohort = state.cohortData,
    target = $('clinicalCorrelations');
  if (!data || !cohort) {
    target.innerHTML = '';
    target.hidden = true;
    return;
  }
  const ams = cohort.ams,
    aams = cohort.aams,
    scores = [];
  if (ams) {
    const raw = rawAmsMetric(ams.metrics);
    if (raw) scores.push({ label: 'AMS', metric: raw, data: ams });
    if (ams.metrics.includes('ams_norm'))
      scores.push({ label: 'AMS normalized', metric: 'ams_norm', data: ams });
  }
  if (aams && aams.metrics.includes('aams'))
    scores.push({ label: 'AAMS', metric: 'aams', data: aams });
  const numeric = data.fields.filter((f) => f.type === 'numeric');
  if (!numeric.length || !scores.length) {
    target.innerHTML = '';
    target.hidden = true;
    return;
  }
  const rows = numeric
    .map(
      (field) =>
        `<tr><th scope="row">${esc(field.name)}</th>${scores
          .map((score) => {
            const points = clinicalPoints(data, score.data, score.metric, field, null).points,
              { n, r } = pearsonCorrelation(points);
            return `<td>${r === null ? '—' : r.toFixed(3)} <small>(n=${n})</small></td>`;
          })
          .join('')}</tr>`
    )
    .join('');
  target.innerHTML = `<section class="clinical-correlations">
    <div class="table-heading"><h3>Numeric variable correlations</h3>${csvExportButton()}</div>
    <p class="cohort-note">Pearson r, calculated on matched pairs with available values. At least 3 pairs and variation in both variables are required. Correlation does not imply causation.</p>
    <div class="table-scroll">
    <table>
    <thead>
    <tr>
    <th>Variable</th>${scores
      .map((score) => `<th>${esc(score.label)}</th>`)
      .join('')}</tr></thead><tbody>${rows}</tbody></table></div></section>`;
  target.hidden = false;
  bindCsvExport(
    target,
    'clinical-correlations',
    ['Variable', ...scores.map((score) => score.label)],
    () =>
      [...target.querySelectorAll('tbody tr')].map((row) =>
        [...row.cells].map((cell) => cell.textContent.trim())
      )
  );
}
function renderClinicalPreview() {
  const data = state.clinicalData,
    target = $('clinicalPreview');
  if (!data) {
    target.innerHTML = '';
    return;
  }
  const open = target.querySelector('details')?.open,
    all = [...data.unique.values()],
    rows = all.filter((row) => matchesColumnFilters('metadata', row)),
    table = columnTables.metadata;
  table.page = Math.min(table.page, Math.max(0, Math.ceil(rows.length / 50) - 1));
  const shown = sortColumnRows('metadata', rows, (row) => row).slice(
    table.page * 50,
    (table.page + 1) * 50
  );
  target.innerHTML = `<details class="clinical-preview" ${
    open ? 'open' : ''
  }><summary>Metadata (${fmt(
    all.length
  )} unique pairs)</summary><div class="table-heading">${csvExportButton()}</div><div class="table-scroll"><table><thead><tr>${data.headers
    .map((h, i) => columnFilterHeader('metadata', i, h))
    .join('')}</tr></thead><tbody>${shown
    .map(
      (row) =>
        `<tr>${data.headers
          .map((_, i) => `<td title="${esc(row[i] ?? '')}">${esc(row[i] ?? '')}</td>`)
          .join('')}</tr>`
    )
    .join('')}</tbody></table></div>${tablePagination('metadata', rows.length)}</details>`;
  bindCsvExport(target, 'clinical-metadata', data.headers, () =>
    sortColumnRows('metadata', rows, (row) => row)
  );
}
$('clinicalGenerate').addEventListener('click', () => {
  const scrollPosition = { left: window.scrollX, top: window.scrollY };
  const data = generateSyntheticMetadata(state.cohortData);
  if (!data.rows) {
    $('clinicalStatus').textContent =
      'Select a cohort score table before generating synthetic data.';
    return;
  }
  resetColumnTable('metadata');
  state.clinicalData = data;
  $('clinicalSource').hidden = false;
  $('clinicalSource').textContent =
    'Synthetic data generated for this run. Patient IDs and clinical values are fictional and are not derived from the scores.';
  updateClinicalControls();
  window.scrollTo({ ...scrollPosition, behavior: 'instant' });
});

const STRATA_VARIABLES = [
  { key: 'cohort', label: 'Cohort', aliases: ['cohort', 'cohorte'] },
  {
    key: 'outcome',
    label: 'Clinical outcome',
    aliases: ['clinicaloutcome', 'graftstatus', 'outcome'],
  },
  { key: 'sex', label: 'Sex', aliases: ['sex', 'gender'] },
  {
    key: 'relationship',
    label: 'Relationship',
    aliases: ['relationship', 'relatedness', 'relation'],
  },
];
function strataField(data, variable) {
  for (const alias of variable.aliases) {
    const field = data.fields.find((f) => f.name.toLowerCase().replace(/[^a-z0-9]/g, '') === alias);
    if (field) return field;
  }
  return null;
}
function updateStrataControls(scores) {
  const data = state.clinicalData;
  if (!data) {
    $('stratifiedSection').hidden = true;
    return;
  }
  $('stratifiedSection').hidden = false;
  const prior = $('strataScore').value;
  $('strataScore').innerHTML = scores
    .map(([key, label]) => `<option value="${esc(key)}">${esc(label)}</option>`)
    .join('');
  if (scores.some(([key]) => key === prior)) $('strataScore').value = prior;
  state.strataBy = state.strataBy || [];
  const available = STRATA_VARIABLES.filter((v) => v.key === 'cohort' || strataField(data, v)).map(
    (v) => v.key
  );
  state.strataBy = state.strataBy.filter((key) => available.includes(key));
  $('strataFields').innerHTML =
    '<legend>STRATIFY BY</legend><div class="stratified-options">' +
    STRATA_VARIABLES.map((variable) => {
      const field = strataField(data, variable),
        enabled = variable.key === 'cohort' || !!field;
      return `<label class="${enabled ? '' : 'unavailable'}"><input type="checkbox" value="${
        variable.key
      }" ${state.strataBy.includes(variable.key) ? 'checked' : ''} ${
        enabled ? '' : 'disabled'
      }> ${esc(variable.label)}${!enabled ? ' (not available)' : ''}</label>`;
    }).join('') +
    '</div>';
  renderStratified();
}
function stratifiedGroups(data, scoreData, metric, keys, runName) {
  const scores = uniquePairs(scoreData.rows),
    groups = new Map();
  let excluded = 0;
  for (const [pair, row] of data.unique) {
    const score = scores.map.get(pair)?.scores[metric];
    if (score == null || !Number.isFinite(score)) {
      excluded++;
      continue;
    }
    const values = [];
    let missing = false;
    for (const key of keys) {
      const spec = STRATA_VARIABLES.find((v) => v.key === key),
        field = strataField(data, spec),
        value = field ? row[field.index] : key === 'cohort' ? runName : '';
      if (clinicalMissing(value)) {
        missing = true;
        break;
      }
      values.push([spec.label, String(value).trim()]);
    }
    if (missing) {
      excluded++;
      continue;
    }
    const label = values.length
      ? values.map(([name, value]) => `${name}: ${value}`).join(' · ')
      : 'All pairs';
    if (!groups.has(label)) groups.set(label, []);
    groups.get(label).push({ pair, score, patient: row[data.patientIndex] });
  }
  return {
    groups: [...groups].sort((a, b) => a[0].localeCompare(b[0], undefined, { numeric: true })),
    excluded,
    duplicateScores: scores.duplicates.length,
  };
}
function percentile(sorted, p) {
  const at = (sorted.length - 1) * p,
    lower = Math.floor(at),
    fraction = at - lower;
  return (
    sorted[lower] + (sorted[Math.min(lower + 1, sorted.length - 1)] - sorted[lower]) * fraction
  );
}
function strataLegend(groups, palette) {
  return (
    '<div class="strata-legend">' +
    groups
      .map(
        ([label, points], i) =>
          `<span><i class="clinical-dot" style="background:${palette[i % palette.length]}"></i>${
            i + 1
          }. ${esc(label)} (n=${points.length})</span>`
      )
      .join('') +
    '</div>'
  );
}
function strataHistogram(groups, scoreLabel, palette) {
  const values = groups.flatMap(([, p]) => p.map((x) => x.score));
  let min = Math.min(...values),
    max = Math.max(...values);
  if (min === max) {
    min -= 0.5;
    max += 0.5;
  }
  const count = Math.min(20, Math.max(3, Math.ceil(Math.sqrt(values.length)))),
    width = (max - min) / count,
    counts = groups.map(() => Array(count).fill(0));
  groups.forEach(([, points], i) =>
    points.forEach((p) => {
      counts[i][Math.min(count - 1, Math.max(0, Math.floor((p.score - min) / width)))]++;
    })
  );
  const maxCount = Math.max(
      1,
      ...Array.from({ length: count }, (_, j) => counts.reduce((sum, row) => sum + row[j], 0))
    ),
    bars = [];
  for (let j = 0; j < count; j++) {
    let stacked = 0;
    groups.forEach(([label], i) => {
      const n = counts[i][j];
      if (!n) return;
      const h = (n / maxCount) * 250,
        y = 300 - ((stacked + n) / maxCount) * 250;
      stacked += n;
      const description = `${label}: ${n} pair(s), ${scoreLabel} ${Number(
        (min + j * width).toPrecision(5)
      )}–${Number((min + (j + 1) * width).toPrecision(5))}${j === count - 1 ? ' inclusive' : ''}`;
      bars.push(
        `<rect x="${80 + (j * 540) / count + 1}" y="${y}" width="${Math.max(
          1,
          540 / count - 2
        )}" height="${h}" fill="${
          palette[i % palette.length]
        }" tabindex="0" role="img" data-tooltip="${esc(description)}" aria-label="${esc(
          description
        )}"></rect>`
      );
    });
  }
  return `<svg class="strata-svg" viewBox="0 0 700 360" role="group" aria-label="Stacked histogram of ${esc(
    scoreLabel
  )}"><line x1="80" y1="300" x2="620" y2="300"/><line x1="80" y1="50" x2="80" y2="300"/><text x="70" y="55" text-anchor="end">${maxCount}</text><text x="70" y="300" text-anchor="end">0</text><text x="80" y="320">${esc(
    Number(min.toPrecision(5))
  )}</text><text x="620" y="320" text-anchor="end">${esc(
    Number(max.toPrecision(5))
  )}</text><text x="350" y="350" text-anchor="middle">${esc(
    scoreLabel
  )}</text><text x="10" y="35">Pairs</text>${bars.join('')}</svg>`;
}
function strataDistribution(groups, scoreLabel, palette, mode) {
  const values = groups.flatMap(([, p]) => p.map((x) => x.score));
  let min = Math.min(...values),
    max = Math.max(...values);
  if (min === max) {
    min -= 0.5;
    max += 0.5;
  }
  const y = (value) => 300 - ((value - min) / (max - min)) * 240,
    space = 540 / groups.length,
    shapes = [];
  groups.forEach(([label, points], i) => {
    const sorted = points.map((p) => p.score).sort((a, b) => a - b),
      x = 80 + space * (i + 0.5),
      fill = palette[i % palette.length];
    const q1 = percentile(sorted, 0.25),
      median = percentile(sorted, 0.5),
      q3 = percentile(sorted, 0.75);
    const description = `${label} (n=${points.length}): min ${
      sorted[0]
    }, Q1 ${q1}, median ${median}, Q3 ${q3}, max ${sorted[sorted.length - 1]}`;
    if (mode === 'box')
      shapes.push(
        `<g tabindex="0" role="img" data-tooltip="${esc(description)}" aria-label="${esc(
          description
        )}"><line x1="${x}" y1="${y(sorted[0])}" x2="${x}" y2="${y(
          sorted[sorted.length - 1]
        )}"/><line x1="${x - 8}" y1="${y(sorted[0])}" x2="${x + 8}" y2="${y(
          sorted[0]
        )}"/><line x1="${x - 8}" y1="${y(sorted[sorted.length - 1])}" x2="${x + 8}" y2="${y(
          sorted[sorted.length - 1]
        )}"/><rect x="${x - Math.min(22, space * 0.3)}" y="${y(q3)}" width="${Math.min(
          44,
          space * 0.6
        )}" height="${Math.max(1, y(q1) - y(q3))}" fill="${fill}" opacity="0.75"/><line x1="${
          x - Math.min(22, space * 0.3)
        }" y1="${y(median)}" x2="${x + Math.min(22, space * 0.3)}" y2="${y(
          median
        )}" style="stroke:#172f35;stroke-width:2"/></g>`
      );
    else if (points.length < 2 || sorted[0] === sorted[sorted.length - 1])
      shapes.push(
        `<circle cx="${x}" cy="${y(
          sorted[0]
        )}" r="5" fill="${fill}" tabindex="0" role="img" data-tooltip="${esc(
          description
        )}" aria-label="${esc(description)}"></circle>`
      );
    else {
      const mean = sorted.reduce((a, b) => a + b, 0) / sorted.length,
        sd = Math.sqrt(sorted.reduce((a, b) => a + (b - mean) ** 2, 0) / (sorted.length - 1)),
        bw = Math.max(sd * 1.06 * sorted.length ** -0.2, (max - min) / 1000),
        density = [];
      for (let j = 0; j <= 60; j++) {
        const val = min + ((max - min) * j) / 60;
        density.push(
          sorted.reduce((sum, n) => sum + Math.exp(-0.5 * ((val - n) / bw) ** 2), 0) /
            (sorted.length * bw)
        );
      }
      const peak = Math.max(...density),
        half = Math.min(32, space * 0.4),
        coords = density.map((d, j) => ({
          x: (d / peak) * half,
          y: y(min + ((max - min) * j) / 60),
        })),
        d =
          'M ' +
          coords.map((p) => `${x - p.x} ${p.y}`).join(' L ') +
          ' L ' +
          coords
            .slice()
            .reverse()
            .map((p) => `${x + p.x} ${p.y}`)
            .join(' L ') +
          ' Z';
      shapes.push(
        `<path d="${d}" fill="${fill}" opacity="0.75" tabindex="0" role="img" data-tooltip="${esc(
          description
        )}" aria-label="${esc(description)}"></path><line x1="${x - 8}" y1="${y(median)}" x2="${
          x + 8
        }" y2="${y(median)}" style="stroke:#172f35;stroke-width:2"/>`
      );
    }
    shapes.push(`<text x="${x}" y="325" text-anchor="middle">${i + 1}</text>`);
  });
  return `<svg class="strata-svg" viewBox="0 0 700 350" role="group" aria-label="${
    mode === 'box' ? 'Boxplot' : 'Violin plot'
  } of ${esc(
    scoreLabel
  )}"><line x1="80" y1="300" x2="620" y2="300"/><line x1="80" y1="60" x2="80" y2="300"/><text x="70" y="300" text-anchor="end">${esc(
    Number(min.toPrecision(5))
  )}</text><text x="70" y="65" text-anchor="end">${esc(
    Number(max.toPrecision(5))
  )}</text><text x="10" y="35">${esc(scoreLabel)}</text>${shapes.join('')}</svg>`;
}
function renderStratified() {
  const data = state.clinicalData,
    metric = $('strataScore').value,
    mode = $('strataPlot').value,
    scoreData = metric === 'aams' ? state.cohortData?.aams : state.cohortData?.ams;
  $('strataChart').innerHTML = '';
  if (!data || !scoreData || !metric) {
    $('strataStatus').textContent = 'Select a cohort score table and import or generate metadata.';
    return;
  }
  const result = stratifiedGroups(
      data,
      scoreData,
      metric,
      state.strataBy || [],
      state.run || 'Current run'
    ),
    groups = result.groups;
  const total = groups.reduce((sum, [, points]) => sum + points.length, 0);
  $(
    'strataStatus'
  ).textContent = `${total} pair(s) in ${groups.length} group(s); ${result.excluded} metadata pair(s) excluded for missing scores or selected variables; ${data.duplicates.length} duplicate metadata pair ID(s) and ${result.duplicateScores} duplicate score pair ID(s) excluded.`;
  if (!groups.length) {
    $('strataChart').innerHTML = '<p class="cohort-note">No matching data for this selection.</p>';
    return;
  }
  if (groups.length > 20) {
    $('strataChart').innerHTML =
      '<p class="cohort-note">More than 20 groups: select fewer stratification variables.</p>';
    return;
  }
  const scoreLabel = metric === 'aams' ? 'AAMS' : metric === 'ams_norm' ? 'AMS normalized' : 'AMS',
    palette = [
      '#287c67',
      '#b6554f',
      '#547eb0',
      '#b28737',
      '#8d71a9',
      '#ba6e9c',
      '#547f83',
      '#8a713d',
      '#6f8855',
      '#835b68',
      '#55749b',
      '#b07143',
      '#304f75',
      '#a44a75',
      '#658537',
      '#6d56a5',
      '#c47739',
      '#508e9f',
      '#8e5e45',
      '#759f76',
    ];
  const plot =
    mode === 'histogram'
      ? strataHistogram(groups, scoreLabel, palette)
      : strataDistribution(groups, scoreLabel, palette, mode);
  const note =
    mode === 'histogram'
      ? 'Bars show the number of pairs per score interval, stacked by group.'
      : mode === 'box'
      ? 'Boxes show Q1, median and Q3; whiskers show minimum and maximum.'
      : 'Kernel density estimates are scaled to the same maximum width within each group. Groups with fewer than two distinct values are shown as points; a line marks the median.';
  $('strataChart').innerHTML = `<div class="strata-scroll">${plot}</div>${strataLegend(
    groups,
    palette
  )}<p class="strata-note">${note} Hover or focus a mark for its details. Groups are not tests of statistical significance.</p>`;
}
$('strataScore').addEventListener('change', renderStratified);
$('strataPlot').addEventListener('change', renderStratified);
$('strataFields').addEventListener('change', (event) => {
  if (event.target.type !== 'checkbox') return;
  const key = event.target.value;
  state.strataBy = state.strataBy || [];
  if (event.target.checked) {
    if (!state.strataBy.includes(key)) state.strataBy.push(key);
  } else state.strataBy = state.strataBy.filter((value) => value !== key);
  state.strataBy.sort(
    (a, b) =>
      STRATA_VARIABLES.findIndex((v) => v.key === a) -
      STRATA_VARIABLES.findIndex((v) => v.key === b)
  );
  renderStratified();
});

function histogramHistory(kind) {
  if (!state.histHistory) state.histHistory = {};
  return state.histHistory[kind] || (state.histHistory[kind] = { items: [null], index: 0 });
}
function histogramControls(kind) {
  const history = histogramHistory(kind);
  return `<div class="heat-zoom-controls" aria-label="Distribution selection navigation"><button type="button" data-hist-nav="back" data-kind="${kind}" aria-label="Previous selection" ${
    history.index === 0 ? 'disabled' : ''
  }>←</button><button type="button" data-hist-nav="forward" data-kind="${kind}" aria-label="Next selection" ${
    history.index >= history.items.length - 1 ? 'disabled' : ''
  }>→</button><button type="button" data-hist-nav="home" data-kind="${kind}" ${
    history.index === 0 && !scoreRange(kind) && !scorePair(kind) ? 'disabled' : ''
  }>Full view</button><span>View ${history.index + 1} / ${history.items.length}</span></div>`;
}
function navigateHistogram(kind, action) {
  if (action === 'home') {
    histogramHistory(kind).index = 0;
    if (kind !== 'aams') state.normalizationZoom = null;
    clearHistogramSelection(kind);
    return;
  }
  const history = histogramHistory(kind),
    next = action === 'home' ? 0 : history.index + (action === 'back' ? -1 : 1);
  if (next < 0 || next >= history.items.length) return;
  if (scoreRange(kind) && scoreRange(kind).kind !== kind)
    histogramHistory(scoreRange(kind).kind).index = 0;
  history.index = next;
  setScoreRange(kind, history.items[next]);
  state.page = 0;
  renderCohort(kind === 'aams' ? 'aams' : 'ams');
}
function clearHistogramSelection(kind = 'ams', anchor = null) {
  if (scoreRange(kind)?.source === 'scatter') {
    navigateScatter(0);
    return;
  }
  const range = scoreRange(kind);
  if (range) histogramHistory(range.kind).index = 0;
  if (kind !== 'aams' && (anchor || range?.kind === 'normalization')) {
    state.normalizationZoom = null;
    anchor ||= $('amsNormalizationChart');
  }
  setScoreRange(kind, null);
  state.page = 0;
  const render = () => renderCohort(kind === 'aams' ? 'aams' : 'ams');
  if (anchor) keepViewportPosition(anchor, render);
  else render();
}
function selectHistogramBins(kind, start, end, data, metric) {
  const source = kind === 'aams' ? data.aams : data.ams,
    score =
      kind === 'aams'
        ? 'aams'
        : kind === 'ams_norm'
        ? 'ams_norm'
        : rawAmsMetric(source?.metrics);
  if (!source || !score) return;
  const textPairs = kind === 'aams' ? state.aamsColumnPairFilter : state.amsColumnPairFilter;
  const rows = textPairs ? source.rows.filter((row) => textPairs.has(row.pair)) : source.rows;
  const bins = scoreBins(rows, score),
    first = Math.max(0, Math.min(start, end)),
    last = Math.min(bins.length - 1, Math.max(start, end));
  if (first > last) return;
  if (scoreRange(kind) && scoreRange(kind).kind !== kind)
    histogramHistory(scoreRange(kind).kind).index = 0;
  const prior = scoreRange(kind),
    history = histogramHistory(kind);
  if (prior && prior.kind === kind && prior.startBin === first && prior.endBin === last) {
    history.index = 0;
    setScoreRange(kind, null);
  } else {
    const selection = {
      kind,
      source: 'histogram',
      startBin: first,
      endBin: last,
      label:
        displayMetric(score) +
        ' : ' +
        bins[first].label +
        (first === last ? '' : ' → ' + bins[last].label),
      pairs: [
        ...new Set(bins.slice(first, last + 1).flatMap((bin) => bin.rows.map((row) => row.pair))),
      ],
    };
    history.items = history.items.slice(0, history.index + 1);
    history.items.push(selection);
    history.index = history.items.length - 1;
    setScoreRange(kind, selection);
  }
  if (kind === 'aams') state.aamsPair = null;
  else state.cohortPair = null;
  state.page = 0;
  renderCohort(kind === 'aams' ? 'aams' : 'ams');
}
function attachHistogramBrush(histogram, data, metric) {
  const kind = histogram.dataset.histogram,
    overlay = histogram.querySelector('.hist-brush');
  let start = null;
  function binAt(x) {
    const buttons = [...histogram.querySelectorAll('[data-bin]')];
    let best = 0,
      distance = Infinity;
    buttons.forEach((button, index) => {
      const rect = button.getBoundingClientRect(),
        d = Math.abs(x - (rect.left + rect.right) / 2);
      if (d < distance) {
        distance = d;
        best = index;
      }
    });
    return best;
  }
  histogram.addEventListener('pointerdown', (event) => {
    if (event.button !== 0) return;
    const rect = histogram.getBoundingClientRect();
    start = {
      x: Math.max(rect.left, Math.min(rect.right, event.clientX)),
      bin: binAt(event.clientX),
    };
    histogram.setPointerCapture(event.pointerId);
    event.preventDefault();
  });
  histogram.addEventListener('pointermove', (event) => {
    if (!start) return;
    const rect = histogram.getBoundingClientRect(),
      x = Math.max(rect.left, Math.min(rect.right, event.clientX));
    overlay.hidden = false;
    overlay.style.left = Math.min(start.x, x) - rect.left + 'px';
    overlay.style.width = Math.max(1, Math.abs(x - start.x)) + 'px';
    hideChartTooltip();
  });
  histogram.addEventListener('pointerup', (event) => {
    if (!start) return;
    const first = start.bin,
      last = binAt(event.clientX);
    start = null;
    overlay.hidden = true;
    state.histogramDragging = true;
    selectHistogramBins(kind, first, last, data, metric);
    setTimeout(() => {
      state.histogramDragging = false;
    }, 0);
  });
  histogram.addEventListener('pointercancel', () => {
    start = null;
    overlay.hidden = true;
  });
}

function updateClinicalPatients() {
  const data = state.clinicalData;
  if (!data) {
    $('clinicalPatientControls').hidden = true;
    return;
  }
  const previous = $('clinicalPatient').value,
    pairs = [...data.unique].sort((a, b) => a[0].localeCompare(b[0], undefined, { numeric: true }));
  $('clinicalPatient').innerHTML = pairs
    .map(
      ([pair, row]) =>
        `<option value="${esc(pair)}">${esc(row[data.patientIndex])} · ${esc(pair)}</option>`
    )
    .join('');
  if (pairs.some(([pair]) => pair === previous)) $('clinicalPatient').value = previous;
  $('clinicalPatientControls').hidden = !pairs.length;
}
function selectClinicalPatient(pair) {
  if (!state.clinicalData?.unique.has(pair)) return;
  $('clinicalPatient').value = pair;
  openPairDetails(pair, 'aams');
}
$('clinicalPatientOpen').addEventListener('click', () =>
  selectClinicalPatient($('clinicalPatient').value)
);

function peptideDetailData(text, path, fullText, fullPath) {
  const rows = parseDelimited(text, detectDelimiter(text, path));
  if (!rows.length) throw new Error('Empty AAMS detail table.');
  const headers = rows.shift(),
    index = (name) => headers.findIndex((h) => h.trim().toLowerCase() === name),
    indices = {};
  for (const name of [
    'chrom',
    'pos',
    'gene_id',
    'transcript_id',
    'peptide_id',
    'hla_peptides',
    'hla',
    'el_rank',
  ])
    indices[name] = index(name);
  if (indices.hla_peptides < 0) throw new Error('The hla_peptides column is missing.');
  const keyNames = ['chrom', 'pos', 'gene_id', 'transcript_id', 'peptide_id'],
    proteinByKey = new Map();
  let joined = false;
  if (fullText !== null && keyNames.every((name) => indices[name] >= 0)) {
    const full = parseDelimited(fullText, detectDelimiter(fullText, fullPath));
    if (full.length) {
      const fh = full.shift().map((h) => h.trim().toLowerCase()),
        fi = keyNames.map((name) => fh.indexOf(name)),
        protein = fh.indexOf('protein_position');
      if (fi.every((i) => i >= 0) && protein >= 0) {
        joined = true;
        for (const row of full) {
          const parts = fi.map((i) => (row[i] || '').trim()),
            value = (row[protein] || '').trim();
          if (parts.some(clinicalMissing) || clinicalMissing(value)) continue;
          const key = JSON.stringify(parts);
          if (!proteinByKey.has(key)) proteinByKey.set(key, new Set());
          proteinByKey.get(key).add(value);
        }
      }
    }
  }
  const value = (row, key) => (indices[key] >= 0 ? (row[indices[key]] || '').trim() : '');
  const entries = rows.map((row) => {
    let protein = '';
    if (joined) {
      const parts = keyNames.map((key) => value(row, key));
      if (!parts.some(clinicalMissing)) {
        const positions = proteinByKey.get(JSON.stringify(parts));
        if (positions) protein = [...positions].sort().join(', ');
      }
    }
    return {
      peptide: value(row, 'hla_peptides'),
      hla: value(row, 'hla'),
      chrom: value(row, 'chrom'),
      pos: value(row, 'pos'),
      gene: value(row, 'gene_id'),
      transcript: value(row, 'transcript_id'),
      protein,
      rank: value(row, 'el_rank'),
    };
  });
  return { entries, joined, page: 0 };
}
function renderPeptideDetails() {
  const data = state.peptideDetails,
    target = $('peptideDetails');
  if (!data) {
    target.innerHTML = '';
    return;
  }
  const fields = [
    ['Pair', 'pair'],
    ['Peptide', 'peptide'],
    ['HLA', 'hla'],
    ['Chromosome', 'chrom'],
    ['Mismatch genomic position', 'pos'],
    ['Gene ID', 'gene'],
    ['Transcript ID', 'transcript'],
    ['Mismatch protein position', 'protein'],
    ['EL rank', 'rank'],
  ];
  const filter = state.peptideFilters || {},
    filtered = cohortPeptideEntries();
  const size = 50,
    pages = Math.max(1, Math.ceil(filtered.length / size));
  data.page = Math.max(0, Math.min(data.page, pages - 1));
  const visible = sortColumnRows('peptides', filtered, (row) =>
      fields.map(([, key]) => row[key])
    ).slice(data.page * size, (data.page + 1) * size),
    active = !!filter.hla || !!filter.rank || !!filter.peptide;
  const summary = [
    filter.peptide ? `Peptide: ${filter.peptide}` : '',
    filter.hla ? `HLA: ${filter.hla}` : '',
    filter.rank ? `EL_Rank: ${filter.rank.label}` : '',
  ]
    .filter(Boolean)
    .join(' · ');
  target.innerHTML = `<section class="peptide-details">
    <div class="table-heading"><h4>Peptides and mismatch positions</h4>${csvExportButton()}</div>
    <p class="cohort-note">Genomic and protein positions describe the mismatch, not the peptide start or end. ${
      data.joined
        ? 'Protein positions are matched from the reconstruction table by chromosome, position, gene, transcript and protein ID.'
        : 'Protein positions are unavailable because a matching reconstruction table or its identifiers were not found.'
    }</p>${
    active
      ? `<p class="cohort-note">Filters: ${esc(summary)} · ${fmt(filtered.length)} of ${fmt(
          data.entries.length
        )} rows <button type="button" class="text-btn" data-peptide-clear>Clear filters</button></p>`
      : ''
  }<div class="table-scroll"><table><thead><tr>${fields
    .map(([label], i) => columnFilterHeader('peptides', i, label))
    .join('')}</tr></thead><tbody>${visible
    .map(
      (row) =>
        `<tr>${fields
          .map(([, key]) =>
            key === 'peptide' && row[key]
              ? `<td><button type="button" class="pair-link" data-peptide-select="${esc(
                  row[key]
                )}" title="Show peptide in heatmap">${esc(row[key])}</button></td>`
              : key === 'pair' && row[key]
              ? `<td><button type="button" class="pair-link" data-peptide-pair="${esc(
                  row[key]
                )}" title="Show pair in AAMS per pair">${esc(row[key])}</button></td>`
              : `<td title="${esc(row[key] || '')}">${esc(row[key] || '—')}</td>`
          )
          .join('')}</tr>`
    )
    .join('')}</tbody></table></div><div class="pagination"><span>${
    filtered.length
      ? `${fmt(data.page * size + 1)}–${fmt(
          Math.min((data.page + 1) * size, filtered.length)
        )} of ${fmt(filtered.length)} rows`
      : 'No matching peptide rows'
  }</span><div><button type="button" data-peptide-prev ${
    data.page === 0 ? 'disabled' : ''
  }>← Previous</button><button type="button" data-peptide-next ${
    data.page >= pages - 1 ? 'disabled' : ''
  }>Next →</button></div></div></section>`;
  bindCsvExport(
    target,
    'peptides',
    fields.map(([label]) => label),
    () =>
      sortColumnRows('peptides', filtered, (row) => fields.map(([, key]) => row[key])).map((row) =>
        fields.map(([, key]) => row[key])
      )
  );
  target.querySelectorAll('[data-peptide-pair]').forEach((button) =>
    button.addEventListener('click', () => {
      const pair = button.dataset.peptidePair;
      selectAamsPairs([pair]);
      const chart = $('affinityCharts'),
        container = chart.querySelector('[data-score-pair-bars="aams"]'),
        row =
          container &&
          [...container.querySelectorAll('[data-pair]')]
            .find((el) => el.dataset.pair === pair)
            ?.closest('.bar-row');
      if (row)
        container.scrollTop = Math.max(
          0,
          row.offsetTop - container.clientHeight / 2 + row.offsetHeight / 2
        );
      chart.scrollIntoView({ behavior: 'smooth', block: 'start' });
    })
  );
  target.querySelectorAll('[data-peptide-select]').forEach((button) =>
    button.addEventListener('click', () => {
      const input = $('peptideHeatSearch');
      input.value = button.dataset.peptideSelect;
      input.dispatchEvent(new Event('input', { bubbles: true }));
      $('peptideHeatmapSection').scrollIntoView({ behavior: 'smooth', block: 'start' });
    })
  );
  target.querySelector('[data-peptide-prev]').addEventListener('click', () => {
    data.page--;
    renderPeptideDetails();
  });
  target.querySelector('[data-peptide-next]').addEventListener('click', () => {
    data.page++;
    renderPeptideDetails();
  });
  const clear = target.querySelector('[data-peptide-clear]');
  if (clear)
    clear.addEventListener('click', () => {
      state.peptideFilters = { hla: null, rank: null };
      data.page = 0;
      refreshPeptideCohort(true);
    });
}

const TEXT_SCALE_KEY = 'allopipe-dashboard-text-scale';
function textScale() {
  const value = Number(document.documentElement.style.getPropertyValue('--font-scale'));
  return Number.isFinite(value) && value >= 0.5 && value <= 2 ? value : 1;
}
function setTextScale(value, save = true) {
  const scale = Math.min(
    2,
    Math.max(0.5, Math.round((Number.isFinite(value) ? value : 1) * 10) / 10)
  );
  const pagePosition = save ? { left: window.scrollX, top: window.scrollY } : null;
  const positions = state.heatData
    ? ['heatWindows', 'heatGenes'].map(
        (id) => $(id).querySelector('.genome-scroll')?.scrollLeft ?? 0
      )
    : [];
  document.documentElement.style.setProperty('--font-scale', String(scale));
  updateGeneDetailPairLabels();
  $('fontValue').textContent = Math.round(scale * 100) + '%';
  $('fontSmaller').disabled = scale <= 0.5;
  $('fontLarger').disabled = scale >= 2;
  if (save) {
    try {
      localStorage.setItem(TEXT_SCALE_KEY, String(scale));
    } catch (error) {
      /* Display still works without persistent storage. */
    }
  }
  if (state.heatData) {
    if (state.heatData.windows.length) renderGenomeHeatmap();
    if (state.heatData.genes.length) renderGeneHeatmap();
    ['heatWindows', 'heatGenes'].forEach((id, i) => {
      const scroller = $(id).querySelector('.genome-scroll');
      if (scroller) scroller.scrollLeft = positions[i];
    });
  }
  if (pagePosition) window.scrollTo({ ...pagePosition, behavior: 'instant' });
}
$('fontSmaller').addEventListener('click', () => setTextScale(textScale() - 0.1));
$('fontLarger').addEventListener('click', () => setTextScale(textScale() + 0.1));
$('fontReset').addEventListener('click', () => setTextScale(1));
try {
  const stored = localStorage.getItem(TEXT_SCALE_KEY);
  setTextScale(stored === null ? 1 : Number(stored), false);
} catch (error) {
  setTextScale(1, false);
}

function scatterBoundsFromBox(bounds, box) {
  return {
    xmin: bounds.xmin + ((box.minX - 70) / 500) * (bounds.xmax - bounds.xmin),
    xmax: bounds.xmin + ((box.maxX - 70) / 500) * (bounds.xmax - bounds.xmin),
    ymin: bounds.ymin + ((215 - box.maxY) / 175) * (bounds.ymax - bounds.ymin),
    ymax: bounds.ymin + ((215 - box.minY) / 175) * (bounds.ymax - bounds.ymin),
  };
}
function scatterZoomHistory() {
  return state.scatterHistory || (state.scatterHistory = { items: [null], index: 0 });
}
function scatterZoomControls() {
  const history = scatterZoomHistory();
  return `<div class="heat-zoom-controls" aria-label="Scatter plot zoom navigation">
    <button type="button" id="scatterBack" aria-label="Previous zoom" ${
      history.index === 0 ? 'disabled' : ''
    }>←</button><button type="button" id="scatterForward" aria-label="Next zoom" ${
    history.index >= history.items.length - 1 ? 'disabled' : ''
  }>→</button><button type="button" id="scatterHome" ${
    history.index === 0 ? 'disabled' : ''
  }>Full view</button><span>View ${history.index + 1} / ${history.items.length}</span></div>`;
}
function navigateScatter(index) {
  const history = scatterZoomHistory();
  if (index < 0 || index >= history.items.length) return;
  history.index = index;
  updateScatterView({ syncSelection: true });
}

function updateScatterView({ syncSelection = scatterZoomHistory().index > 0 } = {}) {
  const chart = $('affinityComparison');
  const top = chart.getBoundingClientRect().top;
  const left = window.scrollX;
  renderAffinityComparison();
  if (syncSelection) applyScatterSelection();
  window.scrollTo({
    left,
    top: window.scrollY + chart.getBoundingClientRect().top - top,
    behavior: 'instant',
  });
}

function bindScatterZoom() {
  const svg = $('amsAamsScatter'),
    brush = $('scatterBrush'),
    history = scatterZoomHistory(),
    bounds = state.scatterBounds;
  let start = null,
    dragging = false;
  $('scatterBack').addEventListener('click', () => navigateScatter(history.index - 1));
  $('scatterForward').addEventListener('click', () => navigateScatter(history.index + 1));
  $('scatterHome').addEventListener('click', () => navigateScatter(0));
  function point(event) {
    const ctm = svg.getScreenCTM();
    if (!ctm) return null;
    const p = svg.createSVGPoint();
    p.x = event.clientX;
    p.y = event.clientY;
    const v = p.matrixTransform(ctm.inverse());
    return { x: Math.max(70, Math.min(570, v.x)), y: Math.max(40, Math.min(215, v.y)) };
  }
  function clear() {
    start = null;
    dragging = false;
    brush.setAttribute('visibility', 'hidden');
    hideChartTooltip();
  }
  svg.addEventListener('pointerdown', (event) => {
    if (event.button !== 0) return;
    const p = point(event);
    if (!p) return;
    start = { ...p, clientX: event.clientX, clientY: event.clientY };
  });
  svg.addEventListener('pointermove', (event) => {
    if (!start) return;
    const p = point(event);
    if (!p) return;
    if (
      !dragging &&
      Math.hypot(event.clientX - start.clientX, event.clientY - start.clientY) >= 4
    ) {
      dragging = true;
      svg.setPointerCapture(event.pointerId);
      const selection = window.getSelection?.();
      if (selection?.anchorNode && svg.contains(selection.anchorNode)) selection.removeAllRanges();
    }
    if (!dragging) return;
    event.preventDefault();
    hideChartTooltip();
    brush.setAttribute('visibility', 'visible');
    brush.setAttribute('x', Math.min(start.x, p.x));
    brush.setAttribute('y', Math.min(start.y, p.y));
    brush.setAttribute('width', Math.abs(start.x - p.x));
    brush.setAttribute('height', Math.abs(start.y - p.y));
  });
  svg.addEventListener('pointerup', (event) => {
    if (!start) return;
    const p = point(event),
      origin = start,
      wasDragging = dragging;
    clear();
    if (!wasDragging || !p) return;
    const minX = Math.min(origin.x, p.x),
      maxX = Math.max(origin.x, p.x),
      minY = Math.min(origin.y, p.y),
      maxY = Math.max(origin.y, p.y);
    if (maxX - minX < 1 || maxY - minY < 1) {
      $('scatterStatus').textContent = 'Draw a rectangle with both width and height.';
      return;
    }
    const selectedBounds = scatterBoundsFromBox(bounds, { minX, maxX, minY, maxY });
    history.items = history.items.slice(0, history.index + 1);
    history.items.push(selectedBounds);
    navigateScatter(history.items.length - 1);
  });
  svg.addEventListener('pointercancel', clear);
  svg.addEventListener('lostpointercapture', clear);
}

function peptideRankBins(values) {
  if (!values.length) return [];
  let min = Infinity,
    max = -Infinity;
  for (const value of values) {
    if (value < min) min = value;
    if (value > max) max = value;
  }
  const span = max - min,
    rough = span > 0 ? span / 5 : Math.max(Math.abs(min) * 0.1, 0.01),
    power = 10 ** Math.floor(Math.log10(rough)),
    fraction = rough / power;
  const step = (fraction <= 1 ? 1 : fraction <= 2 ? 2 : fraction <= 5 ? 5 : 10) * power;
  const clean = (value) => Number(value.toPrecision(12)),
    format = (value) =>
      Number(value.toPrecision(8)).toLocaleString('en-US', { maximumFractionDigits: 12 });
  let low = clean(Math.floor(min / step) * step);
  if (low > min) low = clean(low - step);
  let high = clean(Math.ceil(max / step) * step);
  if (high < max) high = clean(high + step);
  if (high <= low) high = clean(low + step);
  const count = Math.max(1, Math.round((high - low) / step));
  const bins = Array.from({ length: count }, (_, i) => {
    const lower = clean(low + i * step),
      upper = clean(low + (i + 1) * step),
      last = i === count - 1;
    return {
      low: lower,
      high: upper,
      last,
      label: `[${format(lower)}, ${format(upper)}${last ? ']' : ')'}`,
      count: 0,
    };
  });
  for (const value of values) {
    let i = bins.findIndex(
      (bin) => value >= bin.low && (bin.last ? value <= bin.high : value < bin.high)
    );
    if (i >= 0) bins[i].count++;
  }
  return bins;
}
function renderPeptideCharts() {
  const result = state.peptideSummary;
  if (!result) {
    $('peptideCharts').innerHTML = '';
    return;
  }
  const filter = state.peptideFilters || {},
    hla = [...cohortPeptideStats(cohortPeptideEntries({ ignoreHla: true })).perHla]
      .map(([allele, seqs]) => [allele, seqs.size])
      .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
  const hlaMax = Math.max(1, ...hla.map(([, n]) => n)),
    bins = peptideRankBins(cohortPeptideStats(cohortPeptideEntries({ ignoreRank: true })).ranks),
    rankMax = Math.max(1, ...bins.map((bin) => bin.count));
  const hlaChart = hla.length
    ? `<div class="cohort-chart"><h4>Distinct peptides per HLA</h4><div class="bars peptide-select-bars" data-peptide-brush="hla">${hla
        .map(
          ([allele, n]) =>
            `<div class="bar-row"><span class="bar-label" title="${esc(allele)}">${esc(
              allele
            )}</span><button type="button" class="track ${
              (Array.isArray(filter.hla) ? filter.hla.includes(allele) : filter.hla === allele)
                ? 'active'
                : ''
            }" data-peptide-hla="${esc(allele)}" aria-pressed="${
              Array.isArray(filter.hla) ? filter.hla.includes(allele) : filter.hla === allele
            }" aria-label="Filter table by ${esc(allele)}: ${fmt(
              n
            )} distinct peptides"><span class="fill" style="width:${
              (n / hlaMax) * 100
            }%"></span></button><span class="bar-value">${fmt(n)}</span></div>`
        )
        .join('')}</div>
          <p class="cohort-note">Click an HLA or drag across rows to filter cohort peptides. Counts are distinct sequences.</p>
          </div>`
    : '';
  const rankChart = bins.length
    ? `<div class="cohort-chart">
      <h4>EL_Rank distribution · peptide–pair–HLA associations</h4>
      <div class="bars peptide-select-bars" data-peptide-brush="rank">${bins
        .map(
          (bin, i) =>
            `<div class="bar-row"><span class="bar-label" title="${esc(bin.label)}">${esc(
              bin.label
            )}</span><button type="button" class="track ${
              filter.rank && bin.low >= filter.rank.low && bin.high <= filter.rank.high
                ? 'active'
                : ''
            }" data-peptide-rank="${i}" aria-pressed="${
              filter.rank && bin.low >= filter.rank.low && bin.high <= filter.rank.high
            }" aria-label="Filter table by EL_Rank ${esc(bin.label)}: ${fmt(bin.count)} rows" ${
              bin.count ? '' : 'disabled'
            }><span class="fill" style="width:${
              (bin.count / rankMax) * 100
            }%"></span></button><span class="bar-value">${fmt(bin.count)}</span></div>`
        )
        .join('')}</div>
          <p class="cohort-note">Click an interval or drag across rows to filter cohort peptides. Intervals include the lower bound and exclude the upper bound, except the last interval.</p>
          </div>`
    : '';
  const target = $('peptideCharts');
  target.innerHTML =
    hlaChart + rankChart || '<p class="cohort-empty">No peptide values available.</p>';
  target.querySelectorAll('[data-peptide-hla]').forEach((button) =>
    button.addEventListener('click', () => {
      if (state.peptideBrushSuppress) return;
      const value = button.dataset.peptideHla;
      state.peptideFilters.hla = state.peptideFilters.hla === value ? null : value;
      if (state.peptideDetails) state.peptideDetails.page = 0;
      refreshPeptideCohort(true);
    })
  );
  target.querySelectorAll('[data-peptide-rank]').forEach((button) =>
    button.addEventListener('click', () => {
      if (state.peptideBrushSuppress) return;
      const bin = bins[Number(button.dataset.peptideRank)],
        previous = state.peptideFilters.rank;
      state.peptideFilters.rank =
        previous && previous.low === bin.low && previous.high === bin.high ? null : bin;
      if (state.peptideDetails) state.peptideDetails.page = 0;
      refreshPeptideCohort(true);
    })
  );
  target.querySelectorAll('[data-peptide-brush]').forEach((container) => {
    let start = null;
    const overlay = document.createElement('div');
    overlay.className = 'aams-pair-brush';
    overlay.hidden = true;
    container.appendChild(overlay);
    container.addEventListener('pointerdown', (event) => {
      if (event.button !== 0) return;
      start = {
        x: event.clientX,
        y: event.clientY,
        dragging: false,
        button: event.target.closest('.bar-row')?.querySelector('button:not(:disabled)'),
      };
      container.setPointerCapture(event.pointerId);
    });
    container.addEventListener('pointermove', (event) => {
      if (!start) return;
      if (!start.dragging && Math.abs(event.clientY - start.y) < 5) return;
      start.dragging = true;
      event.preventDefault();
      const rect = container.getBoundingClientRect();
      overlay.hidden = false;
      overlay.style.left = '0';
      overlay.style.width = container.clientWidth + 'px';
      overlay.style.top = Math.min(start.y, event.clientY) - rect.top + container.scrollTop + 'px';
      overlay.style.height = Math.abs(event.clientY - start.y) + 'px';
    });
    container.addEventListener('pointerup', (event) => {
      const origin = start;
      start = null;
      overlay.hidden = true;
      if (!origin) return;
      if (!origin.dragging) {
        origin.button?.click();
        return;
      }
      state.peptideBrushSuppress = true;
      const low = Math.min(origin.y, event.clientY),
        high = Math.max(origin.y, event.clientY),
        rows = [...container.querySelectorAll('.bar-row')].filter((row) => {
          const r = row.getBoundingClientRect();
          return r.bottom >= low && r.top <= high;
        });
      if (container.dataset.peptideBrush === 'hla') {
        const values = rows
          .map((row) => row.querySelector('[data-peptide-hla]')?.dataset.peptideHla)
          .filter(Boolean);
        if (values.length) state.peptideFilters.hla = values;
      } else {
        const selected = rows
          .map((row) => bins[Number(row.querySelector('[data-peptide-rank]')?.dataset.peptideRank)])
          .filter(Boolean);
        if (selected.length) {
          const first = selected[0],
            last = selected.at(-1);
          state.peptideFilters.rank = {
            low: first.low,
            high: last.high,
            last: last.last,
            label: first.label + (selected.length > 1 ? ' → ' + last.label : ''),
          };
        }
      }
      if (state.peptideDetails) state.peptideDetails.page = 0;
      refreshPeptideCohort(true);
      setTimeout(() => {
        state.peptideBrushSuppress = false;
      }, 0);
    });
    container.addEventListener('pointercancel', () => {
      start = null;
      overlay.hidden = true;
    });
  });
}

// The local export bundle contains the dashboard sources needed for a standalone HTML file.
function exportNeeded(path) {
  const parts = path.toLowerCase().split('/'),
    name = parts.at(-1);
  return (
    ['ams_df.tsv', 'aams_df.tsv'].includes(name) ||
    (parts.includes('logs') && name.endsWith('_run.log')) ||
    (parts.includes('plots') && name === 'distrib.png') ||
    /(vep.*summary|summary.*vep).*\.html?$/.test(name) ||
    (parts.includes('run_tables') && name.includes('mismatches') && /\.(tsv|csv)$/.test(name)) ||
    (parts.includes('aams_run_tables') &&
      (/_aams_el_.*\.(tsv|csv)$/.test(name) || name.endsWith('_full.tsv')))
  );
}
function exportRelativePath(path, run) {
  const parts = path.split('/'),
    runIndex = parts.indexOf(run);
  return runIndex >= 0 ? parts.slice(runIndex + 1).join('/') : parts.slice(1).join('/');
}
function exportBase64(file) {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () => resolve(String(reader.result).split(',')[1]);
    reader.onerror = () => reject(reader.error || Error('Could not read file.'));
    reader.readAsDataURL(file);
  });
}
async function packExportFiles(files, reportProgress) {
  const manifest = files.map(({ path, file }) => ({ path, size: file.size }));
  const raw = new Blob(files.map(({ file }) => file));
  let consumed = 0;
  let lastPercent = -1;
  const meter = new TransformStream({
    transform(chunk, controller) {
      consumed += chunk.byteLength;
      const percent = raw.size ? Math.floor((100 * consumed) / raw.size) : 100;
      if (percent !== lastPercent) reportProgress(percent);
      lastPercent = percent;
      controller.enqueue(chunk);
    },
  });
  const stream = raw.stream().pipeThrough(meter).pipeThrough(new CompressionStream('gzip'));
  const gzip = await new Response(stream).blob();
  const compressed = gzip.size < raw.size;
  return {
    manifest,
    encoding: compressed ? 'gzip' : 'raw',
    data: await exportBase64(compressed ? gzip : raw),
  };
}

// This function is included as source in the autonomous HTML export.
async function loadStandaloneRun(payload) {
  await new Promise(requestAnimationFrame);
  await new Promise(requestAnimationFrame);
  try {
    if (!payload.archive.manifest.length) throw Error('No run files in the export.');
    $('standaloneLoadingText').textContent = 'Opening run archive…';
    const { manifest, encoding, data } = payload.archive;
    let bytes;
    if (typeof Uint8Array.fromBase64 === 'function') {
      bytes = Uint8Array.fromBase64(data);
    } else {
      const binary = atob(data);
      bytes = new Uint8Array(binary.length);
      for (let i = 0; i < binary.length; i++) bytes[i] = binary.charCodeAt(i);
    }
    let content = new Blob([bytes]);
    if (encoding === 'gzip') {
      if (typeof DecompressionStream === 'undefined')
        throw Error('This browser does not support gzip decompression.');
      content = await new Response(
        content.stream().pipeThrough(new DecompressionStream('gzip'))
      ).blob();
    }
    let offset = 0;
    const files = manifest.map(({ path, size }) => {
      const file = new File([content.slice(offset, offset + size)], path.split('/').pop());
      offset += size;
      Object.defineProperty(file, 'webkitRelativePath', { value: path });
      return file;
    });
    if (offset !== content.size) throw Error('Run archive size does not match its manifest.');
    addFiles(files);
    if (payload.clinical) {
      state.clinicalData = { ...payload.clinical, unique: new Map(payload.clinical.unique) };
      $('clinicalSource').hidden = false;
      $('clinicalSource').textContent =
        payload.clinical.source === 'synthetic'
          ? 'Synthetic metadata included in this export.'
          : 'Clinical metadata included in this export.';
      updateClinicalControls();
    }
    while (
      !state.cohortData &&
      !$('cohort').hidden &&
      !$('cohortStatus').textContent.startsWith('Could not read scores:')
    ) {
      await new Promise(requestAnimationFrame);
    }
    $('standaloneLoading').remove();
  } catch (error) {
    $('standaloneLoadingText').textContent = 'Could not load dashboard: ' + error.message;
  }
}

function standaloneHtml(assets, payload) {
  const safeJson = JSON.stringify(payload).replace(/</g, '\\u003c');
  const bootstrap = `(${loadStandaloneRun.toString()})(${safeJson});`;
  return assets.html
    .replace(
      /<link rel="stylesheet" href="style\.css"\s*\/?>/,
      () =>
        '<style>' +
        assets.css +
        `</style><style>
          .export-control { display: none !important; }
          #standaloneLoading {
            position: fixed; inset: 0; z-index: 9999; display: flex;
            align-items: center; justify-content: center; gap: 14px;
            background: #f5f7f5; color: #214d3d; font: 16px sans-serif;
          }
          #standaloneLoading .spinner {
            width: 24px; height: 24px; border: 3px solid #d3e5d8;
            border-top-color: #43846a; border-radius: 50%;
            animation: standalone-spin 1s linear infinite;
          }
          @keyframes standalone-spin { to { transform: rotate(360deg); } }
        </style>`
    )
    .replace(
      '<body>',
      () =>
        `<body>
          <div id="standaloneLoading" role="status" aria-live="polite">
            <span class="spinner" aria-hidden="true"></span>
            <span id="standaloneLoadingText">Loading dashboard and run data…</span>
          </div>`
    )
    .replace(
      /<script src="app\.js"><\/script>/,
      () =>
        '<script>' +
        assets.js.replace(/<\/script/gi, '<\\/script') +
        '</script><script>' +
        bootstrap +
        '</script>'
    )
    .replace(
      'href="favicon.svg"',
      () => `href="data:image/svg+xml,${encodeURIComponent(assets.icon)}"`
    )
    .replace(
      'href="example-metadata.csv"',
      () => `href="data:text/csv;charset=utf-8,${encodeURIComponent(assets.example)}"`
    );
}

async function loadExportAssets() {
  if (typeof EXPORT_ASSETS === 'undefined') {
    const script = document.createElement('script');
    script.src = 'export-bundle.js';
    try {
      await new Promise((resolve, reject) => {
        script.onload = resolve;
        script.onerror = () =>
          reject(new Error('Run python3 dashboard/build_export_bundle.py from the repository root and try again.'));
        document.head.append(script);
      });
    } finally {
      script.remove();
    }
  }
  return EXPORT_ASSETS;
}

$('exportRun').addEventListener('click', async () => {
  const run = state.run,
    files = state.runs.get(run);
  if (!files) return;
  $('exportRun').disabled = true;
  $('exportStatus').textContent = 'Preparing standalone dashboard…';
  try {
    if (typeof CompressionStream === 'undefined')
      throw Error('This browser does not support gzip compression.');
    const assets = await loadExportAssets();
    const selected = [...files]
      .map(([path, file]) => ({ relative: exportRelativePath(path, run), file }))
      .filter((item) => item.relative && exportNeeded(item.relative))
      .sort((a, b) => a.relative.localeCompare(b.relative))
      .map(({ relative, file }) => ({ path: run + '/' + relative, file }));
    const archive = await packExportFiles(selected, (percent) => {
      $('exportStatus').textContent = `Compressing run data… ${percent}%`;
    });
    $('exportStatus').textContent = 'Assembling standalone dashboard…';
    const clinical = state.clinicalData
      ? { ...state.clinicalData, unique: [...state.clinicalData.unique] }
      : null;
    const html = standaloneHtml(assets, { archive, clinical }),
      blob = new Blob([html], { type: 'text/html;charset=utf-8' }),
      url = URL.createObjectURL(blob),
      link = document.createElement('a');
    link.href = url;
    link.download = run.replace(/[^a-z0-9._-]+/gi, '_') + '-dashboard.html';
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 60000);
    const message = `Standalone dashboard ready: ${(blob.size / 1048576).toFixed(
      1
    )} MB.\nIt includes run data${clinical ? ' and clinical metadata' : ''} and is not anonymized.`;
    $('exportStatus').textContent = message;
    setTimeout(() => {
      if ($('exportStatus').textContent === message) $('exportStatus').textContent = '';
    }, 5000);
  } catch (error) {
    $('exportStatus').textContent = 'Export failed: ' + error.message;
  } finally {
    $('exportRun').disabled = false;
  }
});

function setSidebarCollapsed(collapsed, save = true) {
  document.body.classList.toggle('sidebar-hidden', collapsed);
  const button = $('sidebarToggle');
  button.setAttribute('aria-expanded', String(!collapsed));
  button.setAttribute('aria-label', collapsed ? 'Show sidebar' : 'Hide sidebar');
  button.title = collapsed ? 'Show sidebar' : 'Hide sidebar';
  if (save)
    try {
      localStorage.setItem('allopipe-dashboard-sidebar-hidden', String(collapsed));
    } catch (error) {}
  scheduleSectionHighlight();
}
let runSelectionHighlightTimer;
$('runSelectionLink').addEventListener('click', () => {
  if (document.body.classList.contains('sidebar-hidden')) setSidebarCollapsed(false);
  const section = $('runSelection');
  clearTimeout(runSelectionHighlightTimer);
  section.classList.remove('run-selection-highlight');
  // Restart the fade when the link is clicked again.
  void section.offsetWidth;
  section.classList.add('run-selection-highlight');
  runSelectionHighlightTimer = setTimeout(() => {
    section.classList.remove('run-selection-highlight');
  }, 1800);
});
$('sidebarToggle').addEventListener('click', () =>
  setSidebarCollapsed(!document.body.classList.contains('sidebar-hidden'))
);
try {
  setSidebarCollapsed(localStorage.getItem('allopipe-dashboard-sidebar-hidden') === 'true', false);
} catch (error) {}

// Recompute the actual canvas width when the sidebar or viewport changes.
if (typeof ResizeObserver !== 'undefined') {
  const widths = new Map();
  let heatResizeFrame = null;
  const observer = new ResizeObserver((entries) => {
    let changed = false;
    for (const entry of entries) {
      const width = Math.round(entry.contentRect.width);
      if (width > 0 && widths.get(entry.target.id) !== width) {
        widths.set(entry.target.id, width);
        changed = true;
      }
    }
    if (!changed || heatResizeFrame !== null) return;
    heatResizeFrame = requestAnimationFrame(() => {
      heatResizeFrame = null;
      if ($('peptideHeatCanvas')) renderPeptideHeatmap();
      if (!state.heatData) return;
      if ($('genomeCanvas')) renderGenomeHeatmap();
      if ($('geneCanvas')) renderGeneHeatmap();
    });
  });
  observer.observe($('heatWindows'));
  observer.observe($('heatGenes'));
  observer.observe($('peptideHeatmap'));
  new ResizeObserver(updateGeneDetailPairLabels).observe($('geneMismatchView'));
}

function resetGeneMismatchView() {
  cancelHeatmapLoad('geneDetail');
  state.geneMismatchRequest = (state.geneMismatchRequest || 0) + 1;
  state.geneMismatchDetail = null;
  $('geneMismatchGene').innerHTML = '<option>Select a gene in the heatmap</option>';
  $('geneMismatchGene').disabled = true;
  $('geneMismatchView').innerHTML = '';
}
function selectMismatchGenes(genes) {
  const select = $('geneMismatchGene');
  const previous = select.value;
  select.innerHTML =
    (genes.length > 1 ? '<option value="" disabled selected>Choose a gene</option>' : '') +
    genes.map((gene) => `<option value="${esc(gene)}">${esc(gene)}</option>`).join('');
  if (genes.includes(previous)) select.value = previous;
  select.disabled = false;
  if (select.value && select.value !== previous) loadGeneMismatches();
}
$('geneMismatchGene').addEventListener('change', loadGeneMismatches);
$('geneDetailSortMean').addEventListener('change', refreshGeneMismatchSort);
const mismatchAminoColors = {
  A: '#b9d8f2',
  C: '#f3dfa2',
  D: '#f3b6ae',
  E: '#e9c4aa',
  F: '#d8b4e8',
  G: '#c9dfb4',
  H: '#a8d9d0',
  I: '#f4c5d7',
  K: '#bcbff0',
  L: '#addce6',
  M: '#d7d0a4',
  N: '#f0d0b8',
  P: '#b5d3bf',
  Q: '#e0c4dc',
  R: '#b4c8dc',
  S: '#dfddae',
  T: '#f0bfa5',
  V: '#c7c1df',
  W: '#bfd6a1',
  Y: '#e4b8c2',
  '*': '#c7c7c7',
};
function mismatchLetterColor(letter) {
  return mismatchAminoColors[letter] || '#eeeeee';
}
async function loadGeneMismatches() {
  const gene = $('geneMismatchGene').value,
    data = state.heatData;
  if (!data || !/^ENSG\d+$/.test(gene)) return;
  const request = (state.geneMismatchRequest = (state.geneMismatchRequest || 0) + 1),
    target = $('geneMismatchView'),
    positions = new Map(),
    available = new Set();
  const total = data.pairs.length;
  const loading = startHeatmapLoad('geneDetail', `Gene detail 0 / ${fmt(total)}`);
  state.geneMismatchDetail = null;
  target.innerHTML = `<div class="heat-placeholder-content gene-detail-loading" role="status">
    ${heatProgressMarkup()}<span class="heat-loading-text">Loading ${gene} mismatches…</span>
  </div>`;
  try {
    for (let n = 0; n < total; n++) {
      const pair = data.pairs[n];
      if (pair.data?.sourceFile && pair.data.hasGeneColumns) {
        const text = await pair.data.sourceFile.text();
        if (request !== state.geneMismatchRequest) return;
        const rows = parseDelimited(text, detectDelimiter(text, pair.data.sourcePath)),
          headers = rows.shift().map((h) => h.trim().toLowerCase());
        const ci = headers.indexOf('chrom'),
          pi = headers.indexOf('pos'),
          mi = headers.indexOf('mismatch'),
          di = headers.indexOf('diff'),
          ai = headers.indexOf('aa_alt');
        const gi = headers
          .map((h, i) => (/^(genes(?:_[xy])?|gene_id)$/.test(h) ? i : -1))
          .filter((i) => i >= 0);
        available.add(pair.pair);
        for (const row of rows) {
          if (
            !(number(row[mi]) > 0) ||
            !gi.some((i) =>
              ((row[i] || '').match(/ENSG\d+(?:\.\d+)?/g) || []).some(
                (id) => id.split('.')[0] === gene
              )
            )
          )
            continue;
          const pos = number(row[pi]),
            chrom = (row[ci] || '').trim();
          if (!chrom || !Number.isSafeInteger(pos) || pos < 1) continue;
          const key = JSON.stringify([chrom, pos]);
          if (!positions.has(key)) positions.set(key, new Map());
          const cells = positions.get(key);
          if (!cells.has(pair.pair)) cells.set(pair.pair, new Set());
          const letters = (row[di] || row[ai] || '').match(/[A-Z*]/g) || [];
          for (const letter of letters) cells.get(pair.pair).add(letter);
        }
      }
      if (request !== state.geneMismatchRequest) return;
      const completed = n + 1;
      const message =
        completed === total
          ? 'Preparing mismatch positions…'
          : `Loading ${gene} mismatches… ${fmt(completed)} / ${fmt(total)} pair tables`;
      updateHeatProgress(target, completed, total, message);
      loading.update(
        completed === total ? 'Preparing gene detail…' : `Gene detail ${fmt(completed)} / ${fmt(total)}`
      );
      await new Promise((resolve) => setTimeout(resolve, 0));
    }
    if (request !== state.geneMismatchRequest) return;
    const keys = [...positions.keys()].sort((a, b) => {
      const [ac, ap] = JSON.parse(a),
        [bc, bp] = JSON.parse(b);
      return ac.localeCompare(bc, undefined, { numeric: true }) || ap - bp;
    });
    state.geneMismatchDetail = {
      gene,
      pairs: data.pairs.map((p) => p.pair),
      positions,
      keys,
      available,
    };
    renderGeneMismatches();
  } catch (error) {
    if (request === state.geneMismatchRequest)
      target.innerHTML = `<p class="cohort-empty">Could not load gene mismatches: ${esc(
        error.message
      )}</p>`;
  } finally {
    loading.finish();
  }
}
function sortGeneMismatchPairs({ pairs, positions, available }) {
  // Each position is one row, so every available pair has the same denominator.
  const counts = new Map();
  for (const cells of positions.values()) {
    for (const pair of cells.keys()) counts.set(pair, (counts.get(pair) || 0) + 1);
  }
  return pairs
    .slice()
    .sort(
      (a, b) =>
        Number(available.has(b)) - Number(available.has(a)) ||
        (counts.get(b) || 0) - (counts.get(a) || 0)
    );
}

function refreshGeneMismatchSort() {
  if (!state.geneMismatchDetail) return;
  const target = $('geneMismatchView');
  const top = target.querySelector('.gene-detail-scroll')?.scrollTop || 0;
  renderGeneMismatches();
  const scroll = target.querySelector('.gene-detail-scroll');
  if (scroll) scroll.scrollTop = top;
}

function updateGeneDetailPairLabels() {
  const scroll = $('geneMismatchView').querySelector('.gene-detail-scroll');
  const pairs = state.geneMismatchDetail?.pairs;
  if (!scroll || !pairs?.length || !scroll.clientWidth) return;

  const table = scroll.querySelector('.gene-detail-table');
  const rem = parseFloat(getComputedStyle(document.documentElement).fontSize);
  const labelLength = pairs.reduce((length, pair) => Math.max(length, pair.length), 0);
  const widthScale = heatmapWidths.geneDetail / 100;
  const positionWidth = 8.5 * rem;
  const labelWidth = 0.5 * labelLength * rem + 5;
  const horizontalWidth = Math.max(1.5 * widthScale * rem, labelWidth);
  const availableWidth = scroll.clientWidth * widthScale;
  const vertical = positionWidth + labelWidth * pairs.length > availableWidth;
  const pairWidth = vertical ? Math.max(1.25, 1.3 * widthScale) * rem : horizontalWidth;
  table.classList.toggle('vertical-pair-labels', vertical);
  table.style.setProperty('--gene-detail-position-width', positionWidth + 'px');
  table.style.setProperty(
    '--gene-detail-min-width',
    positionWidth + pairWidth * pairs.length + 'px'
  );
}

function renderGeneMismatches() {
  const detail = state.geneMismatchDetail;
  if (!detail) return;
  const { gene, positions, keys, available } = detail;
  const pairs = $('geneDetailSortMean').checked
    ? (detail.sortedPairs ??= sortGeneMismatchPairs(detail))
    : detail.pairs;
  const batchSize = 100;
  let rendered = Math.min(keys.length, detail.renderedRows || batchSize);
  const renderRows = (rows) =>
    rows
      .map((key) => {
        const [chrom, pos] = JSON.parse(key),
          cells = positions.get(key);
        return `<tr><th><a href="${esc(
          ensemblRegionUrl(chrom, Math.max(1, pos - 100), pos + 100)
        )}" target="_blank" rel="noopener noreferrer">Chr ${esc(chrom.replace(/^chr/i, ''))}:${fmt(
          pos
        )}</a></th>${pairs
          .map((pair) => {
            const letters = cells.get(pair);
            return `<td title="${esc(pair)} · ${esc(chrom)}:${pos}">${
              !available.has(pair)
                ? '<span class="gene-aa-unavailable">?</span>'
                : letters
                ? [...letters].length
                  ? [...letters]
                      .sort()
                      .map(
                        (letter) =>
                          `<span class="gene-aa" style="background:${mismatchLetterColor(
                            letter
                          )}">${esc(letter)}</span>`
                      )
                      .join('<span class="gene-aa-separator"> / </span>')
                  : '<span class="gene-aa">?</span>'
                : '·'
            }</td>`;
          })
          .join('')}</tr>`;
      })
      .join('');
  $('geneMismatchView').innerHTML = `<div class="table-heading">
    <p class="gene-count">${esc(gene)} · ${fmt(keys.length)} mismatch positions · ${fmt(
    pairs.length
  )} pairs</p>
    ${keys.length ? csvExportButton() : ''}</div>
    <p class="cohort-note">Cells show mismatch amino acids from the diff column. Each amino acid has its own color; distinct letters are separated by /. · = no mismatch; ? = table or gene annotation unavailable.</p>${
      keys.length
        ? `<div class="gene-detail-scroll" tabindex="0" role="region" aria-label="Gene mismatch table">
          <table class="gene-detail-table">
          <thead><tr><th>Position (GRCh38)</th>${pairs
            .map((pair) => `<th><span class="gene-detail-pair-label">${esc(pair)}</span></th>`)
            .join('')}</tr></thead><tbody>${renderRows(
            keys.slice(0, rendered)
          )}</tbody></table></div>`
        : '<p class="cohort-empty">No mismatch positions found for this gene.</p>'
    }`;
  const target = $('geneMismatchView');
  const scroll = target.querySelector('.gene-detail-scroll');
  if (scroll) {
    updateGeneDetailPairLabels();
    const body = scroll.querySelector('tbody');
    const appendRowsNearBottom = () => {
      while (
        rendered < keys.length &&
        scroll.scrollHeight - scroll.scrollTop - scroll.clientHeight < 240
      ) {
        const end = Math.min(keys.length, rendered + batchSize);
        body.insertAdjacentHTML('beforeend', renderRows(keys.slice(rendered, end)));
        rendered = end;
        detail.renderedRows = rendered;
      }
    };
    scroll.addEventListener('scroll', appendRowsNearBottom, { passive: true });
    appendRowsNearBottom();
    scroll.addEventListener('keydown', (event) => {
      if (event.target !== scroll || !['ArrowLeft', 'ArrowRight'].includes(event.key)) return;
      event.preventDefault();
      const direction = event.key === 'ArrowLeft' ? -1 : 1;
      scroll.scrollBy({ left: direction * scroll.clientWidth * 0.8 });
    });
  }
  bindCsvExport(target, 'gene-mismatches', ['Position (GRCh38)', ...pairs], () =>
    keys.map((key) => {
      const [chrom, position] = JSON.parse(key);
      const cells = positions.get(key);
      return [
        chrom + ':' + position,
        ...pairs.map((pair) => {
          if (!available.has(pair)) return '?';
          const letters = cells.get(pair);
          return letters ? [...letters].sort().join(' / ') || '?' : '·';
        }),
      ];
    })
  );
}

async function loadPeptideHeatmap(run, report) {
  const request = (state.peptideHeatRequest = (state.peptideHeatRequest || 0) + 1),
    target = $('peptideHeatmap');
  state.peptideHeatData = null;
  $('peptideHeatmap').style.minHeight = '';
  state.peptideHeatHistory = [null];
  state.peptideHeatIndex = 0;
  $('peptideHeatSearch').value = '';
  $('peptideHeatLocalSearch').value = '';
  const tables = [...state.runs.get(run)].filter(([path]) => /(^|\/)aams_run_tables\//i.test(path));
  const files = tables.filter(([path]) => /_aams_EL_.*\.(tsv|csv)$/i.test(path));
  if (!files.length) {
    target.innerHTML = '<p class="cohort-empty">No AAMS peptide tables available.</p>';
    $('peptideStatus').textContent = 'No AAMS peptide tables available.';
    renderPeptidePairOptions();
    return;
  }
  target.innerHTML = `<div class="heat-placeholder-content" role="status">
    ${heatProgressMarkup()}<span class="heat-loading-text">Loading peptide tables…</span>
  </div>`;
  const reconstructionByName = new Map();
  for (const [path, file] of tables) {
    const name = path.split('/').pop();
    if (!name.endsWith('_full.tsv')) continue;
    reconstructionByName.set(name, reconstructionByName.has(name) ? null : [path, file]);
  }
  const checkpoint = heatLoadCheckpoint();
  const updateProgress = (completed, total, message) => {
    updateHeatProgress(target, completed, total, message);
    report(message, completed, total);
  };
  report(`Peptide tables 0 / ${fmt(files.length)}`);
  const pairMaps = new Map(),
    peptides = new Set(),
    errors = [],
    cohortRows = [];
  for (let n = 0; n < files.length; n++) {
    const [path, file] = files[n],
      base = path.split('/').pop(),
      pair = base.match(/^(P\d+)_/i)?.[1] || base.replace(/_aams_EL_.*$/i, '');
    try {
      const text = await file.text();
      if (request !== state.peptideHeatRequest) return;
      const fullName = base.replace(/_aams_EL_.*\.(?:tsv|csv)$/i, '_full.tsv');
      const reconstruction = reconstructionByName.get(fullName);
      const [fullPath, fullFile] = reconstruction || ['', null];
      const fullText = fullFile ? await fullFile.text().catch(() => null) : null;
      if (request !== state.peptideHeatRequest) return;
      const detail = peptideDetailData(text, path, fullText, fullPath);
      for (const row of detail.entries)
        if (row.peptide && !clinicalMissing(row.peptide)) cohortRows.push({ ...row, pair });
      if (!pairMaps.has(pair)) pairMaps.set(pair, new Map());
      const map = pairMaps.get(pair);
      for (const row of detail.entries) {
        const seq = row.peptide;
        if (!seq || clinicalMissing(seq)) continue;
        const rank = number(row.rank);
        peptides.add(seq);
        if (!map.has(seq)) map.set(seq, { rank: null });
        const cell = map.get(seq);
        if (rank !== null && rank >= 0 && (cell.rank === null || rank < cell.rank))
          cell.rank = rank;
      }
    } catch (error) {
      errors.push(base);
    }
    if (request !== state.peptideHeatRequest) return;
    await checkpoint(
      () =>
        updateProgress(
          n + 1,
          files.length,
          n + 1 === files.length
            ? 'Indexing peptide sequences…'
            : `Peptide tables ${fmt(n + 1)} / ${fmt(files.length)}`
        ),
      n + 1 === files.length
    );
  }
  if (request !== state.peptideHeatRequest) return;
  const pairs = [...pairMaps.keys()].sort((a, b) =>
    a.localeCompare(b, undefined, { numeric: true })
  );
  const frequencies = new Map(),
    bestRanks = new Map();
  let minRank = Infinity,
    maxRank = 0;
  for (const map of pairMaps.values()) {
    for (const [seq, cell] of map) {
      frequencies.set(seq, (frequencies.get(seq) || 0) + 1);
      if (cell.rank === null) continue;
      bestRanks.set(seq, Math.min(bestRanks.get(seq) ?? Infinity, cell.rank));
      minRank = Math.min(minRank, cell.rank);
      maxRank = Math.max(maxRank, cell.rank);
    }
  }
  const keys = [...peptides].sort(
    (a, b) => frequencies.get(b) - frequencies.get(a) || a.localeCompare(b)
  );
  if (!Number.isFinite(minRank)) minRank = 0;
  state.peptideHeatRankMin = minRank;
  state.peptideHeatRankMax = Math.max(0.01, Math.ceil(maxRank * 100) / 100);
  state.peptideHeatAllPairs = false;
  state.peptideHeatSort = false;
  for (const id of ['peptideHeatRank', 'peptideHeatRankValue']) {
    $(id).min = String(minRank);
    $(id).max = String(state.peptideHeatRankMax);
    $(id).step = id === 'peptideHeatRank' ? 'any' : '0.01';
    $(id).value = String(state.peptideHeatRankMax);
  }
  await checkpoint(() => updateProgress(0, 0, 'Merging peptide results…'), true);
  if (request !== state.peptideHeatRequest) return;
  state.peptideCohortRows = mergeCohortPeptides(cohortRows);
  state.peptideDetails = {
    entries: state.peptideCohortRows,
    joined: state.peptideCohortRows.some((row) => row.protein),
    page: 0,
  };
  state.peptideHeatData = { pairMaps, pairs, keys, bestRanks, errors, minRank, maxRank };
  $('peptideStatus').textContent = `${pairs.length} pairs loaded from ${
    files.length - errors.length
  } AAMS detail tables.${errors.length ? ' ' + errors.length + ' tables could not be read.' : ''}`;
  await checkpoint(() => updateProgress(0, 0, 'Preparing peptide summary…'), true);
  if (request !== state.peptideHeatRequest) return;
  renderPeptidePairOptions();
  refreshPeptideCohort(false);
  await checkpoint(() => updateProgress(0, 0, 'Drawing peptide heatmap…'), true);
  if (request === state.peptideHeatRequest) renderPeptideHeatmap();
}
function synchronizePeptideSearch(source) {
  const other =
    source.id === 'peptideHeatSearch' ? $('peptideHeatLocalSearch') : $('peptideHeatSearch');
  other.value = source.value;
  columnTables.peptides.filters[1] = source.value;
  state.peptideHeatHistory = [null];
  state.peptideHeatIndex = 0;
  keepViewportPosition(source, () => renderCohort('aams', { refreshPeptides: true }));
}
$('peptideHeatSearch').addEventListener('input', (event) => synchronizePeptideSearch(event.target));
function renderPeptideHeatmap() {
  const data = state.peptideHeatData,
    target = $('peptideHeatmap');
  if (!data) return;
  const query = $('peptideHeatLocalSearch').value.trim().toUpperCase(),
    rankMode = true;
  const threshold = Number($('peptideHeatRank').value);
  const includeUnranked = threshold >= state.peptideHeatRankMax;
  // The row filter is based on the full cohort, even when the columns are zoomed.
  const history = state.peptideHeatHistory,
    index = state.peptideHeatIndex,
    view = history[index];
  const matches = (seq) =>
    seq.toUpperCase().includes(query) &&
    (includeUnranked || (data.bestRanks.get(seq) ?? Infinity) <= threshold);
  const keys = (view?.keys || data.keys).filter(matches);
  const selectedPairs = visibleAamsPairs();
  let pairs = data.pairs.filter((pair) => !selectedPairs || selectedPairs.has(pair));
  if (state.peptideHeatSort) {
    const means = new Map(
      pairs.map((pair) => {
        const cells = data.pairMaps.get(pair);
        let sum = 0,
          count = 0;
        for (const seq of keys) {
          const cell = cells.get(seq);
          if (!peptideHeatCell(cell, threshold)) continue;
          sum += cell.rank ?? 0;
          count++;
        }
        return [pair, count ? sum / count : -Infinity];
      })
    );
    pairs = pairs.slice().sort((a, b) => means.get(b) - means.get(a));
  }
  const magnifier =
    '<svg class="zoom-magnifier" viewBox="0 0 16 16" aria-hidden="true"><circle cx="6.5" cy="6.5" r="4.5"/><path d="m10 10 4 4"/></svg>';
  const nav = `<div class="heat-zoom-controls" aria-label="Peptide heatmap zoom navigation">
    <div class="heat-fixed-navigation">
    <button type="button" data-pep-nav="${index - 1}" ${
    index === 0 ? 'disabled' : ''
  }>←</button><button type="button" data-pep-nav="${index + 1}" ${
    index === history.length - 1 ? 'disabled' : ''
  }>→</button><button type="button" data-pep-nav="0" data-pep-home ${
    index === 0 && !state.peptidePairs ? 'disabled' : ''
  }>Full view</button><button type="button" data-pep-scale="2" title="Zoom out ×2">${magnifier}<span>−</span></button><button type="button" data-pep-scale="0.5" title="Zoom in ×2">${magnifier}<span>+</span></button></div><label class="heat-axis-lock"><input id="peptideHeatAllPairs" type="checkbox" ${
    state.peptideHeatAllPairs ? 'checked' : ''
  }>All pairs</label><label class="heat-axis-lock"><input id="peptideHeatSort" type="checkbox" ${
    state.peptideHeatSort ? 'checked' : ''
  }>Sort by mean EL rank per pair ↓</label></div>`;
  const bands = geneBands(keys, 600),
    step = Math.max(1, Math.ceil(keys.length / 600));
  $('peptideShownCount').textContent = `Shown: ${fmt(keys.length)} of ${fmt(
    data.keys.length
  )} peptides`;
  keepEmptyHeatmapHeight(target, !keys.length || !pairs.length);
  target.innerHTML = `${nav}<p class="cohort-note">${
    rankMode
      ? 'Best (lowest) EL rank across HLA alleles; darker blue = lower rank. Gray = peptide present without a valid rank.'
      : 'Blue = peptide present; white = absent or outside the EL rank threshold.'
  } ${
    bands.some((b) => b.length > 1)
      ? 'Rows group peptides: presence means at least one peptide is present; rank is the minimum in the group. Click a peptide label or drag a box to inspect grouped peptides.'
      : 'Click a peptide or pair label to select it; drag a box to zoom.'
  }${data.errors.length ? ' ' + data.errors.length + ' tables could not be read.' : ''}</p>${
    keys.length
      ? `<div class="peptide-heat-scroll">
           <div class="heat-canvas-wrap">
             <canvas id="peptideHeatCanvas" role="img" aria-label="Peptide by pair heatmap"></canvas>
             <div class="heat-selection" hidden></div>
           </div>
         </div>
         <p id="peptideHeatSelection" class="cohort-note" aria-live="polite">
           Hover over a cell to inspect it.
         </p>`
      : '<p class="cohort-empty">No matching peptides.</p>'
  }`;
  target.querySelectorAll('[data-pep-nav]').forEach((button) =>
    button.addEventListener('click', () => {
      const next = Number(button.dataset.pepNav);
      const selection = button.hasAttribute('data-pep-home') ? null : history[next]?.pairs;
      applyPeptideHeatZoom(next, selection);
    })
  );
  target.querySelectorAll('[data-pep-scale]').forEach((button) =>
    button.addEventListener('click', () => {
      const factor = Number(button.dataset.pepScale);
      const source = view?.keys ? data.keys.filter(matches) : keys;
      pushPeptideHeatZoom(
        scaleHeatmapDomain(source, keys, factor),
        scaleHeatmapDomain(data.pairs, pairs, factor)
      );
    })
  );
  $('peptideHeatAllPairs').addEventListener('change', (event) => {
    state.peptideHeatAllPairs = event.target.checked;
    if (event.target.checked) pushPeptideHeatZoom(view?.keys || null, null);
    else refreshPeptideHeatmap();
  });
  $('peptideHeatSort').addEventListener('change', (event) => {
    state.peptideHeatSort = event.target.checked;
    renderPeptideHeatmap();
  });
  if (!keys.length || !pairs.length) {
    if (!pairs.length)
      target.insertAdjacentHTML(
        'beforeend',
        '<p class="cohort-empty">No peptide data for the selected pairs.</p>'
      );
    return;
  }
  const left = 190,
    top = 130,
    width = heatmapPlotWidth(target, left, pairs.length, 'peptide'),
    cellWidth = (width - left - 12) / pairs.length,
    rowHeight =
      $('peptideCompact').checked || heatmapManual.peptide
        ? Math.max(120, (window.innerHeight * heatmapHeights.peptide) / 100) / bands.length
        : Math.max(2, Math.min(22, 900 / bands.length)),
    height = top + bands.length * rowHeight + 12;
  const canvas = $('peptideHeatCanvas');
  canvas.width = width;
  canvas.height = height;
  const ctx = canvas.getContext('2d');
  ctx.fillStyle = 'white';
  ctx.fillRect(0, 0, width, height);
  ctx.font = `${11 * textScale()}px monospace`;
  const matrix = bands.map((band) =>
    pairs.map((pair) => {
      let present = false,
        rank = null;
      for (const seq of band) {
        const cell = data.pairMaps.get(pair).get(seq);
        if (!peptideHeatCell(cell, threshold)) continue;
        present = true;
        if (cell.rank !== null && (rank === null || cell.rank < rank)) rank = cell.rank;
      }
      return { present, rank };
    })
  );
  let maxRank = 0;
  for (const row of matrix)
    for (const cell of row) if (cell.rank !== null) maxRank = Math.max(maxRank, cell.rank);
  const colorMode = state.peptideHeatColorMode || 'dynamic';
  let minRank = Infinity;
  for (const row of matrix)
    for (const cell of row) if (cell.rank !== null) minRank = Math.min(minRank, cell.rank);
  if (!Number.isFinite(minRank)) minRank = data.minRank;
  if (colorMode === 'fixed') {
    minRank = data.minRank;
    maxRank = data.maxRank;
  }
  target.querySelector('.cohort-note').insertAdjacentHTML(
    'afterend',
    `<div class="heat-legend">
        <div class="heat-color-scale" role="group" aria-label="Peptide heatmap color scale">
        <span>COLOR SCALE</span>${['dynamic', 'fixed']
          .map(
            (mode) =>
              `<button type="button" data-peptide-color-mode="${mode}" aria-pressed="${
                mode === colorMode
              }" class="${mode === colorMode ? 'active' : ''}">${
                mode === 'dynamic' ? 'Dynamic' : 'Fixed'
              }</button>`
          )
          .join('')}</div><span>Best EL rank: ${fmt(maxRank)} (light) → ${fmt(minRank)} (dark) · ${
      colorMode === 'fixed' ? 'fixed across the full run' : 'dynamic for the current view'
    }</span>${['#edf3f7', '#c4d5e2', '#8cabc2', '#527c99']
      .map((color) => `<span class="heat-legend-swatch" style="background:${color}"></span>`)
      .join('')}</div>`
  );
  target.querySelectorAll('[data-peptide-color-mode]').forEach((button) =>
    button.addEventListener('click', () => {
      state.peptideHeatColorMode = button.dataset.peptideColorMode;
      renderPeptideHeatmap();
    })
  );
  ctx.fillStyle = '#446154';
  drawHeatmapPairLabels(ctx, pairs, left, top, cellWidth);
  ctx.strokeStyle = 'rgba(49,94,123,.5)';
  ctx.beginPath();
  for (let i = 0; i <= pairs.length; i++) {
    const x = left + i * cellWidth;
    ctx.moveTo(x, top - 4);
    ctx.lineTo(x, top);
  }
  ctx.stroke();
  const every = Math.max(1, Math.ceil(17 / rowHeight));
  bands.forEach((band, j) => {
    const y = top + j * rowHeight;
    if (j % every === 0) {
      ctx.fillStyle = '#446154';
      ctx.textAlign = 'right';
      ctx.fillText(
        band.length === 1
          ? band[0]
          : `Peptides ${j * step + 1}–${Math.min(keys.length, (j + 1) * step)}`,
        left - 8,
        y + Math.max(10, rowHeight * 0.8)
      );
    }
    matrix[j].forEach((cell, i) => {
      ctx.fillStyle = !cell.present
        ? '#ffffff'
        : !rankMode
        ? '#8cabc2'
        : cell.rank === null
        ? '#c7ccd0'
        : ['#edf3f7', '#c4d5e2', '#8cabc2', '#527c99'][
            Math.min(
              3,
              Math.floor(
                (maxRank > minRank ? 1 - (cell.rank - minRank) / (maxRank - minRank) : 1) * 4
              )
            )
          ];
      ctx.fillRect(left + i * cellWidth, y, cellWidth, rowHeight);
    });
  });
  function peptideAxis(event) {
    const rect = canvas.getBoundingClientRect(),
      x = ((event.clientX - rect.left) * canvas.width) / rect.width,
      y = ((event.clientY - rect.top) * canvas.height) / rect.height;
    if (y < top && x >= left && x < left + pairs.length * cellWidth)
      return { pair: Math.floor((x - left) / cellWidth) };
    if (x < left && y >= top - 3 && y < top + bands.length * rowHeight + 10) {
      let best = null;
      for (let j = 0; j < bands.length; j += every) {
        const labelY = top + j * rowHeight + Math.max(10, rowHeight * 0.8),
          distance = Math.abs(y - (labelY - 5));
        if (!best || distance < best.distance) best = { row: j, distance };
      }
      if (best && best.distance <= 8) return best;
    }
    return null;
  }
  canvas.addEventListener('pointermove', (event) => {
    canvas.style.cursor = peptideAxis(event) ? 'pointer' : 'crosshair';
  });
  canvas.addEventListener('click', (event) => {
    const axis = peptideAxis(event);
    if (!axis) return;
    if (axis.pair !== undefined) {
      state.peptideHeatAllPairs = false;
      pushPeptideHeatZoom(view?.keys || null, [pairs[axis.pair]]);
    } else pushPeptideHeatZoom(bands[axis.row]);
  });
  canvas.addEventListener('pointermove', (event) => {
    const rect = canvas.getBoundingClientRect(),
      i = Math.floor((((event.clientX - rect.left) * width) / rect.width - left) / cellWidth),
      j = Math.floor((((event.clientY - rect.top) * height) / rect.height - top) / rowHeight);
    if (i < 0 || i >= pairs.length || j < 0 || j >= bands.length) {
      hideChartTooltip();
      return;
    }
    const cell = matrix[j][i],
      message = `${pairs[i]} · ${
        bands[j].length === 1 ? bands[j][0] : fmt(bands[j].length) + ' peptides in this group'
      } · ${
        cell.present
          ? 'Best EL rank: ' + (cell.rank ?? '—')
          : 'Not present or outside the EL rank threshold'
      }`;
    $('peptideHeatSelection').textContent = message;
    canvas.setAttribute('data-tooltip', message);
    showChartTooltip(canvas, event.clientX, event.clientY);
  });
  canvas.addEventListener('pointerleave', hideChartTooltip);
  attachHeatmapBox(
    canvas,
    { left, top, cellWidth, rowHeight, rows: bands.length, columns: pairs.length },
    (box) => {
      pushPeptideHeatZoom(
        bands.slice(box.rowStart, box.rowEnd + 1).flat(),
        pairs.slice(box.colStart, box.colEnd + 1)
      );
    },
    (cell) => {
      if (bands[cell.row].length === 1) pushPeptideHeatZoom(bands[cell.row], [pairs[cell.col]]);
    }
  );
}

function peptideHeatCell(cell, threshold) {
  return (
    !!cell && (cell.rank !== null ? cell.rank <= threshold : threshold >= state.peptideHeatRankMax)
  );
}
function applyPeptideHeatZoom(index, pairs) {
  state.peptideHeatIndex = index;
  const current = state.peptidePairs;
  const unchanged =
    pairs === undefined ||
    (pairs === null
      ? !current
      : current?.size === pairs.length && pairs.every((pair) => current.has(pair)));
  if (unchanged) {
    refreshPeptideHeatmap();
    return;
  }

  if (pairs !== null) state.peptideHeatAllPairs = false;
  if (pairs === null) histogramHistory('aams').index = 0;
  setScoreRange(
    'aams',
    pairs === null
      ? null
      : {
          kind: 'aams',
          source: 'pairs',
          domainPairs: null,
          pairs,
          label: 'AAMS heatmap pair selection',
        }
  );
  keepViewportPosition($('peptideHeatmapSection'), () =>
    renderCohort('aams', { preservePeptideZoom: true })
  );
}

function pushPeptideHeatZoom(keys, pairs) {
  const history = state.peptideHeatHistory.slice(0, state.peptideHeatIndex + 1);
  const current = state.peptidePairs ? [...state.peptidePairs] : null;
  history[state.peptideHeatIndex] = { ...history[state.peptideHeatIndex], pairs: current };
  const allPairs = state.peptideHeatData.pairs;
  let wanted = current;
  if (pairs === null) wanted = null;
  else if (pairs && !state.peptideHeatAllPairs) {
    const selected = visibleAamsPairs();
    const shown = allPairs.filter((pair) => !selected || selected.has(pair));
    // Row-only zooms keep the explicit selection even when text filters hide some pairs.
    if (pairs.length !== shown.length || !pairs.every((pair) => shown.includes(pair))) {
      wanted = pairs.length === allPairs.length ? null : pairs;
    }
  }
  history.push({ keys, pairs: wanted });
  state.peptideHeatHistory = history;
  applyPeptideHeatZoom(history.length - 1, wanted);
}
for (const id of ['peptideHeatRank', 'peptideHeatRankValue'])
  $(id).addEventListener('input', (event) => {
    if (!state.peptideHeatData || event.target.value === '') return;
    const value = Number(event.target.value);
    if (
      !Number.isFinite(value) ||
      value < state.peptideHeatRankMin ||
      value > state.peptideHeatRankMax
    )
      return;
    const anchor = event.target,
      top = anchor.getBoundingClientRect().top;
    for (const other of ['peptideHeatRank', 'peptideHeatRankValue'])
      if (other !== id) $(other).value = String(value);
    renderPeptideHeatmap();
    window.scrollBy({
      top: anchor.getBoundingClientRect().top - top,
      left: 0,
      behavior: 'instant',
    });
  });

function mergeCohortPeptides(rows) {
  const merged = new Map(),
    fields = ['chrom', 'pos', 'gene', 'transcript', 'protein'];
  for (const row of rows) {
    const key = JSON.stringify([row.pair, row.peptide, row.hla]);
    if (!merged.has(key))
      merged.set(key, {
        ...row,
        metadata: Object.fromEntries(fields.map((field) => [field, new Set()])),
      });
    const entry = merged.get(key),
      rank = number(row.rank),
      old = number(entry.rank);
    if (rank !== null && (old === null || rank < old)) entry.rank = String(rank);
    for (const field of fields) if (row[field]) entry.metadata[field].add(row[field]);
  }
  return [...merged.values()].map(({ metadata, ...row }) => ({
    ...row,
    ...Object.fromEntries(fields.map((field) => [field, [...metadata[field]].sort().join(', ')])),
  }));
}
function peptideCohortFields() {
  return ['pair', 'peptide', 'hla', 'chrom', 'pos', 'gene', 'transcript', 'protein', 'rank'];
}
function peptideColumnPairs() {
  if (!Object.values(columnTables.peptides.filters).some((value) => value.trim())) return null;
  const fields = peptideCohortFields();
  return new Set(
    (state.peptideCohortRows || [])
      .filter((row) =>
        matchesColumnFilters(
          'peptides',
          fields.map((field) => row[field])
        )
      )
      .map((row) => row.pair)
  );
}

function cohortPeptideEntries(options = {}) {
  const filter = state.peptideFilters || {},
    query = $('peptideHeatSearch').value.trim().toUpperCase();
  return (state.peptideCohortRows || []).filter((row) => {
    if (state.peptidePairs && !state.peptidePairs.has(row.pair)) return false;
    if (query && !row.peptide.toUpperCase().includes(query)) return false;
    if (filter.peptide && row.peptide !== filter.peptide) return false;
    if (
      !options.ignoreHla &&
      filter.hla &&
      !(Array.isArray(filter.hla) ? filter.hla.includes(row.hla) : row.hla === filter.hla)
    )
      return false;
    const rank = number(row.rank);
    if (
      !options.ignoreRank &&
      filter.rank &&
      (rank === null ||
        rank < filter.rank.low ||
        (filter.rank.last ? rank > filter.rank.high : rank >= filter.rank.high))
    )
      return false;
    return matchesColumnFilters(
      'peptides',
      peptideCohortFields().map((field) => row[field])
    );
  });
}
function cohortPeptideStats(rows) {
  const unique = new Set(),
    associations = new Set(),
    pairs = new Set(),
    perHla = new Map(),
    predictions = new Map();
  for (const row of rows) {
    unique.add(row.peptide);
    pairs.add(row.pair);
    associations.add(JSON.stringify([row.peptide, row.pair]));
    if (row.hla) {
      if (!perHla.has(row.hla)) perHla.set(row.hla, new Set());
      perHla.get(row.hla).add(row.peptide);
    }
    const key = JSON.stringify([row.peptide, row.pair, row.hla]),
      rank = number(row.rank);
    if (rank !== null && (!predictions.has(key) || rank < predictions.get(key)))
      predictions.set(key, rank);
  }
  const lengths = new Map();
  for (const seq of unique) lengths.set(seq.length, (lengths.get(seq.length) || 0) + 1);
  return {
    rows: rows.length,
    unique: unique.size,
    associations: associations.size,
    pairs: pairs.size,
    perHla,
    lengths: new Map([...lengths].sort((a, b) => a[0] - b[0])),
    ranks: [...predictions.values()],
  };
}
function refreshPeptideCohort(preservePosition = false) {
  if (!state.peptideDetails) return;
  const focus = document.activeElement;
  const anchor = focus?.closest('#peptideCharts, #peptideDetails') || $('peptideSection');
  const top = preservePosition ? anchor.getBoundingClientRect().top : 0;
  const result = cohortPeptideStats(cohortPeptideEntries());
  state.peptideSummary = result;
  $('peptideStats').innerHTML = `<div class="mismatch-totals">${[
    ['DISTINCT PEPTIDE SEQUENCES', result.unique],
    ['PEPTIDE–PAIR ASSOCIATIONS', result.associations],
    ['PEPTIDE–PAIR–HLA ASSOCIATIONS', result.rows],
    ['HLA ALLELES', result.perHla.size],
  ]
    .map(([label, count]) => `<div><span>${label}</span><strong>${fmt(count)}</strong></div>`)
    .join('')}</div>`;
  $('peptideStats')
    .querySelector('.mismatch-totals')
    .insertAdjacentHTML(
      'beforeend',
      `<div><span>PEPTIDE LENGTHS</span><strong>${
        [...result.lengths]
          .map(([length, count]) =>
            result.lengths.size === 1 ? `${length} aa` : `${length} aa: ${fmt(count)}`
          )
          .join(' · ') || '—'
      }</strong></div>`
    );
  renderPeptideCharts();
  renderPeptideDetails();
  if (preservePosition)
    window.scrollBy({
      top: anchor.getBoundingClientRect().top - top,
      left: 0,
      behavior: 'instant',
    });
}
function renderPairCounter(kind, total, selected) {
  const label = kind.toUpperCase();
  const status = selected === null ? 'shown' : 'selected';
  $(kind + 'PairCount').innerHTML = `
    <span class="pair-count-label">${label} pairs <span class="pair-count-status">${status}:</span></span>
    <strong>${fmt(selected ?? total)} / ${fmt(total)}</strong>`;
}

function renderPeptidePairOptions() {
  const pairs = [
      ...new Set([
        ...(state.cohortData?.aams?.rows || []).map((row) => row.pair),
        ...(state.peptideHeatData?.pairs || []),
      ]),
    ],
    selected = visibleAamsPairs();
  renderPairCounter(
    'aams',
    pairs.length,
    selected ? pairs.filter((pair) => selected.has(pair)).length : null
  );
  $('aamsPairsAll').hidden = !selected;
  const select = $('aamsPairSearch'),
    current = selected?.size === 1 ? [...selected][0] : '';
  select.innerHTML =
    '<option value="">Select a pair</option>' +
    pairs
      .filter((pair) => !state.aamsColumnPairFilter || state.aamsColumnPairFilter.has(pair))
      .map((pair) => `<option value="${esc(pair)}">${esc(pair)}</option>`)
      .join('');
  select.value = current;
}
$('amsPairsAll').addEventListener('click', () => {
  columnTables.ams.filters = {};
  columnTables.ams.page = 0;
  navigateHistogram('ams', 'home');
});
$('amsPairSearch').addEventListener('change', (event) => {
  const pair = (state.cohortData?.ams?.rows || []).find(
    (row) => row.pair === event.target.value
  )?.pair;
  if (pair) selectScorePairs([pair], 'ams');
});
$('aamsPairsAll').addEventListener('click', () => {
  columnTables.peptides.filters = {};
  columnTables.peptides.page = 0;
  if (state.peptideDetails) state.peptideDetails.page = 0;
  $('peptideHeatSearch').value = '';
  $('peptideHeatLocalSearch').value = '';
  navigateHistogram('aams', 'home');
});
$('aamsPairSearch').addEventListener('change', (event) => {
  const pair = [
    ...(state.cohortData?.aams?.rows || []).map((row) => row.pair),
    ...(state.peptideHeatData?.pairs || []),
  ].find((pair) => pair.toLowerCase() === event.target.value.trim().toLowerCase());
  if (pair) selectAamsPairs([pair]);
});
function scoreSelectionPairs(kind) {
  const selection = scoreRange(kind);
  if (selection && (selection.kind === 'aams') === (kind === 'aams'))
    return new Set(selection.pairs);
  return scorePair(kind) ? new Set([scorePair(kind)]) : null;
}
function scorePairBarRows(rows, kind) {
  const selection = scoreRange(kind);
  if (!selection || (selection.kind === 'aams') !== (kind === 'aams')) return rows;
  const domain = selection.source === 'pairs' ? selection.domainPairs : selection.pairs;
  return domain ? rows.filter((row) => domain.includes(row.pair)) : rows;
}
function selectAamsPairs(pairs) {
  selectScorePairs(pairs, 'aams');
}
function selectScorePairs(pairs, kind) {
  const prior = scoreRange(kind),
    sameModule = prior && (prior.kind === 'aams') === (kind === 'aams');
  const domainPairs = sameModule
    ? prior.source === 'pairs'
      ? prior.domainPairs
      : prior.pairs
    : null;
  const history = histogramHistory(kind),
    selection = {
      kind,
      source: 'pairs',
      domainPairs,
      pairs: [...new Set(pairs)],
      label: kind === 'aams' ? 'AAMS pair selection' : 'AMS pair selection',
    };
  history.items = history.items.slice(0, history.index + 1);
  history.items.push(selection);
  history.index++;
  setScoreRange(kind, selection);
  state.page = 0;
  renderCohort(kind === 'aams' ? 'aams' : 'ams');
}
function selectScorePairClick(pair, kind, event) {
  const multiple = event.ctrlKey || event.metaKey,
    data = kind === 'aams' ? state.cohortData.aams : state.cohortData.ams;
  const pairs = multiple
    ? new Set(scoreSelectionPairs(kind) || data.rows.map((row) => row.pair))
    : new Set();
  if (multiple && pairs.has(pair)) pairs.delete(pair);
  else pairs.add(pair);
  selectScorePairs([...pairs], kind);
  if (pairs.has(pair))
    for (const container of document.querySelectorAll('[data-score-pair-bars]')) {
      const row = [...container.querySelectorAll('[data-pair]')]
        .find((el) => el.dataset.pair === pair)
        ?.closest('.bar-row');
      if (row)
        container.scrollTop = Math.max(
          0,
          row.offsetTop - container.clientHeight / 2 + row.offsetHeight / 2
        );
    }
}
$('peptideFiltersReset').addEventListener('click', () => {
  state.peptidePairs = null;
  state.peptideFilters = { hla: null, rank: null };
  resetColumnTable('peptides');
  $('peptideHeatSearch').value = '';
  $('peptideHeatLocalSearch').value = '';
  state.peptideHeatHistory = [null];
  state.peptideHeatIndex = 0;
  if (state.peptideHeatData) renderPeptideHeatmap();
  navigateHistogram('aams', 'home');
  renderPeptidePairOptions();
  refreshPeptideCohort(true);
});

function bindScorePairBrush(container) {
  const kind = container.dataset.scorePairBars;
  container.style.position = 'relative';
  const overlay = document.createElement('div');
  overlay.className = 'aams-pair-brush ' + (kind === 'aams' ? '' : 'ams-pair-brush');
  overlay.hidden = true;
  container.appendChild(overlay);
  let start = null;
  container.addEventListener('pointerdown', (event) => {
    if (event.button !== 0) return;
    const target = event.target.closest('.bar-row')?.querySelector('[data-pair]');
    start = {
      x: event.clientX,
      y: event.clientY,
      pair: target?.dataset.pair,
      dragging: false,
      ctrlKey: event.ctrlKey,
      metaKey: event.metaKey,
    };
    container.setPointerCapture(event.pointerId);
    event.preventDefault();
  });
  container.addEventListener('pointermove', (event) => {
    if (!start) return;
    if (Math.abs(event.clientY - start.y) < 5 && !start.dragging) return;
    start.dragging = true;
    event.preventDefault();
    hideChartTooltip();
    const rect = container.getBoundingClientRect();
    overlay.hidden = false;
    overlay.style.left = '0';
    overlay.style.width = container.clientWidth + 'px';
    overlay.style.top =
      Math.max(0, Math.min(start.y, event.clientY) - rect.top + container.scrollTop) + 'px';
    overlay.style.height = Math.abs(event.clientY - start.y) + 'px';
  });
  container.addEventListener('pointerup', (event) => {
    const origin = start;
    start = null;
    overlay.hidden = true;
    if (!origin) return;
    state.aamsBarDragging = true;
    if (origin.dragging) {
      const low = Math.min(origin.y, event.clientY),
        high = Math.max(origin.y, event.clientY),
        selected =
          origin.ctrlKey || origin.metaKey
            ? new Set(
                scoreSelectionPairs(kind) ||
                  (kind === 'aams' ? state.cohortData.aams : state.cohortData.ams).rows.map(
                    (row) => row.pair
                  )
              )
            : new Set();
      for (const row of container.querySelectorAll('.bar-row')) {
        const rect = row.getBoundingClientRect();
        if (rect.bottom >= low && rect.top <= high) {
          const button = row.querySelector('[data-pair]');
          if (button) selected.add(button.dataset.pair);
        }
      }
      selectScorePairs([...selected], kind);
    } else if (origin.pair) selectScorePairClick(origin.pair, kind, origin);
    setTimeout(() => {
      state.aamsBarDragging = false;
    }, 0);
  });
  container.addEventListener('pointercancel', () => {
    start = null;
    overlay.hidden = true;
  });
}

function refreshPeptideHeatmap() {
  keepViewportPosition($('peptideHeatmapSection'), renderPeptideHeatmap);
}
$('peptideHeatLocalSearch').addEventListener('input', (event) =>
  synchronizePeptideSearch(event.target)
);

function scoreRange(kind) {
  return kind === 'aams' ? state.aamsRange : state.cohortRange;
}
function scorePair(kind) {
  return kind === 'aams' ? state.aamsPair : state.cohortPair;
}
function setScoreRange(kind, range) {
  if (kind === 'aams') {
    state.aamsRange = range;
    state.aamsPair = null;
  } else {
    state.cohortRange = range;
    state.cohortPair = null;
  }
}

// Per-tab view state is restored after the saved run's async sections have loaded.
const DASHBOARD_VIEW_KEY = 'allopipe-dashboard-view';
const viewportSections = [
  'runSummary',
  'vepReport',
  'alloCountSection',
  'countCharts',
  'amsScoreTable',
  'amsNormalizationChart',
  'mismatchSection',
  'heatWindows',
  'heatGenes',
  'geneMismatchSection',
  'distribFigure',
  'alloAffinitySection',
  'affinityComparison',
  'affinityCharts',
  'peptideSection',
  'peptideDetails',
  'peptideHeatmapSection',
  'clinicalSection',
];

function readDashboardView() {
  try {
    return JSON.parse(sessionStorage.getItem(DASHBOARD_VIEW_KEY));
  } catch {
    return null;
  }
}

window.addEventListener('pagehide', () => {
  try {
    if (!state.run || $('workspace').hidden) {
      sessionStorage.removeItem(DASHBOARD_VIEW_KEY);
      return;
    }
    const offset = $('dashboardHeader').getBoundingClientRect().bottom + 24;
    const section = viewportSections
      .map((id) => $(id))
      .filter((element) => {
        if (!element || element.closest('[hidden]')) return false;
        const rect = element.getBoundingClientRect();
        return rect.height > 0 && rect.top <= offset;
      })
      .sort((a, b) => a.getBoundingClientRect().top - b.getBoundingClientRect().top)
      .at(-1);
    sessionStorage.setItem(
      DASHBOARD_VIEW_KEY,
      JSON.stringify({
        run: state.run,
        top: window.scrollY,
        section: section?.id,
        offset: section?.getBoundingClientRect().top,
        heatmaps: Object.fromEntries(
          heatmapNames.map((name) => [
            name,
            {
              compact: $(name + 'Compact').checked,
              manual: heatmapManual[name],
              height: heatmapHeights[name],
              width: heatmapWidths[name],
            },
          ])
        ),
        expandedSections: [...$('sectionNav').querySelectorAll('details')].map(
          (group) => group.open
        ),
      })
    );
  } catch {
    // The browser may not allow session storage for local pages.
  }
});

function restoreHeatmapSizes(heatmaps) {
  for (const name of heatmapNames) {
    const saved = heatmaps?.[name];
    if (!saved) continue;
    $(name + 'Compact').checked = saved.compact;
    heatmapManual[name] = saved.manual;
    heatmapHeights[name] = saved.height;
    heatmapWidths[name] = saved.width;
    updateHeatSizeControls(name);
  }
}

function trackDashboardRestore(view, ready, isCurrent) {
  if (view.expandedSections) {
    $('sectionNav')
      .querySelectorAll('details')
      .forEach((group, index) => {
        group.open = view.expandedSections[index] ?? true;
      });
  }
  const controller = new AbortController();
  const signal = controller.signal;
  let frame = null;
  const position = () => {
    frame = null;
    if (!signal.aborted && isCurrent()) restoreDashboardPosition(view);
  };
  const queue = () => {
    if (frame === null && !signal.aborted && isCurrent()) frame = requestAnimationFrame(position);
  };
  const observer = typeof ResizeObserver === 'undefined' ? null : new ResizeObserver(queue);
  const stop = () => {
    controller.abort();
    observer?.disconnect();
    if (frame !== null) cancelAnimationFrame(frame);
  };
  for (const event of ['wheel', 'touchstart', 'pointerdown', 'keydown']) {
    window.addEventListener(event, stop, { signal, passive: true });
  }
  observer?.observe($('workspace'));
  // Move to the section on the first paint, then track its offset as data arrives.
  queue();
  Promise.allSettled(ready).then(() => {
    if (frame !== null) cancelAnimationFrame(frame);
    if (!signal.aborted) position();
    stop();
  });
}

function restoreDashboardPosition(view) {
  const target = view.section ? $(view.section) : null;
  const top =
    target && !target.closest('[hidden]')
      ? window.scrollY + target.getBoundingClientRect().top - view.offset
      : view.top;
  window.scrollTo({ top, behavior: 'instant' });
  scheduleSectionHighlight();
}
