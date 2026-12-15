// Acceptance expectations independent of the app registry for the November 18 display release.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { join } from 'node:path';

export const datasetId = 'senior-display-20261118-40b43475';
export const roster = {
  Cohort: { phenocycler: ['pc_composition', 'pc_islet_immune_density', 'pc_composition_by_donor',
    'pc_marker_signatures', 'pc_marker_availability', 'pc_cell_umap'] },
  Plot: { phenocycler: ['pc_plot_left', 'pc_plot_right'] },
  Trajectory: { phenocycler: ['pc_trajectory', 'pc_ordering', 'pc_feature_heatmap'] },
  Spatial: { phenocycler: ['pc_tissue_scatter', 'pc_selected_object', 'pc_endocrine_objects'],
    phenocycler_clusters: ['pc_spatial_clusters'] },
  Neighborhoods: { phenocycler: ['pc_cell_distribution', 'pc_composition_enrichment', 'pc_distance_profile'] },
  Xenium: { xenium: ['xe_composition', 'xe_call_states'], xenium_clusters: ['xe_spatial_clusters'] },
  Viewer: { phenocycler: ['viewer'] },
};

export function checkRoster(actual, expected, where) {
  assert.deepEqual([...actual].sort(), [...expected].sort(), where + ': expected ' + expected.join(', ') + ', saw ' + actual.join(', '));
}

export function checkTab(name, pane, releases) {
  const owners = roster[name];
  assert.ok(owners, 'Unexpected tab ' + name);
  checkRoster(pane.cards.map(card => card.id), Object.values(owners).flat(), name + ' card roster');
  for (const [key, ids] of Object.entries(owners)) {
    const release = releases[key];
    assert.ok(release, 'Missing release entry ' + key);
    for (const id of ids) {
      const card = pane.cards.find(item => item.id === id);
      const chip = card.chip.split(' · ');
      assert.deepEqual([chip[0], chip[1], chip[2]?.toLowerCase()], [
        release.modality, release.release_id, release.status,
      ], name + '/' + id + ' has a missing or incorrect release chip: ' + card.chip);
      assert.ok(card.chipClasses.includes('ie-release-status-' + release.status), id + ' has incorrect chip status');
    }
  }
  // Viewer has one chip on its image card. The other tabs also list their releases above the cards.
  if (name !== 'Viewer') {
    checkRoster(pane.lines.map(line => line.id), Object.keys(owners).map(key => releases[key].release_id), name + ' release line');
  }
}

// The download uses R's write.csv, with one header and one record per line.
// Values may contain commas and doubled quotes, including in class display names.
const csvFields = line => Array.from(line.matchAll(/(?:^|,)(?:"((?:[^"]|"")*)"|([^",]*))(?=,|$)/g),
  match => match[1] === undefined ? match[2] : match[1].replaceAll('""', '"'));

export function checkCounts(csv, trace) {
  const lines = csv.split(/\r?\n/).filter(line => line && !line.startsWith('#'));
  const header = csvFields(lines.shift() || '');
  const fields = ['donor', 'distance_from_um', 'distance_to_um', 'class', 'cells', 'cells_all_classes_at_distance'];
  const index = Object.fromEntries(fields.map(name => [name, header.indexOf(name)]));
  assert.ok(Object.values(index).every(i => i >= 0), 'Distance download has missing columns');
  const bins = new Map();
  for (const line of lines) {
    const row = csvFields(line);
    assert.equal(row[index.donor], '112', 'Wrong donor in the downloaded profile');
    if (row[index.class] !== 'T-regulatory') continue;
    const from = Number(row[index.distance_from_um]);
    const to = Number(row[index.distance_to_um]);
    assert.equal(to - from, 5, 'Unexpected distance interval');
    const centre = (from + to) / 2;
    assert.ok(!bins.has(centre), 'Duplicate regulatory T-cell bin in CSV');
    const cells = row[index.cells], total = row[index.cells_all_classes_at_distance];
    assert.match(cells, /^\d+$/, 'Missing or invalid class count');
    assert.match(total, /^\d+$/, 'Missing or invalid bin total');
    bins.set(centre, { cells: Number(cells), total: Number(total) });
  }
  assert.equal(bins.size, 60, 'Expected 60 regulatory T-cell counts in the CSV');
  assert.equal(trace.x.length, bins.size, 'Chart and CSV bin counts differ');
  assert.equal(trace.y.length, bins.size, 'Chart has missing count values');
  let otherCells = 0;
  for (let i = 0; i < 60; ++i) {
    const centre = -97.5 + 5 * i;
    assert.equal(trace.x[i], centre, 'Missing or unordered regulatory T-cell bin on the chart');
    const bin = bins.get(centre);
    assert.ok(bin, 'Missing CSV bin at ' + centre);
    assert.equal(trace.y[i], bin.cells, 'Chart and CSV counts differ at ' + centre + ' µm');
    if (centre === 62.5 || centre === 152.5) assert.equal(bin.cells, 1, 'Expected one cell flanking the gap');
    if (centre >= 67.5 && centre <= 147.5) {
      assert.equal(bin.cells, 0, 'Expected a measured zero at ' + centre + ' µm');
      otherCells += bin.total;
    }
  }
  assert.equal(otherCells, 275659, 'Wrong number of measured cells across the gap');
  return { donor: '112', class: 'T-regulatory', bins_compared: bins.size,
    measured_zero_bins_65_to_150_um: 17, other_cells_in_these_bins: otherCells };
}

export async function checkDistanceDownload(tab, seconds, out) {
  // Exercise the selectize input that supplies the shared Neighborhoods donor.
  for (const donor of ['6380', '112']) {
    await tab.evaluate(`document.querySelector('select[id$="pc_cell_distribution_donor"]').selectize.setValue('${donor}')`);
    assert.ok(await tab.until(`document.querySelector('[id$="pc_distance_profile_state"]').textContent.trim().startsWith('Donor ${donor} (')`, seconds),
      'Distance profile did not follow donor ' + donor);
  }
  await tab.evaluate(`(() => {
    for (const [group, value] of [['level', 'detail'], ['view', 'density'], ['unit', 'count']]) {
      document.querySelector('[id$="pc_distance_profile_' + group + '"] input[value="' + value + '"]').click();
    }
  })()`);
  assert.ok(await tab.until(`!!document.querySelector('[id$="pc_distance_profile_include"] input[value="T-regulatory"]')`, seconds),
    'The detail-level class selector did not offer regulatory T cells');
  await tab.evaluate(`(() => {
    const choices = document.querySelector('[id$="pc_distance_profile_include"]');
    choices.closest('details').open = true;
    for (const box of choices.querySelectorAll('input[type="checkbox"]')) {
      if (box.checked !== (box.value === 'T-regulatory')) box.click();
    }
    choices.closest('details').open = false;
  })()`);
  const trace = await tab.until(`(() => {
    const card = document.querySelector('[data-card-id="pc_distance_profile"]');
    const plot = card.querySelector('.js-plotly-plot');
    if (!plot || card.querySelector('.recalculating') || !plot._fullLayout?.yaxis.title.text?.startsWith('Cells in each')) return null;
    if (plot.data.length !== 1) return null;
    const series = plot.data.find(item => item.name === 'Regulatory T cell' && item.mode === 'lines');
    return series && { x: Array.from(series.x), y: Array.from(series.y) };
  })()`, seconds);
  assert.ok(trace, 'The detail/count regulatory T-cell line did not draw for donor 112');
  const csv = await tab.evaluate(`(async () => {
    const link = document.querySelector('a[id$="pc_distance_profile_csv"]');
    if (!link?.getAttribute('href') || new URL(link.href).origin !== location.origin) throw Error('Missing local distance-profile CSV link');
    const response = await fetch(link.href, { credentials: 'same-origin', signal: AbortSignal.timeout(60000) });
    if (!response.ok) throw Error('Distance profile download returned ' + response.status);
    return response.text();
  })()`);
  const file = join(out, 'distance-profile-112.csv');
  writeFileSync(file, csv);
  await tab.evaluate(`document.querySelector('[id$="pc_distance_profile_plot"]').scrollIntoView({ block: 'center' })`);
  const screenshot = await tab.shot(join(out, 'distance-profile-112.png'));
  const counts = checkCounts(csv, trace);
  return { ...counts, donors_selected: ['6380', '112'], csv: file, screenshot };
}
