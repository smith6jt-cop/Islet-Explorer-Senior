#!/usr/bin/env node
// Walk every tab of the app at an address in headless Chrome, as a signed-in visitor would,
// and say what the browser did.
//
//   node check-senior.mjs --url https://<site>/islet-explorer/ --manifest <data>/manifest.json
//        --out <folder> [--password-file <file>] [--user <name>] [--expect-sign-in]
//        [--chrome <binary>] [--card-seconds 240]
//
// It checks, in order:
//   1. with --expect-sign-in: the address answers 401 without a sign-in and 200 with it;
//   2. no data file of the dataset is reachable by address (the manifest, a table);
//   3. the rail lists the groups and tabs; on each tab every card is drawn or carries a named
//      note, shows no error, and its chip and the tab's release line name a release, with its
//      status, that the manifest holds;
//   4. over the whole visit: no request to any host but the site's, no failed or non-2xx
//      request, no console error, no page error, no content-policy violation.
// For the pinned November 18 handoff the rail and chips must match the reviewed roster.
// The Neighborhoods check switches donors, draws the regulatory T-cell line in count
// units and compares it with the downloaded CSV, including all seventeen measured zeros.
// One screenshot per tab and `senior-check.json` go to --out. Exit 0 only if nothing failed.
// The Viewer tab's own checks (tiles, channels) are check-viewer.mjs.
//
// The sign-in is read from a file (one line, mode 600) and sent as a header; it is never
// printed, logged or written. Needs Node 22 or later and Chrome; nothing else.
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { openBrowser, readCredentials, sleep } from './devtools.mjs';
import { datasetId, roster, checkRoster, checkTab, checkDistanceDownload } from './check-handoff.mjs';

const args = process.argv.slice(2);
const option = (name, fallback) => { const i = args.indexOf(name); return i === -1 ? fallback : args[i + 1]; };
const flag = name => args.includes(name);
const url = option('--url'); const manifestPath = option('--manifest'); const out = option('--out');
if (!url || !manifestPath || !out) {
  console.error('usage: check-senior.mjs --url URL --manifest FILE --out DIR [--password-file FILE] [--user NAME] [--expect-sign-in] [--chrome BIN] [--card-seconds N]');
  process.exit(64);
}
if (!url.endsWith('/')) { console.error('--url must end with "/" (the app folder)'); process.exit(64); }
const site = new URL(url);
const cardSeconds = Number(option('--card-seconds', '240'));
const credentials = readCredentials(option('--password-file'), option('--user', 'rehearsal'), readFileSync);
if (flag('--expect-sign-in') && !credentials) { console.error('--expect-sign-in needs --password-file'); process.exit(64); }

const display = JSON.parse(readFileSync(manifestPath, 'utf8')).display;
// What a chip or a release line must name: a release id of the manifest.
const releases = Object.values(display.releases).map(release => ({ id: release.release_id, status: release.status }));
const handoff = display.dataset_id === datasetId;
const tableFiles = Object.values(display.tables || {}).map(table => table.file || table.path).filter(Boolean);
mkdirSync(out, { recursive: true });

const problems = []; const report = { url, dataset: display.dataset_id, steps: {} };
const headers = credentials
  ? { Authorization: 'Basic ' + Buffer.from(`${credentials.user}:${credentials.secret}`).toString('base64') } : {};
const status = async (address, withSignIn) => {
  try {
    const response = await fetch(address, { headers: withSignIn ? headers : {}, redirect: 'manual', signal: AbortSignal.timeout(60000) });
    await response.body?.cancel();
    return response.status;
  } catch (error) { return 'no answer: ' + error.message; }
};

// 1. Sign-in.
if (flag('--expect-sign-in')) {
  const without = await status(url, false); const withIt = await status(url, true);
  report.steps.sign_in = { without_sign_in: without, with_sign_in: withIt };
  if (without !== 401) problems.push(`the address answered ${without} without a sign-in (wanted 401)`);
  if (withIt !== 200) problems.push(`the address answered ${withIt} with the sign-in (wanted 200)`);
}

// 2. No data file by address. A table and the manifest, under the app folder and under each
//    image address; anything but 200 is a refusal.
const dataPaths = ['manifest.json', 'data/manifest.json', ...tableFiles.slice(0, 1).flatMap(file => [file, 'data/' + file])];
const imageFolders = ['local_images', 'images', 'img_data'];
const reachable = [];
for (const path of [...dataPaths, ...imageFolders.map(folder => `${folder}/..%2fmanifest.json`)]) {
  // "..%2f" reaches the server as written; a plain "../" would be resolved before it is sent.
  const got = await status(url + path, true);
  if (got === 200) reachable.push(path);
}
report.steps.data_files_reachable = reachable;
if (reachable.length) problems.push(`data file(s) reachable by address: ${reachable.join(', ')}`);

// 3. The tabs.
const INSPECT = `(function() {
  const visible = el => el.getClientRects().length > 0 && getComputedStyle(el).visibility !== 'hidden';
  const pane = Array.from(document.querySelectorAll('.tab-pane')).find(el => el.classList.contains('active') && visible(el));
  if (!pane) return {visible: false, cards: [], lines: []};
  const cards = Array.from(pane.querySelectorAll('.ie-card-stack > .ie-card')).map(card => {
    const plotly = Array.from(card.querySelectorAll('.plotly.html-widget')).filter(visible);
    const drawn = plotly.filter(el => el.querySelector('.main-svg') && el.querySelectorAll('.trace, .plot .points, .barlayer .point, .heatmaplayer image, .imagelayer image').length > 0);
    const plots = Array.from(card.querySelectorAll('.shiny-plot-output img')).filter(img => visible(img) && img.naturalWidth > 0);
    const notes = Array.from(card.querySelectorAll('.ie-callout, .ie-guard-note, .ie-card-note')).filter(visible);
    const errors = Array.from(card.querySelectorAll('.shiny-output-error')).filter(visible).map(el => el.textContent.trim().slice(0, 200));
    const busy = Array.from(card.querySelectorAll('.recalculating')).filter(visible).length;
    const chip = card.querySelector('.ie-release-chip');
    const host = card.querySelector('.ie-viewer-host');
    const viewer = host ? (host.getAttribute('data-viewer-state') || '') : '';
    // A card that says its figure is an image must hold that image: a PNG the server drew.
    const asImage = Array.from(card.querySelectorAll('[data-drawn-as="image"]')).filter(visible).length > 0;
    const images = Array.from(card.querySelectorAll('.imagelayer image')).filter(img =>
      (img.getAttribute('href') || img.getAttribute('xlink:href') || '').startsWith('data:image/png')).length;
    return {id: card.dataset.cardId || '', widgets: plotly.length, asImage: asImage, images: images,
            drawn: drawn.length + plots.length + (viewer === 'shown' ? 1 : 0),
            notes: notes.length, errors: errors, busy: busy, chip: chip ? chip.textContent.trim() : '',
            chipClasses: chip ? Array.from(chip.classList) : []};
  });
  const lines = Array.from(pane.querySelectorAll('.ie-release-line-item')).map(item => ({
    id: (item.querySelector('.ie-release-id') || {}).textContent || '',
    status: (item.querySelector('.ie-release-status') || {}).className || ''}));
  return {visible: true, value: pane.getAttribute('data-value') || '', cards: cards, lines: lines};
})()`;
// The pane must be the tab that was asked for: the one before stays active for a moment.
const settled = (pane, name) => pane && pane.visible && pane.value === name && pane.cards.length > 0 &&
  pane.cards.every(card => !card.busy && (card.errors.length || card.notes > 0 || (card.drawn > 0 && card.drawn >= card.widgets)));

const browser = await openBrowser({ chromeBinary: option('--chrome', '/usr/bin/google-chrome'), width: 1600, height: 1250 });
let tab;
try {
  tab = await browser.newTab({ site, credentials, width: 1600, height: 1250 });
  await tab.navigate(url);
  if (!await tab.until(`!!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())`, 240)) {
    problems.push('the app did not connect within 240 s');
  } else {
    const tabs = await tab.evaluate(`Array.from(document.querySelectorAll('.ie-rail input[type=radio]')).map(el => el.value)`);
    report.steps.groups = await tab.evaluate(`Array.from(document.querySelectorAll('.ie-rail-heading')).map(el => el.textContent.trim())`);
    report.steps.tabs = {};
    if (!tabs.length) problems.push('the rail lists no tab');
    if (handoff) {
      try { checkRoster(tabs, Object.keys(roster), 'Tab roster'); }
      catch (error) { problems.push(error.message); }
    }
    for (const name of tabs) {
      await tab.evaluate(`(function(){const r=Array.from(document.querySelectorAll('.ie-rail input[type=radio]')).find(el => el.value === ${JSON.stringify(name)}); r.click(); return true;})()`);
      const deadline = Date.now() + cardSeconds * 1000; let pane = null;
      while (Date.now() < deadline) {
        try { pane = await tab.evaluate(INSPECT); } catch { pane = null; }
        if (settled(pane, name)) break;
        await sleep(1000);
      }
      const file = join(out, `tab-${name.replace(/[^A-Za-z0-9]+/g, '_')}.png`);
      await tab.shot(file, { whole: true });
      report.steps.tabs[name] = { cards: pane ? pane.cards : [], release_lines: pane ? pane.lines : [], screenshot: file };
      if (!pane || !pane.visible || pane.value !== name) { problems.push(`${name}: the tab did not open`); continue; }
      if (!pane.cards.length) problems.push(`${name}: no card`);
      if (handoff) {
        try { checkTab(name, pane, display.releases); }
        catch (error) { problems.push(error.message); }
      }
      for (const card of pane.cards) {
        const where = `${name}/${card.id}`;
        if (card.errors.length) problems.push(`${where}: ${card.errors[0]}`);
        if (card.drawn < 1 && card.notes < 1) problems.push(`${where}: neither drawn nor a named note`);
        if (card.widgets > card.drawn && card.notes < 1) problems.push(`${where}: a figure did not draw`);
        if (card.asImage && card.images < 1) problems.push(`${where}: the card says its figure is an image, and no image was drawn`);
        if (card.chip && !releases.some(release => card.chip.includes(release.id))) problems.push(`${where}: its chip names no release of the manifest (${card.chip})`);
      }
      for (const line of pane.lines) {
        const release = releases.find(item => item.id === line.id.trim());
        if (!release) problems.push(`${name}: the release line names ${line.id.trim() || 'nothing'}, which the manifest does not hold`);
        else if (!line.status.includes(`ie-release-status-${release.status}`)) problems.push(`${name}: the release line gives ${release.id} another status than the manifest's ${release.status}`);
      }
      if (handoff && name === 'Neighborhoods') {
        try { report.steps.distance_profile = await checkDistanceDownload(tab, cardSeconds, out); }
        catch (error) { problems.push('Neighborhoods/distance profile: ' + error.message); }
      }
    }
  }
} catch (error) {
  problems.push('the check itself failed: ' + error.message);
}

// 4. The whole visit.
if (tab) {
  const seen = tab.summary();
  Object.assign(report, seen.report);
  problems.push(...seen.problems);
}
report.problems = problems;
writeFileSync(join(out, 'senior-check.json'), JSON.stringify(report, null, 2) + '\n');
for (const [name, entry] of Object.entries(report.steps.tabs || {})) {
  for (const card of entry.cards) console.log(`  ${name.padEnd(14)} ${card.id.padEnd(30)} drawn=${card.drawn} notes=${card.notes}`);
}
for (const problem of problems) console.log('  FAIL  ' + problem);
console.log(problems.length ? `senior check: FAILED (${problems.length})` : 'senior check: OK');
await browser.close();
process.exit(problems.length ? 1 : 0);
