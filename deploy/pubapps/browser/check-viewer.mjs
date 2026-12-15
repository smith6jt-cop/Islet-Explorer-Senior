#!/usr/bin/env node
// Drive the Viewer tab in headless Chrome and say what the browser did.
//
//   node check-viewer.mjs --url http://127.0.0.1:8845/islet-explorer/ --manifest <data>/manifest.json
//        --out <folder> [--password-file <file>] [--user rehearsal] [--chrome <binary>]
//        [--donor <id>] [--switch-to <n>]
//
// It opens the app, goes to the Viewer tab and, for every image the manifest lists (or the one
// --donor names), chooses its donor, waits for the framed page to say its layers are shown,
// loads the first and the last tile of a channel, switches a channel on and another off,
// zooms to full resolution, and takes a screenshot. It fails (exit 1) on: a request to any
// host but the app's, a failed or non-2xx request, a console error, a page error, a
// content-policy violation, an address that carries a query string, or a tile that did not
// load. Needs Node 22 or later and Chrome; nothing else. The sign-in is read from a file
// and sent as a header; it is never printed or written.
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { openBrowser, readCredentials, sleep } from './devtools.mjs';

const args = process.argv.slice(2);
const option = (name, fallback) => { const i = args.indexOf(name); return i === -1 ? fallback : args[i + 1]; };
const url = option('--url'); const manifestPath = option('--manifest'); const out = option('--out');
if (!url || !manifestPath || !out) {
  console.error('usage: check-viewer.mjs --url URL --manifest FILE --out DIR [--password-file FILE] [--user NAME] [--chrome BIN] [--donor ID] [--switch-to N]');
  process.exit(64);
}
const site = new URL(url);
const credentials = readCredentials(option('--password-file'), option('--user', 'rehearsal'), readFileSync);
const viewer = JSON.parse(readFileSync(manifestPath, 'utf8')).display.viewer;
if (!viewer || viewer.backend !== 'tissuumaps-static') { console.error('the manifest lists no viewer image'); process.exit(66); }
const only = option('--donor');
const images = viewer.images.filter(image => !only || image.donor === only);
if (!images.length) { console.error(`the manifest lists no viewer image for donor ${only}`); process.exit(66); }
const tileSize = viewer.tile_format.tile_size;
mkdirSync(out, { recursive: true });

const problems = [];
// The framed page, reached from the app page: same origin, so its window is at hand. Code is
// passed as functions of that window, never as text for the frame to evaluate.
const FRAME = `document.querySelector('iframe.ie-viewer-frame').contentWindow`;
const storePattern = store => new RegExp(`/(local_images|images|img_data)/${store}/([0-9]+)_files/([0-9]+)/([0-9]+)_([0-9]+)\\.jpg$`);
const anyTile = /\/(local_images|images|img_data)\/t-[0-9a-f]+\/[0-9]+_files\/[0-9]+\/[0-9]+_[0-9]+\.jpg$/;

const report = { url, images: [] };
const browser = await openBrowser({ chromeBinary: option('--chrome', '/usr/bin/google-chrome') });
let tab;
try {
  tab = await browser.newTab({ site, credentials });
  const { evaluate, until, requests } = tab;
  const need = async (what, expression, seconds) => {
    const value = await until(expression, seconds);
    if (!value) problems.push(`timed out (${seconds} s): ${what}`);
    return value;
  };
  const shot = name => tab.shot(join(out, name));

  await tab.navigate(url);
  await need('the app connects', `!!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())`, 240);
  await evaluate(`(function(){const r=document.querySelector('.ie-rail input[type=radio][value="Viewer"]'); if(!r) return false; r.click(); return true;})()`)
    || problems.push('the rail has no Viewer tab');

  for (const [position, image] of images.entries()) {
    const steps = {}; const label = `image ${position + 1} of ${images.length}`;
    const say = text => problems.push(`${label}: ${text}`);
    report.images.push({ donor: image.donor, store: image.store, steps });
    const top = Math.ceil(Math.log2(Math.max(image.width, image.height)));
    const lastColumn = Math.ceil(image.width / tileSize) - 1, lastRow = Math.ceil(image.height / tileSize) - 1;
    const firstShown = image.layers.findIndex(layer => layer.visible);
    const switchTo = Number(option('--switch-to', String(image.layers.findIndex(layer => !layer.visible && layer.in_release))));
    const tilePattern = storePattern(image.store);
    const tilesLoaded = channel => [...requests.values()].filter(r => {
      const m = tilePattern.exec(new URL(r.url).pathname); return m && Number(m[2]) === channel && r.status === 200;
    });

    // Choose the donor as a visitor would, then wait for the page framed for this image.
    const chosen = await need(`${label}: the donor can be chosen`, `(function(){
      const pane = document.querySelector('.tab-pane.active'); const s = pane && pane.querySelector('select');
      if (!s) return false;
      if (s.value !== ${JSON.stringify(image.donor)}) { s.value = ${JSON.stringify(image.donor)}; s.dispatchEvent(new Event('change', {bubbles: true})); }
      return s.value === ${JSON.stringify(image.donor)};
    })()`, 60);
    if (!chosen) continue;
    const state = await need(`${label}: the viewer page says its layers are shown`, `(function(){
      const h = document.querySelector('.tab-pane.active .ie-viewer-host'); const s = h && h.getAttribute('data-viewer-state');
      if (s === 'refused' || s === 'failed') return s;
      if (s !== 'shown') return '';
      const w = ${FRAME};
      return (w.tmapp && w.tmapp.layers && w.tmapp.layers.length && String(w.tmapp.layers[0].tileSource).includes(${JSON.stringify(image.store)})) ? s : '';
    })()`, 180);
    steps.viewer_state = state || 'none';
    if (state !== 'shown') { say(`the viewer page ended as '${state}'`); continue; }

    await evaluate(`document.querySelector('.ie-viewer-host').scrollIntoView({block:'center'})`);
    steps.frame_address = await evaluate(`${FRAME}.location.pathname + ${FRAME}.location.search + ${FRAME}.location.hash`);
    steps.layers_listed = await evaluate(`${FRAME}.document.querySelectorAll('.visible-layers').length`);
    steps.items_in_viewer = await evaluate(`${FRAME}.tmapp.ISS_viewer.world.getItemCount()`);
    if (steps.layers_listed !== image.layers.length) say(`the page lists ${steps.layers_listed} layers, the manifest ${image.layers.length}`);
    for (let i = 0; i < 60 && !tilesLoaded(firstShown).length; i++) await sleep(500);
    steps.first_channel_tiles_on_open = tilesLoaded(firstShown).length;
    if (!steps.first_channel_tiles_on_open) say('no tile of the channel that opens first was loaded');
    await shot(`viewer-${position + 1}-open.png`);

    // The first and the last tile of one channel, loaded as the page loads a tile.
    const stem = image.layers[firstShown].tiles.replace(/\.dzi$/, '');
    const edge = [`${stem}_files/0/0_0.jpg`, `${stem}_files/${top}/${lastColumn}_${lastRow}.jpg`];
    steps.first_and_last_tile = await evaluate(`(async function(){
      const w = ${FRAME}; const base = w.tmapp.layers[${firstShown}].tileSource.replace(/[^/]+$/, '');
      const load = name => new Promise(done => { const img = new w.Image();
        img.onload = () => done({tile: name, loaded: true, width: img.naturalWidth, height: img.naturalHeight});
        img.onerror = () => done({tile: name, loaded: false}); img.src = base + name; });
      return [await load(${JSON.stringify(edge[0])}), await load(${JSON.stringify(edge[1])})];
    })()`);
    for (const tile of steps.first_and_last_tile) if (!tile.loaded) say(`tile did not load: ${tile.tile}`);

    // Switch a channel on, and the first one off.
    const before = tilesLoaded(switchTo).length;
    await evaluate(`(function(){const d=${FRAME}.document; d.getElementById('visible-layer-${switchTo}').click(); return true;})()`);
    for (let i = 0; i < 60 && tilesLoaded(switchTo).length <= before; i++) await sleep(500);
    await evaluate(`(function(){const d=${FRAME}.document; d.getElementById('visible-layer-${firstShown}').click(); return true;})()`);
    await sleep(1500);
    steps.switched = {
      on: image.layers[switchTo].name, off: image.layers[firstShown].name,
      tiles_before: before, tiles_after: tilesLoaded(switchTo).length,
      opacity_on: await evaluate(`${FRAME}.tmapp.ISS_viewer.world.getItemAt(${switchTo}).opacity`),
      opacity_off: await evaluate(`${FRAME}.tmapp.ISS_viewer.world.getItemAt(${firstShown}).opacity`),
    };
    if (steps.switched.tiles_after <= before) say(`switching ${image.layers[switchTo].name} on loaded no tile of it`);
    if (!(steps.switched.opacity_on > 0) || steps.switched.opacity_off !== 0) say('switching channels did not change what is drawn');
    await shot(`viewer-${position + 1}-switched.png`);

    // A dialog of the fork: its close button carries the one inline handler the policy allows
    // by hash. It must be accepted (no violation) and must close the dialog.
    steps.dialog = await evaluate(`(async function(){
      const w = ${FRAME}; const d = w.document; const pause = ms => new Promise(r => setTimeout(r, ms));
      w.interfaceUtils.alert('Checking the dialog.', 'Check');
      await pause(1200);
      const modal = d.getElementById('messagebox_modal'); const button = d.getElementById('messagebox_closeButton');
      const out = {made: !!modal, handler: button ? button.getAttribute('onclick') : null,
                   open_before: !!modal && modal.classList.contains('show')};
      if (button) button.dispatchEvent(new w.MouseEvent('click', {bubbles: true, cancelable: true}));
      await pause(1200);
      out.open_after = !!modal && modal.classList.contains('show');
      return out;
    })()`);
    if (!steps.dialog.made || !steps.dialog.open_before || steps.dialog.open_after) say('the dialog did not open and close');

    // The fork answers any message with a picture of the view. Nothing must come back.
    steps.reply_to_a_stray_message = await evaluate(`(async function(){
      let reply = 'none';
      const listen = e => { if (e.data && e.data.type === 'screenshot') reply = 'a picture of the view'; };
      window.addEventListener('message', listen);
      ${FRAME}.postMessage({type: 'anything'}, location.origin);
      await new Promise(r => setTimeout(r, 2500));
      window.removeEventListener('message', listen);
      return reply;
    })()`);
    if (steps.reply_to_a_stray_message !== 'none') say('the viewer page answered a stray message');

    // Full resolution in the middle of the image: tiles of the deepest level.
    await evaluate(`(function(){const v=${FRAME}.tmapp.ISS_viewer; v.viewport.zoomTo(v.world.getItemAt(0).imageToViewportZoom(1), null, true); v.viewport.applyConstraints(true); return true;})()`);
    const deepest = new RegExp(`_files/${top}/`);
    for (let i = 0; i < 60 && !tilesLoaded(switchTo).some(r => deepest.test(r.url)); i++) await sleep(500);
    steps.full_resolution_tiles = tilesLoaded(switchTo).filter(r => deepest.test(r.url)).length;
    if (!steps.full_resolution_tiles) say('no full-resolution tile loaded after zooming in');
    await sleep(1500);
    await shot(`viewer-${position + 1}-full-resolution.png`);
    await evaluate(`(function(){const d=${FRAME}.document; d.getElementById('visible-layer-${firstShown}').click(); ${FRAME}.tmapp.ISS_viewer.viewport.goHome(true); return true;})()`);
    await sleep(4000);
    steps.screenshot = await shot(`viewer-${position + 1}.png`);
    steps.hidden_controls = await evaluate(`(function(){const d=${FRAME}.document; const seen = s => { const e=d.querySelector(s); return !!e && e.getClientRects().length > 0; };
      return ['#load_project_menu','#save_project_menu','#edit_project_json','#download_all_files','#ISS_region_files_import','#ISS_import_regions','#plus-1-button','#main-navbar'].filter(seen);})()`);
    if (steps.hidden_controls.length) say('controls that should be hidden are visible: ' + steps.hidden_controls.join(', '));
    steps.outside_links = await evaluate(`[...${FRAME}.document.querySelectorAll('a[href]')].map(a => a.href).filter(h => new URL(h).origin !== location.origin)`);
    if (steps.outside_links.length) say('the viewer page links outside the site');
    const tiles = [...requests.values()].filter(r => tilePattern.test(new URL(r.url).pathname));
    steps.tile_requests = tiles.length; steps.tiles_loaded = tiles.filter(r => r.status === 200).length;
  }
} catch (error) {
  problems.push('the check itself failed: ' + error.message);
}

if (tab) {
  const seen = tab.summary();
  // The viewer page, its scripts and the tiles: none of their addresses may carry anything.
  const withQuery = seen.all.filter(r => { const u = new URL(r.url);
    return (u.search || u.hash) && /\/(tissuumaps|local_images|images|img_data)\//.test(u.pathname); });
  const tiles = seen.all.filter(r => anyTile.test(new URL(r.url).pathname));
  Object.assign(report, seen.report, {
    addresses_with_a_query_string: withQuery.map(r => new URL(r.url).pathname + '?…'),
    viewer_page_files: seen.all.filter(r => /\/tissuumaps\//.test(new URL(r.url).pathname)).length,
    tile_requests: tiles.length, tiles_loaded: tiles.filter(r => r.status === 200).length,
    image_addresses_used: [...new Set(tiles.map(r => anyTile.exec(new URL(r.url).pathname)[1]))],
  });
  problems.push(...seen.problems);
  if (withQuery.length) problems.push(`${withQuery.length} address(es) carried a query string`);
}
report.problems = problems;
writeFileSync(join(out, 'viewer-check.json'), JSON.stringify(report, null, 2) + '\n');
console.log(JSON.stringify(report, null, 2));
console.log(problems.length ? `viewer check: FAILED (${problems.length})` : `viewer check: OK (${report.images.length} image(s))`);
await browser.close();
process.exit(problems.length ? 1 : 0);
