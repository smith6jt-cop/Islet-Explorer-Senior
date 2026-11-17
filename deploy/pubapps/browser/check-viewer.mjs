#!/usr/bin/env node
// Drive the Viewer tab in headless Chrome and say what the browser did.
//
//   node check-viewer.mjs --url http://127.0.0.1:8845/islet-explorer/ --manifest <data>/manifest.json
//        --out <folder> [--password-file <file>] [--user rehearsal] [--chrome <binary>] [--switch-to <n>]
//
// It opens the app, goes to the Viewer tab, waits for the framed page to say its layers are
// shown, loads the first and the last tile of a channel, switches a channel on and another
// off, zooms to full resolution, and takes a screenshot. It fails (exit 1) on: a request to
// any host but the app's, a failed or non-2xx request, a console error, a page error, a
// content-policy violation, an address that carries a query string, or a tile that did not
// load. Needs Node 22 or later and Chrome; nothing else. The sign-in is read from a file
// and sent as a header; it is never printed or written.
import { spawn } from 'node:child_process';
import { mkdtempSync, mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const args = process.argv.slice(2);
const option = (name, fallback) => { const i = args.indexOf(name); return i === -1 ? fallback : args[i + 1]; };
const url = option('--url'); const manifestPath = option('--manifest'); const out = option('--out');
if (!url || !manifestPath || !out) {
  console.error('usage: check-viewer.mjs --url URL --manifest FILE --out DIR [--password-file FILE] [--user NAME] [--chrome BIN] [--switch-to N]');
  process.exit(64);
}
const chromeBinary = option('--chrome', '/usr/bin/google-chrome');
const passwordFile = option('--password-file'); const user = option('--user', 'rehearsal');
const site = new URL(url);
const viewer = JSON.parse(readFileSync(manifestPath, 'utf8')).display.viewer;
if (!viewer || viewer.backend !== 'tissuumaps-static') { console.error('the manifest lists no viewer image'); process.exit(66); }
const image = viewer.images[0];
const tileSize = viewer.tile_format.tile_size;
const top = Math.ceil(Math.log2(Math.max(image.width, image.height)));
const lastColumn = Math.ceil(image.width / tileSize) - 1, lastRow = Math.ceil(image.height / tileSize) - 1;
const firstShown = image.layers.findIndex(layer => layer.visible);
const switchTo = Number(option('--switch-to', String(image.layers.findIndex(layer => !layer.visible && layer.in_release))));
mkdirSync(out, { recursive: true });

const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));
const profile = mkdtempSync(join(tmpdir(), 'check-viewer-'));
const chrome = spawn(chromeBinary, ['--headless=new', '--remote-debugging-port=0', `--user-data-dir=${profile}`,
  '--no-first-run', '--no-default-browser-check', '--disable-background-networking', '--disable-component-update',
  '--disable-sync', '--disable-default-apps', '--disable-extensions', '--metrics-recording-only', '--mute-audio',
  '--hide-scrollbars', '--window-size=1700,1250', 'about:blank'], { stdio: ['ignore', 'ignore', 'pipe'] });
let finished = false;
const stop = () => { if (!finished) { finished = true; try { chrome.kill('SIGTERM'); } catch {} try { rmSync(profile, { recursive: true, force: true }); } catch {} } };
process.on('exit', stop);

const endpoint = await new Promise((resolve, reject) => {
  let text = '';
  const timer = setTimeout(() => reject(new Error('Chrome did not start')), 30000);
  chrome.stderr.on('data', chunk => {
    text += chunk;
    const found = /DevTools listening on (ws:\/\/\S+)/.exec(text);
    if (found) { clearTimeout(timer); resolve(found[1]); }
  });
  chrome.on('exit', () => reject(new Error('Chrome exited: ' + text.slice(-400))));
});

const socket = new WebSocket(endpoint);
await new Promise((resolve, reject) => { socket.onopen = resolve; socket.onerror = () => reject(new Error('no DevTools connection')); });
let nextId = 0; const waiting = new Map(); const listeners = [];
socket.onmessage = event => {
  const message = JSON.parse(event.data);
  if (message.id && waiting.has(message.id)) {
    const { resolve, reject } = waiting.get(message.id); waiting.delete(message.id);
    if (message.error) reject(new Error(message.error.message)); else resolve(message.result);
  } else if (message.method) for (const listener of listeners) listener(message);
};
const send = (method, params = {}, sessionId) => new Promise((resolve, reject) => {
  const id = ++nextId; waiting.set(id, { resolve, reject });
  socket.send(JSON.stringify({ id, method, params, sessionId }));
});

const { targetId } = await send('Target.createTarget', { url: 'about:blank' });
const { sessionId } = await send('Target.attachToTarget', { targetId, flatten: true });
const page = (method, params) => send(method, params, sessionId);

const requests = new Map(); const problems = []; const consoleErrors = []; const violations = []; const pageErrors = [];
listeners.push(message => {
  if (message.sessionId !== sessionId) return;
  const p = message.params;
  if (message.method === 'Network.requestWillBeSent') {
    requests.set(p.requestId, { url: p.request.url, type: p.type, status: null, failed: null });
  } else if (message.method === 'Network.responseReceived') {
    const entry = requests.get(p.requestId); if (entry) entry.status = p.response.status;
  } else if (message.method === 'Network.loadingFailed') {
    const entry = requests.get(p.requestId); if (entry) entry.failed = p.errorText + (p.blockedReason ? ` (${p.blockedReason})` : '');
  } else if (message.method === 'Network.webSocketCreated') {
    requests.set('ws-' + p.requestId, { url: p.url, type: 'WebSocket', status: 101, failed: null });
  } else if (message.method === 'Runtime.consoleAPICalled' && p.type === 'error') {
    consoleErrors.push(p.args.map(a => a.value ?? a.description ?? '').join(' ').slice(0, 400));
  } else if (message.method === 'Runtime.exceptionThrown') {
    pageErrors.push((p.exceptionDetails.exception?.description || p.exceptionDetails.text || '').slice(0, 400));
  } else if (message.method === 'Log.entryAdded') {
    const text = `${p.entry.text} ${p.entry.url || ''}`.slice(0, 400);
    if (/Content Security Policy|Refused to/i.test(p.entry.text)) violations.push(text);
    else if (p.entry.level === 'error') consoleErrors.push(text);
  } else if (message.method === 'Audits.issueAdded' && p.issue.code === 'ContentSecurityPolicyIssue') {
    const d = p.issue.details.contentSecurityPolicyIssueDetails;
    violations.push(`${d.violatedDirective} ${d.blockedURL || ''} (${d.contentSecurityPolicyViolationType})`);
  }
});
for (const domain of ['Network', 'Page', 'Runtime', 'Log', 'Audits']) await page(domain + '.enable');
if (passwordFile) {
  const secret = readFileSync(passwordFile, 'utf8').trim();
  await page('Network.setExtraHTTPHeaders', { headers: { Authorization: 'Basic ' + Buffer.from(`${user}:${secret}`).toString('base64') } });
}
await page('Emulation.setDeviceMetricsOverride', { width: 1700, height: 1250, deviceScaleFactor: 1, mobile: false });

const evaluate = async expression => {
  const result = await page('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true });
  if (result.exceptionDetails) throw new Error(result.exceptionDetails.exception?.description || result.exceptionDetails.text);
  return result.result.value;
};
const until = async (what, expression, seconds) => {
  const deadline = Date.now() + seconds * 1000; let value;
  while (Date.now() < deadline) {
    try { value = await evaluate(expression); } catch { value = null; }
    if (value) return value;
    await sleep(500);
  }
  problems.push(`timed out (${seconds} s): ${what}`);
  return value;
};
// The framed page, reached from the app page: same origin, so its window is at hand. Code is
// passed as functions of that window, never as text for the frame to evaluate.
const FRAME = `document.querySelector('iframe.ie-viewer-frame').contentWindow`;
const shot = async name => {
  const { data } = await page('Page.captureScreenshot', { format: 'png' });
  writeFileSync(join(out, name), Buffer.from(data, 'base64'));
  return join(out, name);
};
const tilePattern = new RegExp(`/(local_images|images|img_data)/${image.store}/([0-9]+)_files/([0-9]+)/([0-9]+)_([0-9]+)\\.jpg$`);
const tilesLoaded = channel => [...requests.values()].filter(r => {
  const m = tilePattern.exec(new URL(r.url).pathname); return m && Number(m[2]) === channel && r.status === 200;
});

const report = { url, store_checked: true, steps: {} };
try {
  await page('Page.navigate', { url });
  await until('the app connects', `!!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected())`, 240);
  await evaluate(`(function(){const r=document.querySelector('.ie-rail input[type=radio][value="Viewer"]'); if(!r) return false; r.click(); return true;})()`)
    || problems.push('the rail has no Viewer tab');
  const state = await until('the viewer page says its layers are shown',
    `(function(){const h=document.querySelector('.tab-pane.active .ie-viewer-host'); const s=h&&h.getAttribute('data-viewer-state'); return (s==='shown'||s==='refused'||s==='failed')?s:'';})()`, 180);
  report.steps.viewer_state = state || 'none';
  if (state !== 'shown') problems.push(`the viewer page ended as '${state}'`);
  if (state === 'shown') {
    await evaluate(`document.querySelector('.ie-viewer-host').scrollIntoView({block:'center'})`);
    report.steps.frame_address = await evaluate(`${FRAME}.location.pathname + ${FRAME}.location.search + ${FRAME}.location.hash`);
    report.steps.layers_listed = await evaluate(`${FRAME}.document.querySelectorAll('.visible-layers').length`);
    report.steps.items_in_viewer = await evaluate(`${FRAME}.tmapp.ISS_viewer.world.getItemCount()`);
    if (report.steps.layers_listed !== image.layers.length) problems.push(`the page lists ${report.steps.layers_listed} layers, the manifest ${image.layers.length}`);
    for (let i = 0; i < 60 && !tilesLoaded(firstShown).length; i++) await sleep(500);
    report.steps.first_channel_tiles_on_open = tilesLoaded(firstShown).length;
    if (!report.steps.first_channel_tiles_on_open) problems.push('no tile of the channel that opens first was loaded');
    await shot('viewer-open.png');

    // The first and the last tile of one channel, loaded as the page loads a tile.
    const stem = image.layers[firstShown].tiles.replace(/\.dzi$/, '');
    const edge = [`${stem}_files/0/0_0.jpg`, `${stem}_files/${top}/${lastColumn}_${lastRow}.jpg`];
    report.steps.first_and_last_tile = await evaluate(`(async function(){
      const w = ${FRAME}; const base = w.tmapp.layers[${firstShown}].tileSource.replace(/[^/]+$/, '');
      const load = name => new Promise(done => { const img = new w.Image();
        img.onload = () => done({tile: name, loaded: true, width: img.naturalWidth, height: img.naturalHeight});
        img.onerror = () => done({tile: name, loaded: false}); img.src = base + name; });
      return [await load(${JSON.stringify(edge[0])}), await load(${JSON.stringify(edge[1])})];
    })()`);
    for (const tile of report.steps.first_and_last_tile) if (!tile.loaded) problems.push(`tile did not load: ${tile.tile}`);

    // Switch a channel on, and the first one off.
    const before = tilesLoaded(switchTo).length;
    await evaluate(`(function(){const d=${FRAME}.document; d.getElementById('visible-layer-${switchTo}').click(); return true;})()`);
    for (let i = 0; i < 60 && tilesLoaded(switchTo).length <= before; i++) await sleep(500);
    await evaluate(`(function(){const d=${FRAME}.document; d.getElementById('visible-layer-${firstShown}').click(); return true;})()`);
    await sleep(1500);
    report.steps.switched = {
      on: image.layers[switchTo].name, off: image.layers[firstShown].name,
      tiles_before: before, tiles_after: tilesLoaded(switchTo).length,
      opacity_on: await evaluate(`${FRAME}.tmapp.ISS_viewer.world.getItemAt(${switchTo}).opacity`),
      opacity_off: await evaluate(`${FRAME}.tmapp.ISS_viewer.world.getItemAt(${firstShown}).opacity`),
    };
    if (report.steps.switched.tiles_after <= before) problems.push(`switching ${image.layers[switchTo].name} on loaded no tile of it`);
    if (!(report.steps.switched.opacity_on > 0) || report.steps.switched.opacity_off !== 0) problems.push('switching channels did not change what is drawn');
    await shot('viewer-switched.png');

    // A dialog of the fork: its close button carries the one inline handler the policy allows
    // by hash. It must be accepted (no violation) and must close the dialog.
    report.steps.dialog = await evaluate(`(async function(){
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
    if (!report.steps.dialog.made || !report.steps.dialog.open_before || report.steps.dialog.open_after) problems.push('the dialog did not open and close');

    // The fork answers any message with a picture of the view. Nothing must come back.
    report.steps.reply_to_a_stray_message = await evaluate(`(async function(){
      let reply = 'none';
      const listen = e => { if (e.data && e.data.type === 'screenshot') reply = 'a picture of the view'; };
      window.addEventListener('message', listen);
      ${FRAME}.postMessage({type: 'anything'}, location.origin);
      await new Promise(r => setTimeout(r, 2500));
      window.removeEventListener('message', listen);
      return reply;
    })()`);
    if (report.steps.reply_to_a_stray_message !== 'none') problems.push('the viewer page answered a stray message');

    // Full resolution in the middle of the image: tiles of the deepest level.
    await evaluate(`(function(){const v=${FRAME}.tmapp.ISS_viewer; v.viewport.zoomTo(v.world.getItemAt(0).imageToViewportZoom(1), null, true); v.viewport.applyConstraints(true); return true;})()`);
    for (let i = 0; i < 60 && !tilesLoaded(switchTo).some(r => new RegExp(`_files/${top}/`).test(r.url)); i++) await sleep(500);
    report.steps.full_resolution_tiles = tilesLoaded(switchTo).filter(r => new RegExp(`_files/${top}/`).test(r.url)).length;
    if (!report.steps.full_resolution_tiles) problems.push('no full-resolution tile loaded after zooming in');
    await sleep(1500);
    await shot('viewer-full-resolution.png');
    await evaluate(`(function(){const d=${FRAME}.document; d.getElementById('visible-layer-${firstShown}').click(); ${FRAME}.tmapp.ISS_viewer.viewport.goHome(true); return true;})()`);
    await sleep(4000);
    report.screenshot = await shot('viewer.png');
    report.steps.hidden_controls = await evaluate(`(function(){const d=${FRAME}.document; const seen = s => { const e=d.querySelector(s); return !!e && e.getClientRects().length > 0; };
      return ['#load_project_menu','#save_project_menu','#edit_project_json','#download_all_files','#ISS_region_files_import','#ISS_import_regions','#plus-1-button','#main-navbar'].filter(seen);})()`);
    if (report.steps.hidden_controls.length) problems.push('controls that should be hidden are visible: ' + report.steps.hidden_controls.join(', '));
    report.steps.outside_links = await evaluate(`[...${FRAME}.document.querySelectorAll('a[href]')].map(a => a.href).filter(h => new URL(h).origin !== location.origin)`);
    if (report.steps.outside_links.length) problems.push('the viewer page links outside the site');
  }
} catch (error) {
  problems.push('the check itself failed: ' + error.message);
}

const all = [...requests.values()].filter(r => !/^(data|blob|about|chrome):/.test(r.url));
const outside = all.filter(r => new URL(r.url).host !== site.host);
const failed = all.filter(r => r.failed && !/ERR_ABORTED/.test(r.failed));
const notOk = all.filter(r => r.status !== null && r.status !== 101 && (r.status < 200 || r.status >= 400));
// The viewer page, its scripts and the tiles: none of their addresses may carry anything.
const withQuery = all.filter(r => { const u = new URL(r.url);
  return (u.search || u.hash) && /\/(tissuumaps|local_images|images|img_data)\//.test(u.pathname); });
const tiles = all.filter(r => tilePattern.test(new URL(r.url).pathname));
const viewerPage = all.filter(r => /\/tissuumaps\//.test(new URL(r.url).pathname));
Object.assign(report, {
  requests: all.length, requests_to_other_hosts: outside.length, other_hosts: [...new Set(outside.map(r => new URL(r.url).host))],
  failed_requests: failed.map(r => `${r.failed} ${new URL(r.url).pathname}`), responses_not_ok: notOk.map(r => `${r.status} ${new URL(r.url).pathname}`),
  addresses_with_a_query_string: withQuery.map(r => new URL(r.url).pathname + '?…'),
  viewer_page_files: viewerPage.length, tile_requests: tiles.length, tiles_loaded: tiles.filter(r => r.status === 200).length,
  image_addresses_used: [...new Set(tiles.map(r => tilePattern.exec(new URL(r.url).pathname)[1]))],
  console_errors: consoleErrors, page_errors: pageErrors, policy_violations: [...new Set(violations)],
});
if (outside.length) problems.push(`${outside.length} request(s) to another host`);
if (failed.length) problems.push(`${failed.length} failed request(s)`);
if (notOk.length) problems.push(`${notOk.length} response(s) that were not 2xx or 3xx`);
if (withQuery.length) problems.push(`${withQuery.length} address(es) carried a query string`);
if (consoleErrors.length) problems.push(`${consoleErrors.length} console error(s)`);
if (pageErrors.length) problems.push(`${pageErrors.length} page error(s)`);
if (report.policy_violations.length) problems.push(`${report.policy_violations.length} content-policy violation(s)`);
report.problems = problems;
writeFileSync(join(out, 'viewer-check.json'), JSON.stringify(report, null, 2) + '\n');
console.log(JSON.stringify(report, null, 2));
console.log(problems.length ? `viewer check: FAILED (${problems.length})` : 'viewer check: OK');
try { await send('Browser.close'); } catch {}
stop();
process.exit(problems.length ? 1 : 0);
