// Headless Chrome over its DevTools connection, for the browser checks in this folder.
// Needs Node 22 or later and Chrome; nothing else.
//
//   const browser = await openBrowser({ chromeBinary });
//   const tab = await browser.newTab({ site, credentials, width, height });
//   await tab.navigate(url); await tab.until('what', 'expression', seconds); ...
//   const seen = tab.summary();   // requests, errors and policy violations, counted
//   await browser.close();
//
// A sign-in is given as { user, secret } and sent as a header. It is never printed or written.
import { spawn } from 'node:child_process';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

export const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

export async function openBrowser({ chromeBinary = '/usr/bin/google-chrome', width = 1700, height = 1250 } = {}) {
  const profile = mkdtempSync(join(tmpdir(), 'check-browser-'));
  const chrome = spawn(chromeBinary, ['--headless=new', '--remote-debugging-port=0', `--user-data-dir=${profile}`,
    '--no-first-run', '--no-default-browser-check', '--disable-background-networking', '--disable-component-update',
    '--disable-sync', '--disable-default-apps', '--disable-extensions', '--metrics-recording-only', '--mute-audio',
    '--hide-scrollbars', `--window-size=${width},${height}`, 'about:blank'], { stdio: ['ignore', 'ignore', 'pipe'] });
  let finished = false;
  const stop = () => {
    if (finished) return;
    finished = true;
    try { chrome.kill('SIGTERM'); } catch {}
    try { rmSync(profile, { recursive: true, force: true }); } catch {}
  };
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
  await new Promise((resolve, reject) => {
    socket.onopen = resolve;
    socket.onerror = () => reject(new Error('no DevTools connection'));
  });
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

  async function newTab({ site, credentials = null, width: w = width, height: h = height } = {}) {
    const { targetId } = await send('Target.createTarget', { url: 'about:blank' });
    const { sessionId } = await send('Target.attachToTarget', { targetId, flatten: true });
    const page = (method, params) => send(method, params, sessionId);
    const requests = new Map(); const consoleErrors = []; const pageErrors = []; const violations = [];
    listeners.push(message => {
      if (message.sessionId !== sessionId) return;
      const p = message.params;
      if (message.method === 'Network.requestWillBeSent') {
        requests.set(p.requestId, { url: p.request.url, type: p.type, status: null, failed: null });
      } else if (message.method === 'Network.responseReceived') {
        const entry = requests.get(p.requestId); if (entry) entry.status = p.response.status;
      } else if (message.method === 'Network.loadingFailed') {
        const entry = requests.get(p.requestId);
        if (entry) entry.failed = p.errorText + (p.blockedReason ? ` (${p.blockedReason})` : '');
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
    if (credentials) {
      const token = Buffer.from(`${credentials.user}:${credentials.secret}`).toString('base64');
      await page('Network.setExtraHTTPHeaders', { headers: { Authorization: 'Basic ' + token } });
    }
    await page('Emulation.setDeviceMetricsOverride', { width: w, height: h, deviceScaleFactor: 1, mobile: false });

    const evaluate = async expression => {
      const result = await page('Runtime.evaluate', { expression, awaitPromise: true, returnByValue: true });
      if (result.exceptionDetails) throw new Error(result.exceptionDetails.exception?.description || result.exceptionDetails.text);
      return result.result.value;
    };
    // Ask until the expression is truthy; returns its last value (falsy after `seconds`).
    const until = async (expression, seconds) => {
      const deadline = Date.now() + seconds * 1000; let value;
      while (Date.now() < deadline) {
        try { value = await evaluate(expression); } catch { value = null; }
        if (value) return value;
        await sleep(500);
      }
      return value;
    };
    const shot = async (file, { whole = false } = {}) => {
      const { data } = await page('Page.captureScreenshot', { format: 'png', captureBeyondViewport: whole });
      writeFileSync(file, Buffer.from(data, 'base64'));
      return file;
    };
    // What the tab asked for and what went wrong, with a line per kind of problem.
    const summary = () => {
      const all = [...requests.values()].filter(r => !/^(data|blob|about|chrome):/.test(r.url));
      const outside = site ? all.filter(r => new URL(r.url).host !== site.host) : [];
      const failed = all.filter(r => r.failed && !/ERR_ABORTED/.test(r.failed));
      const notOk = all.filter(r => r.status !== null && r.status !== 101 && (r.status < 200 || r.status >= 400));
      const policy = [...new Set(violations)];
      const problems = [];
      if (outside.length) problems.push(`${outside.length} request(s) to another host`);
      if (failed.length) problems.push(`${failed.length} failed request(s)`);
      if (notOk.length) problems.push(`${notOk.length} response(s) that were not 2xx or 3xx`);
      if (consoleErrors.length) problems.push(`${consoleErrors.length} console error(s)`);
      if (pageErrors.length) problems.push(`${pageErrors.length} page error(s)`);
      if (policy.length) problems.push(`${policy.length} content-policy violation(s)`);
      return {
        all, problems,
        report: {
          requests: all.length, requests_to_other_hosts: outside.length,
          other_hosts: [...new Set(outside.map(r => new URL(r.url).host))],
          failed_requests: failed.map(r => `${r.failed} ${new URL(r.url).pathname}`),
          responses_not_ok: notOk.map(r => `${r.status} ${new URL(r.url).pathname}`),
          console_errors: consoleErrors, page_errors: pageErrors, policy_violations: policy,
        },
      };
    };
    return { page, evaluate, until, shot, summary, requests, navigate: url => page('Page.navigate', { url }) };
  }

  const close = async () => { try { await send('Browser.close'); } catch {} stop(); };
  return { newTab, close };
}

// Read a one-line sign-in file. The value goes nowhere but the request header.
export function readCredentials(passwordFile, user, readFileSync) {
  if (!passwordFile) return null;
  return { user, secret: readFileSync(passwordFile, 'utf8').trim() };
}
