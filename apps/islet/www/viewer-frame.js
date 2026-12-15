// The Viewer tab's side of the viewer: frame the page the app bundle carries and hand it the
// layer list the server sent over the app's own connection. Nothing is put in an address.
(function () {
  'use strict';
  var PAGE = 'tissuumaps/index.html';
  var STATES = { ready: 'loading', shown: 'shown', refused: 'refused', failed: 'failed' };
  var WORDS = {
    loading: 'Loading the image…',
    shown: '',
    refused: 'The viewer page refused what it was handed; no image is shown.',
    failed: 'The viewer page could not show the image.'
  };
  var current = null;   // {host, status, payload, frame}

  function setState(state) {
    if (!current) return;
    current.host.setAttribute('data-viewer-state', state);
    if (current.status) current.status.textContent = WORDS[state] || '';
  }

  function open(message) {
    var host = document.getElementById(String(message.host));
    if (!host || message.page !== PAGE || !message.payload) return;
    // Coming back to the tab does not reload an image that is already there.
    if (current && current.host === host && current.frame.isConnected &&
        current.payload.store === message.payload.store &&
        host.getAttribute('data-viewer-state') !== 'failed') return;
    host.textContent = '';
    var frame = document.createElement('iframe');
    frame.className = 'ie-viewer-frame';
    frame.title = host.getAttribute('data-viewer-title') || 'Image viewer';
    frame.setAttribute('referrerpolicy', 'no-referrer');
    current = { host: host, status: document.getElementById(String(message.status)),
                payload: message.payload, frame: frame };
    setState('loading');
    frame.src = PAGE;
    host.appendChild(frame);
  }

  window.addEventListener('message', function (event) {
    if (!current || event.origin !== window.location.origin ||
        event.source !== current.frame.contentWindow) return;
    var data = event.data;
    if (!data || data.type !== 'ie-viewer-state' || !STATES[data.state]) return;
    if (data.state === 'ready') {
      current.frame.contentWindow.postMessage(
        { type: 'ie-viewer-layers', payload: current.payload }, window.location.origin);
    }
    setState(STATES[data.state]);
    if (data.reason) current.host.setAttribute('data-viewer-reason', String(data.reason).slice(0, 80));
  });

  function register() {
    if (!window.Shiny || !window.Shiny.addCustomMessageHandler) return false;
    window.Shiny.addCustomMessageHandler('ie-viewer-open', open);
    return true;
  }
  if (!register()) document.addEventListener('DOMContentLoaded', register);
})();
