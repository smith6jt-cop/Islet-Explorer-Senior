// Start-up of the viewer page. The last script of the page.
//
// The TissUUmaps fork's page starts itself from an inline script. Here that script is this
// file, with the same steps (fork commit b9a186c, templates/tissuumaps.html) in the same
// order, and two differences:
//   * nothing is read from the page's address (no ?tmap=, no ?path=); policy.js has already
//     refused an address that carries either;
//   * the fork's start-up (registerActions, init, loadProject) does not run until the app
//     page that frames this one has handed over a layer list and policy.js has accepted it.
// The fork's own scripts are not changed.
(function () {
  'use strict';
  if (window.IEViewerGate !== 'open' || !window.IEViewerPolicy) return;

  var origin = window.location.origin;
  var started = false;

  function tell(state, reason) {
    window.parent.postMessage({ type: 'ie-viewer-state', state: state, reason: reason || '' }, origin);
  }

  // Controls that fetch from outside the site, download the project or import local files.
  // policy.css hides them; this takes them out of reach of the keyboard as well.
  var HIDDEN = ['#load_project_menu', '#save_project_menu', '#edit_project_json', '#download_all_files',
    '#ISS_region_files_import', '#ISS_import_regions', '#plus-1', '#plus-1-button', '#project_select',
    '#project_plugins_input', '[data-bs-target="#markers-regions-import-gui"]', '#title-tab-plugins'];
  function restrict() {
    HIDDEN.forEach(function (selector) {
      document.querySelectorAll(selector).forEach(function (control) {
        control.setAttribute('aria-hidden', 'true');
        control.setAttribute('tabindex', '-1');
        if ('disabled' in control) control.disabled = true;
      });
    });
    document.querySelectorAll('a[href]').forEach(function (link) {
      var target;
      try { target = new URL(link.getAttribute('href'), window.location.href); } catch (error) { target = null; }
      if (!target || target.origin !== origin) { link.removeAttribute('href'); link.removeAttribute('target'); }
    });
  }

  // ---- the steps of the fork's inline script, moved -----------------------------------------
  function workaroundJQueryOffset() {
    // Workaround JQuery Issue 2292 (https://github.com/jquery/jquery-ui/issues/2292)
    $.fn.offset = (function (_super) {
      return function () {
        var originalResult = _super.apply(this, arguments);
        var zoom = 1;
        try {
          if (this && this[0] && this[0].currentCSSZoom) zoom = this[0].currentCSSZoom;
        } catch (error) {
          zoom = 1;
        }
        originalResult.top = originalResult.top / zoom;
        originalResult.left = originalResult.left / zoom;
        return originalResult;
      };
    })($.fn.offset);
  }

  function framedLayout() {
    OpenSeadragon.MouseTracker.passiveWheelEvents = false;
    document.getElementById('main-navbar').classList.add('collapse');
    var menu = document.getElementById('ISS_menu');
    menu.style.zoom = 0.7;
    ['col-xl-4', 'col-lg-5', 'col-md-6', 'col-sm-8'].forEach(function (name) { menu.classList.remove(name); });
    ['col-xl-3', 'col-lg-4', 'col-md-5', 'col-sm-6'].forEach(function (name) { menu.classList.add(name); });
  }

  function framedControls() {
    document.getElementById('main-navbar').classList.add('collapse');
    var badge = document.getElementById('powered_by_tissuumaps');
    tmapp['ISS_viewer'].addControl(badge, {
      anchor: OpenSeadragon.ControlAnchor.BOTTOM_LEFT, attachToViewer: true, autoFade: false
    });
    badge.classList.remove('d-none');
    // The fork also attaches its menu-bar toggler here. The menu bar holds only what this
    // page hides or does not need, so the toggler stays hidden.
  }

  function meta(name) {
    var node = document.querySelector('meta[name="' + name + '"]');
    return node ? node.getAttribute('content') : '';
  }

  function start(state) {
    glUtils._markershapes = 'static/misc/markershapes.png';
    h5Utils.worker_path = 'static/js/utils/h5Utils_worker.js';
    h5Utils.relative_root = '../../../';
    tmapp.registerActions();
    tmapp.init();
    tmapp.version = meta('ie-tissuumaps-version');
    tmapp.schema_version = meta('ie-tissuumaps-schema');
    projectUtils.loadProject(state);
    flask.init();
    framedControls();
    restrict();
    overlayUtils.waitLayersReady().then(function () {
      restrict();
      // The Layers tab is the one this page is for.
      var layers = document.getElementById('title-tab-image');
      if (layers && window.bootstrap) window.bootstrap.Tab.getOrCreateInstance(layers).show();
      tell('shown');
    }, function () { tell('failed', 'viewer_layers_not_ready'); });
  }

  window.addEventListener('message', function (event) {
    if (started || event.origin !== origin || event.source !== window.parent) return;
    var data = event.data;
    if (!data || data.type !== 'ie-viewer-layers') return;
    var state;
    try {
      state = window.IEViewerPolicy.checkedProject(data.payload, window.location.href);
    } catch (error) {
      tell('refused', error && error.message ? String(error.message) : 'viewer_layers_invalid');
      return;
    }
    started = true;
    try {
      start(state);
    } catch (error) {
      tell('failed', 'viewer_start_failed');
      throw error;
    }
  });

  $(document).ready(function () {
    workaroundJQueryOffset();
    framedLayout();
    // The slider label's inline handler, moved out of the page.
    var slider = document.getElementById('ISS_globalmarkersize_text');
    if (slider) {
      slider.addEventListener('input', function () {
        document.getElementById('ISS_globalmarkersize_label').textContent = this.value;
      });
    }
    restrict();
    tell('ready');
  });
})();
