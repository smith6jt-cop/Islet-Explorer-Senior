// What the viewer page accepts. The first script of the page: it runs before any script of
// the TissUUmaps fork is fetched.
//
// The page takes nothing from its address. A query string or a fragment is refused, because
// the fork's scripts read `?tmap=` and `?path=` and would load whatever they name. The layer
// list is handed over by the app page that frames this one (startup.js), and every image
// address in it is rebuilt here from three checked names: an image address of the site, an
// opaque tile-set folder, and a numbered .dzi file.
//
// No browser global is needed by the two checks, so they run under Node in the tests.
(function (root) {
  'use strict';

  var PAGE = /\/tissuumaps\/(?:index\.html)?$/;
  var IMAGE_ADDRESSES = ['local_images', 'images', 'img_data'];
  var STORE = /^t-[0-9a-f]{16}$/;
  var TILES = /^[0-9]{2,4}\.dzi$/;
  var NAME = /^[A-Za-z0-9][A-Za-z0-9 _.+()\[\]\/-]{0,79}$/;
  var COLOR = /^([0-9]{1,3}),([0-9]{1,3}),([0-9]{1,3})$/;
  var COMPOSITES = ['lighter', 'source-over'];
  var MAX_LAYERS = 400;

  function refuse(code) { throw new Error(code); }

  // The page's own address: http(s), .../tissuumaps/ or .../tissuumaps/index.html, and
  // nothing after it. Returns the app's base address (the folder above the page).
  function checkedLocation(href) {
    var page = new URL(href);
    if (page.protocol !== 'http:' && page.protocol !== 'https:') refuse('viewer_location_invalid');
    if (!PAGE.test(page.pathname) || page.username || page.password) refuse('viewer_location_invalid');
    if (page.search || page.hash || href.indexOf('?') !== -1 || href.indexOf('#') !== -1) {
      refuse('viewer_address_carries_data');
    }
    return new URL('../', page);
  }

  function number(value, low, high, code) {
    if (typeof value !== 'number' || !isFinite(value) || value < low || value > high) refuse(code);
    return value;
  }

  // The layer list -> the project the fork's own loader takes. Throws on anything else.
  function checkedProject(payload, href) {
    var app = checkedLocation(href);
    if (!payload || typeof payload !== 'object' || Array.isArray(payload)) refuse('viewer_layers_invalid');
    if (typeof payload.title !== 'string' || !NAME.test(payload.title)) refuse('viewer_title_invalid');
    if (IMAGE_ADDRESSES.indexOf(payload.base) === -1) refuse('viewer_image_address_invalid');
    if (typeof payload.store !== 'string' || !STORE.test(payload.store)) refuse('viewer_store_invalid');
    if (COMPOSITES.indexOf(payload.composite) === -1) refuse('viewer_composite_invalid');
    var mpp = number(payload.pixel_size_um, 0.001, 100, 'viewer_pixel_size_invalid');
    if (!Array.isArray(payload.layers) || !payload.layers.length || payload.layers.length > MAX_LAYERS) {
      refuse('viewer_layers_invalid');
    }
    var folder = app.pathname + payload.base + '/' + payload.store + '/';
    var state = {
      filename: payload.title, layers: [], layerOpacities: {}, layerVisibilities: {},
      layerFilters: {}, filters: ['Color', 'Brightness', 'Gamma'], compositeMode: payload.composite,
      mpp: mpp, backgroundColor: '#000000', markerFiles: [], regionFiles: [], hideTabs: false,
      hideNavigator: false
    };
    var names = {}, files = {};
    payload.layers.forEach(function (layer, index) {
      if (!layer || typeof layer !== 'object') refuse('viewer_layer_invalid');
      if (typeof layer.name !== 'string' || !NAME.test(layer.name) || names[layer.name]) refuse('viewer_layer_name_invalid');
      if (typeof layer.tiles !== 'string' || !TILES.test(layer.tiles) || files[layer.tiles]) refuse('viewer_layer_tiles_invalid');
      var color = typeof layer.color === 'string' ? COLOR.exec(layer.color) : null;
      if (!color || Math.max(+color[1], +color[2], +color[3]) > 255) refuse('viewer_layer_color_invalid');
      if (typeof layer.visible !== 'boolean') refuse('viewer_layer_invalid');
      names[layer.name] = true; files[layer.tiles] = true;
      // Rebuilt from the checked names, then held to this site and to the image folder.
      var address = new URL(folder + layer.tiles, app);
      if (address.origin !== app.origin || address.pathname !== folder + layer.tiles ||
          address.search || address.hash || address.username || address.password) {
        refuse('viewer_image_address_invalid');
      }
      state.layers.push({ name: layer.name, tileSource: address.pathname });
      state.layerOpacities[String(index)] = number(layer.opacity, 0, 1, 'viewer_layer_opacity_invalid');
      state.layerVisibilities[String(index)] = layer.visible;
      state.layerFilters[String(index)] = [
        { name: 'Color', value: layer.color }, { name: 'Brightness', value: 0 }, { name: 'Gamma', value: 1 }
      ];
    });
    return state;
  }

  var api = { checkedLocation: checkedLocation, checkedProject: checkedProject };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  root.IEViewerPolicy = api;

  // In the page: hold the address before anything else is fetched. A refused page stops
  // loading, so no script of the fork runs.
  if (root.document && root.location) {
    var reason = '';
    try {
      checkedLocation(root.location.href);
      if (root.parent === root) reason = 'viewer_not_framed';
      else if (root.parent.location.origin !== root.location.origin) reason = 'viewer_frame_foreign';
    } catch (error) {
      reason = error && error.message ? String(error.message) : 'viewer_frame_foreign';
    }
    root.IEViewerGate = reason ? 'refused' : 'open';

    // Messages. The fork's flask.js answers ANY message, from any sender, with a picture of
    // the current view. This listener is registered first, so it runs first: it stops the
    // event there, and passes on only what the app page that frames this one sent.
    var receiver = null;
    api.receive = function (handler) { receiver = handler; };
    root.addEventListener('message', function (event) {
      event.stopImmediatePropagation();
      if (event.origin !== root.location.origin || event.source !== root.parent) return;
      if (receiver) receiver(event.data);
    });
    if (reason) {
      if (typeof root.stop === 'function') root.stop();
      var say = function () {
        var body = root.document.body || root.document.documentElement;
        body.textContent = '';
        var note = root.document.createElement('p');
        note.setAttribute('role', 'status');
        note.setAttribute('data-viewer-refused', reason);
        note.textContent = 'Open an image from the Viewer tab of the app.';
        body.appendChild(note);
      };
      if (root.document.body) say(); else root.document.addEventListener('DOMContentLoaded', say);
    }
  }
})(typeof window !== 'undefined' ? window : globalThis);
