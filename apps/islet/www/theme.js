/* Colour theme: dark by default, light one button away, as on the PubApps Islet Explorer.
   Loaded in <head> without defer, so the attribute is on <html> before the first paint. The
   choice is kept in localStorage under the same key the CODEX app uses, and mirrored to the
   server as input$app_theme so figures are drawn in the theme's colours. */
(function () {
  'use strict';
  var theme = 'dark';
  try {
    var stored = window.localStorage.getItem('islet-theme');
    if (stored === 'light' || stored === 'dark') theme = stored;
  } catch (e) { /* private window: not remembered */ }
  document.documentElement.setAttribute('data-theme', theme);

  function current() {
    return document.documentElement.getAttribute('data-theme') === 'light' ? 'light' : 'dark';
  }
  function label(button) {
    if (!button) return;
    var dark = current() === 'dark';
    button.textContent = dark ? '☀ Light theme' : '☾ Dark theme';
    button.setAttribute('aria-label', dark ? 'Switch to the light theme' : 'Switch to the dark theme');
  }
  function tell() {
    if (window.Shiny && window.Shiny.setInputValue) window.Shiny.setInputValue('app_theme', current());
  }
  document.addEventListener('DOMContentLoaded', function () {
    var button = document.getElementById('theme_toggle');
    label(button);
    if (button) {
      button.addEventListener('click', function () {
        var next = current() === 'dark' ? 'light' : 'dark';
        document.documentElement.setAttribute('data-theme', next);
        try { window.localStorage.setItem('islet-theme', next); } catch (e) { /* not remembered */ }
        label(button);
        tell();
      });
    }
  });
  document.addEventListener('shiny:connected', tell);
})();
