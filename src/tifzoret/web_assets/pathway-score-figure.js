// The image and all downloads share one set of applied style controls.
export function showScoreFigure(section) {
  if (!section) return;
  const form = section.querySelector("form");
  if (!form) return;
  const status = section.querySelector("[role=status]");
  const exports = section.querySelector("#pwScoreExports");
  let revision = 0;
  function draw() {
    const version = ++revision;
    const url = new URL(section.dataset.url, location.href);
    for (const [key, value] of new FormData(form)) url.searchParams.set(key, value);
    url.searchParams.set("ids", form.elements.ids.checked ? "1" : "0");
    exports.hidden = true;
    const image = section.querySelector("#pwScoreImage");
    image.hidden = true;
    status.textContent = "Preparing figure…";
    const next = new Image();
    next.onload = () => {
      if (version !== revision || !section.isConnected) return;
      next.id = image.id;
      next.alt = image.alt;
      image.replaceWith(next);
      url.searchParams.set("download", "1");
      for (const link of exports.querySelectorAll("[data-score-format]")) {
        url.searchParams.set("format", link.dataset.scoreFormat);
        link.href = url.href;
      }
      status.textContent = "";
      exports.hidden = false;
      if (version === 1 && location.hash === "#pwSampleScores") section.scrollIntoView();
    };
    next.onerror = () => {
      if (version === revision) status.textContent = "Could not draw this figure. Apply the style again to retry.";
    };
    url.searchParams.set("format", "png");
    next.src = url.href;
  }
  form.onsubmit = event => {event.preventDefault(); draw();};
  section.querySelector("#pwScoreDefaults").onclick = () => {form.reset(); draw();};
  const saved = section.querySelector("#pwSavedHeatmap");
  const focused = section.querySelector("#pwFocusedHeatmap");
  function choose(selected) {
    if (saved) saved.hidden = selected;
    focused.hidden = !selected;
    section.querySelector("#pwShowSaved")?.setAttribute("aria-pressed", String(!selected));
    section.querySelector("#pwShowSelected")?.setAttribute("aria-pressed", String(selected));
    if (selected && revision === 0) draw();
  }
  function switchView(selected) {
    const url = new URL(location.href);
    if (selected) url.searchParams.set("heatmap", "selected");
    else url.searchParams.delete("heatmap");
    history.replaceState(null, "", url);
    choose(selected);
  }
  section.querySelector("#pwShowSaved")?.addEventListener("click", () => switchView(false));
  section.querySelector("#pwShowSelected")?.addEventListener("click", () => switchView(true));
  const selected = !saved || new URL(location.href).searchParams.get("heatmap") === "selected";
  choose(selected);
  if (!selected && location.hash === "#pwSampleScores") {
    requestAnimationFrame(() => section.isConnected && section.scrollIntoView());
  }
}
