import {expressionPanel} from "./gene-expression.js";
import {showScoreFigure} from "./pathway-score-figure.js";

const view = document.querySelector("#pathwaysView");
if (view) {
  const el = id => view.querySelector("#" + id);
  const base = view.dataset.base;
  const contrast = () => view.dataset.contrast || document.getElementById("activeContrast").value;
  const inline = el("pathwayExpression");
  const panel = inline ? expressionPanel(base, contrast) : null;
  const clean = s => String(s).replace(/_/g, " ").trim().toLowerCase();
  const number = (x, digits) => x !== "" && Number.isFinite(Number(x)) ? Number(x).toPrecision(digits) : "unavailable";
  let library, selected, selectedGene, controller, loading = false, figureVersion = 0, renderTimer;

  function saveSelection(term, gene) {
    const url = new URL(location.href);
    for (const [k, v] of [["term", term], ["gene", gene]]) {
      if (v) url.searchParams.set(k, v); else url.searchParams.delete(k);
    }
    history.replaceState(null, "", url);
  }
  function reset() {
    controller?.abort();
    clearTimeout(renderTimer);
    figureVersion++;
    selected = null;
    selectedGene = null;
    if (panel) {panel.clear(); inline.hidden = true;}
    el("pathwayResult").hidden = true;
    el("factorialPathway").replaceChildren();
    el("curveExports").hidden = true;
    el("curvePreview").hidden = true;
  }
  function expression(gene, focus) {
    selectedGene = gene.gene_id;
    saveSelection(selected.term, selectedGene);
    inline.hidden = false;
    el("expressionHeading").textContent = gene.gene_symbol + (library.comparison.unit === "mice" ? " expression by mouse" : " expression by sample");
    panel.select(selectedGene);
    view.querySelectorAll("[data-gene]").forEach(a => a.setAttribute("aria-current", String(a.dataset.gene === selectedGene)));
    if (focus) el("expressionHeading").focus();
  }
  function drawGenes() {
    const q = clean(el("edgeFilter").value);
    const rows = selected.drivers.filter(g => clean(g.gene_symbol + " " + g.gene_id).includes(q));
    const body = el("drivers");
    body.replaceChildren();
    for (const g of rows) {
      const row = body.insertRow(), cell = row.insertCell();
      const flags = [g.presence_absence_genes && "Presence/absence interval: " + g.presence_absence_genes,
                     g.block_genes && "Divergent block: " + g.block_genes].filter(Boolean);
      const name = g.gene_symbol + (flags.length ? "*" : "");
      if (library.comparison.expression && g.gene_id) {
        const a = document.createElement("a");
        const url = new URL(panel ? location.href : base, location.href);
        if (panel) url.searchParams.set("term", selected.term);
        else {url.searchParams.set("contrast", contrast()); url.hash = "genes";}
        url.searchParams.set("gene", g.gene_id);
        a.href = url; a.textContent = name; a.dataset.gene = g.gene_id; a.title = [g.gene_id, ...flags].join(" · ");
        if (selectedGene === g.gene_id) a.setAttribute("aria-current", "true");
        if (panel) a.onclick = e => {
          if (e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) return;
          e.preventDefault(); expression(g, true);
        };
        cell.append(a);
      } else {cell.textContent = name; cell.title = g.gene_id || "No matching ranked gene ID";}
      row.insertCell().textContent = number(g.log2_fold_change, 3);
    }
    el("edgeStatus").textContent = rows.length ? rows.length + " of " + selected.drivers.length + " leading-edge genes" : "No matching leading-edge genes.";
  }
  function figure() {
    const version = ++figureVersion;
    clearTimeout(renderTimer);
    el("curveExports").hidden = true; el("curvePreview").hidden = true;
    el("curveEditor").hidden = !library.render;
    if (!library.render) {
      el("curveStatus").textContent = "This release has no saved ranks and gene sets for drawing this plot.";
      return;
    }
    el("curveStatus").textContent = "Drawing the publication figure from the saved gene ranks…";
    const params = new URLSearchParams({contrast:contrast(), term:selected.term, title:el("curveTitle").value.trim(),
      positive:el("positiveInk").value, negative:el("negativeInk").value});
    const url = base + "/pathway?" + params;
    const preview = new Image();
    preview.alt = selected.label + ": running enrichment score, leading-edge hits, rank color strip and signed ranking statistic.";
    preview.onload = () => {
      if (figureVersion !== version) return;
      preview.id = "curvePreview"; el("curvePreview").replaceWith(preview);
      el("curvePdf").href = url + "&format=pdf&download=1";
      el("curvePng").href = url + "&format=png&download=1";
      el("curveExports").hidden = false; el("curveStatus").textContent = "";
    };
    preview.onerror = () => {
      if (figureVersion === version) el("curveStatus").textContent = "The figure could not be drawn. Use Apply style to retry. The saved gene results remain available.";
    };
    // Arrowing through the list should not queue a full publication render for every row.
    renderTimer = setTimeout(() => {preview.src = url + "&format=preview";}, 350);
  }
  async function choose(term, requestedGene) {
    reset(); saveSelection(term, null);
    if (!term) return;
    controller = new AbortController();
    const signal = controller.signal;
    el("pickStatus").textContent = "Loading pathway…";
    try {
      const params = new URLSearchParams({contrast:contrast(), term});
      const response = await fetch(base + "/pathway?" + params, {signal});
      if (!response.ok) throw Error();
      const d = await response.json();
      if (signal.aborted) return;
      selected = d;
      const factorial = el("factorialPathway");
      factorial.innerHTML = d.comparison_html;
      showScoreFigure(factorial.querySelector("#pwSampleScores"));
      for (const link of factorial.querySelectorAll("[data-open-contrast]")) {
        const id = link.dataset.openContrast;
        if (id === contrast()) {
          link.onclick = event => {
            if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
            event.preventDefault();
            el("pathwayPlots").focus({preventScroll:true});
            el("pathwayPlots").scrollIntoView();
          };
        }
        if (factorial.dataset.focusUrl) {
          const url = new URL(factorial.dataset.focusUrl.replace("__contrast__", encodeURIComponent(id)), location.href);
          url.searchParams.set("term", d.term);
          link.href = url;
        }
      }
      el("pathwayTitle").textContent = d.label;
      const side = Number(d.NES) >= 0 ? library.comparison.positive : library.comparison.negative;
      const significant = d.padj !== "" && Number.isFinite(Number(d.padj)) && Number(d.padj) < 0.05;
      el("termStats").textContent = (significant ? "Enrichment toward " : "Score points toward ") + side +
        " · Normalized enrichment score (NES) " + number(d.NES, 3) + " · FDR " + number(d.padj, 3) +
        (significant ? "" : " · Does not meet FDR < 0.05.");
      el("edgeSummary").textContent = d.drivers.length + " of " + d.size +
        " measured pathway genes make up the leading edge: the subset contributing most to the enrichment score. " +
        (library.comparison.expression ? "Select a gene to see its expression." : "Sample-level expression is unavailable for this release.");
      el("driverTsv").href = base + "/pathway?" + params + "&format=tsv";
      el("driverKey").hidden = !d.drivers.some(g => g.presence_absence_genes || g.block_genes);
      el("edgeFilter").value = "";
      el("curveTitle").placeholder = d.label;
      el("curveStyle").reset();
      drawGenes();
      el("pickStatus").textContent = "";
      el("pathwayResult").hidden = false;
      figure();
      if (requestedGene && panel) {
        const g = d.drivers.find(g => g.gene_id === requestedGene);
        if (g && library.comparison.expression) expression(g, false);
        else el("pickStatus").textContent = "The linked gene is unavailable for this pathway.";
      }
    } catch (err) {
      if (!signal.aborted) el("pickStatus").textContent = "Could not load this pathway. Select it again or reload to retry.";
    }
  }
  function filter() {
    const q = clean(el("termFilter").value), old = el("terms").value;
    const terms = library.terms.filter(t => clean(t.pathway + " " + t.pathway_label).includes(q));
    const list = el("terms");
    list.replaceChildren(...terms.map(t => {
      const option = new Option(t.pathway_label + " · NES " + number(t.NES, 3), t.pathway);
      option.title = t.pathway;
      return option;
    }));
    list.value = old;
    el("termCount").textContent = "Pathways (" + terms.length + " of " + library.terms.length + ")";
    if (old && list.value !== old) {reset(); saveSelection(null, null);}
    el("pickStatus").textContent = !terms.length ? "No matching pathways. Try a different search." :
      list.value ? "" : "Select a pathway to see its enrichment plot and genes.";
  }
  async function load() {
    if (view.hidden || library || loading) return;
    loading = true;
    try {
      const res = await fetch(base + "/pathways?" + new URLSearchParams({contrast:contrast()}));
      if (!res.ok) throw Error();
      library = await res.json();
      const {context, unit, groups} = library.comparison;
      el("pathwayCohort").textContent = [context, ...groups.map(g => g.label + " (" + g.n + " " +
        (g.n === 1 ? (unit === "mice" ? "mouse" : "sample") : unit) + ")")].filter(Boolean).join(" · ");
      const params = new URLSearchParams(location.search), term = params.get("term");
      filter();
      if (term && library.terms.some(t => t.pathway === term)) {
        el("terms").value = term; choose(term, params.get("gene"));
      } else if (term) el("pickStatus").textContent = "The linked pathway is not in this contrast. Select one from the list.";
    } catch {el("pickStatus").textContent = "Could not load saved pathways. Reload to retry.";}
    loading = false;
  }
  el("terms").onchange = () => choose(el("terms").value, null);
  el("termFilter").oninput = () => {if (library) filter();};
  el("edgeFilter").oninput = drawGenes;
  el("curveStyle").onsubmit = e => {e.preventDefault(); figure();};
  el("curveDefaults").onclick = () => {el("curveStyle").reset(); figure();};
  new MutationObserver(load).observe(view, {attributes:true, attributeFilter:["hidden"]});
  load();
}
