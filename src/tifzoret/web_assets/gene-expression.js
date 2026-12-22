// Keep the preview, exports and measurement table attached to the same gene and style.
export function expressionPanel(base, contrast) {
  const el = id => document.getElementById(id);
  let active, pending, revision = 0, controls = [];
  const styleKey = () => "tifzoret:gene-style:1:" + base + ":" + contrast();
  const titleKey = () => styleKey() + ":" + active.gene;
  function read(key) {
    try { return JSON.parse(localStorage.getItem(key)); } catch { return null; }
  }
  function save(key, value) {
    try { localStorage.setItem(key, JSON.stringify(value)); } catch { /* Session edits still apply. */ }
  }
  function configure() {
    const saved = read(styleKey()) || {};
    el("geneTitle").value = read(titleKey()) || "";
    el("geneTitle").placeholder = active.symbol || active.gene;
    el("reverseGroups").checked = saved.reverse === true;
    const list = el("geneGroupStyles");
    list.replaceChildren();
    controls = active.group_info.map(group => {
      const row = document.createElement("div");
      row.className = "group-style";
      function field(caption, type, value) {
        const label = document.createElement("label"), input = document.createElement("input");
        label.textContent = caption;
        input.type = type;
        input.setAttribute("aria-label",group.label+" "+caption.toLowerCase());
        input.value = value;
        label.append(input); row.append(label);
        return input;
      }
      const prefs = saved.groups?.[group.key];
      const color = field("Color", "color", prefs?.color || group.color);
      const label = field("Group label", "text", prefs?.label || group.label);
      label.maxLength = 100;
      list.append(row);
      return {group, color, label};
    });
  }
  function render() {
    const version = ++revision;
    const params = new URLSearchParams({gene:active.gene, contrast:contrast(), title:el("geneTitle").value.trim()});
    const reverse = el("reverseGroups").checked;
    if (reverse) params.set("reverse","1");
    controls.forEach(({color,label},i) => {
      params.set("color"+i,color.value); params.set("label"+i,label.value.trim());
    });
    const url = base+"/expression?"+params;
    const body = el("geneRows").querySelector("tbody");
    body.replaceChildren();
    for (const {group,label} of reverse ? [...controls].reverse() : controls) {
      for (const r of active.rows.filter(r => r.group === group.key)) {
        const row = body.insertRow();
        for (const value of [r.sample,label.value.trim() || group.label,r.count,Number(r.cpm.toPrecision(5))])
          row.insertCell().textContent = value;
      }
    }
    el("geneFigure").hidden = true;
    el("geneExports").hidden = true;
    el("geneTsv").href = url+"&download=1&format=tsv";
    el("figureStatus").textContent = "Preparing figure…";
    const preview = new Image();
    preview.onload = () => {
      if (version !== revision) return;
      preview.id = "geneFigure";
      preview.alt = active.symbol+" expression in counts per million by group";
      el("geneFigure").replaceWith(preview);
      for (const fmt of ["Pdf","Svg","Png"]) el("gene"+fmt).href=url+"&download=1&format="+fmt.toLowerCase();
      el("geneExports").hidden = false;
      el("figureStatus").textContent = "";
    };
    preview.onerror = () => {
      if (version === revision) el("figureStatus").textContent = "The figure could not be rendered. Restore the defaults or select the gene again.";
    };
    preview.src = url+"&format=svg";
  }
  el("geneStyle").onsubmit = event => {
    event.preventDefault();
    save(titleKey(),el("geneTitle").value.trim());
    save(styleKey(),{reverse:el("reverseGroups").checked,groups:Object.fromEntries(controls.map(
      ({group,color,label})=>[group.key,{color:color.value,label:label.value.trim()}]))});
    render();
  };
  el("restoreGeneStyle").onclick = () => {
    save(styleKey(),null); save(titleKey(),null); configure(); render();
  };
  function clear() {
    revision++;
    pending?.abort();
    el("geneDetail").hidden = true;
    el("genePrompt").hidden = false;
    el("genePrompt").textContent = "Select a gene to see its expression.";
  }
  return {clear, select(gene) {
    clear();
    el("genePrompt").textContent = "Loading expression…";
    pending = $.getJSON(base+"/expression",{gene,contrast:contrast()}).done(data => {
      active = data;
      el("geneName").textContent = (data.symbol || data.gene)+" · "+data.gene;
      const stat = value => value !== "" && Number.isFinite(Number(value)) ? Number(value).toPrecision(3) : "unavailable";
      el("geneStats").textContent = "Model log₂ fold change "+stat(data.effect)+" · adjusted P "+(data.padj==="0"?"below numerical precision":stat(data.padj));
      el("measurementTitle").textContent = data.unit==="mice"?"Expression by mouse":"Expression by sample";
      el("genePrompt").hidden=true; el("geneDetail").hidden=false;
      configure(); render();
    }).fail(xhr=>{
      if(xhr.statusText!=="abort")el("genePrompt").textContent=xhr.responseJSON?.error || "Could not load this gene’s measurements.";
    });
  }};
}
