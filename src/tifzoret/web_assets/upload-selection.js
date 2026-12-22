const byId = (id) => document.getElementById(id);
const tableExtension = /\.(csv|tsv|txt|tab|xlsx?|ods)(\.gz)?$/i;
const tableRoles = [
  ["counts", "Count matrix"],
  ["sheet", "Sample sheet"],
  ["", "Skip file"],
];

function initialRole(name) {
  if (/\.bam$/i.test(name)) return "bam";
  if (/\.(bai|csi)$/i.test(name)) return "index";
  const stem = name
    .replace(tableExtension, "")
    .toLowerCase()
    .replace(/[^a-z0-9]/g, "");
  if (/^(?:(?:raw|gene|feature|read)*counts?(?:matrix)?|countmatrix)$/.test(stem)) return "counts";
  if (/^(?:samples?|samplesheet|samplemetadata|metadata)$/.test(stem)) return "sheet";
  return "";
}

function sizeLabel(bytes) {
  const units = ["B", "KB", "MB", "GB", "TB", "PB"];
  const index = Math.min(Math.floor(Math.log10(Math.max(bytes, 1)) / 3), units.length - 1);
  return (
    (bytes / 1000 ** index).toLocaleString(undefined, { maximumFractionDigits: 2 }) + " " + units[index]
  );
}

export function setupSelection() {
  const entries = new Map();
  const nameInput = byId("studyName");
  let editedName = false;
  nameInput.addEventListener("input", () => { editedName = true; });
  const selected = () => [...entries.values()].filter((entry) => entry.role);
  const isAlignment = (entry) => ["bam", "index"].includes(entry.type);

  function summarize() {
    const items = selected();
    const counts = items.filter((item) => item.role === "counts").length;
    const sheets = items.filter((item) => item.role === "sheet").length;
    const bams = items.filter((item) => item.role === "bam").length;
    let issue = "";
    if (!counts && !bams && !(byId("newUpload").dataset.into && sheets))
      issue = "Choose a count matrix or include at least one BAM.";
    else if (counts > 1)
      issue = "Choose one count matrix for this study. Set the other matrices to Skip file.";
    else if (sheets > 1)
      issue = "Choose one sample sheet for this study. Set the other sheets to Skip file.";
    else if (!bams && items.some((item) => item.role === "index"))
      issue = "Include a BAM with the selected indexes.";
    else if (items.some((item) => !item.file.size))
      issue = "Skip or replace empty files before uploading.";
    else if (items.length > 2000) issue = "Select up to 2,000 files per study.";
    byId("selectionIssue").textContent = issue;
    byId("submitUpload").disabled = Boolean(issue);
    byId("selectedTotal").textContent =
      items.length +
      (items.length === 1 ? " file" : " files") +
      " selected · " +
      sizeLabel(items.reduce((sum, item) => sum + item.file.size, 0));
    const alignments = [...entries.values()].filter(isAlignment);
    const checked = alignments.filter((item) => item.role).length;
    const totalBams = alignments.filter((item) => item.type === "bam").length;
    const totalIndexes = alignments.length - totalBams;
    const indexes = checked - bams;
    const countLabel = (included, total) =>
      included === total ? String(total) : included + " of " + total;
    byId("alignmentSummary").textContent =
      countLabel(bams, totalBams) +
      (totalBams === 1 ? " BAM" : " BAMs") +
      " · " +
      countLabel(indexes, totalIndexes) +
      (totalIndexes === 1 ? " index" : " indexes");
    byId("alignmentGroup").hidden = !alignments.length;
    byId("allAlignments").checked = checked > 0 && checked === alignments.length;
    byId("allAlignments").indeterminate = checked > 0 && checked < alignments.length;
  }

  function fileLabel(entry) {
    const label = document.createElement("span");
    label.className = "file-label";
    label.textContent = entry.path;
    const size = document.createElement("small");
    size.textContent = sizeLabel(entry.file.size);
    label.append(size);
    return label;
  }

  function render() {
    const alignments = byId("alignments"),
      tables = byId("tables");
    alignments.replaceChildren();
    tables.replaceChildren();
    for (const entry of entries.values()) {
      const row = document.createElement("label");
      if (isAlignment(entry)) {
        row.className = "check-row";
        const check = document.createElement("input");
        check.type = "checkbox";
        check.checked = Boolean(entry.role);
        check.onchange = () => {
          entry.role = check.checked ? entry.type : "";
          summarize();
        };
        row.append(check, fileLabel(entry));
        alignments.append(row);
      } else {
        row.className = "table-choice";
        const select = document.createElement("select");
        for (const [value, title] of tableRoles) select.add(new Option(title, value));
        select.value = entry.role;
        select.setAttribute("aria-label", "File type for " + entry.path);
        select.onchange = () => {
          entry.role = select.value;
          summarize();
        };
        row.append(fileLabel(entry), select);
        tables.append(row);
      }
    }
    byId("review").hidden = !entries.size;
    byId("upload-details").hidden = !entries.size;
    nameInput.disabled = !entries.size;
    summarize();
  }

  function add(input, folder) {
    let skipped = 0,
      conflict = "";
    for (const file of input.files) {
      const path = file.webkitRelativePath || file.name;
      const type = initialRole(file.name);
      if (
        folder &&
        (path.split("/").some((part) => part.startsWith(".")) ||
          (!type && !tableExtension.test(file.name)))
      ) {
        skipped++;
        continue;
      }
      const key = path.toLowerCase();
      const existing = entries.get(key);
      if (existing) {
        if (
          existing.file.size !== file.size ||
          existing.file.lastModified !== file.lastModified ||
          existing.path !== path
        )
          conflict =
            "Kept the first file at “" + path + "”. To include both, choose their parent folders.";
        continue;
      }
      entries.set(key, { path, file, type, role: type });
    }
    const notes = [];
    if (folder && entries.size && !editedName && !nameInput.value) {
      const root = input.files[0]?.webkitRelativePath.split("/")[0] || "";
      if (!/^(?:bam[s]?|alignments?|data|counts?|files?|downloads?|results?|core|output[s]?)$/i.test(root)) {
        nameInput.value = root.replace(/[_-]+/g, " ").trim().slice(0,160);
      }
    }
    if (skipped)
      notes.push("Skipped " + skipped + (skipped === 1 ? " unrelated file." : " unrelated files."));
    if (conflict) notes.push(conflict);
    byId("selectionNote").textContent = notes.join(" ");
    input.value = "";
    render();
  }

  byId("folder").onchange = (event) => add(event.target, true);
  byId("looseFiles").onchange = (event) => add(event.target, false);
  byId("clearFiles").onclick = () => {
    entries.clear();
    if (!editedName) nameInput.value = "";
    byId("selectionNote").textContent = "";
    render();
  };
  byId("allAlignments").onchange = (event) => {
    for (const entry of entries.values()) {
      if (isAlignment(entry)) entry.role = event.target.checked ? entry.type : "";
    }
    render();
  };
  return selected;
}
