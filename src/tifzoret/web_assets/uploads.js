import { setupSelection } from "./upload-selection.js";
(() => {
  const el = (id) => document.getElementById(id);
  let study = JSON.parse(el("initial").textContent);
  let selection = new Map(),
    busy = false,
    pauseRequested = false,
    attempt = null;
  const roles = { counts: "Count matrix", bam: "BAM", index: "Index", sheet: "Sample sheet" };
  const selectedFiles = setupSelection();
  document.querySelectorAll("[data-picker]").forEach((button) => {
    button.onclick = () => el(button.dataset.picker).click();
  });
  const bytes = (n) => n.toLocaleString() + " B";
  function message(text = "") {
    el("problem").textContent = text;
    el("problem").hidden = !text;
  }
  async function api(url, options = {}) {
    const res = await fetch(url, { cache: "no-store", ...options });
    if (!res.ok) {
      const detail = await res.json().catch(() => ({}));
      throw Error(detail.error || "Transfer request failed (" + res.status + ").");
    }
    return res.json();
  }
  function receipt() {
    if (!study) return;
    for (const link of document.querySelectorAll(".app-sidebar a, #receiptBack")) {
      if (busy) {
        link.target = "_blank";
        link.rel = "noopener";
      } else {
        link.removeAttribute("target");
      }
    }
    const complete = study.files.filter((f) => f.received === f.size).length;
    study.complete = complete === study.files.length;
    el("newUpload").hidden = true;
    el("receipt").hidden = false;
    el("receiptTitle").textContent = study.title;
    if (el("continueStudy")) {
      el("continueStudy").hidden = !study.complete;
      el("setupLink").href = "/studies/" + study.id;
    }
    el("deliveryStatus").textContent =
      (study.complete ? "Files received" : busy ? "Uploading" : "Upload incomplete") +
      " · " +
      complete +
      " of " +
      study.files.length +
      " files received";
    const totalBytes = study.files.reduce((sum, file) => sum + file.size, 0);
    const receivedBytes = study.files.reduce((sum, file) => sum + file.received, 0);
    const progress = el("transferProgress");
    const filesSelected = study.files.every((f) => f.received === f.size || selection.has(f.path));
    progress.hidden = study.complete;
    progress.max = totalBytes;
    progress.value = receivedBytes;
    if (study.complete) {
      el("receiptNext").textContent = "Open the study to review your files and see the available analyses.";
    } else {
      const percent = Math.floor(100 * receivedBytes / totalBytes);
      const instruction = busy ? "Keep this tab open during the transfer." :
        filesSelected ? "Choose Resume upload to continue." : "Choose the original files to resume.";
      el("receiptNext").textContent = percent + "% received. " + instruction;
    }
    const rows = el("fileRows");
    if (!rows.children.length) {
      for (const f of study.files) {
        const tr = rows.insertRow();
        tr.insertCell().textContent = f.path;
        tr.cells[0].className = "filename";
        tr.insertCell().textContent = roles[f.role];
        tr.insertCell().textContent = bytes(f.size);
        const cell = tr.insertCell(),
          progress = document.createElement("progress");
        progress.max = f.size;
        progress.setAttribute("aria-label", f.path);
        cell.append(document.createElement("span"), progress);
      }
    }
    for (const f of study.files) {
      const cell = rows.rows[f.number].cells[3],
        done = f.received === f.size;
      cell.firstChild.textContent = done
        ? "Received"
        : f.received
          ? Math.floor((100 * f.received) / f.size) + "%"
          : "Waiting";
      cell.lastChild.hidden = done;
      cell.lastChild.value = f.received;
      cell.title = bytes(f.received) + " of " + bytes(f.size);
    }
    el("pause").hidden = !busy || study.complete;
    el("resume").hidden = busy || study.complete;
    el("resumeSelect").hidden = busy || study.complete || filesSelected;
    el("newStudy").hidden = !study.complete;
  }
  async function hash(buffer) {
    const result = await crypto.subtle.digest("SHA-256", buffer);
    return Array.from(new Uint8Array(result), (b) => b.toString(16).padStart(2, "0")).join("");
  }
  async function transfer() {
    if (busy) return;
    busy = true;
    pauseRequested = false;
    el("pause").disabled = false;
    message();
    try {
      study = await api(study.url + "/status");
      receipt();
      for (const f of study.files) {
        if (f.received === f.size) continue;
        const file = selection.get(f.path);
        if (!file || file.size !== f.size)
          throw Error("Reselect " + f.path + " (" + bytes(f.size) + ") to continue.");
        const url = study.url + "/files/" + f.number,
          step = study.chunk_size;
        const previous = f.received ? await api(url + "/checksums") : [];
        for (let offset = 0; offset < f.size; offset += step) {
          if (pauseRequested) return;
          const block = await file.slice(offset, offset + step).arrayBuffer();
          const digest = await hash(block);
          if (offset < f.received) {
            if (previous[offset / step] !== digest) {
              selection.delete(f.path);
              throw Error("Previously received bytes differ. Reselect the original " + f.path + ".");
            }
            el("deliveryStatus").textContent =
              "Checking saved bytes of " +
              f.name +
              " · " +
              Math.floor((100 * Math.min(offset + step, f.received)) / f.received) +
              "%";
            continue;
          }
          const next = await api(url + "?offset=" + offset, {
            method: "POST",
            headers: {
              "X-Tifzoret": "workspace",
              "X-Chunk-SHA256": digest,
              "Content-Type": "application/octet-stream",
            },
            body: block,
          });
          f.received = next.received;
          receipt();
        }
      }
    } catch (error) {
      message(error.message);
    } finally {
      busy = false;
      receipt();
    }
  }
  el("newUpload").addEventListener("submit", async (event) => {
    event.preventDefault();
    if (el("submitUpload").disabled) return;
    message();
    const chosen = selectedFiles();
    const files = chosen.map(({ path, file, role }) => ({
      path,
      name: file.name,
      size: file.size,
      role,
    }));
    const hasBam = files.some((f) => f.role === "bam");
    const hasCounts = files.some((f) => f.role === "counts");
    const kind = hasBam && hasCounts ? "mixed" : hasBam ? "bam" : hasCounts ? "counts" : "sheet";
    const spec = { title: el("studyName").value.trim(), kind, files, into: el("newUpload").dataset.into || null },
      fingerprint = JSON.stringify(spec);
    if (!attempt || attempt.fingerprint !== fingerprint)
      attempt = { fingerprint, id: crypto.randomUUID().replaceAll("-", "") };
    const inputs = [...el("newUpload").elements];
    inputs.forEach((x) => (x.disabled = true));
    try {
      study = await api("/uploads", {
        method: "POST",
        headers: { "Content-Type": "application/json", "X-Tifzoret": "workspace" },
        body: JSON.stringify({ ...spec, id: attempt.id }),
      });
      selection = new Map(chosen.map(({ path, file }) => [path, file]));
      history.replaceState(null, "", study.url);
      receipt();
      document.title = study.title + " · File receipt · Tifzoret";
      el("receiptTitle").focus();
      await transfer();
    } catch (error) {
      message(error.message);
    } finally {
      inputs.forEach((x) => (x.disabled = false));
    }
  });
  el("pause").onclick = () => {
    pauseRequested = true;
    el("pause").disabled = true;
  };
  function reselect(input) {
    message();
    let matched = 0;
    const occurrences = new Map();
    for (const file of input.files) {
      const key = JSON.stringify([file.name, file.size]);
      occurrences.set(key, (occurrences.get(key) || 0) + 1);
    }
    for (const file of input.files) {
      const sameName = study.files.filter((f) => f.size === file.size && f.name === file.name);
      const exact = sameName.filter((f) => f.path === file.webkitRelativePath);
      const unique = occurrences.get(JSON.stringify([file.name, file.size])) === 1;
      const matches = exact.length
        ? exact
        : sameName.filter((f) => unique && (!file.webkitRelativePath || f.path === f.name));
      if (matches.length === 1 && matches[0].received < matches[0].size) {
        selection.set(matches[0].path, file);
        matched++;
      } else if (matches.length > 1 && !file.webkitRelativePath) {
        message("Several unfinished files share this name and size. Reselect the original folder.");
      }
    }
    if (!matched && el("problem").hidden)
      message("Choose the original folder or unfinished files listed in this receipt.");
    input.value = "";
    receipt();
  }
  el("resumeFiles").onchange = (event) => reselect(event.target);
  el("resumeFolder").onchange = (event) => reselect(event.target);
  el("resume").onclick = transfer;
  receipt();
})();
