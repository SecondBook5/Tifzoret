"use strict";
const studyFiles = document.getElementById("study-files");
function openStudyFiles() {
  if (location.hash === "#study-files") studyFiles.open = true;
}
openStudyFiles();
window.addEventListener("hashchange", openStudyFiles);
for (const link of document.querySelectorAll('a[href="#study-files"]')) {
  link.addEventListener("click", () => { studyFiles.open = true; });
}
for (const form of document.querySelectorAll(".attach-form")) {
  form.addEventListener("submit", async event => {
    event.preventDefault();
    const button = form.querySelector("button"), status = form.querySelector("output");
    button.disabled = true;
    status.textContent = form.dataset.kind === "result" ? "Checking count data and sample annotations…" : "Attaching delivery…";
    try {
      const reply = await fetch(form.dataset.url, {method:"POST", headers:{"Content-Type":"application/json","X-Tifzoret":"workspace"},
        body:JSON.stringify({kind:form.dataset.kind, id:form.querySelector("select").value})});
      const data = await reply.json();
      if (!reply.ok) throw Error(data.error || "Could not attach this item.");
      location.assign(data.url);
    } catch (error) {
      status.textContent = error.message;
      button.disabled = false;
    }
  });
}
