"use strict";
(() => {
  const form = document.getElementById("library-search");
  if (!form) return;
  const input = document.getElementById("find-study");
  const clear = document.getElementById("clear-search");
  const saved = document.getElementById("saved-group");
  const groups = document.querySelectorAll(".library-group");
  let wasOpen = saved?.open, searching = false;

  function filter() {
    const query = input.value.trim().toLocaleLowerCase();
    if (query && !searching) wasOpen = saved?.open;
    let matches = 0;
    for (const group of groups) {
      let count = 0;
      for (const row of group.querySelectorAll("[data-name]")) {
        row.hidden = !row.dataset.name.toLocaleLowerCase().includes(query);
        if (!row.hidden) count++;
      }
      group.hidden = count === 0;
      if (group === saved) {
        saved.open = query ? count > 0 : wasOpen;
        document.getElementById("analysis-count").textContent = count;
      }
      matches += count;
    }
    searching = Boolean(query);
    clear.hidden = !query;
    document.getElementById("no-matches").hidden = matches !== 0;
    document.getElementById("search-status").textContent = query ? matches + (matches===1 ? " match" : " matches") : "";
  }
  form.hidden = false;
  form.addEventListener("submit",event=>event.preventDefault());
  input.addEventListener("input",filter);
  clear.addEventListener("click",()=>{input.value = ""; filter(); input.focus();});
  filter();
})();
