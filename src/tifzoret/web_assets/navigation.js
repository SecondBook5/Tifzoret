"use strict";
(() => {
  const button = document.querySelector(".nav-toggle");
  const sidebar = button.closest(".app-sidebar");
  sidebar.classList.add("collapsible");
  button.addEventListener("click", () => {
    button.setAttribute("aria-expanded", String(sidebar.classList.toggle("expanded")));
  });
  sidebar.addEventListener("keydown", (event) => {
    if (event.key === "Escape" && sidebar.classList.contains("expanded")) {
      sidebar.classList.remove("expanded");
      button.setAttribute("aria-expanded", "false");
      button.focus();
    }
  });
  const badge = document.getElementById("running-count");
  let timer, pending = false;
  function showCount(value) {
    badge.textContent = value + " running";
    badge.hidden = !value;
  }
  async function update() {
    clearTimeout(timer);
    if (document.hidden || pending) return;
    pending = true;
    try {
      const response = await fetch(badge.dataset.url, {cache:"no-store"});
      if (!response.ok) throw Error();
      showCount((await response.json()).running);
    } catch {
      badge.hidden = true;
    } finally {
      pending = false;
      if (!document.hidden) timer = setTimeout(update, 15000);
    }
  }
  if (document.getElementById("activity")) {
    const sync = () => showCount(Number(document.getElementById("active-job-total").textContent));
    sync();
    document.addEventListener("jobs-refreshed", sync);
  } else {
    update();
    document.addEventListener("visibilitychange", update);
  }
})();
