"use strict";
(() => {
  const list = document.getElementById("activity");
  const status = document.getElementById("refresh-status");
  const format = new Intl.DateTimeFormat(undefined, {dateStyle:"medium", timeStyle:"short"});
  let previous, timer, loading = false;

  function localTimes() {
    for (const item of list.querySelectorAll("time")) item.textContent = format.format(new Date(item.dateTime));
  }
  async function refresh() {
    clearTimeout(timer);
    if (loading || document.hidden) return;
    loading = true;
    try {
      const response = await fetch(list.dataset.url, {cache:"no-store"});
      if (!response.ok) throw Error();
      const html = await response.text();
      if (html !== previous) {
        const focused = list.contains(document.activeElement) ? document.activeElement.href : null;
        list.innerHTML = html;
        localTimes();
        document.dispatchEvent(new Event("jobs-refreshed"));
        if (focused) Array.from(list.querySelectorAll("a")).find(a => a.href === focused)?.focus({preventScroll:true});
        previous = html;
      }
      status.textContent = "Updates every 5 seconds";
    } catch {
      status.textContent = "Update unavailable · retrying";
    } finally {
      loading = false;
      if (!document.hidden) timer = setTimeout(refresh, 5000);
    }
  }
  localTimes();
  timer = setTimeout(refresh, 5000);
  document.addEventListener("visibilitychange", refresh);
})();
