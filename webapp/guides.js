(() => {
  "use strict";

  function initTheme() {
    const btn = document.getElementById("theme-toggle");
    if (!btn) return;
    const root = document.documentElement;
    const states = ["auto", "light", "dark"];
    let idx = Math.max(0, states.indexOf(localStorage.getItem("gata2-theme") || "auto"));

    function apply() {
      const mode = states[idx];
      if (mode === "auto") {
        root.removeAttribute("data-theme");
        btn.textContent = "Theme: Auto";
      } else {
        root.setAttribute("data-theme", mode);
        btn.textContent = `Theme: ${mode[0].toUpperCase()}${mode.slice(1)}`;
      }
      localStorage.setItem("gata2-theme", mode);
    }

    btn.addEventListener("click", () => {
      idx = (idx + 1) % states.length;
      apply();
    });
    apply();
  }

  function initGlossarySearch() {
    const input = document.getElementById("glossary-search");
    const list = document.getElementById("glossary-list");
    const countEl = document.getElementById("glossary-count");
    if (!input || !list) return;

    const items = [...list.querySelectorAll(".glossary-item")];

    function filter() {
      const q = input.value.trim().toLowerCase();
      let visible = 0;
      items.forEach((item) => {
        const hay = `${item.textContent} ${item.dataset.keywords || ""}`.toLowerCase();
        const match = !q || hay.includes(q);
        item.hidden = !match;
        if (match) visible += 1;
      });
      if (countEl) {
        countEl.textContent = `Showing ${visible} of ${items.length} glossary terms.`;
      }
    }

    input.addEventListener("input", filter);
    filter();
  }

  document.addEventListener("DOMContentLoaded", () => {
    initTheme();
    initGlossarySearch();
  });
})();
