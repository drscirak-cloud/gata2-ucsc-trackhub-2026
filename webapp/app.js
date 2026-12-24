(() => {
  "use strict";

  const HUB_URL = "https://drscirak-cloud.github.io/gata2-ucsc-trackhub-2026/hub.txt";
  const UCSC_BASE = `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&hubUrl=${encodeURIComponent(HUB_URL)}`;
  const collator = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });

  let atlasData = [];
  let snvData = [];
  let registryData = [];
  let summaryData = { energetics: [], emberger: [], enhancers: [], kitagawa: [], donor_pu1: [] };
  let energeticsByVar = new Map();
  let embergerByVar = new Map();
  let molViewer = null;
  let viewerInitialized = false;
  let currentSiteResnum = 398;
  let currentDetailRow = null;
  let activateTabFn = null;
  let viewMode = "clinician";

  const GLOSSARY_TIPS = {
    atlas: {
      title: "9,120 Computational Missense Atlas",
      body: "Covers all 19 possible amino-acid substitutions at every position of human GATA2 (480 codons, MANE Select NM_032638.5). 2,812 changes are reachable by a single-nucleotide variant (SNV) in GRCh38.",
      href: "clinical-guide.html#term-mane",
      linkText: "Clinician Guide: MANE Select & Atlas"
    },
    domains: {
      title: "GATA2 Protein Domains",
      body: "ZF2 (aa 349-388) and Basic C-Tail/NLS (aa 389-404) are the primary germline MDS/immunodeficiency hotspots; ZF1 (aa 293-322) binds palindromic DNA and LMO4/FOG1 cofactors; Inter-Finger Linker (aa 323-348) is prone to sequence-predictor false positives.",
      href: "clinical-guide.html#term-domains",
      linkText: "Full domain map"
    },
    alphamissense: {
      title: "AlphaMissense Score (0 to 1)",
      body: "Deep-learning pathogenicity score (LP >= 0.564, Amb intermediate, LB likely benign). Strong across the full protein, but flags 95.2% (20/21) of population gnomAD variants in the Inter-Finger Linker (aa 323-348) as LP.",
      href: "clinical-guide.html#term-alphamissense",
      linkText: "Read about the Linker Trap"
    },
    dist45: {
      title: "3D Distance to DNA or Zn2+ (4.5 A Cutoff)",
      body: "Shortest atomic distance (in Angstroms) from the mutated amino acid to DNA or Zn2+ in PDB 4HCA. Structured core residues (pLDDT >= 70) at <= 4.5 A captured 13/13 functionally impaired alleles and excluded three non-LoF controls.",
      href: "clinical-guide.html#term-dist",
      linkText: "Explain 4.5 A proximity rule"
    },
    zinc: {
      title: "Explicit Zn(CYM)4(2-) vs. Neutral Cys-SH",
      body: "Each zinc finger requires a tetrahedral Zn2+ ion coordinated by four negatively charged cysteine thiolates. Neutral Cys-SH approximations add a +17.81 kcal/mol offset and can invert energy signs.",
      href: "clinical-guide.html#term-zinc",
      linkText: "Explain zinc coordination"
    },
    gnomad: {
      title: "gnomAD v4.1 Allele Count (AC)",
      body: "Number of times this allele was observed across ~807,000 population individuals. AC = 0 means absent from gnomAD; repeated population observations (especially in the linker) argue against high-penetrance early disease.",
      href: "clinical-guide.html#term-gnomad",
      linkText: "Explain gnomAD AC"
    },
    ps3: {
      title: "Recommended ACMG PS3 Functional Assay",
      body: "Suggests the laboratory functional experiment (ACMG/AMP PS3 category) best suited to test this variant's structural mechanism (DNA binding, zinc folding, LMO4/FOG1 binding, splicing, or PKC signaling).",
      href: "clinical-guide.html#term-ps3",
      linkText: "Clinician PS3 guide"
    },
    dde: {
      title: "Static Binding Energy Difference (ddE, kcal/mol)",
      body: "Potential-energy difference between mutant and wild-type DNA complexes in minimized 3D models. Larger positive values reflect modeled electrostatic disruption (mainly Arg+ loss), NOT full thermodynamic free energy (ddG) or clinical severity.",
      href: "science-guide.html#section-dde",
      linkText: "Scientific theory: ddE vs. ddG"
    },
    pdb: {
      title: "PDB 4HCA (Palindromic) vs. 4HC7 (Single-Site)",
      body: "4HCA covers aa 291-400 (including Arg398) on a two-site palindromic DNA motif; 4HC7 covers aa 291-397 (ending before Arg398) on a single WGATAR site. Contacts < 4.0 A count direct atomic touches to DNA.",
      href: "clinical-guide.html#term-pdb",
      linkText: "Explain 4HCA vs. 4HC7"
    },
    plddt: {
      title: "AlphaFold pLDDT Confidence (0 to 100)",
      body: "Per-residue structural confidence. Values > 80 mark well-folded zinc fingers; values < 50 in N-terminal, central, or C-terminal IDRs reflect native protein flexibility rather than modeling error.",
      href: "clinical-guide.html#term-plddt",
      linkText: "Explain pLDDT"
    },
    d3d: {
      title: "3D Structural Damage (D3D) & Benchmark Score",
      body: "Research ranking indices integrating 3D DNA/Zn proximity and structural context to prioritize variants for experimental validation. Not a clinical diagnostic probability.",
      href: "clinical-guide.html#term-d3d",
      linkText: "Explain D3D & Priority Score"
    },
    avi: {
      title: "AlphaGenome Variant Impact (AVI Phred)",
      body: "Phred-scaled non-coding variant impact score (20 = top 1%, 30 = top 0.1%). Always inspect alongside tissue-specific DNase/RNA tracks because 82.5% of non-coding AVI hits are conservation-led (Cactus).",
      href: "clinical-guide.html#term-alphagenome",
      linkText: "Explain AlphaGenome & AVI"
    },
    modality: {
      title: "Leading Modality & Feature Importance",
      body: "Shows which AlphaGenome data track (e.g., Splicing, Cactus evolutionary conservation, DNase, ChIP, RNA) contributed the highest share of the overall AVI Phred score for that SNV.",
      href: "science-guide.html#section-cis",
      linkText: "Scientific cis-regulation methods"
    },
    kitagawa: {
      title: "Kitagawa Composition Share (Single-Cell)",
      body: "Separates bone marrow cell-type loss (fewer monocytic-dendritic progenitors, 56.9% to 69.4% of the PU.1 score drop in GATA2-MDS) from transcriptional change inside surviving matched cells.",
      href: "clinical-guide.html#term-kitagawa",
      linkText: "Explain Kitagawa decomposition"
    }
  };

  function tipBtn(key, label) {
    return `<button type="button" class="info-tip-btn" data-tip="${esc(key)}" aria-label="Explain ${esc(label)}">i</button>`;
  }

  const esc = (s) =>
    String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");

  function ucscLink(chrom, pos, pad = 25) {
    const start = Math.max(1, Number(pos) - pad);
    const end = Number(pos) + pad;
    return `${UCSC_BASE}&position=${encodeURIComponent(`${chrom}:${start}-${end}`)}`;
  }

  /* ========================================================================
   * 1. Theme Toggle (light / dark / auto via color-scheme)
   * ====================================================================== */
  function initTheme() {
    const btn = document.getElementById("theme-toggle");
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

  /* ========================================================================
   * 2. Accessible Tabs (focusgroup + hidden="until-found" + beforematch)
   *    Selection by activation so 3D PDB fetch happens only when user opens tab.
   * ====================================================================== */
  function initTabs() {
    const tablist = document.querySelector(".tablist");
    const tabs = [...tablist.querySelectorAll('[role="tab"], .tab-btn')];
    const panels = tabs.map((t) => document.querySelector(`[role="tabpanel"][aria-labelledby="${t.id}"]`));

    function activateTab(targetTab) {
      tabs.forEach((tab, i) => {
        const selected = tab === targetTab;
        tab.setAttribute("aria-selected", String(selected));
        tab.toggleAttribute("focusgroupstart", selected);
        if (!("focusgroup" in HTMLElement.prototype)) {
          tab.tabIndex = selected ? 0 : -1;
        }
        const panel = panels[i];
        if (selected) {
          panel.removeAttribute("hidden");
        } else {
          panel.setAttribute("hidden", "until-found");
        }
      });

      if (targetTab.id === "tab-structure" && !viewerInitialized) {
        viewerInitialized = true;
        loadSelectedStructure();
      }
    }

    tabs.forEach((tab, idx) => {
      tab.addEventListener("click", () => activateTab(tab));
      // Fallback keyboard support for browsers without native focusgroup
      if (!("focusgroup" in HTMLElement.prototype)) {
        tab.tabIndex = idx === 0 ? 0 : -1;
        tab.addEventListener("keydown", (e) => {
          let next = null;
          if (e.key === "ArrowRight") next = tabs[(idx + 1) % tabs.length];
          else if (e.key === "ArrowLeft") next = tabs[(idx - 1 + tabs.length) % tabs.length];
          else if (e.key === "Home") next = tabs[0];
          else if (e.key === "End") next = tabs[tabs.length - 1];
          if (next) {
            e.preventDefault();
            next.focus();
          }
        });
      }
    });

    // Sync tab selection if browser find-in-page opens a hidden="until-found" panel
    panels.forEach((panel, i) => {
      panel.addEventListener("beforematch", () => activateTab(tabs[i]));
    });

    activateTabFn = (tabId) => {
      const target = document.getElementById(tabId);
      if (target) activateTab(target);
    };
  }

  /* ========================================================================
   * 2b. Interactive Hover/Click/Keyboard Floating Tooltips (Viewport-Safe)
   * ====================================================================== */
  function initTooltips() {
    const tip = document.createElement("div");
    tip.id = "floating-tooltip";
    tip.className = "floating-tooltip";
    tip.setAttribute("role", "dialog");
    tip.setAttribute("aria-live", "polite");
    tip.hidden = true;
    document.body.appendChild(tip);

    let activeTrigger = null;
    let pinned = false;
    let hideTimer = null;

    function clearHide() {
      if (hideTimer) {
        clearTimeout(hideTimer);
        hideTimer = null;
      }
    }

    function hideTip() {
      clearHide();
      if (activeTrigger) {
        activeTrigger.setAttribute("aria-expanded", "false");
        activeTrigger = null;
      }
      pinned = false;
      tip.hidden = true;
    }

    function positionTip(trigger) {
      const rect = trigger.getBoundingClientRect();
      tip.hidden = false;
      const tipRect = tip.getBoundingClientRect();
      const pad = 12;
      let left = rect.left + rect.width / 2 - tipRect.width / 2;
      left = Math.max(pad, Math.min(left, window.innerWidth - tipRect.width - pad));
      let top = rect.bottom + 8;
      if (top + tipRect.height > window.innerHeight - pad) {
        top = Math.max(pad, rect.top - tipRect.height - 8);
      }
      tip.style.left = `${left}px`;
      tip.style.top = `${top}px`;
    }

    function showTip(trigger, shouldPin = false) {
      const key = trigger.dataset.tip;
      const info = GLOSSARY_TIPS[key];
      if (!info) return;
      clearHide();
      if (activeTrigger && activeTrigger !== trigger) {
        activeTrigger.setAttribute("aria-expanded", "false");
      }
      activeTrigger = trigger;
      pinned = shouldPin;
      trigger.setAttribute("aria-expanded", "true");
      tip.innerHTML = `
        <div class="floating-tooltip-head">
          <span class="floating-tooltip-title">${esc(info.title)}</span>
          <button type="button" class="floating-tooltip-close" aria-label="Close explanation">&times;</button>
        </div>
        <p class="floating-tooltip-body">${esc(info.body)}</p>
        <div class="floating-tooltip-foot">
          <span style="color:var(--fg-muted)">Research Resource Only</span>
          <a href="${esc(info.href)}">${esc(info.linkText)} &rarr;</a>
        </div>
      `;
      tip.querySelector(".floating-tooltip-close").addEventListener("click", hideTip);
      positionTip(trigger);
    }

    function scheduleHide() {
      if (pinned) return;
      clearHide();
      hideTimer = setTimeout(hideTip, 180);
    }

    document.addEventListener("mouseover", (e) => {
      const btn = e.target.closest(".info-tip-btn[data-tip]");
      if (btn && !pinned) {
        showTip(btn, false);
      }
    });
    document.addEventListener("mouseout", (e) => {
      const btn = e.target.closest(".info-tip-btn[data-tip]");
      if (btn && !pinned) {
        scheduleHide();
      }
    });
    tip.addEventListener("mouseenter", clearHide);
    tip.addEventListener("mouseleave", scheduleHide);

    document.addEventListener("focusin", (e) => {
      const btn = e.target.closest(".info-tip-btn[data-tip]");
      if (btn) showTip(btn, false);
    });

    document.addEventListener("click", (e) => {
      const btn = e.target.closest(".info-tip-btn[data-tip]");
      if (btn) {
        e.preventDefault();
        e.stopPropagation();
        if (activeTrigger === btn && pinned) {
          hideTip();
        } else {
          showTip(btn, true);
        }
        return;
      }
      if (!tip.hidden && !tip.contains(e.target)) {
        hideTip();
      }
    });

    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && !tip.hidden) hideTip();
    });
    window.addEventListener("scroll", () => {
      if (activeTrigger && !tip.hidden) positionTip(activeTrigger);
    }, { passive: true });
    window.addEventListener("resize", () => {
      if (activeTrigger && !tip.hidden) positionTip(activeTrigger);
    });
  }

  /* ========================================================================
   * 2c. Clinician vs. Full Biophysics View Mode
   * ====================================================================== */
  function initViewMode() {
    const btnClin = document.getElementById("mode-clinician");
    const btnSci = document.getElementById("mode-scientist");
    if (!btnClin || !btnSci) return;

    function setMode(mode) {
      viewMode = mode === "scientist" ? "scientist" : "clinician";
      document.body.setAttribute("data-view-mode", viewMode);
      btnClin.setAttribute("aria-pressed", String(viewMode === "clinician"));
      btnSci.setAttribute("aria-pressed", String(viewMode === "scientist"));
      localStorage.setItem("gata2-view-mode", viewMode);
      if (currentDetailRow && !document.getElementById("variant-detail-card").hidden) {
        showVariantDetail(currentDetailRow);
      }
    }

    btnClin.addEventListener("click", () => setMode("clinician"));
    btnSci.addEventListener("click", () => setMode("scientist"));
    setMode(localStorage.getItem("gata2-view-mode") || "clinician");
  }

  /* ========================================================================
   * 3. Sortable Tables (Invoker commands + feature-detected click fallback,
   *    Intl.Collator, data-value, moveBefore DOM reordering, role="status")
   * ====================================================================== */
  function moveRowsInOrder(tbody, orderedRows) {
    const supportsMoveBefore = typeof tbody.moveBefore === "function";
    for (const row of orderedRows) {
      if (supportsMoveBefore) {
        tbody.moveBefore(row, null);
      } else {
        tbody.appendChild(row);
      }
    }
  }

  function initSortableTable(tableId, statusId) {
    const table = document.getElementById(tableId);
    const status = document.getElementById(statusId);
    if (!table || !status) return;

    function sortBy(button) {
      const th = button.closest("th");
      const tbody = table.tBodies[0];
      if (!th || !tbody) return;

      const direction = th.getAttribute("aria-sort") === "ascending" ? "descending" : "ascending";
      for (const header of table.tHead.rows[0].cells) {
        header.removeAttribute("aria-sort");
      }
      th.setAttribute("aria-sort", direction);

      const colIdx = th.cellIndex;
      const type = th.dataset.type || "text";
      const factor = direction === "ascending" ? 1 : -1;

      // Extract comparison key once per row before sorting
      const keyed = [...tbody.rows].map((row) => {
        const cell = row.cells[colIdx];
        const raw = cell ? (cell.dataset.value ?? cell.textContent.trim()) : "";
        const val = type === "number" ? Number(raw) : raw;
        return { row, val };
      });

      keyed.sort((a, b) => {
        if (type === "number") {
          const av = Number.isNaN(a.val) ? -Infinity : a.val;
          const bv = Number.isNaN(b.val) ? -Infinity : b.val;
          return factor * (av - bv);
        }
        return factor * collator.compare(a.val, b.val);
      });

      moveRowsInOrder(tbody, keyed.map((k) => k.row));
      status.textContent = `Sorted by ${button.textContent.trim()}, ${direction}, ${keyed.length} rows`;
    }

    table.addEventListener("command", (event) => {
      if (event.command === "--sort") {
        sortBy(event.source);
      }
    });

    // Feature-detected fallback ONLY when Invoker Commands are unsupported
    if (!("commandForElement" in HTMLButtonElement.prototype)) {
      for (const button of table.tHead.querySelectorAll('button[command="--sort"]')) {
        button.addEventListener("click", () => sortBy(button));
      }
    }
  }

  /* ========================================================================
   * 4. Tab 1: 9,120 Missense Atlas & PS3 Assay Detail Card
   * ====================================================================== */
  function amTag(am, amc) {
    if (am === null || am === undefined) return '<span class="tag">N/A</span>';
    const cls = amc === "LP" ? "tag-red" : amc === "Amb" ? "tag-amber" : "tag-teal";
    return `<span class="tag ${cls}">${Number(am).toFixed(4)} (${esc(amc)})</span>`;
  }

  function showVariantDetail(row) {
    currentDetailRow = row;
    const [resnum, vid, hgvsP, domain, snv, plddt, dna, zn, d3d, ceff, am, amc, inGn, gnAc, gpos, ps3] = row;
    const card = document.getElementById("variant-detail-card");
    const energ = energeticsByVar.get(vid);
    const emb = embergerByVar.get(vid);

    const minDist = Math.min(dna, zn);
    const outsideCore = dna >= 90 && zn >= 90;
    const isDirectContact = !outsideCore && minDist <= 4.5;
    const passesStructuredFilter = isDirectContact && plddt >= 70;
    const isLinkerTrap = domain === "Linker" && amc === "LP";

    const contactPill = outsideCore
      ? '<span class="tag tag-violet">Outside Crystallized ZF Core (IDR)</span>'
      : passesStructuredFilter
      ? `<span class="tag tag-red">Structured Filter Match (${minDist.toFixed(2)} &Aring; &le; 4.5 &Aring;; pLDDT ${plddt.toFixed(1)} &ge; 70)</span>`
      : isDirectContact
      ? `<span class="tag tag-amber">Near DNA/Zn (${minDist.toFixed(2)} &Aring;) &middot; Excluded by pLDDT &lt; 70 (${plddt.toFixed(1)})</span>`
      : `<span class="tag tag-teal">Outside 4.5 &Aring; DNA/Zn Shell (${minDist.toFixed(2)} &Aring;)</span>`;

    const popPill = inGn
      ? `<span class="tag tag-amber">Observed in gnomAD v4.1 (AC = ${gnAc})</span>`
      : '<span class="tag tag-red">Absent in gnomAD v4.1 (AC = 0)</span>';

    const plainText = outsideCore
      ? `This substitution sits in the flexible ${esc(domain)} outside the crystallized zinc-finger DNA core (aa 291 to 400). Sequence scores alone do not distinguish benign flexibility from specific signaling motifs (such as C-terminal PKC sites); follow the recommended assay below.`
      : passesStructuredFilter
      ? `This residue sits ${minDist.toFixed(2)} &Aring; from DNA or a structural Zn<sup>2+</sup> ion with AlphaFold pLDDT ${plddt.toFixed(1)} (&ge; 70), matching the exploratory structured-core filter. Substitutions inside this shell directly perturb DNA recognition or zinc-finger stability in benchmarked alleles.`
      : isDirectContact
      ? `This residue lies ${minDist.toFixed(2)} &Aring; from DNA or Zn<sup>2+</sup> in the reconstructed 4HCA loop, but its AlphaFold pLDDT (${plddt.toFixed(1)}) is below 70, so it is excluded by the structured-core filter (&le; 4.5 &Aring; and pLDDT &ge; 70).`
      : `This residue sits ${minDist.toFixed(2)} &Aring; away from DNA and Zn<sup>2+</sup> (beyond the 4.5 &Aring; direct-contact shell). Check cofactor-surface exceptions (such as ZF1 LMO4/FOG1 sites) and population allele count before assigning functional impairment.`;

    const linkerAlertHtml = isLinkerTrap
      ? `<div class="linker-alert-box" role="note">
          <strong>Inter-Finger Linker False-Positive Alert (aa 323 to 348):</strong>
          AlphaMissense labels this linker substitution as Likely Pathogenic (${Number(am).toFixed(4)}). Across the flexible Inter-Finger Linker (aa 323 to 348), AlphaMissense flags 97.2% (480/494) of all possible substitutions and 95.2% (20/21) of unlabeled gnomAD v4.1 population alleles as LP despite zero curated germline pathogenic missense linker variants in Kotmayer 2025 / ClinVar${passesStructuredFilter ? " (only singleton p.Lys324Arg passes the structured &le; 4.5 &Aring; and pLDDT &ge; 70 filter)" : isDirectContact ? ` (excluded by pLDDT ${plddt.toFixed(1)} &lt; 70 in reconstructed loop aa 336 to 346)` : `, and this site lies ${minDist.toFixed(2)} &Aring; (&gt; 4.5 &Aring;) from DNA and Zn<sup>2+</sup>`}. Avoid classifying linker VUS as pathogenic without orthogonal functional or segregation evidence.
          <a href="clinical-guide.html#term-linker">Learn why &rarr;</a>
        </div>`
      : "";

    let extraHtml = "";
    if (energ || emb) {
      extraHtml = `
        <div class="detail-grid" style="margin-top:0.65rem">
          ${energ ? `<div class="detail-stat"><span>Explicit Zn(CYM)4 &Delta;&Delta;E (4HCA / 4HC7) ${tipBtn("dde", "Explicit Zn ddE")}</span><strong>${esc(energ["Explicit Zn(CYM)₄²⁻ ΔΔE 4HCA / 4HC7 (kcal/mol)"])} kcal/mol</strong></div>` : ""}
          ${energ ? `<div class="detail-stat"><span>4HCA DNA Contacts (&lt;4.0 &Aring;, Explicit Zn / Cys-SH) ${tipBtn("pdb", "4HCA DNA Contacts")}</span><strong>${esc(energ["4HCA Local DNA Contacts (<4.0 Å) Explicit Zn / Cys-SH"])}</strong></div>` : ""}
          ${emb ? `<div class="detail-stat"><span>Biophysical Charge Class</span><strong>${esc(emb.Variant_and_Charge_Class)}</strong></div>` : ""}
          ${emb ? `<div class="detail-stat"><span>Clinical Context</span><strong>${esc(emb.Clinical_Context)}</strong></div>` : ""}
        </div>`;
    }

    const sciOpenAttr = viewMode === "scientist" ? " open" : "";

    card.innerHTML = `
      <div class="detail-header">
        <div>
          <h3 class="detail-title">${esc(hgvsP)} (<code>${esc(vid)}</code>) &middot; ${esc(domain)}</h3>
          <span style="font-size:0.82rem;color:var(--fg-muted)">GRCh38 codon midpoint: <code>chr3:${gpos.toLocaleString()}</code> &middot; ${snv ? "hg38 SNV-accessible" : "Requires multi-nucleotide change"}</span>
        </div>
        <div style="display:flex;gap:0.5rem;flex-wrap:wrap">
          <a class="btn btn-primary" target="_blank" rel="noopener" href="${ucscLink("chr3", gpos, 30)}">View Codon in UCSC</a>
          <a class="btn btn-secondary" href="clinical-guide.html#glossary">Glossary</a>
          <button type="button" class="btn btn-ghost" id="close-detail-btn">Close</button>
        </div>
      </div>
      <div class="clinical-summary-box">
        <h4>Plain-Language Clinical &amp; Structural Summary</h4>
        <div class="clinical-pills">${contactPill} ${popPill} ${amTag(am, amc)}</div>
        <p style="margin:0;color:var(--fg)">${plainText}</p>
      </div>
      ${linkerAlertHtml}
      <div class="ps3-box">
        <strong>Recommended ACMG PS3 Functional Assay ${tipBtn("ps3", "Recommended PS3 Assay")}:</strong> ${esc(ps3)}
      </div>
      <details class="biophysics-details"${sciOpenAttr}>
        <summary>Biophysical &amp; Computational Metrics (3D distance, pLDDT, D<sub>3D</sub>, OpenMM &Delta;&Delta;E)</summary>
        <div class="detail-grid" style="margin-top:0.7rem">
          <div class="detail-stat"><span>AlphaMissense Score ${tipBtn("alphamissense", "AlphaMissense")}</span><strong>${amTag(am, amc)}</strong></div>
          <div class="detail-stat"><span>3D Dist to DNA / Zn<sup>2+</sup> ${tipBtn("dist45", "3D Distance")}</span><strong>${outsideCore ? "Outside ZF core" : `${dna.toFixed(2)} &Aring; / ${zn.toFixed(2)} &Aring;`}</strong></div>
          <div class="detail-stat"><span>AlphaFold pLDDT ${tipBtn("plddt", "AlphaFold pLDDT")}</span><strong>${plddt.toFixed(1)}</strong></div>
          <div class="detail-stat"><span>gnomAD v4.1 Allele Count ${tipBtn("gnomad", "gnomAD AC")}</span><strong>${inGn ? `${gnAc} (observed)` : "0 (absent)"}</strong></div>
          <div class="detail-stat"><span>3D Structural Damage (D<sub>3D</sub>) ${tipBtn("d3d", "D3D Score")}</span><strong>${d3d.toFixed(3)}</strong></div>
          <div class="detail-stat"><span>Benchmark Priority Score ${tipBtn("d3d", "Benchmark Priority")}</span><strong>${ceff.toFixed(1)}%</strong></div>
        </div>
        ${extraHtml}
      </details>
      <div class="disclaimer-inline">
        <strong>Research Use Only:</strong> Computational annotation supporting variant prioritization and PS3 assay selection; not a standalone diagnostic classification.
      </div>
    `;
    card.hidden = false;
    document.getElementById("close-detail-btn").addEventListener("click", () => {
      card.hidden = true;
    });
  }

  function renderAtlas() {
    const q = document.getElementById("atlas-search").value.trim().toLowerCase();
    const dom = document.getElementById("atlas-domain").value;
    const sub = document.getElementById("atlas-subset").value;
    const limit = Number(document.getElementById("atlas-limit").value);

    const filtered = atlasData.filter((r) => {
      const [resnum, vid, hgvsP, domain, snv, _pl, dna, zn, _d3d, _ceff, _am, amc, inGn] = r;
      if (dom !== "ALL" && domain !== dom) return false;
      if (sub === "SNV" && !snv) return false;
      if (sub === "GNOMAD" && !inGn) return false;
      if (sub === "AM_LP" && amc !== "LP") return false;
      if (sub === "DNA_CLOSE" && Math.min(dna, zn) > 4.5) return false;
      if (sub === "STRUCT_FILTER" && (Math.min(dna, zn) > 4.5 || _pl < 70)) return false;
      if (q) {
        const hay = `${vid} ${hgvsP} ${resnum} ${domain}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    const shown = filtered.slice(0, limit);
    document.getElementById("atlas-count").textContent =
      `Showing ${shown.length.toLocaleString()} of ${filtered.length.toLocaleString()} matching substitutions (total atlas: ${atlasData.length.toLocaleString()}).`;

    const tbody = document.getElementById("atlas-tbody");
    const frag = document.createDocumentFragment();
    shown.forEach((r) => {
      const [resnum, vid, hgvsP, domain, _snv, _pl, dna, zn, _d3d, _ceff, am, amc, _inGn, gnAc, _gpos, ps3] = r;
      const tr = document.createElement("tr");
      tr.innerHTML = `
        <th scope="row">${esc(hgvsP)} <span style="color:var(--fg-muted);font-weight:400">(${esc(vid)})</span></th>
        <td data-value="${resnum}">${resnum}</td>
        <td>${esc(domain)}</td>
        <td data-value="${am ?? -1}">${amTag(am, amc)}</td>
        <td data-value="${dna}">${dna >= 90 ? "Outside core" : dna.toFixed(2)}</td>
        <td data-value="${zn}">${zn >= 90 ? "Outside core" : zn.toFixed(2)}</td>
        <td data-value="${gnAc}">${gnAc}</td>
        <td>${esc(ps3)}</td>
      `;
      tr.addEventListener("click", () => showVariantDetail(r));
      frag.appendChild(tr);
    });
    tbody.replaceChildren(frag);

    // Clear active sort header when filter changes
    for (const th of document.querySelectorAll("#atlas-table thead th")) {
      th.removeAttribute("aria-sort");
    }
    const exactMatch = q
      ? filtered.find((r) => r[1].toLowerCase() === q || r[2].toLowerCase() === q)
      : null;
    if (exactMatch) {
      showVariantDetail(exactMatch);
    } else if (filtered.length === 1) {
      showVariantDetail(filtered[0]);
    }
  }

  /* ========================================================================
   * 5. Tab 2: Enhancers, 1,452 AlphaGenome SNVs, Kitagawa & N=68 Registry
   * ====================================================================== */
  function renderEnhancersAndKitagawa() {
    const cardsEl = document.getElementById("enhancer-cards");
    cardsEl.innerHTML = summaryData.enhancers
      .map((e) => {
        const href = e.UCSC_Chrom ? ucscLink(e.UCSC_Chrom, e.UCSC_Pos, e.UCSC_Pad || 500) : ucscLink("chr3", 128483314, 400);
        return `
          <article class="enh-card">
            <span class="tag tag-violet">Peak AVI Phred: ${esc(e.Peak_AVI_Phred)}</span>
            <h3>${esc(e.Element_Name)}</h3>
            <p><strong>Coordinates:</strong> <code>${esc(e.GRCh38_Motif_Coords)}</code></p>
            <p><strong>Motif Grammar:</strong> ${esc(e.Motif_Topology)}</p>
            <p><strong>Predicted 1-bp Peak DNase (CD34+ CMP / Dermal LEC / SK-N-SH):</strong> ${esc(e.DNASE_CD34_CMP)} / ${esc(e.DNASE_Lymphatic_EC)} / ${esc(e.DNASE_SK_N_SH)}</p>
            <p><strong>Specificity:</strong> ${esc(e.Lineage_Specificity)}</p>
            <div style="margin-top:auto;padding-top:0.4rem">
              <a class="btn btn-secondary" target="_blank" rel="noopener" href="${href}">Open Locus in UCSC</a>
            </div>
          </article>`;
      })
      .join("");

    const kitBox = document.getElementById("kitagawa-box");
    const kitFeatured = summaryData.kitagawa.filter(
      (k) => k.Comparison.includes("PU1_18Gene") || k.Comparison.includes("PU1_Disjoint11")
    );
    kitBox.innerHTML = `
      <div class="kpi-grid" style="margin-top:0">
        ${kitFeatured
          .map(
            (k) => `
          <article class="kpi-card">
            <span class="kpi-label">${esc(k.Comparison)} &middot; ${esc(k.Weighting)}</span>
            <strong class="kpi-value">${esc(k.Composition_Share_Pct)}% comp / ${esc(k.Within_Lineage_Share_Pct)}% within</strong>
            <span class="kpi-note">Total &Delta;: ${esc(k.Total_Diff_log1p)} | Comp: ${esc(k.Composition_Term)} ${esc(k.Composition_95CI)} | Within: ${esc(k.Within_Lineage_Term)} ${esc(k.Within_Lineage_95CI)}</span>
          </article>`
          )
          .join("")}
      </div>`;
  }

  function renderSnvs() {
    const q = document.getElementById("snv-search").value.trim().toLowerCase();
    const win = document.getElementById("snv-window").value;
    const minAvi = Number(document.getElementById("snv-avi").value);

    const filtered = snvData.filter((s) => {
      if (win !== "ALL" && s.w !== win) return false;
      if (s.avi < minAvi) return false;
      if (q && !`${s.v} ${s.w} ${s.mod} ${s.pos}`.toLowerCase().includes(q)) return false;
      return true;
    });

    const shown = filtered.slice(0, 200);
    document.getElementById("snv-count").textContent =
      `Showing ${shown.length.toLocaleString()} of ${filtered.length.toLocaleString()} matching SNVs (total scanned: ${snvData.length.toLocaleString()}).`;

    const tbody = document.getElementById("snv-tbody");
    const frag = document.createDocumentFragment();
    shown.forEach((s) => {
      const tr = document.createElement("tr");
      const badgeCls = s.avi >= 30 ? "tag-red" : s.avi >= 20 ? "tag-violet" : "tag-teal";
      tr.innerHTML = `
        <th scope="row"><a target="_blank" rel="noopener" href="${ucscLink("chr3", s.pos, 35)}">${esc(s.v)}</a></th>
        <td>${esc(s.w)}</td>
        <td data-value="${s.pos}">${s.pos.toLocaleString()}</td>
        <td data-value="${s.avi}"><span class="tag ${badgeCls}">${s.avi.toFixed(2)}</span></td>
        <td>${esc(s.mod)}</td>
        <td data-value="${s.imp}">${s.imp.toFixed(3)}</td>
      `;
      frag.appendChild(tr);
    });
    tbody.replaceChildren(frag);
  }

  function renderRegistry() {
    const q = document.getElementById("reg-search").value.trim().toLowerCase();
    const filtered = registryData.filter((r) => {
      if (!q) return true;
      return `${r.case_id} ${r.hgvs_c} ${r.hgvs_p} ${r.group} ${r.subcat} ${r.clinvar_id}`.toLowerCase().includes(q);
    });

    const tbody = document.getElementById("reg-tbody");
    const frag = document.createDocumentFragment();
    filtered.forEach((r) => {
      const cls = r.group.includes("gnomAD")
        ? "tag-teal"
        : r.group.includes("Somatic")
        ? "tag-amber"
        : r.group.includes("Regulatory")
        ? "tag-violet"
        : "tag-red";
      const tr = document.createElement("tr");
      tr.innerHTML = `
        <th scope="row">${esc(r.case_id)}</th>
        <td><code>${esc(r.hgvs_c)}</code> (${esc(r.hgvs_p)})</td>
        <td><span class="tag ${cls}">${esc(r.group.replaceAll("_", " "))}</span></td>
        <td>${esc(r.clinvar_id || "Literature/gnomAD")}</td>
        <td data-value="${r.am ?? -1}">${r.am !== null && r.am !== undefined ? Number(r.am).toFixed(4) : "N/A"}</td>
        <td data-value="${r.oof_c_eff}">${Number(r.oof_c_eff).toFixed(1)}%</td>
        <td><a target="_blank" rel="noopener" href="${ucscLink(r.chrom, r.start1, 40)}">UCSC</a></td>
      `;
      frag.appendChild(tr);
    });
    tbody.replaceChildren(frag);
  }

  /* ========================================================================
   * 6. Tab 3: Interactive 3Dmol.js Structure Viewer & Energetics Matrix
   * ====================================================================== */
  function renderEnergeticsTable() {
    const tbody = document.getElementById("energ-tbody");
    const frag = document.createDocumentFragment();
    summaryData.energetics.forEach((e) => {
      const label = e["Variant (HGVS)"] || "";
      const shortKey = label.includes("HIP") ? `${label.split(" ")[0]}_HIP` : label.split(" ")[0];
      const emb = embergerByVar.get(shortKey);
      const tr = document.createElement("tr");
      tr.innerHTML = `
        <th scope="row">${esc(e["Variant (HGVS)"])}</th>
        <td>${esc(e.Domain)}</td>
        <td>${esc(e["Explicit Zn(CYM)₄²⁻ ΔΔE 4HCA / 4HC7 (kcal/mol)"])}</td>
        <td>${esc(e["Neutral Cys-SH Control ΔΔE 4HCA / 4HC7 (kcal/mol)"])}</td>
        <td>${esc(e["4HCA Local DNA Contacts (<4.0 Å) Explicit Zn / Cys-SH"])}</td>
        <td>${esc(emb ? emb.Clinical_Context : "See Table S8D")}</td>
      `;
      frag.appendChild(tr);
    });
    tbody.replaceChildren(frag);
  }

  function updateStructureSidebar(key, resnum, pdbFile) {
    const side = document.getElementById("structure-metrics");
    const cleanKey = key.replace("_4HC7", "");
    const energ = energeticsByVar.get(cleanKey);
    const emb = embergerByVar.get(cleanKey);

    if (key.startsWith("WT")) {
      side.innerHTML = `
        <h3>${key === "WT_4HCA" ? "4HCA Palindromic DNA Wild-Type" : "4HC7 Single-Site DNA Wild-Type"}</h3>
        <dl class="metrics-list">
          <div><dt>Human GATA2 Span</dt><dd>${key === "WT_4HCA" ? "aa 291-400 (includes Arg398)" : "aa 291-397 (ends before Arg398)"}</dd></div>
          <div><dt>Metal Parameterization</dt><dd>Explicit Zn<sup>2+</sup> coordinated by four deprotonated CYM thiolates per finger</dd></div>
          <div><dt>Domain Color Key</dt><dd>ZF1 amber &middot; Linker violet &middot; ZF2 crimson &middot; Basic C-Tail rose &middot; Zn<sup>2+</sup> teal spheres &middot; DNA slate-blue</dd></div>
          <div><dt>PDB File</dt><dd><code>${esc(pdbFile)}</code></dd></div>
        </dl>`;
      return;
    }

    side.innerHTML = `
      <h3>${esc(energ ? energ["Variant (HGVS)"] : cleanKey)} (Residue ${resnum})</h3>
      <dl class="metrics-list">
        <div><dt>Domain ${tipBtn("domains", "GATA2 Domain")}</dt><dd>${esc(energ ? energ.Domain : "GATA2 Zinc Finger Core")}</dd></div>
        <div><dt>Explicit Zn(CYM)<sub>4</sub><sup>2-</sup> &Delta;&Delta;E (4HCA / 4HC7) ${tipBtn("dde", "Explicit Zn ddE")}</dt><dd>${esc(energ ? energ["Explicit Zn(CYM)₄²⁻ ΔΔE 4HCA / 4HC7 (kcal/mol)"] : "N/A")} kcal/mol</dd></div>
        <div><dt>Neutral Cys-SH Control &Delta;&Delta;E (4HCA / 4HC7) ${tipBtn("zinc", "Neutral Cys-SH Control")}</dt><dd>${esc(energ ? energ["Neutral Cys-SH Control ΔΔE 4HCA / 4HC7 (kcal/mol)"] : "N/A")} kcal/mol</dd></div>
        <div><dt>4HCA DNA Contacts (&lt;4.0 &Aring;) ${tipBtn("pdb", "4HCA DNA Contacts")}</dt><dd>${esc(energ ? energ["4HCA Local DNA Contacts (<4.0 Å) Explicit Zn / Cys-SH"] : "N/A")}</dd></div>
        <div><dt>Charge / Mechanism Class</dt><dd>${esc(emb ? emb.Variant_and_Charge_Class : "Direct structural complex")}</dd></div>
        <div><dt>Clinical Context</dt><dd>${esc(emb ? emb.Clinical_Context : "See Table S8D")}</dd></div>
      </dl>
      <p class="disclaimer-inline">Research Use Only. Static &Delta;&Delta;E values are not clinical severity scores. <a href="science-guide.html#section-dde">Theory &rarr;</a></p>`;
  }

  async function loadSelectedStructure() {
    const sel = document.getElementById("pdb-select").value;
    const [pdbFile, resStr, key] = sel.split("|");
    currentSiteResnum = Number(resStr);
    document.getElementById("btn-download-pdb").href = `webapp/pdb/${pdbFile}`;
    updateStructureSidebar(key, currentSiteResnum, pdbFile);

    const status = document.getElementById("mol-status");
    const container = document.getElementById("mol-viewer");

    if (typeof window.$3Dmol === "undefined") {
      status.textContent = "3Dmol.js library unavailable offline; download the PDB file directly using the button above.";
      return;
    }

    status.textContent = `Loading ${pdbFile}...`;
    try {
      const resp = await fetch(`webapp/pdb/${pdbFile}`);
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const pdbText = await resp.text();

      if (!molViewer) {
        molViewer = window.$3Dmol.createViewer(container, { backgroundColor: "#161b22" });
      }
      molViewer.clear();
      molViewer.addModel(pdbText, "pdb");

      // Style DNA chains B and C (neutral editorial slate)
      molViewer.setStyle({ chain: ["B", "C"] }, { cartoon: { color: "#7a8694", thickness: 0.35 }, stick: { color: "#a0acb8", radius: 0.12 } });
      // Style GATA2 protein domains on chain A (NEJM / Okabe-Ito colorblind-safe palette)
      molViewer.setStyle({ chain: "A", resi: "291-322" }, { cartoon: { color: "#d48a29" } });
      molViewer.setStyle({ chain: "A", resi: "323-348" }, { cartoon: { color: "#9b7bb5" } });
      molViewer.setStyle({ chain: "A", resi: "349-388" }, { cartoon: { color: "#ce4b38" } });
      molViewer.setStyle({ chain: "A", resi: "389-404" }, { cartoon: { color: "#c46d8a" } });
      // Highlight coordinated Cys4 cysteines (ZF1: 295,298,316,319; ZF2: 349,352,370,373) and Zn ions
      molViewer.addStyle({ chain: "A", resi: [295, 298, 316, 319, 349, 352, 370, 373] }, { stick: { color: "#6ba3d6", radius: 0.18 } });
      molViewer.setStyle({ resn: "ZN" }, { sphere: { color: "#4c8cc4", radius: 0.9 } });
      // Highlight selected variant site in warm matte gold sticks + label
      molViewer.addStyle({ chain: "A", resi: currentSiteResnum }, { stick: { color: "#e6b422", radius: 0.28 } });
      molViewer.addLabel(`${key} (aa ${currentSiteResnum})`, {
        position: { chain: "A", resi: currentSiteResnum, atom: "CA" },
        backgroundColor: "#161b22",
        borderColor: "#e6b422",
        fontColor: "#e6b422",
        fontSize: 12,
      });

      molViewer.zoomTo();
      molViewer.render();
      status.textContent = `Loaded ${pdbFile}. Drag to rotate, scroll to zoom; gold sticks mark residue ${currentSiteResnum}.`;
    } catch (err) {
      status.textContent = `Could not load ${pdbFile}: ${err.message}`;
    }
  }

  function applyUrlParams() {
    const params = new URLSearchParams(window.location.search);
    const tabParam = params.get("tab");
    const variantParam = params.get("variant");

    const tabMap = {
      atlas: "tab-atlas",
      enhancers: "tab-enhancers",
      structure: "tab-structure",
      ucsc: "tab-ucsc",
      guide: "tab-guide"
    };
    if (tabParam && tabMap[tabParam] && activateTabFn) {
      activateTabFn(tabMap[tabParam]);
    }
    if (variantParam) {
      if (activateTabFn) activateTabFn("tab-atlas");
      document.getElementById("atlas-search").value = variantParam;
      document.getElementById("atlas-domain").value = "ALL";
      document.getElementById("atlas-subset").value = "ALL";
      renderAtlas();
    }
  }

  /* ========================================================================
   * 7. Boot & Event Wiring
   * ====================================================================== */
  async function boot() {
    initTheme();
    initTabs();
    initTooltips();
    initViewMode();
    initSortableTable("atlas-table", "atlas-sort-status");
    initSortableTable("snv-table", "snv-sort-status");
    initSortableTable("reg-table", "reg-sort-status");

    // In-app walkthrough jump buttons (Guide tab)
    document.querySelectorAll("[data-jump-variant]").forEach((btn) => {
      btn.addEventListener("click", () => {
        if (activateTabFn) activateTabFn("tab-atlas");
        document.getElementById("atlas-search").value = btn.dataset.jumpVariant;
        document.getElementById("atlas-domain").value = "ALL";
        document.getElementById("atlas-subset").value = "ALL";
        renderAtlas();
        document.getElementById("variant-detail-card").scrollIntoView({ behavior: "smooth", block: "nearest" });
      });
    });
    document.querySelectorAll("[data-jump-tab]").forEach((btn) => {
      btn.addEventListener("click", () => {
        if (activateTabFn) activateTabFn(btn.dataset.jumpTab);
        document.querySelector(".tabs-shell").scrollIntoView({ behavior: "smooth", block: "start" });
      });
    });

    // Copy Hub URL button
    document.getElementById("copy-hub-btn").addEventListener("click", async () => {
      const inp = document.getElementById("hub-url-input");
      const fb = document.getElementById("copy-feedback");
      try {
        await navigator.clipboard.writeText(inp.value);
        fb.textContent = "Hub URL copied to clipboard.";
      } catch {
        inp.select();
        fb.textContent = "Selected URL for manual copy.";
      }
    });

    // Presets
    document.querySelectorAll(".chip[data-preset]").forEach((chip) => {
      chip.addEventListener("click", () => {
        document.getElementById("atlas-search").value = chip.dataset.preset;
        document.getElementById("atlas-domain").value = "ALL";
        document.getElementById("atlas-subset").value = "ALL";
        renderAtlas();
      });
    });

    // Filter listeners
    ["atlas-search", "atlas-domain", "atlas-subset", "atlas-limit"].forEach((id) => {
      document.getElementById(id).addEventListener("input", renderAtlas);
      document.getElementById(id).addEventListener("change", renderAtlas);
    });
    ["snv-search", "snv-window", "snv-avi"].forEach((id) => {
      document.getElementById(id).addEventListener("input", renderSnvs);
      document.getElementById(id).addEventListener("change", renderSnvs);
    });
    document.getElementById("reg-search").addEventListener("input", renderRegistry);

    // 3D viewer controls
    document.getElementById("pdb-select").addEventListener("change", () => {
      viewerInitialized = true;
      loadSelectedStructure();
    });
    document.getElementById("btn-zoom-site").addEventListener("click", () => {
      if (molViewer) {
        molViewer.zoomTo({ chain: "A", resi: currentSiteResnum }, 500);
      }
    });
    document.getElementById("btn-reset-view").addEventListener("click", () => {
      if (molViewer) {
        molViewer.zoomTo({}, 500);
      }
    });

    // Load all compact static JSON datasets in parallel
    try {
      const [atlasRes, snvRes, regRes, sumRes] = await Promise.all([
        fetch("webapp/data/atlas_9120.json").then((r) => r.json()),
        fetch("webapp/data/snv_1452.json").then((r) => r.json()),
        fetch("webapp/data/registry_68.json").then((r) => r.json()),
        fetch("webapp/data/summary_tables.json").then((r) => r.json()),
      ]);

      atlasData = atlasRes.rows || [];
      snvData = snvRes || [];
      registryData = regRes || [];
      summaryData = sumRes || summaryData;

      summaryData.energetics.forEach((e) => {
        const label = e["Variant (HGVS)"] || "";
        const key = label.includes("HIP") ? `${label.split(" ")[0]}_HIP` : label.split(" ")[0];
        energeticsByVar.set(key, e);
      });
      summaryData.emberger.forEach((e) => {
        const raw = (e.Substitution || e.Variant || "").replace(/^p\./, "").trim();
        const sk = raw.includes("HIP") ? `${raw.split(" ")[0]}_HIP` : raw.split(" ")[0];
        if (sk) embergerByVar.set(sk, e);
      });

      renderAtlas();
      renderEnhancersAndKitagawa();
      renderSnvs();
      renderRegistry();
      renderEnergeticsTable();
      applyUrlParams();
    } catch (err) {
      document.getElementById("atlas-count").textContent = `Data loading error: ${err.message}`;
    }
  }

  document.addEventListener("DOMContentLoaded", boot);
})();
