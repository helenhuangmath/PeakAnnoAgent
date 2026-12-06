/* PeakAnnoAgent pathway explorer: interactive top-term chart, pathway network and gene-pathway map.
   No dependencies. Used by the web run page (data from /api/runs/<id>/explore/<E>) and by the
   self-contained HTML report (data inlined as JSON).

   PeakExplore.mount(container, data, opts)
     data  = {enrichment: [{method, group, term, padj, count, genes}], networks: {key: {nodes, edges}}}
     opts  = {onGene(symbol) -> void (optional), geneInfo(symbol) -> Promise<object> (optional), title}
*/
(function () {
  const NS = "http://www.w3.org/2000/svg";
  const PALETTE = ["#18bc9c", "#3498db", "#e74c3c", "#f39c12", "#9b59b6", "#2c3e50", "#1abc9c", "#e67e22", "#34495e", "#16a085", "#c0392b", "#8e44ad"];
  const esc = (s) => String(s == null ? "" : s).replace(/[&<>"']/g, (c) => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
  const el = (tag, attrs, ...kids) => {
    const e = tag.startsWith("svg:") ? document.createElementNS(NS, tag.slice(4)) : document.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (k === "text") e.textContent = v;
      else if (k === "html") e.innerHTML = v;
      else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
      else if (v !== null && v !== undefined) e.setAttribute(k, v);
    }
    kids.forEach((k) => k && e.appendChild(typeof k === "string" ? document.createTextNode(k) : k));
    return e;
  };
  const genesOf = (s) => String(s || "").split(/[;,\s]+/).map((g) => g.trim()).filter(Boolean);
  const nlog = (p) => { const v = parseFloat(p); return isNaN(v) ? 0 : v <= 0 ? 320 : -Math.log10(v); };   // padj 0 (underflow) is the strongest, not the weakest
  const fmtP = (p) => { const v = parseFloat(p); return isNaN(v) ? "" : (v < 1e-3 ? v.toExponential(2) : v.toFixed(3)); };
  const download = (name, text, mime) => {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([text], {type: mime || "text/plain"}));
    a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 100);
  };
  function svgText(svg) {
    const c = svg.cloneNode(true);
    c.setAttribute("xmlns", NS);
    c.querySelectorAll("*").forEach((n) => { n.removeAttribute("class"); });
    return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(c);
  }
  function svgToPng(svg, name) {
    const w = +svg.getAttribute("width"), h = +svg.getAttribute("height");
    const img = new Image();
    img.onload = () => {
      const cv = document.createElement("canvas"); cv.width = w * 2; cv.height = h * 2;
      const ctx = cv.getContext("2d"); ctx.scale(2, 2); ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, w, h); ctx.drawImage(img, 0, 0);
      cv.toBlob((b) => { const a = document.createElement("a"); a.href = URL.createObjectURL(b); a.download = name; a.click(); }, "image/png");
    };
    img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svgText(svg));
  }
  // Inline the few styles the SVG needs so downloads look like the page.
  const SVG_STYLE = "text{font-family:Lato,Helvetica,Arial,sans-serif;fill:#2c3e50}.axis line,.axis path{stroke:#dce4ec}.bar:hover{opacity:.8}.node{cursor:pointer}.edge{stroke:#95a5a6;stroke-opacity:.5}";

  // ------------------------------------------------------------------ force layout (Fruchterman-Reingold, deterministic)
  function layout(nodes, edges, w, h, iters, o) {
    o = Object.assign({k: 0.45, gravity: 0.1, pull: 0.4}, o || {});
    const n = nodes.length; if (!n) return nodes;
    const idx = new Map(nodes.map((d, i) => [d.id, i]));
    let seed = 7; const rnd = () => (seed = (seed * 9301 + 49297) % 233280) / 233280;
    nodes.forEach((d, i) => { const a = 2 * Math.PI * i / n; const rr = 0.25 + 0.6 * rnd(); d.x = w / 2 + (w / 2.6) * rr * Math.cos(a); d.y = h / 2 + (h / 2.6) * rr * Math.sin(a); });
    const links = edges.map((e) => [idx.get(e.source), idx.get(e.target), e.weight || 1]).filter((l) => l[0] !== undefined && l[1] !== undefined && l[0] !== l[1]);
    const k = Math.sqrt((w * h) / n) * o.k;
    const total = iters || 300;
    const dx = new Float64Array(n), dy = new Float64Array(n);
    for (let t = 0; t < total; t++) {
      const temp = Math.max(1, (w / 8) * (1 - t / total));
      dx.fill(0); dy.fill(0);
      for (let i = 0; i < n; i++) {
        const a = nodes[i];
        for (let j = i + 1; j < n; j++) {
          const b = nodes[j];
          let ddx = a.x - b.x, ddy = a.y - b.y; let d = Math.sqrt(ddx * ddx + ddy * ddy) || 0.01;
          const min = (a.space || a.r) + (b.space || b.r) + 6;   // never overlap
          const f = (k * k) / d * (d < min ? 3 : 1);
          ddx /= d; ddy /= d;
          dx[i] += ddx * f; dy[i] += ddy * f; dx[j] -= ddx * f; dy[j] -= ddy * f;
        }
      }
      for (const [i, j, wgt] of links) {
        const a = nodes[i], b = nodes[j];
        let ddx = b.x - a.x, ddy = b.y - a.y; const d = Math.sqrt(ddx * ddx + ddy * ddy) || 0.01;
        const f = (d * d) / k * (o.pull + Math.min(1, wgt));
        ddx /= d; ddy /= d;
        dx[i] += ddx * f; dy[i] += ddy * f; dx[j] -= ddx * f; dy[j] -= ddy * f;
      }
      for (let i = 0; i < n; i++) {
        const a = nodes[i]; if (a.fixed) continue;
        // gravity keeps disconnected pieces on the canvas
        const gx = w / 2 - a.x, gy = h / 2 - a.y; const gd = Math.sqrt(gx * gx + gy * gy) || 0.01;
        dx[i] += gx * o.gravity * (a.kind === "gene" ? 0.5 : 1); dy[i] += gy * o.gravity * (a.kind === "gene" ? 0.5 : 1);
        const len = Math.sqrt(dx[i] * dx[i] + dy[i] * dy[i]) || 0.01;
        const step = Math.min(len, temp);
        a.x = Math.max(a.r + 4, Math.min(w - a.r - 4, a.x + dx[i] / len * step));
        a.y = Math.max(a.r + 14, Math.min(h - a.r - 16, a.y + dy[i] / len * step));
      }
    }
    return nodes;
  }

  // Readable term name (the server sends `label`; older runs only have the raw id).
  const nameOf = (r) => (r && (r.label || r.term)) || "";
  // Wrap on spaces to `width` characters; words are never cut and no line is dropped.
  function wrapText(t, width) {
    const lines = [];
    String(t).split(/\s+/).forEach((w) => { const l = lines.length ? lines[lines.length - 1] : null; if (l !== null && (l + " " + w).length <= width) lines[lines.length - 1] = l + " " + w; else lines.push(w); });
    return lines;
  }
  // Collections by their usual names (the tables use short keys).
  const COLLECTIONS = {go_bp: "GO Biological Process", go_mf: "GO Molecular Function", go_cc: "GO Cellular Component",
    kegg: "KEGG", hallmark: "Hallmark", reactome: "Reactome", wikipathways: "WikiPathways", custom: "Custom signatures"};
  let collName = (m) => COLLECTIONS[String(m).toLowerCase()] || String(m);
  const SORTS = {padj: "significance", count: "gene count", ratio: "gene ratio"};
  const HALO = "paint-order:stroke;stroke:#fff;stroke-width:3px;stroke-linejoin:round";
  // Push labelled boxes apart ({x, y, hw, up, down} in px) until none overlap.
  function separate(boxes, pad, w, h) {
    for (let it = 0; it < 300; it++) {
      let moved = false;
      for (let i = 0; i < boxes.length; i++) for (let j = i + 1; j < boxes.length; j++) {
        const a = boxes[i], b = boxes[j];
        const dx = b.x - a.x, dy = (b.y + (b.down - b.up) / 2) - (a.y + (a.down - a.up) / 2);
        const ox = a.hw + b.hw + pad - Math.abs(dx), oy = (a.up + a.down + b.up + b.down) / 2 + pad - Math.abs(dy);
        if (ox > 0 && oy > 0) {
          if (ox < oy * 1.6) { const sg = dx >= 0 ? 1 : -1; a.x -= sg * (ox / 2 + 0.5); b.x += sg * (ox / 2 + 0.5); }
          else { const sg = dy >= 0 ? 1 : -1; a.y -= sg * (oy / 2 + 0.5); b.y += sg * (oy / 2 + 0.5); }
          moved = true;
        }
      }
      if (w) boxes.forEach((b) => { b.x = Math.max(b.hw + 4, Math.min(w - b.hw - 4, b.x)); b.y = Math.max(b.up + 4, Math.min(h - b.down - 4, b.y)); });
      if (!moved) break;
    }
  }

  // ------------------------------------------------------------------ the explorer
  function mount(root, data, opts) {
    opts = opts || {};
    root.classList.add("explore");
    const enrich = (data.enrichment || []).map((r) => ({...r, genes_list: genesOf(r.genes), score: nlog(r.padj)}));
    const networks = data.networks || {};
    if (data.collections) collName = (m) => data.collections[String(m).toLowerCase()] || COLLECTIONS[String(m).toLowerCase()] || String(m);
    if (!enrich.length && !Object.keys(networks).length) { root.innerHTML = '<p class="muted">No pathway data to explore.</p>'; return; }
    const methods = [...new Set(enrich.map((r) => r.method))];
    const groups = [...new Set(enrich.map((r) => r.group))];
    const state = {view: opts.view || "terms", method: methods[0] || Object.keys(networks)[0], group: groups.includes("all") ? "all" : groups[0], top: 20, sort: "padj", query: "", sigOnly: true, selected: null, gene: null};
    // The table holds every tested term: only those at or below the run's cutoff count as enriched.
    const cutoff = +data.padj_cutoff > 0 ? +data.padj_cutoff : 0.05;
    const isSig = (r) => { const v = parseFloat(r.padj); return !isNaN(v) && v <= cutoff; };
    const GROUP_COLOUR = {promoter: "#e74c3c", distal: "#3498db"}, GROUP_DEFAULT = "#18bc9c", NOT_SIG = "#c8d0d4";

    // toolbar
    const tabs = el("div", {class: "ex-tabs"});
    const views = [["terms", "Top terms"], ["network", "Pathway network"], ["genes", "Gene–pathway map"]];
    const sel = (name, values, labelFn) => el("select", {onchange: (e) => { state[name] = e.target.value; render(); }},
      ...values.map((v) => el("option", {value: v, text: labelFn ? labelFn(v) : v, selected: String(state[name]) === String(v) ? "selected" : null})));
    const controls = el("div", {class: "ex-controls"});
    const stage = el("div", {class: "ex-stage"});
    const panel = el("aside", {class: "ex-panel"});
    const dl = el("div", {class: "ex-dl"});
    const tipBox = el("div", {class: "ex-tip", style: "display:none"});
    root.append(el("div", {class: "ex-head"}, tabs, dl), controls, el("div", {class: "ex-body"}, stage, panel), tipBox);
    // Hover card that follows the pointer (native SVG titles appear late and cannot be styled).
    function tip(node, html) {
      node.addEventListener("pointerenter", () => { tipBox.innerHTML = html(); tipBox.style.display = "block"; });
      node.addEventListener("pointermove", (e) => {
        const w = tipBox.offsetWidth, h = tipBox.offsetHeight;
        tipBox.style.left = Math.max(4, Math.min(e.clientX + 14, window.innerWidth - w - 8)) + "px";
        tipBox.style.top = (e.clientY + 18 + h > window.innerHeight ? Math.max(4, e.clientY - h - 10) : e.clientY + 18) + "px";
      });
      const hide = () => { tipBox.style.display = "none"; };
      node.addEventListener("pointerleave", hide); node.addEventListener("pointerdown", hide);
    }
    const ratioOf = (r) => { const m = /^\s*(\d+)\s*\/\s*(\d+)/.exec(r.gene_ratio || ""); return m && +m[2] ? +m[1] / +m[2] : 0; };
    const nGenes = (r) => +r.count || (r.genes_list || genesOf(r.genes)).length;
    const termTip = (r, extra) => () => {
      const genes = r.genes_list || genesOf(r.genes);
      return `<b>${esc(nameOf(r))}</b><br>${extra ? esc(extra) + "<br>" : ""}padj ${esc(fmtP(r.padj))} · ${nGenes(r)} gene${nGenes(r) === 1 ? "" : "s"}${r.gene_ratio ? " · ratio " + esc(r.gene_ratio) : ""}` +
        (genes.length ? `<br><span class="ex-tipgenes">${esc(genes.slice(0, 14).join(", "))}${genes.length > 14 ? ` … +${genes.length - 14}` : ""}</span>` : "");
    };

    function toolbar() {
      tabs.innerHTML = "";
      views.forEach(([k, label]) => {
        if (k === "network" && !Object.keys(networks).length) return;
        tabs.appendChild(el("button", {type: "button", class: "ex-tab" + (state.view === k ? " on" : ""), text: label, onclick: () => { state.view = k; render(); }}));
      });
      controls.innerHTML = "";
      const keys = state.view === "network" ? Object.keys(networks) : methods;
      if (!keys.includes(state.method)) state.method = keys[0];
      // One button per collection, each with its number of significant terms.
      const pills = el("div", {class: "ex-pills", role: "group", "aria-label": "Gene-set collection"});
      keys.forEach((m) => {
        const n = nSignificant(m);
        pills.append(el("button", {type: "button", class: "ex-pill" + (state.method === m ? " on" : "") + (n ? "" : " none"),
          title: `${collName(m)}: ${n} significant term${n === 1 ? "" : "s"} (padj ≤ ${cutoff})`,
          onclick: () => { state.method = m; state.selected = null; render(); }}, collName(m), el("span", {class: "ex-n", text: String(n)})));
      });
      controls.append(pills);
      if (state.view !== "network") {
        const opts2 = el("div", {class: "ex-opts"});
        if (groups.length > 1) opts2.append(el("label", {}, "Peaks ", sel("group", groups)));
        opts2.append(el("label", {}, "Show ", sel("top", [10, 20, 30, 50], (v) => `top ${v}`)));
        opts2.append(el("label", {}, "Sort by ", sel("sort", Object.keys(SORTS), (v) => SORTS[v])));
        opts2.append(el("label", {title: `Untick to also see terms above the cutoff (drawn in grey).`},
          el("input", {type: "checkbox", checked: state.sigOnly ? "checked" : null, onchange: (e) => { state.sigOnly = e.target.checked; render(); }}), ` significant only (padj ≤ ${cutoff})`));
        opts2.append(el("input", {type: "search", class: "ex-find", placeholder: "Find a term or gene…", "aria-label": "Find a term or gene", value: state.query,
          oninput: (e) => { state.query = e.target.value.trim().toLowerCase(); draw(); }}));
        controls.append(opts2);
      }
      dl.innerHTML = "";
      const svg = () => stage.querySelector("svg");
      const name = `${(opts.title || "pathways").replace(/\W+/g, "_")}_${state.view}_${String(state.method).replace(/\W+/g, "_")}`;
      dl.append(el("span", {class: "muted small", text: "Download"}),
        el("button", {type: "button", class: "ex-link", text: "SVG", onclick: () => svg() && download(name + ".svg", svgText(svg()), "image/svg+xml")}),
        el("button", {type: "button", class: "ex-link", text: "PNG", onclick: () => svg() && svgToPng(svg(), name + ".png")}),
        el("button", {type: "button", class: "ex-link", text: "TSV", onclick: () => download(name + ".tsv", currentTsv(), "text/tab-separated-values")}));
    }

    function pool() {
      return enrich.filter((r) => r.method === state.method && (groups.length < 2 || r.group === state.group)).sort((a, b) => b.score - a.score);
    }
    function matches(r) {
      const q = state.query;
      if (!q) return true;
      return nameOf(r).toLowerCase().includes(q) || String(r.term).toLowerCase().includes(q) ||
        r.genes_list.some((g) => g.toLowerCase() === q || (q.length >= 3 && g.toLowerCase().startsWith(q)));
    }
    function rows() {
      const rs = pool().filter((r) => (!state.sigOnly || isSig(r)) && matches(r));
      if (state.sort === "count") rs.sort((a, b) => nGenes(b) - nGenes(a) || b.score - a.score);
      else if (state.sort === "ratio") rs.sort((a, b) => ratioOf(b) - ratioOf(a) || b.score - a.score);
      return rs.slice(0, +state.top);
    }
    // Number of significant terms of a collection for the peak group shown (counted over the whole table).
    function nSignificant(method) {
      method = method === undefined ? state.method : method;
      const k = `${method}|${state.group}`;
      if (data.n_significant && data.n_significant[k] !== undefined) return +data.n_significant[k];
      const own = enrich.filter((r) => r.method === method && (groups.length < 2 || r.group === state.group));
      return own.length ? own.filter(isSig).length : ((networks[method] || {}).nodes || []).length;
    }
    function emptyMessage() {
      const p = el("p", {class: "muted"});
      const sig = pool().filter((r) => !state.sigOnly || isSig(r));
      if (state.query && sig.length) p.append(`No ${state.sigOnly ? "significant " : ""}${collName(state.method)} term or gene matches “${state.query}”.`);
      else if (state.sigOnly && pool().length) {
        p.append(`No ${collName(state.method)} term passes padj ≤ ${cutoff} for this selection. `,
          el("button", {type: "button", class: "ex-link", text: "Show the best terms anyway (not significant)", onclick: () => { state.sigOnly = false; render(); }}));
      } else p.append("No terms for this selection.");
      return p;
    }
    function niceTicks(max, n) {
      const raw = max / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
      const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw - 1e-12);
      const out = [];
      for (let i = 0; i * step <= max + 1e-9; i++) out.push(+(i * step).toPrecision(6));
      return out;
    }
    function currentTsv() {
      if (state.view === "network") {
        const net = networks[state.method] || {nodes: []};
        return ["term\tmodule\tmodule_label\tpadj\tcount\tgenes", ...net.nodes.map((n) => [n.term, n.module, n.module_label, n.padj, n.count, n.genes].join("\t"))].join("\n");
      }
      return ["method\tgroup\tterm\tpadj\tcount\tgenes", ...rows().map((r) => [r.method, r.group, r.term, r.padj, r.count, r.genes_list.join(";")].join("\t"))].join("\n");
    }

    // --- gene panel
    function showTerm(t) {
      state.selected = t; state.gene = null;
      panel.innerHTML = "";
      if (!t) { panel.append(el("p", {class: "muted", text: "Click a bar, a node or a term to see its genes."})); return; }
      const genes = t.genes_list || genesOf(t.genes);
      panel.append(el("h4", {text: nameOf(t), title: t.term}),
        el("p", {class: "muted small", html: `${esc(collName(t.method || state.method))}${t.group ? " · " + esc(t.group) + " peaks" : ""}${t.module_label ? " · module: " + esc(t.module_title || t.module_label) : ""}<br>padj ${esc(fmtP(t.padj))} · ${genes.length} gene${genes.length === 1 ? "" : "s"}${t.gene_ratio ? " · ratio " + esc(t.gene_ratio) : ""}`}));
      const chips = el("div", {class: "ex-genes"});
      genes.forEach((g) => chips.append(el("button", {type: "button", class: "ex-gene", text: g, title: "gene details", onclick: () => showGene(g, t)})));
      panel.append(chips);
      panel.append(el("div", {class: "ex-actions"},
        el("button", {type: "button", class: "ex-link", text: "copy genes", onclick: () => navigator.clipboard && navigator.clipboard.writeText(genes.join("\n"))}),
        el("button", {type: "button", class: "ex-link", text: "genes.tsv", onclick: () => download(`${t.term.replace(/\W+/g, "_")}_genes.tsv`, "gene\n" + genes.join("\n"))})));
      // which other shown terms share these genes
      const others = rows().filter((r) => r !== t && r.term !== t.term).map((r) => [r, r.genes_list.filter((g) => genes.includes(g)).length]).filter((x) => x[1] > 0).sort((a, b) => b[1] - a[1]).slice(0, 6);
      if (others.length) panel.append(el("h5", {text: "Shares genes with"}), el("ul", {class: "ex-list"}, ...others.map(([r, n]) => el("li", {}, el("a", {href: "#", text: nameOf(r), onclick: (e) => { e.preventDefault(); showTerm(r); highlight(r); }}), ` (${n})`))));
    }
    async function showGene(g, fromTerm) {
      state.gene = g;
      const box = el("div", {class: "ex-geneinfo"}, el("b", {text: g}), " ");
      const inTerms = enrich.filter((r) => r.method === state.method && r.genes_list.includes(g)).map((r) => r.term);
      const uniq = [...new Set(inTerms)];
      box.append(el("span", {class: "muted small", text: `in ${uniq.length} ${collName(state.method)} term${uniq.length === 1 ? "" : "s"} of this run`}));
      if (opts.onGene) box.append(" ", el("a", {href: "#", class: "ex-link", text: "search this run →", onclick: (e) => { e.preventDefault(); opts.onGene(g); }}));
      const old = panel.querySelector(".ex-geneinfo"); if (old) old.remove();
      panel.insertBefore(box, panel.querySelector(".ex-genes").nextSibling);
      if (opts.geneInfo) {
        try {
          const d = await opts.geneInfo(g);
          if (d && d.found !== false) {
            const bits = [];
            if (d.peaks && d.peaks.length) bits.push(`${d.peaks.length} peak(s): ` + d.peaks.slice(0, 4).map((p) => `${p.PeakID || p.peak || ""} (${p.region_class || ""}${p.distance_to_tss !== undefined ? ", " + p.distance_to_tss + " bp" : ""})`).join("; "));
            if (d.rnaseq) bits.push(`RNA-seq ${d.rnaseq.direction || ""} log2FC ${d.rnaseq.log2FoldChange ?? d.rnaseq.log2fc ?? ""}`);
            if (d.control) bits.push("expected gene (positive control)");
            if (d.pathways && d.pathways.length) bits.push(`${d.pathways.length} pathway(s) in all collections`);
            if (bits.length) box.append(el("ul", {class: "ex-list small"}, ...bits.map((b) => el("li", {text: b}))));
          }
        } catch (e) { /* offline or no index */ }
      }
      uniq.filter((t) => !fromTerm || t !== fromTerm.term).slice(0, 8).forEach((t) => box.append(el("a", {href: "#", class: "ex-term", text: nameOf(enrich.find((x) => x.term === t)) || t, onclick: (e) => { e.preventDefault(); const r = enrich.find((x) => x.term === t && x.method === state.method); if (r) { showTerm(r); highlight(r); } }})));
    }
    function highlight(t) {
      stage.querySelectorAll(".sel").forEach((n) => n.classList.remove("sel"));
      if (!t) return;
      stage.querySelectorAll(`[data-term]`).forEach((n) => { if (n.dataset.term === t.term) n.classList.add("sel"); });
    }

    // --- views
    function drawTerms() {
      const rs = rows();
      stage.innerHTML = "";
      if (!rs.length) { stage.append(emptyMessage()); return; }
      // Sizes in px: term names 15, numbers 13. Long names wrap onto two lines and are never shortened
      // unless they need more than two.
      const FS = 15, NS_ = 13, CH = 0.53 * FS, ROW1 = 32, ROW2 = 46, TOP = 64, BOTTOM = 56, RIGHT = 70;
      const W = Math.max(640, Math.min(stage.clientWidth || 820, 1100));
      const longest = Math.max(...rs.map((r) => nameOf(r).length));
      const left = Math.round(Math.max(190, Math.min(longest * CH + 24, W * 0.46)));
      const perLine = Math.max(12, Math.floor((left - 20) / CH));
      const labels = rs.map((r) => {
        const lines = wrapText(nameOf(r), perLine);
        if (lines.length > 2) { lines.length = 2; lines[1] = lines[1].slice(0, perLine - 1).replace(/\s+$/, "") + "…"; }
        return lines;
      });
      const ys = []; let yy = TOP;
      labels.forEach((l) => { ys.push(yy); yy += l.length > 1 ? ROW2 : ROW1; });
      const H = yy + BOTTOM;
      const line = nlog(cutoff);
      const max = Math.max(...rs.map((r) => r.score), line * 1.5, 1);
      const colour = GROUP_COLOUR[state.group] || GROUP_DEFAULT;
      const x = (v) => left + (v / max) * (W - left - RIGHT);
      const svg = el("svg:svg", {width: W, height: H, viewBox: `0 0 ${W} ${H}`, class: "ex-svg"});
      svg.append(el("svg:style", {text: SVG_STYLE}));
      svg.append(el("svg:text", {x: 14, y: 26, "font-size": 17, "font-weight": 700, text: `${collName(state.method)}${groups.length > 1 ? " · " + state.group + " peaks" : ""}`}));
      niceTicks(max, 5).forEach((v) => {
        const px = x(v);
        svg.append(el("svg:line", {x1: px, x2: px, y1: TOP - 4, y2: yy + 4, stroke: "#e3e8ea"}));
        svg.append(el("svg:text", {x: px, y: yy + 22, "font-size": NS_, "text-anchor": "middle", fill: "#5d6d7e", text: String(v)}));
      });
      svg.append(el("svg:line", {x1: left, x2: left, y1: TOP - 4, y2: yy + 4, stroke: "#95a5a6"}));
      svg.append(el("svg:text", {x: left + (W - left - RIGHT) / 2, y: yy + 46, "font-size": 14, "text-anchor": "middle", text: "−log10 adjusted p-value"}));
      svg.append(el("svg:text", {x: W - 12, y: TOP - 12, "font-size": NS_, "text-anchor": "end", fill: "#5d6d7e", text: "genes"}));
      // the significance cutoff of the run
      svg.append(el("svg:line", {x1: x(line), x2: x(line), y1: TOP - 8, y2: yy + 4, stroke: "#2c3e50", "stroke-width": 1.2, "stroke-dasharray": "5 4"}));
      svg.append(el("svg:text", {x: x(line) + 5, y: TOP - 12, "font-size": NS_, fill: "#2c3e50", text: `padj ${cutoff}`}));
      rs.forEach((r, i) => {
        const y = ys[i], h = labels[i].length > 1 ? ROW2 : ROW1, mid = y + h / 2;
        const g = el("svg:g", {class: "bar node", "data-term": r.term, onclick: () => { showTerm(r); highlight(r); }});
        g.append(el("svg:rect", {x: 0, y, width: W, height: h, fill: "#fff", "fill-opacity": 0, style: "stroke:none"}));          // the whole row reacts
        const t = el("svg:text", {x: left - 10, y: mid + FS * 0.35 - (labels[i].length - 1) * FS * 0.56, "font-size": FS, "text-anchor": "end"});
        labels[i].forEach((l, k) => t.append(el("svg:tspan", {x: left - 10, dy: k ? FS * 1.12 : 0, text: l})));
        g.append(t);
        g.append(el("svg:rect", {x: left, y: mid - 10, width: Math.max(3, x(r.score) - left), height: 20, rx: 3, fill: isSig(r) ? (GROUP_COLOUR[r.group] || GROUP_DEFAULT) : NOT_SIG}));
        g.append(el("svg:text", {x: x(r.score) + 7, y: mid + NS_ * 0.36, "font-size": NS_, fill: "#5d6d7e", text: String(nGenes(r))}));
        tip(g, termTip(r));
        svg.append(g);
      });
      stage.append(svg);
      const nSig = nSignificant(), shownSig = rs.filter(isSig).length;
      const legend = el("div", {class: "ex-legend"},
        el("span", {}, el("i", {style: `background:${colour};border-radius:2px`}), ` ${groups.length > 1 ? state.group + " peaks, " : ""}padj ≤ ${cutoff}`));
      if (shownSig < rs.length) legend.append(el("span", {}, el("i", {style: `background:${NOT_SIG};border-radius:2px`}), " not significant"));
      legend.append(el("span", {text: `┆ dashed line: cutoff`}), el("span", {text: "number after a bar: genes of the term near peaks"}));
      stage.append(legend);
      stage.append(el("p", {class: "muted small", text: `${shownSig} of ${nSig} significant term${nSig === 1 ? "" : "s"} shown${state.query ? ` that match “${state.query}”` : ""}${shownSig < rs.length ? `, plus ${rs.length - shownSig} above the cutoff` : ""}, sorted by ${SORTS[state.sort]}. Click a bar to list its genes; hover for details.`}));
    }

    // Module colours and layout match the R figure (SimpNetworkViz style): when the node table carries
    // x/y (inches, y up) the modules keep their packed positions, each in a tinted outline.
    const NET_PALETTE = ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000",
      "#7E6148", "#B09C85", "#E18727", "#20854E", "#7876B1", "#6F99AD", "#EE4C97", "#0072B5", "#BC3C29", "#925E9F", "#FDAF91", "#AD002A"];
    const mixHex = (hex, to, a) => "#" + [1, 3, 5].map((i) => { const c = parseInt(hex.slice(i, i + 2), 16); return Math.round(c + (to - c) * a).toString(16).padStart(2, "0"); }).join("");
    function convexHull(pts) {
      const p = pts.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
      if (p.length < 3) return p;
      const cross = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
      const lo = [], up = [];
      for (const q of p) { while (lo.length >= 2 && cross(lo[lo.length - 2], lo[lo.length - 1], q) <= 0) lo.pop(); lo.push(q); }
      for (const q of p.slice().reverse()) { while (up.length >= 2 && cross(up[up.length - 2], up[up.length - 1], q) <= 0) up.pop(); up.push(q); }
      return lo.slice(0, -1).concat(up.slice(0, -1));
    }

    function drawNetwork() {
      const net = networks[state.method];
      stage.innerHTML = "";
      if (!net || !net.nodes || !net.nodes.length) { stage.append(el("p", {class: "muted", text: "No network for this collection."})); return; }
      const colours = (data.palette && data.palette.length) ? data.palette : NET_PALETTE;
      const maxC = Math.max(...net.nodes.map((n) => +n.count || 1));
      const nodes = net.nodes.map((n) => ({...n, id: n.term, genes_list: genesOf(n.genes), method: state.method}));
      const edges = (net.edges || []).map((e) => ({source: e.from, target: e.to, weight: +e.jaccard || 0.2}));
      const sizes = {};
      nodes.forEach((n) => { sizes[n.module] = (sizes[n.module] || 0) + 1; });
      const clustered = (n) => sizes[n.module] >= 2;
      // Modules with two or more terms get the palette colours in order, as in the PDF figure.
      const named = [...new Set(nodes.filter(clustered).map((n) => +n.module))].sort((x, y) => x - y);
      const color = (n) => clustered(n) ? colours[named.indexOf(+n.module) % colours.length] : "#BDBDBD";
      const fixed = nodes.every((n) => n.x !== undefined && n.x !== null && n.x !== "" && isFinite(+n.x) && isFinite(+n.y));
      const avail = Math.max(560, stage.clientWidth || 760);
      let W = Math.min(avail, 1100), H, FS = 14, TS = 16;
      if (fixed) {
        // The layout (inches) left room for 17 pt labels wrapped at 18 characters: draw at a scale that
        // keeps them readable (at least 12 px), and let the stage scroll sideways when it is wider.
        const xs = nodes.map((n) => +n.x), ys = nodes.map((n) => +n.y);
        const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
        const padX = 130, padTop = 110, padBot = 170;
        const sc = Math.max(62, Math.min((avail - 2 * padX) / Math.max(x1 - x0, 1e-6), 76));
        FS = 17 * sc / 72; TS = 21 * sc / 72;
        W = Math.round((x1 - x0) * sc + 2 * padX);
        H = Math.round((y1 - y0) * sc + padTop + padBot);
        nodes.forEach((n) => { n.x = padX + (+n.x - x0) * sc; n.y = padTop + (y1 - +n.y) * sc; n.r = sc * (0.1 + 0.14 * Math.sqrt((+n.count || 1) / maxC)); });
      } else {
        nodes.forEach((n) => { n.r = 5 + 11 * Math.sqrt((+n.count || 1) / maxC); });
        H = Math.max(420, Math.min(640, 160 + nodes.length * 12));
        layout(nodes, edges, W, H, 300, {k: 0.45, gravity: 0.1, pull: 0.4});
      }
      const LH = FS * 1.1;
      const svg = el("svg:svg", {width: W, height: H, viewBox: `0 0 ${W} ${H}`, class: "ex-svg ex-wide"});
      svg.append(el("svg:style", {text: SVG_STYLE}));
      const byId = new Map(nodes.map((n) => [n.id, n]));
      nodes.forEach((n) => { n.lines = wrapText(nameOf(n), 18); n.lw = Math.max(...n.lines.map((l) => l.length)) * 0.55 * FS / 2; });
      if (!fixed) {      // no precomputed positions: keep the labels apart here
        const boxes = nodes.map((n) => ({n, x: n.x, y: n.y, hw: Math.max(n.lw, n.r), up: n.r, down: n.r + 4 + n.lines.length * LH}));
        separate(boxes, 6, W, H);
        boxes.forEach((b) => { b.n.x = b.x; b.n.y = b.y; });
      }
      // Outlines and titles per module (only for the precomputed layout, where modules are apart).
      const mods = [...new Set(nodes.map((n) => String(n.module)))];
      const hg = el("svg:g");
      if (fixed) {
        mods.forEach((m) => {
          const ms = nodes.filter((n) => String(n.module) === m);
          if (ms.length < 2) return;
          const pts = [];
          ms.forEach((n) => { const w = Math.max(n.r, n.lw) + 8, bot = n.y + n.r + 6 + n.lines.length * LH; for (let a = 0; a < 16; a++) pts.push([n.x + (n.r + 10) * Math.cos(a * Math.PI / 8), n.y + (n.r + 10) * Math.sin(a * Math.PI / 8)]); pts.push([n.x - w, bot], [n.x + w, bot], [n.x - w, n.y - n.r], [n.x + w, n.y - n.r]); });
          const hull = convexHull(pts), base = color(ms[0]);
          hg.append(el("svg:polygon", {points: hull.map((q) => q.join(",")).join(" "), fill: mixHex(base, 255, 0.86), stroke: mixHex(base, 255, 0.25), "stroke-width": 1.4, "stroke-linejoin": "round"}));
          const top = Math.min(...hull.map((q) => q[1])), xs = hull.map((q) => q[0]);
          const span = Math.max(...xs) - Math.min(...xs);
          const rows = wrapText(`Module ${m}: ${ms[0].module_title || ms[0].module_label || ""}`, Math.max(24, Math.floor(span / (0.56 * TS))));
          const t = el("svg:text", {x: (Math.min(...xs) + Math.max(...xs)) / 2, y: top - 8 - (rows.length - 1) * TS * 1.1, "text-anchor": "middle", "font-size": TS, "font-weight": 700, style: `fill:${mixHex(base, 0, 0.35)}`});
          rows.forEach((l, i) => t.append(el("svg:tspan", {x: (Math.min(...xs) + Math.max(...xs)) / 2, dy: i ? TS * 1.1 : 0, text: l})));
          hg.append(t);
        });
      }
      svg.append(hg);
      const eg = el("svg:g");
      edges.forEach((e) => {
        const a = byId.get(e.source), b = byId.get(e.target);
        if (!a || !b) return;
        const within = String(a.module) === String(b.module);
        eg.append(el("svg:line", {class: "edge", x1: a.x, y1: a.y, x2: b.x, y2: b.y, "stroke-width": within ? 0.5 + 3 * e.weight : 0.6, style: within ? "" : "stroke-opacity:.25;stroke-dasharray:4 3", "data-a": a.id, "data-b": b.id}));
      });
      svg.append(eg);
      const ng = el("svg:g");
      nodes.forEach((n) => {
        const g = el("svg:g", {class: "node", "data-term": n.term, transform: `translate(${n.x},${n.y})`, onclick: () => { showTerm({...n, module_label: n.module_label}); highlight(n); }});
        tip(g, termTip(n, clustered(n) ? `Module ${n.module}: ${n.module_title || n.module_label || ""}` : "not in a module"));
        g.append(el("svg:circle", {r: n.r, fill: color(n), stroke: mixHex(color(n), 0, 0.3), "stroke-width": 0.8}));
        const t = el("svg:text", {y: n.r + FS, "font-size": FS, "text-anchor": "middle", style: HALO});
        n.lines.forEach((l, i) => t.append(el("svg:tspan", {x: 0, dy: i ? LH : 0, text: l})));
        g.append(t);
        drag(g, n, () => { g.setAttribute("transform", `translate(${n.x},${n.y})`); eg.querySelectorAll(`line[data-a="${CSS.escape(n.id)}"]`).forEach((l) => { l.setAttribute("x1", n.x); l.setAttribute("y1", n.y); }); eg.querySelectorAll(`line[data-b="${CSS.escape(n.id)}"]`).forEach((l) => { l.setAttribute("x2", n.x); l.setAttribute("y2", n.y); }); });
        ng.append(g);
      });
      svg.append(ng);
      stage.append(svg);
      const legend = el("div", {class: "ex-legend"});
      mods.forEach((m) => { const n0 = nodes.find((n) => String(n.module) === m) || {}; if (fixed && !clustered(n0)) return; legend.append(el("span", {}, el("i", {style: `background:${color(n0)}`}), ` Module ${m}: ${n0.module_title || n0.module_label || ""}`)); });
      stage.append(legend, el("p", {class: "muted small", text: "Nodes are pathways (size = genes, colour = module); edges link pathways that share genes (width = Jaccard; dashed lines join different modules). A module is a group of pathways that share genes, numbered by significance and named after its most significant pathway. Grey nodes share too few genes to join a module. Drag to rearrange, click for genes."}));
    }

    function drawGeneMap() {
      const rs = rows();
      stage.innerHTML = "";
      if (!rs.length) { stage.append(emptyMessage()); return; }
      const terms = rs.slice(0, Math.min(rs.length, 15));
      const colours = (data.palette && data.palette.length) ? data.palette : PALETTE;
      const geneCount = new Map();
      terms.forEach((t) => t.genes_list.forEach((g) => geneCount.set(g, (geneCount.get(g) || 0) + 1)));
      const genes = [...geneCount.keys()];
      const W = Math.max(640, Math.min(stage.clientWidth || 760, 1100)), H = Math.max(700, Math.min(1050, 500 + genes.length * 5 + terms.length * 16));
      const TFS = 15, TLH = TFS * 1.12, GFS = 12.5;
      const maxG = Math.max(1, ...terms.map((x) => x.genes_list.length));
      const nodes = [
        ...terms.map((t) => { const lines = wrapText(nameOf(t), 22); return {id: "T:" + t.term, kind: "term", data: t, r: 9 + 10 * Math.sqrt(t.genes_list.length / maxG), lines, hw: Math.max(...lines.map((l) => l.length)) * 0.56 * TFS / 2}; }),
        ...genes.map((g) => ({id: "G:" + g, kind: "gene", data: g, r: Math.min(9, 3 + 1.1 * geneCount.get(g)), lines: [g], hw: g.length * 0.56 * GFS / 2})),
      ];
      const edges = []; terms.forEach((t) => t.genes_list.forEach((g) => edges.push({source: "T:" + t.term, target: "G:" + g, weight: 0.05})));
      // Terms repel each other as far as their labels reach, so the names have room.
      nodes.forEach((n) => { n.space = n.kind === "term" ? Math.max(n.r, n.hw * 0.8) : n.r + 4; });
      layout(nodes, edges, W, H, 300, {k: 0.7, gravity: 0.06, pull: 0.08});
      const labelled = (n) => n.kind === "term" || geneCount.get(n.data) > 1 || genes.length <= 60;
      const boxes = nodes.filter(labelled).map((n) => { const fs = n.kind === "term" ? TLH : GFS * 1.1; return {n, x: n.x, y: n.y, hw: Math.max(n.hw, n.r) + 2, up: n.r, down: n.r + 3 + n.lines.length * fs}; });
      separate(boxes, 3, W, H);
      boxes.forEach((b) => { b.n.x = b.x; b.n.y = b.y; });
      const svg = el("svg:svg", {width: W, height: H, viewBox: `0 0 ${W} ${H}`, class: "ex-svg"});
      svg.append(el("svg:style", {text: SVG_STYLE}));
      const byId = new Map(nodes.map((n) => [n.id, n]));
      const eg = el("svg:g");
      edges.forEach((e) => { const a = byId.get(e.source), b = byId.get(e.target); eg.append(el("svg:line", {class: "edge", x1: a.x, y1: a.y, x2: b.x, y2: b.y, "stroke-width": 0.7, style: `stroke:${colours[terms.indexOf(a.data) % colours.length]};stroke-opacity:.35`, "data-a": a.id, "data-b": b.id})); });
      svg.append(eg);
      const ng = el("svg:g");
      // genes first, pathways on top, so pathway names are never hidden
      nodes.slice().sort((a, b) => (a.kind === "term") - (b.kind === "term")).forEach((n) => {
        const isT = n.kind === "term";
        const g = el("svg:g", {class: "node" + (isT ? " term" : " gene"), "data-term": isT ? n.data.term : null, transform: `translate(${n.x},${n.y})`,
          onclick: () => { if (isT) { showTerm(n.data); highlight(n.data); } else { showTerm(terms.find((t) => t.genes_list.includes(n.data))); showGene(n.data); } }});
        tip(g, isT ? termTip(n.data) : () => `<b>${esc(n.data)}</b><br>in ${geneCount.get(n.data)} of the ${terms.length} terms shown<br><span class="ex-tipgenes">${esc(terms.filter((t) => t.genes_list.includes(n.data)).map(nameOf).slice(0, 6).join("; "))}</span>`);
        const fill = isT ? colours[terms.indexOf(n.data) % colours.length] : (geneCount.get(n.data) > 1 ? "#2c3e50" : "#95a5a6");
        g.append(el("svg:circle", {r: n.r, fill, stroke: "#fff", "stroke-width": 1}));
        if (labelled(n)) {
          const fs = isT ? TFS : GFS, lh = isT ? TLH : GFS * 1.1;
          const t = el("svg:text", {y: n.r + fs, "font-size": fs, "font-weight": isT ? 700 : 400, "text-anchor": "middle", style: HALO + (isT ? `;fill:${mixHex(fill, 0, 0.35)}` : "")});
          n.lines.forEach((l, i) => t.append(el("svg:tspan", {x: 0, dy: i ? lh : 0, text: l})));
          g.append(t);
        }
        drag(g, n, () => { g.setAttribute("transform", `translate(${n.x},${n.y})`); eg.querySelectorAll(`line[data-a="${CSS.escape(n.id)}"]`).forEach((l) => { l.setAttribute("x1", n.x); l.setAttribute("y1", n.y); }); eg.querySelectorAll(`line[data-b="${CSS.escape(n.id)}"]`).forEach((l) => { l.setAttribute("x2", n.x); l.setAttribute("y2", n.y); }); });
        ng.append(g);
      });
      svg.append(ng);
      stage.append(svg, el("p", {class: "muted small", text: `${terms.length} top terms (coloured) and their ${genes.length} genes. Dark genes sit in several terms. Click a gene for its terms, a term for its genes; drag to rearrange.`}));
    }

    function drag(g, n, redraw) {
      let start = null;
      g.addEventListener("pointerdown", (e) => { start = {x: e.clientX, y: e.clientY, nx: n.x, ny: n.y}; g.setPointerCapture(e.pointerId); e.preventDefault(); });
      g.addEventListener("pointermove", (e) => { if (!start) return; const svg = g.ownerSVGElement; const sc = svg.getBoundingClientRect().width / +svg.getAttribute("width"); n.x = start.nx + (e.clientX - start.x) / sc; n.y = start.ny + (e.clientY - start.y) / sc; n.fixed = true; redraw(); });
      g.addEventListener("pointerup", () => { start = null; });
    }

    function draw() {
      tipBox.style.display = "none";
      if (state.view === "network") drawNetwork(); else if (state.view === "genes") drawGeneMap(); else drawTerms();
      if (state.selected) highlight(state.selected); else showTerm(null);
    }
    function render() { toolbar(); draw(); }
    render();
    return {render, state};
  }

  window.PeakExplore = {mount};
})();
