import { parseCSV } from "./explorer-model.mjs";

const $ = id => document.getElementById(id);
const root = new URL("../data/GSEA_divergence_results/", import.meta.url);
let hierarchy, rowsByRegion = {}, selected = null;
// Per region: { KEGG: rows[], GO: rows[], genes: Set of all leading-edge genes }
let pathwaysByRegion = {};

function showError(error) { $("error").textContent = error.message; $("error").hidden = false; }
function clearError() { $("error").hidden = true; }

async function fetchText(file) {
  const response = await fetch(new URL(file, root), { cache: "no-cache" });
  if (!response.ok) throw new Error(`Could not load ${file}: HTTP ${response.status}.`);
  return response.text();
}

function termId(pathway) { return (pathway.match(/^HP:\d+/) || [pathway])[0]; }
function region() { return $("region").value; }
function rows() { return rowsByRegion[region()]; }

// All descendants of a term (DAG-safe), excluding the term itself.
function descendants(id) {
  const out = new Set(), queue = [...(hierarchy.nodes[id]?.children ?? [])];
  while (queue.length) {
    const next = queue.pop();
    if (out.has(next)) continue;
    out.add(next);
    queue.push(...(hierarchy.nodes[next]?.children ?? []));
  }
  return out;
}
function testedDescendantCount(id) {
  let count = 0;
  for (const d of descendants(id)) if (rows().has(d)) count++;
  return count;
}

function formatNumber(value, digits = 3) {
  const n = Number(value);
  if (value === "" || value === "NA" || !Number.isFinite(n)) return "NA";
  if (n !== 0 && Math.abs(n) < 1e-3) return n.toExponential(2);
  return n.toPrecision(digits);
}
function padjValue(row) {
  // Empty/NA adjusted P values (fgsea could not estimate) sort last.
  if (row.padj === "" || row.padj === "NA") return Infinity;
  const n = Number(row.padj);
  return Number.isFinite(n) ? n : Infinity;
}
function padjSort(a, b) {
  return padjValue(a) - padjValue(b) || a.pathway.localeCompare(b.pathway);
}
function absNES(row) {
  const n = Number(row.NES);
  return Number.isFinite(n) ? Math.abs(n) : -Infinity; // NA NES sorts last
}
function nesSort(a, b) {
  return absNES(b) - absNES(a) || padjSort(a, b);
}
function leadingGenes(row) { return row.leadingEdge ? row.leadingEdge.split("|").filter(Boolean) : []; }

// ----- tree -----
function nodeLabel(id) {
  const node = hierarchy.nodes[id];
  const badgeParts = [];
  if (rows().has(id)) badgeParts.push("self");
  const tested = testedDescendantCount(id);
  if (tested) badgeParts.push(String(tested));
  return { name: node.name, badge: badgeParts.join(" · ") };
}

function renderNode(id) {
  const node = hierarchy.nodes[id];
  const li = document.createElement("li");
  const line = document.createElement("div");
  line.className = "hpo-node";
  const toggle = document.createElement("button");
  toggle.type = "button";
  toggle.className = "hpo-toggle";
  toggle.textContent = "▸";
  toggle.disabled = !node.children.length;
  toggle.setAttribute("aria-label", `Expand ${node.name}`);
  toggle.setAttribute("aria-expanded", "false");
  const select = document.createElement("button");
  select.type = "button";
  select.className = "hpo-select";
  select.dataset.term = id;
  const { name, badge } = nodeLabel(id);
  const idSpan = `<span class="hpo-id">${id}</span>`;
  select.innerHTML = `${name} ${idSpan}${badge ? ` <span class="hpo-badge">${badge}</span>` : ""}`;
  select.addEventListener("click", () => selectTerm(id));
  line.append(toggle, select);
  li.append(line);
  let childList = null;
  toggle.addEventListener("click", () => {
    if (!childList) {
      childList = document.createElement("ul");
      for (const child of node.children) childList.append(renderNode(child));
      li.append(childList);
    }
    const open = childList.hidden === false;
    childList.hidden = open;
    toggle.textContent = open ? "▸" : "▾";
    toggle.setAttribute("aria-expanded", String(!open));
  });
  return li;
}

function renderTree() {
  const container = $("tree");
  container.replaceChildren();
  const list = document.createElement("ul");
  list.append(renderNode(hierarchy.root));
  container.append(list);
  // Open the root level so users immediately see the top branches.
  container.querySelector(".hpo-toggle")?.click();
}

// ----- results -----
function detailCard(row) {
  const wrap = document.createElement("div");
  const grid = document.createElement("dl");
  grid.className = "detail-grid";
  const fields = [["NES", formatNumber(row.NES)],
                  ["Set size", row.size], ["P value", formatNumber(row.pval)],
                  ["Adjusted P (BH)", formatNumber(row.padj)]];
  for (const [label, value] of fields) {
    const cell = document.createElement("div");
    const dt = document.createElement("dt"); dt.textContent = label;
    const dd = document.createElement("dd"); dd.textContent = value;
    cell.append(dt, dd); grid.append(cell);
  }
  wrap.append(grid);
  const genes = leadingGenes(row);
  const p = document.createElement("p");
  p.append(`Leading edge (${genes.length} genes): `);
  for (const gene of genes) {
    const chip = document.createElement("span");
    chip.className = "gene-chip";
    chip.textContent = gene;
    p.append(chip);
  }
  wrap.append(p);
  return wrap;
}

function childrenTable(list) {
  const table = document.createElement("table");
  table.className = "result-table";
  const head = document.createElement("thead");
  const headRow = document.createElement("tr");
  for (const column of ["HPO term", "NES", "Size", "Adjusted P", "Leading edge"]) {
    const th = document.createElement("th"); th.scope = "col"; th.textContent = column; headRow.append(th);
  }
  head.append(headRow);
  const body = document.createElement("tbody");
  for (const row of list) {
    const tr = document.createElement("tr");
    const name = document.createElement("td");
    name.textContent = row.pathway;
    const genes = leadingGenes(row);
    const cells = [
      ["num", formatNumber(row.NES)],
      ["num", row.size], ["num", formatNumber(row.padj)],
    ].map(([cls, text]) => { const td = document.createElement("td"); td.className = cls; td.textContent = text; return td; });
    const lead = document.createElement("td");
    lead.className = "lead-edge";
    lead.title = genes.join(", ");
    lead.textContent = genes.slice(0, 8).join(", ") + (genes.length > 8 ? ` … (+${genes.length - 8})` : "");
    tr.append(name, ...cells, lead);
    body.append(tr);
  }
  table.append(head, body);
  return table;
}

function topGenes(list) {
  const counts = new Map();
  for (const row of list) for (const gene of new Set(leadingGenes(row))) {
    counts.set(gene, (counts.get(gene) ?? 0) + 1);
  }
  return [...counts].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0])).slice(0, 5);
}

function selectTerm(id) {
  selected = id;
  for (const button of document.querySelectorAll(".hpo-select")) {
    button.classList.toggle("selected", button.dataset.term === id);
  }
  renderResults();
}

function renderResults() {
  const selfBox = $("self-result"), tableBox = $("children-table"), topBox = $("top-genes");
  selfBox.replaceChildren(); tableBox.replaceChildren(); topBox.replaceChildren();
  $("children-title").hidden = true;
  if (!selected) { $("result-title").textContent = "Select a term"; return; }
  const node = hierarchy.nodes[selected];
  $("result-title").textContent = `${node.name} (${selected}) · ${region()}`;
  const selfRow = rows().get(selected);
  if (selfRow) {
    selfBox.append(detailCard(selfRow));
  } else {
    const note = document.createElement("p");
    note.className = "hint";
    note.textContent = "This term itself was not tested in this region (fewer than 10 or more than 500 annotated genes among the ranked set).";
    selfBox.append(note);
  }
  // Descendant terms use the exploratory threshold (adjusted P < 0.25),
  // independent of the significance checkbox.
  const allDescendantRows = [...descendants(selected)].map(d => rows().get(d)).filter(Boolean);
  const descendantRows = allDescendantRows.filter(row => padjValue(row) < 0.25).sort(nesSort);
  if (descendantRows.length) {
    $("children-title").hidden = false;
    $("children-title").textContent = `Tested descendant terms (${descendantRows.length}, adjusted P < 0.25), ordered by |NES|`;
    tableBox.append(childrenTable(descendantRows));
    // Top genes count only over the rows actually shown (plus the selected
    // term itself when it passes the same 0.25 threshold).
    const includeSelf = selfRow && padjValue(selfRow) < 0.25;
    const pool = includeSelf ? [selfRow, ...descendantRows] : descendantRows;
    const top = topGenes(pool);
    if (top.length) {
      const heading = document.createElement("h3");
      heading.textContent = "Top 5 genes appearing in most leading edges";
      const list = document.createElement("ol");
      list.className = "top-genes";
      for (const [gene, count] of top) {
        const item = document.createElement("li");
        item.textContent = `${gene} — in ${count} of ${pool.length} leading edges`;
        list.append(item);
      }
      topBox.append(heading, list);
    }
  } else if (!selfRow) {
    const note = document.createElement("p");
    note.className = "hint";
    note.textContent = "No tested terms under this node in this region.";
    tableBox.append(note);
  }
}

// ----- gene -> KEGG / GO lookup -----
function updateLookupGenes() {
  const genes = [...pathwaysByRegion[region()].genes].sort();
  $("lookup-genes").replaceChildren(...genes.map(gene => {
    const node = document.createElement("option");
    node.value = gene;
    return node;
  }));
}

function pathwayTable(list, gene) {
  const table = document.createElement("table");
  table.className = "result-table";
  const head = document.createElement("thead");
  const headRow = document.createElement("tr");
  for (const column of ["Pathway / term", "NES", "Size", "Adjusted P", "Leading-edge position"]) {
    const th = document.createElement("th"); th.scope = "col"; th.textContent = column; headRow.append(th);
  }
  head.append(headRow);
  const body = document.createElement("tbody");
  for (const row of list) {
    const genes = leadingGenes(row);
    const tr = document.createElement("tr");
    const name = document.createElement("td");
    name.textContent = row.pathway;
    const cells = [["num", formatNumber(row.NES)], ["num", row.size], ["num", formatNumber(row.padj)],
                   ["num", `${genes.indexOf(gene) + 1} of ${genes.length}`]]
      .map(([cls, text]) => { const td = document.createElement("td"); td.className = cls; td.textContent = text; return td; });
    tr.append(name, ...cells);
    body.append(tr);
  }
  table.append(head, body);
  return table;
}

// Deep links to the other analysis pages for the selected gene.
function genePageLinks(gene) {
  const wrap = document.createElement("p");
  wrap.className = "hint";
  wrap.append(`Explore ${gene} on: `);
  const pages = [
    ["index.html", "Human–mouse trajectories"],
    ["brainspan.html", "BrainSpan profiles"],
    ["bulk-analysis.html", "NDD bulk analysis"],
  ];
  pages.forEach(([page, label], index) => {
    const url = new URL(page, location.href);
    url.searchParams.set("gene", gene);
    url.searchParams.set("scoutTheme", document.documentElement.dataset.theme);
    const link = document.createElement("a");
    link.href = url.href;
    link.textContent = label;
    if (index) wrap.append(" · ");
    wrap.append(link);
  });
  return wrap;
}

function renderGeneLookup() {
  const container = $("gene-results");
  container.replaceChildren();
  const gene = $("lookup-gene").value.trim().toUpperCase();
  if (!gene) return;
  container.append(genePageLinks(gene));
  const { KEGG, Reactome, GO } = pathwaysByRegion[region()];
  let anyShown = false;
  for (const [label, rows] of [["KEGG pathways", KEGG], ["Reactome pathways", Reactome], ["GO biological processes", GO]]) {
    const hits = rows.filter(row => leadingGenes(row).includes(gene)).sort(nesSort);
    const heading = document.createElement("h3");
    heading.textContent = `${label} with ${gene} in the leading edge (${hits.length}) · ${region()}`;
    container.append(heading);
    if (hits.length) {
      const wrap = document.createElement("div");
      wrap.className = "list-wrap";
      wrap.append(pathwayTable(hits, gene));
      container.append(wrap);
      anyShown = true;
    } else {
      const note = document.createElement("p");
      note.className = "hint";
      note.textContent = `No ${label.toLowerCase()} include ${gene} in their leading edge in this region.`;
      container.append(note);
    }
  }
  if (!anyShown && !pathwaysByRegion[region()].genes.has(gene)) {
    const note = document.createElement("p");
    note.className = "hint";
    note.textContent = `${gene} does not appear in any KEGG, Reactome, or GO leading edge in this region. Check the symbol or try the other region.`;
    container.prepend(note);
  }
}

$("lookup-gene").addEventListener("change", () => { clearError(); renderGeneLookup(); });

$("region").addEventListener("change", () => {
  clearError();
  renderTree();       // badges depend on the region
  renderResults();
  updateLookupGenes();
  renderGeneLookup();
});

async function init() {
  try {
    const [hierarchyText, cortexText, cerebellumText,
           cortexKEGG, cortexReactome, cortexGO,
           cerebellumKEGG, cerebellumReactome, cerebellumGO] = await Promise.all([
      fetchText("hpo-hierarchy.json"),
      fetchText("gsea_cortex_HPO.csv"),
      fetchText("gsea_cerebellum_HPO.csv"),
      fetchText("gsea_cortex_KEGG.csv"),
      fetchText("gsea_cortex_Reactome.csv"),
      fetchText("gsea_cortex_GO_BP.csv"),
      fetchText("gsea_cerebellum_KEGG.csv"),
      fetchText("gsea_cerebellum_Reactome.csv"),
      fetchText("gsea_cerebellum_GO_BP.csv"),
    ]);
    hierarchy = JSON.parse(hierarchyText);
    for (const [name, text] of [["cortex", cortexText], ["cerebellum", cerebellumText]]) {
      rowsByRegion[name] = new Map(parseCSV(text).map(row => [termId(row.pathway), row]));
    }
    for (const [name, keggText, reactomeText, goText] of
         [["cortex", cortexKEGG, cortexReactome, cortexGO],
          ["cerebellum", cerebellumKEGG, cerebellumReactome, cerebellumGO]]) {
      const KEGG = parseCSV(keggText), Reactome = parseCSV(reactomeText), GO = parseCSV(goText);
      const genes = new Set();
      for (const row of [...KEGG, ...Reactome, ...GO]) for (const gene of leadingGenes(row)) genes.add(gene);
      pathwaysByRegion[name] = { KEGG, Reactome, GO, genes };
    }
    $("region").disabled = false;
    $("lookup-gene").disabled = false;
    updateLookupGenes();
    renderTree();
    $("status").textContent = `${Object.keys(hierarchy.nodes).length} HPO terms in the browser · ${rowsByRegion.cortex.size} tested in cortex · ${rowsByRegion.cerebellum.size} in cerebellum.`;
    const query = new URLSearchParams(location.search).get("term");
    if (query && hierarchy.nodes[query]) selectTerm(query);
  } catch (error) {
    $("status").textContent = "GSEA HPO data could not be loaded. Check the data files and serve this page over HTTP.";
    showError(error);
  }
}
init();
