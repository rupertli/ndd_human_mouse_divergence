import { PHASES, EVENT_PHASES, parseCSV, prepareMetrics, rankGenes, summarizeGene, commonGenes, resolveGene, brainspanGeneUrl, transformTrajectory } from "./explorer-model.mjs?v=2";
import { prepareClusters, bulkGeneUrl } from "./bulk-model.mjs";

const dataRoot = new URL("../data/", import.meta.url);
const configs = [
  { id: "cerebrum", title: "Cerebrum · cerebral cortex", folder: "NDD_human_mouse_cortical_enriched", replicate: "mouse donors and pools", phases: EVENT_PHASES },
  { id: "cerebellum", title: "Cerebellum", folder: "NDD_cerebellum_four_phase_descriptive", replicate: "individual mice", phases: PHASES },
];
const phaseLabels = Object.fromEntries([
  ...PHASES.map((phase, i) => [phase, ["Early prenatal", "Mid prenatal", "Late prenatal", "Neonatal"][i]]),
  ...EVENT_PHASES.map((phase, i) => [phase, `Event bin ${i + 1}`]),
]);
const controls = {
  n: document.querySelector("#top-n"),
  direction: document.querySelector("#direction"),
  overlap: document.querySelector("#overlap"),
  error: document.querySelector("#error"),
  gene: document.querySelector("#gene-detail-input"),
  geneError: document.querySelector("#gene-input-error"),
};
const regions = [];
let selectedGene = null;
let bulkClusters = null;
let bulkNavigationError = null;
const bulkNavigation = document.querySelector("#bulk-gene-navigation");
const format = value => Number.isFinite(value) ? value.toFixed(3) : "Not estimable";

function el(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}

function option(value, label) {
  const element = el("option", label);
  element.value = value;
  return element;
}

function icon(name) {
  const svg = svgElement("svg", { class: "icon", "aria-hidden": "true", focusable: "false" });
  svg.append(svgElement("use", { href: `#icon-${name}` }));
  return svg;
}

async function load(url, json = false) {
  const response = await fetch(new URL(url, dataRoot), { cache: "no-cache" });
  if (!response.ok) throw new Error(`Could not load ${url} (HTTP ${response.status}).`);
  return json ? response.json() : response.text();
}

function showError(error) {
  controls.error.hidden = false;
  controls.error.textContent = error.message;
  if (location.protocol === "file:") {
    controls.error.textContent += " Serve the docs folder over HTTP or GitHub Pages; opening index.html directly cannot load data.";
  }
}

function updateBulkNavigation() {
  bulkNavigation.replaceChildren();
  bulkNavigation.hidden = true;
  if (selectedGene) {
    const heading = el("h2", undefined, "icon-heading");
    heading.append(icon("dna"), el("span", "BulkRNASeq analysis for selected gene"));
    const current = new URL(location.href);
    current.searchParams.set("scoutTheme", document.documentElement.dataset.theme);
    const links = el("ul", undefined, "selected-gene-links");
    if (bulkClusters) {
      const url = bulkGeneUrl(bulkClusters, selectedGene, current.href);
      if (url) {
        const link = el("a", `Show NDD bulk analysis for ${selectedGene}`);
        link.href = url;
        const item = el("li");
        item.append(link);
        links.append(item);
        bulkNavigation.append(el("p", `${selectedGene} also has expression/K-means v2 bulk data in cluster ${bulkClusters.byGene.get(selectedGene)}. Explore its cluster peers and HPO, KEGG, and GO enrichment.`));
      }
    }
    const link = el("a", `Show BrainSpan profiles and networks for ${selectedGene}`);
    link.href = brainspanGeneUrl(selectedGene, current.href);
    bulkNavigation.prepend(heading);
    const item = el("li");
    item.append(link);
    links.append(item);
    bulkNavigation.append(links);
    bulkNavigation.hidden = false;
  }
  if (bulkNavigationError) {
    const retry = el("button", "Retry NDD bulk gene lookup");
    retry.type = "button";
    retry.addEventListener("click", loadBulkNavigation);
    bulkNavigation.append(el("p", bulkNavigationError.message, "error"), retry);
    bulkNavigation.hidden = false;
  }
}

async function loadBulkNavigation() {
  bulkNavigationError = null;
  updateBulkNavigation();
  try {
    const data = await load("ASD_Bulk_analysis/bulk-data.json", true);
    bulkClusters = prepareClusters(data.assignments);
  } catch (error) {
    bulkNavigationError = new Error(`NDD bulk gene lookup could not be loaded: ${error.message}`);
  }
  updateBulkNavigation();
}

function createRegion(config, metrics) {
  const state = { ...config, metrics, cellType: "all", chartCell: null, scale: "log", trajectoriesPromise: null };
  const section = el("section", undefined, "region");
  section.id = config.id;
  const card = el("div", undefined, "card");
  const header = el("div", undefined, "region-header");
  const heading = el("h2", undefined, "icon-heading");
  heading.append(icon("brain"), el("span", config.title));
  header.append(heading, el("span", `${rankGenes(metrics).length.toLocaleString()} rankable genes`, "gene-count"));
  const label = el("label", "Rank genes within");
  const select = el("select", undefined, "cell-select");
  select.id = `${config.id}-cell-type`;
  select.append(option("all", "Maximum across cell classes"));
  const cells = [...new Set(metrics.map(row => row.cell_label))].sort();
  for (const cell of cells) select.append(option(cell, cell));
  label.append(select);
  state.scope = el("p", undefined, "scope");
  const wrapper = el("div", undefined, "list-wrap");
  wrapper.tabIndex = 0;
  wrapper.setAttribute("role", "region");
  wrapper.setAttribute("aria-label", `${config.title} gene rankings`);
  const table = el("table", undefined, "rankings");
  const head = el("thead");
  const headings = el("tr");
  for (const text of ["Rank", "Gene", "Divergence"]) {
    const th = el("th", text);
    th.scope = "col";
    headings.append(th);
  }
  head.append(headings);
  state.tbody = el("tbody");
  table.append(head, state.tbody);
  wrapper.append(table);
  state.detail = el("section", undefined, "card detail");
  state.detail.setAttribute("aria-label", `${config.title} selected gene details`);
  card.append(header, label, state.scope, wrapper);
  section.append(card);
  document.querySelector("#regions").append(section);
  document.querySelector("#gene-details").append(state.detail);
  select.addEventListener("change", () => {
    state.cellType = select.value;
    state.chartCell = null;
    refresh();
  });
  return state;
}

function selectGene(gene) {
  selectedGene = gene;
  controls.gene.value = gene;
  controls.gene.removeAttribute("aria-invalid");
  controls.geneError.hidden = true;
  for (const region of regions) {
    region.chartCell = null;
    for (const row of region.tbody.rows) {
      const geneButton = row.querySelector("button");
      const selected = geneButton.firstChild.textContent === selectedGene;
      row.classList.toggle("selected", selected);
      geneButton.setAttribute("aria-pressed", String(selected));
    }
    renderDetail(region);
  }
  updateBulkNavigation();
}

function refresh() {
  if (!controls.n.reportValidity()) return;
  const n = Number(controls.n.value);
  for (const state of regions) {
    state.ranking = rankGenes(state.metrics, state.cellType, controls.direction.value);
    state.visible = state.ranking.slice(0, n);
  }
  const shared = commonGenes(regions[0].visible, regions[1].visible);
  selectedGene ??= regions.find(state => state.visible.length)?.visible[0].gene ?? null;
  controls.gene.value = selectedGene ?? "";
  controls.gene.removeAttribute("aria-invalid");
  controls.geneError.hidden = true;
  controls.overlap.textContent = `${shared.size} shared ${shared.size === 1 ? "gene" : "genes"} · ${regions[0].visible.length} cortex / ${regions[1].visible.length} cerebellum shown`;
  for (const state of regions) {
    state.scope.textContent = state.cellType === "all"
      ? "Ranking by maximum divergence across eligible cell classes. Least divergent = lowest maximum."
      : `Ranking within ${state.cellType}. Summary values below refer only to this cell class.`;
    state.tbody.replaceChildren();
    for (const [index, item] of state.visible.entries()) {
      const tr = el("tr");
      tr.classList.toggle("common", shared.has(item.gene));
      tr.classList.toggle("selected", item.gene === selectedGene);
      const gene = el("td");
      const button = el("button", item.gene, "gene-button");
      button.type = "button";
      button.setAttribute("aria-pressed", String(item.gene === selectedGene));
      if (shared.has(item.gene)) button.append(el("span", "Shared", "badge"));
      button.addEventListener("click", () => selectGene(item.gene));
      gene.append(button);
      const score = el("td", item.score.toFixed(6));
      score.title = String(item.score);
      tr.append(el("td", String(index + 1)), gene, score);
      state.tbody.append(tr);
    }
    renderDetail(state);
  }
  updateBulkNavigation();
}

function renderDetail(state) {
  const rows = state.metrics.filter(row => row.gene === selectedGene &&
    (state.cellType === "all" || row.cell_label === state.cellType));
  const item = rows.length ? summarizeGene(rows) : null;
  state.detail.replaceChildren();
  if (!selectedGene) {
    state.detail.append(el("p", "No eligible genes for this selection."));
    return;
  }
  const title = el("div", undefined, "detail-title");
  const geneHeading = el("h3", undefined, "gene-name icon-heading");
  geneHeading.append(icon("dna"), el("span", selectedGene));
  if (!item) {
    state.detail.append(geneHeading, el("p", `No eligible data for ${selectedGene} in ${state.title}${state.cellType === "all" ? "" : ` / ${state.cellType}`}.`));
    return;
  }
  title.append(geneHeading, el("span", `${item.n_scored_cell_labels}/${item.n_tested_cell_labels} cell classes scored`, "muted"));
  const context = state.cellType === "all"
    ? "Summary across all eligible cell classes; the chart shows one cell class at a time."
    : "Single-cell-class summary: medians and mean equal this cell class's values.";
  const metrics = el("dl", undefined, "metrics");
  for (const key of ["median_spearman_rho", "median_z_rmse", "median_direction_agreement", "mean_descriptive_divergence_score"]) {
    const metric = el("div", undefined, "metric");
    metric.append(el("dt", key), el("dd", format(item[key])));
    metrics.append(metric);
  }
  const chartControls = el("div", undefined, "chart-controls");
  const cellLabel = el("label", "Trajectory cell class");
  const cellSelect = el("select");
  cellSelect.id = `${state.id}-chart-cell`;
  for (const row of [...item.rows].sort((a, b) => a.cell_label.localeCompare(b.cell_label))) {
    cellSelect.append(option(row.cell_label, row.cell_label));
  }
  if (!item.rows.some(row => row.cell_label === state.chartCell)) state.chartCell = item.maxCell ?? item.rows[0].cell_label;
  cellSelect.value = state.chartCell;
  cellLabel.append(cellSelect);
  const scaleLabel = el("label", "Expression scale");
  const scaleSelect = el("select");
  scaleSelect.id = `${state.id}-scale`;
  scaleSelect.append(option("log", "log1p(median CPM)"), option("z", "Z-standardized log1p"));
  scaleSelect.value = state.scale;
  scaleLabel.append(scaleSelect);
  chartControls.append(cellLabel, scaleLabel);
  const chart = el("div");
  const chartHeading = el("h4", undefined, "icon-heading chart-heading");
  chartHeading.append(icon("analysis"), el("span", "Developmental expression"));
  state.detail.append(title, el("p", context, "scope"), metrics, chartHeading, chartControls, chart);
  cellSelect.addEventListener("change", () => {
    state.chartCell = cellSelect.value;
    renderChart(state, item, chart);
  });
  scaleSelect.addEventListener("change", () => {
    state.scale = scaleSelect.value;
    renderChart(state, item, chart);
  });
  renderChart(state, item, chart);
}

function svgElement(tag, attributes = {}, text) {
  const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, String(value));
  if (text !== undefined) node.textContent = text;
  return node;
}

function drawChart(series, state, gene) {
  const svg = svgElement("svg", { viewBox: "0 0 600 320", class: "chart", role: "img", "aria-label": `${gene}: human and mouse ${state.chartCell} trajectories, ${state.scale === "z" ? "z-standardized log expression" : "log1p median CPM"}` });
  svg.append(svgElement("title", {}, `${gene} human–mouse developmental trajectories`));
  const transformed = Object.fromEntries(["human", "mouse"].map(species => [species, transformTrajectory(series[species].median_cpm, state.scale)]));
  const values = [...transformed.human, ...transformed.mouse];
  let low = state.scale === "log" ? 0 : Math.min(...values);
  let high = Math.max(...values);
  const padding = (high - low || 1) * .12;
  high += padding;
  if (state.scale === "z") low -= padding;
  const x = i => 64 + i * 480 / (state.phases.length - 1);
  const seriesX = i => x(state.phases.indexOf(series.phases[i]));
  const y = value => 256 - (value - low) / (high - low) * 208;
  for (let i = 0; i <= 4; i++) {
    const value = low + (high - low) * i / 4;
    svg.append(svgElement("line", { x1: 64, x2: 544, y1: y(value), y2: y(value), class: "grid" }));
    svg.append(svgElement("text", { x: 54, y: y(value) + 4, "text-anchor": "end" }, value.toFixed(1)));
  }
  svg.append(svgElement("text", { x: 64, y: 22 }, state.scale === "z" ? "Z-standardized log1p(median CPM)" : "log1p(median CPM)"));
  state.phases.forEach((phase, index) => {
    const label = phaseLabels[phase];
    const text = svgElement("text", { x: x(index), y: 281, "text-anchor": "middle" });
    const words = label.split(" ");
    text.append(svgElement("tspan", { x: x(index) }, words[0]));
    if (words[1]) text.append(svgElement("tspan", { x: x(index), dy: 16 }, words.slice(1).join(" ")));
    svg.append(text);
  });
  for (const species of ["human", "mouse"]) {
    svg.append(svgElement("polyline", { points: transformed[species].map((value, i) => `${seriesX(i)},${y(value)}`).join(" "), class: species }));
    transformed[species].forEach((value, i) => {
      const point = svgElement("circle", { cx: seriesX(i), cy: y(value), r: 4, class: species });
      point.append(svgElement("title", {}, `${species}, ${phaseLabels[series.phases[i]]}: ${value.toFixed(4)}; median CPM ${series[species].median_cpm[i].toFixed(4)}; ${series[species].n_replicates[i]} replicates`));
      svg.append(point);
    });
  }
  return svg;
}

async function renderChart(state, item, container) {
  const cell = state.chartCell;
  const token = Symbol();
  container.renderToken = token;
  container.replaceChildren(el("p", "Loading phase-level expression…", "muted"));
  try {
    state.trajectoriesPromise ??= load(`${state.folder}/trajectories.json`, true).catch(error => {
      state.trajectoriesPromise = null;
      throw error;
    });
    const data = await state.trajectoriesPromise;
    if (!container.isConnected || container.renderToken !== token) return;
    if (data.phases.join("|") !== state.phases.join("|")) throw new Error("Trajectory data use unexpected developmental phases.");
    const series = data.trajectories[cell]?.[item.gene];
    const row = item.rows.find(entry => entry.cell_label === cell);
    const sharedPhases = series?.phases ?? data.phases;
    if (sharedPhases.join("|") !== row.common_phases) throw new Error("Trajectory data do not match the scored shared phases.");
    for (const species of ["human", "mouse"]) {
      const values = series?.[species];
      if (!values || values.median_cpm.length !== sharedPhases.length || values.n_replicates.length !== sharedPhases.length ||
          !values.median_cpm.every(value => Number.isFinite(value) && value >= 0) ||
          !values.n_replicates.every(value => Number.isInteger(value) && value >= 1)) {
        throw new Error(`Incomplete phase-level data for ${item.gene} / ${cell} / ${species}.`);
      }
    }
    const legend = el("div", undefined, "legend");
    legend.append(el("span", "Human — solid", "human"), el("span", "Mouse – – dashed", "mouse"));
    const note = el("p", `Plotted cell class: ${cell}; ${sharedPhases.length} shared bins/phases. Spearman rho ${format(row.spearman_rho)} · normalized z-RMSE ${format(row.z_rmse)} (raw ${format(row.z_rmse_raw)}) · direction agreement ${format(row.direction_agreement)} · divergence ${format(row.descriptive_divergence_score)}.`, "chart-note");
    const wrapper = el("div", undefined, "replicates");
    const table = el("table");
    const caption = el("caption", `Biological replicates per phase: human donors / ${state.replicate}`);
    const head = el("thead");
    const labels = el("tr");
    for (const label of ["Species", ...sharedPhases.map(phase => phaseLabels[phase])]) {
      const th = el("th", label);
      th.scope = "col";
      labels.append(th);
    }
    head.append(labels);
    const body = el("tbody");
    for (const species of ["human", "mouse"]) {
      const tr = el("tr");
      const th = el("th", species === "human" ? "Human" : "Mouse");
      th.scope = "row";
      tr.append(th, ...series[species].n_replicates.map(value => el("td", String(value))));
      body.append(tr);
    }
    table.append(caption, head, body);
    wrapper.append(table);
    const chartScroll = el("div", undefined, "chart-scroll");
    chartScroll.tabIndex = 0;
    chartScroll.setAttribute("role", "region");
    chartScroll.setAttribute("aria-label", "Developmental trajectory chart; scroll horizontally on narrow screens");
    chartScroll.append(drawChart({ ...series, phases: sharedPhases }, state, item.gene));
    container.replaceChildren(chartScroll, legend, note, wrapper);
  } catch (error) {
    if (!container.isConnected || container.renderToken !== token) return;
    const retry = el("button", "Retry chart");
    retry.type = "button";
    retry.addEventListener("click", () => renderChart(state, item, container));
    container.replaceChildren(el("p", error.message, "error"), retry);
  }
}

try {
  const loaded = await Promise.all(configs.map(async config => {
    const text = await load(`${config.folder}/trajectory_similarity.csv`);
    const metrics = prepareMetrics(parseCSV(text), config.phases);
    if (!metrics.length) throw new Error(`No eligible cell-class comparisons in ${config.title}.`);
    return { config, metrics };
  }));
  for (const { config, metrics } of loaded) regions.push(createRegion(config, metrics));
  const genes = new Set(loaded.flatMap(({ metrics }) => metrics.map(row => row.gene)));
  const suggestions = document.querySelector("#detail-gene-options");
  for (const gene of [...genes].sort()) {
    const suggestion = el("option");
    suggestion.value = gene;
    suggestions.append(suggestion);
  }
  controls.gene.disabled = false;
  document.querySelector("#show-gene-details").disabled = false;
  document.querySelector("#gene-detail-form").addEventListener("submit", event => {
    event.preventDefault();
    const gene = resolveGene(genes, controls.gene.value);
    if (!gene) {
      controls.geneError.textContent = `No gene matches "${controls.gene.value.trim()}" in either dataset. Choose a symbol from the suggestions. Current details still show ${selectedGene}.`;
      controls.geneError.hidden = false;
      controls.gene.setAttribute("aria-invalid", "true");
      return;
    }
    selectGene(gene);
  });
  controls.n.max = String(Math.max(...regions.map(state => new Set(state.metrics.map(row => row.gene)).size)));
  controls.n.disabled = false;
  controls.direction.disabled = false;
  controls.n.addEventListener("change", refresh);
  controls.direction.addEventListener("change", refresh);
  refresh();
  // Deep link: ?gene=SYMBOL preselects that gene's details (as on the
  // BrainSpan and bulk-analysis pages).
  const requestedGene = new URLSearchParams(location.search).get("gene");
  if (requestedGene) {
    const gene = resolveGene(genes, requestedGene);
    if (gene) selectGene(gene);
    else {
      controls.geneError.textContent = `No gene matches "${requestedGene}" in either dataset.`;
      controls.geneError.hidden = false;
    }
  }
  loadBulkNavigation();
} catch (error) {
  controls.overlap.textContent = "Data could not be loaded.";
  showError(error);
}
