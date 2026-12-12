"use strict";

const get = id => document.getElementById(id);
get("support-open").addEventListener("click", () => get("support-dialog").showModal());
const data = JSON.parse(get("report-data").textContent);
const entries = Object.entries(data.metrics);
const groups = Object.keys(data.guides).filter(group => entries.some(([, metric]) => metric.category === group));
const selected = new Set(entries.map(([key]) => key));
const palette = {a: "#0072b2", b: "#bd4b00", c: "#7854a2", ab: "#008368",
  protein: "#2d5786", ligand: "#a63f77", complex: "#202936"};
const secondary = ["#215985", "#687482", "#783782", "#32765c", "#ac4a00",
  "#674b35", "#096969", "#ad3858", "#4c536e", "#234050"];
const nonnegative = new Set(["rmsd", "rmsf", "gyrate", "sasa", "hbond", "distance", "dssp"]);
const plotWidth = 510, plotHeight = 267, scale = 2;
let activeGroup = groups[0];
let shownPlots = [];

function element(tag, text, className) {
  const item = document.createElement(tag);
  if (text) item.textContent = text;
  if (className) item.className = className;
  return item;
}

function link(name, label) {
  const anchor = element("a", label);
  anchor.href = name.split("/").map(encodeURIComponent).join("/");
  anchor.download = name;
  const encoded = data.downloads?.[name];
  if (typeof encoded === "string" && typeof DecompressionStream === "function") {
    anchor.addEventListener("click", async event => {
      event.preventDefault();
      const bytes = Uint8Array.from(atob(encoded), char => char.charCodeAt(0));
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
      const file = await new Response(stream).blob();
      const url = URL.createObjectURL(file);
      const download = element("a");
      download.href = url;
      download.download = name;
      download.click();
      setTimeout(() => URL.revokeObjectURL(url), 10000);
    });
  }
  return anchor;
}

function action(label, handler) {
  const button = element("button", label);
  button.type = "button";
  button.addEventListener("click", handler);
  return button;
}

function number(value) {
  if (Math.abs(value) < 1e-12) return "0";
  if (Math.abs(value) < 0.001 || Math.abs(value) >= 100000) return value.toExponential(1);
  return Number(value.toPrecision(4)).toString();
}

function range(points) {
  return points.reduce(([xmin, xmax, ymin, ymax], [x, y]) =>
    [Math.min(xmin, x), Math.max(xmax, x), Math.min(ymin, y), Math.max(ymax, y)],
    [Infinity, -Infinity, Infinity, -Infinity]);
}

const bounds = Object.fromEntries(entries.map(([key, metric]) => [key, range(metric.points)]));

function scaleKey(metric) {
  const method = metric.category === "rmsd" || metric.category === "dssp" ? metric.note : "";
  return JSON.stringify([metric.category, metric.x, metric.y, method]);
}

const sharedBounds = new Map();
for (const [key, metric] of entries) {
  const axes = scaleKey(metric), next = bounds[key], prior = sharedBounds.get(axes);
  sharedBounds.set(axes, prior ? [
    Math.min(prior[0], next[0]), Math.max(prior[1], next[1]),
    Math.min(prior[2], next[2]), Math.max(prior[3], next[3])
  ] : next);
}

function limits(metric) {
  if (metric.category === "ramachandran") return [-180, 180, -180, 180];
  let [xmin, xmax, ymin, ymax] = sharedBounds.get(scaleKey(metric));
  if (xmin === xmax) {
    const pad = Math.abs(xmin) * 0.06 || 1;
    xmin -= pad; xmax += pad;
  }
  const pad = (ymax - ymin || Math.abs(ymin) || 1) * 0.07;
  return [xmin, xmax, nonnegative.has(metric.category) ? Math.max(0, ymin - pad) : ymin - pad, ymax + pad];
}

function ticks(low, high, whole = false) {
  const step = (high - low) / 4;
  const unit = 10 ** Math.floor(Math.log10(step));
  const base = unit * [1, 2, 2.5, 5, 10].find(value => value * unit >= step);
  const interval = whole ? Math.max(1, Math.ceil(base)) : base;
  const first = Math.ceil(low / interval - 1e-8), last = Math.floor(high / interval + 1e-8);
  return Array.from({length: Math.max(0, last - first + 1)}, (_, i) => (first + i) * interval);
}

function prepare(canvas) {
  const ctx = canvas.getContext("2d");
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.globalAlpha = 1;
  ctx.fillStyle = "white";
  ctx.fillRect(0, 0, canvas.width, canvas.height);
  ctx.scale(scale, scale);
  ctx.font = '11px "Microsoft YaHei UI", system-ui, sans-serif';
  return ctx;
}

function drawPlot(canvas, metric, color) {
  const ctx = prepare(canvas);
  const left = 76, top = 14, right = plotWidth - 18, bottom = plotHeight - 55;
  const [xmin, xmax, ymin, ymax] = limits(metric);
  const px = x => left + (right - left) * (x - xmin) / (xmax - xmin);
  const py = y => bottom - (bottom - top) * (y - ymin) / (ymax - ymin);
  ctx.lineWidth = 0.75;
  ctx.strokeStyle = "#e1e7ec";
  ctx.fillStyle = "#354956";
  const angles = [-180, -90, 0, 90, 180];
  const xs = metric.scatter ? angles : ticks(xmin, xmax, /残基|原子/.test(metric.x));
  const ys = metric.scatter ? angles : ticks(ymin, ymax, /数/.test(metric.y));
  for (const yv of ys) {
    const y = py(yv);
    ctx.beginPath(); ctx.moveTo(left - 4, y); ctx.lineTo(right, y); ctx.stroke();
    ctx.textAlign = "right"; ctx.fillText(number(yv), left - 8, y + 4);
  }
  ctx.textAlign = "center";
  for (const xv of xs) {
    const x = px(xv);
    ctx.beginPath(); ctx.moveTo(x, bottom); ctx.lineTo(x, bottom + 4); ctx.stroke();
    ctx.fillText(number(xv), x, bottom + 18);
  }
  ctx.strokeStyle = "#344956";
  ctx.beginPath(); ctx.moveTo(left, top); ctx.lineTo(left, bottom); ctx.lineTo(right, bottom); ctx.stroke();
  ctx.fillStyle = "#172b39";
  ctx.fillText(metric.x, (left + right) / 2, bottom + 40);
  ctx.save(); ctx.translate(17, (top + bottom) / 2); ctx.rotate(-Math.PI / 2);
  ctx.fillText(metric.y, 0, 0); ctx.restore();
  ctx.save();
  ctx.beginPath(); ctx.rect(left - 1, top - 1, right - left + 2, bottom - top + 2); ctx.clip();
  ctx.strokeStyle = color;
  ctx.fillStyle = color;
  if (metric.scatter || metric.points.length === 1) {
    ctx.globalAlpha = metric.scatter ? 0.55 : 1;
    for (const [x, y] of metric.points) {
      ctx.beginPath(); ctx.arc(px(x), py(y), metric.scatter ? 1.8 : 2.7, 0, Math.PI * 2); ctx.fill();
    }
  } else {
    ctx.lineWidth = 1.65;
    ctx.beginPath();
    metric.points.forEach(([x, y], i) => i ? ctx.lineTo(px(x), py(y)) : ctx.moveTo(px(x), py(y)));
    ctx.stroke();
  }
  ctx.restore();
}

function savePlot(canvas, name) {
  const anchor = element("a");
  anchor.download = name + ".png";
  anchor.href = canvas.toDataURL("image/png");
  anchor.click();
}

function panelName(index) {
  return index < 26 ? String.fromCharCode(97 + index) : String(index + 1);
}

function saveGroup() {
  const columns = shownPlots.length === 1 ? 1 : 2;
  const rowHeight = plotHeight + 40;
  const canvas = element("canvas");
  canvas.width = columns * plotWidth * scale;
  canvas.height = (Math.ceil(shownPlots.length / columns) * rowHeight + 43) * scale;
  const ctx = prepare(canvas);
  ctx.fillStyle = "#162b39";
  ctx.font = 'bold 18px "Microsoft YaHei UI", sans-serif';
  ctx.fillText(data.guides[activeGroup][0], 18, 28);
  for (const [index, {plot, metric}] of shownPlots.entries()) {
    const x = index % columns * plotWidth;
    const y = Math.floor(index / columns) * rowHeight + 43;
    ctx.font = 'bold 12px "Microsoft YaHei UI", sans-serif';
    ctx.fillText(panelName(index) + "   " + metric.title, x + 17, y + 16);
    ctx.drawImage(plot, x, y + 22, plotWidth, plotHeight);
    if (metric.note) {
      ctx.font = '10px "Microsoft YaHei UI", sans-serif';
      ctx.fillText(metric.note, x + 17, y + 22 + plotHeight + 10);
    }
  }
  savePlot(canvas, activeGroup + "-panels");
}

function drawCards() {
  const grid = get("chart-grid");
  grid.replaceChildren();
  shownPlots = [];
  for (const [key, metric] of entries) {
    if (metric.category !== activeGroup || !selected.has(key)) continue;
    const panel = element("figure", null, "chart");
    panel.dataset.key = key;
    const heading = element("figcaption");
    const marker = element("span", panelName(shownPlots.length), "panel-label");
    const dsspNumber = Number(key.split("_")[1]);
    const color = palette[metric.scope] || (metric.category === "dssp" ?
      secondary[(dsspNumber - 1) % secondary.length] : "#265f77") || "#265f77";
    marker.style.color = color;
    heading.append(marker, element("strong", metric.title));
    const plot = element("canvas");
    plot.width = plotWidth * scale;
    plot.height = plotHeight * scale;
    plot.setAttribute("aria-label", metric.title + " · " + metric.x + " / " + metric.y);
    drawPlot(plot, metric, color);
    const detail = element("p", metric.note, "chart-note");
    detail.hidden = !metric.note;
    const foot = element("div", null, "chart-actions");
    foot.append(element("span", metric.count.toLocaleString() + " 个采样点"),
      link(key + ".csv", "CSV"), link(metric.raw || key + ".xvg", "XVG"),
      action("导出 PNG", () => savePlot(plot, key)));
    panel.append(heading, plot, detail, foot);
    grid.append(panel);
    shownPlots.push({plot, metric});
  }
  get("group-save").disabled = shownPlots.length === 0;
  get("no-charts").hidden = shownPlots.length > 0;
}

function showGroup(group) {
  activeGroup = group;
  for (const button of get("metrics").children) {
    button.setAttribute("aria-pressed", String(button.dataset.group === group));
  }
  get("group-title").textContent = data.guides[group][0];
  get("guide").replaceChildren(...data.guides[group][1].map(text => element("p", text)));
  get("guide-details").open = false;
  const chooser = get("metric-choices");
  chooser.replaceChildren();
  for (const [key, metric] of entries) {
    if (metric.category !== group) continue;
    const label = element("label");
    const checkbox = element("input");
    checkbox.type = "checkbox";
    checkbox.checked = selected.has(key);
    checkbox.dataset.key = key;
    checkbox.addEventListener("change", () => {
      if (checkbox.checked) selected.add(key); else selected.delete(key);
      drawCards();
    });
    label.append(checkbox, element("span", metric.title));
    chooser.append(label);
  }
  drawCards();
}

for (const group of groups) {
  const button = action(data.guides[group][0], () => showGroup(group));
  button.dataset.group = group;
  get("metrics").append(button);
}
get("group-save").addEventListener("click", saveGroup);
if (activeGroup) {
  showGroup(activeGroup);
} else {
  get("metric-content").hidden = true;
  get("empty-report").hidden = false;
}

get("selected").textContent = data.selected.join("、") || "未勾选分析项目";
const windowSettings = data.trajectory_window || {};
const windowLabels = {begin: "起点", end: "终点", stride: "采样间隔"};
const windowParts = Object.keys(windowLabels).filter(key => key in windowSettings)
  .map(key => `${windowLabels[key]} ${windowSettings[key]} ps`);
if (windowParts.length) {
  const note = get("trajectory-window");
  note.hidden = false;
  note.textContent = `结构轨迹截取设置 · ${windowParts.join(" · ")}。能量计算读取生产阶段的 EDR。`;
}
if (data.index_note) {
  const note = get("index-note");
  note.hidden = false;
  note.textContent = data.index_note;
}
const customCommands = Object.entries(data.custom_commands || {});
if (customCommands.length) {
  const details = get("custom-commands");
  details.hidden = false;
  details.querySelector("pre").textContent = customCommands.map(([key, value]) =>
    `${key}\n${value.command}${value.stdin ? `\n交互输入\n${value.stdin.trimEnd()}` : ""}`).join("\n\n");
}
for (const [name, label] of Object.entries(data.files)) get("files").append(link(name, label));
for (const [name, detail] of Object.entries(data.issues)) {
  get("issues").append(element("li", name + " · " + detail));
}
