"use strict";

const S = {
  meta: null, index: null, bySym: new Map(), searchKeys: [], alias: {}, samples: [], keysets: null, kegg: null, manifest: null, timing: null,
  shards: new Map(), gene: "CCL17", mode: "seg",
  setTab: "common", setPage: 1, setFilter: "",
  kg: { metric: "fdr", cut: 0.05, minHits: 3, q: "", open: null },
  sf: { study: "", age: "", tissue: "" },
};

const STUDY = {
  Brunner: { short: "Brunner", full: "Brunner 等 2018", gse: "GSE107361", pmid: "29731129", unit: "log₂ 表达（GC-RMA）" },
  Luo: { short: "Luo", full: "Luo 等 2024", gse: "GSE256050", pmid: "38806324", unit: "log₂(1+相对丰度，每百万)" },
  "Renert-Yuval": { short: "Renert-Yuval", full: "Renert-Yuval 等 2021", gse: "PMC9285652 表 E4", pmid: "33453290", unit: "" },
};
const TISSUE = { N: "健康皮肤", NL: "AD正常皮肤", LS: "AD 病灶", "LS/NL": "AD 病灶+AD正常皮肤" };
const TCOLOR = { N: "#4f8a6a", NL: "#d39b2a", LS: "#b5452f" };
const COMP = { "LS-NL": "AD 病灶 − AD正常皮肤", "LS-N": "AD 病灶 − 健康皮肤", "NL-N": "AD正常皮肤 − 健康皮肤" };
const SEG = { child: "儿童（0–<12 岁）", adult: "成年（≥12 岁）" };
const SETS = {
  common: { name: "儿童与成年共同集", desc: "儿童与成年两个年龄段均达标且方向一致" },
  child: { name: "儿童特异候选", desc: "仅儿童年龄段达标" },
  adult: { name: "成年特异候选", desc: "仅成年年龄段达标" },
};

const $ = (sel, el = document) => el.querySelector(sel);
const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const fmtP = (x) => (x == null ? "" : x === 0 ? "0" : x < 0.001 ? x.toExponential(2) : +x.toPrecision(3) + "");
const fmtF = (x) => (x == null ? "" : (Math.abs(x) >= 100 ? x.toFixed(0) : x.toFixed(2)));
const fmtE = (x) => (x == null ? "" : x.toFixed(3));
const isSig = (v) => v && v[2] != null && v[2] < S.meta.thresholds.fdr && Math.abs(v[0]) >= S.meta.thresholds.fch;

function groupLabel(spec) {
  const [study, scope, key] = spec;
  if (scope === "seg") return SEG[key];
  if (scope === "bin") return S.meta.binLabels[key] + " 岁";
  return key + " 岁";
}
function groupShort(spec) {
  const [, scope, key] = spec;
  if (scope === "seg") return key === "child" ? "儿童" : "成年";
  if (scope === "bin") return S.meta.binLabels[key];
  return key;
}
function methodTag(study) {
  if (study === "Luo") return '<span class="tag explore">跨研究探索性检验</span>';
  if (study === "Renert-Yuval") return '<span class="tag sum">原文汇总统计</span>';
  return '<span class="tag">本平台 Welch 检验</span>';
}
function methodText(study) {
  return study === "Luo" ? "跨研究探索性检验（Welch+BH）" : study === "Renert-Yuval" ? "原文汇总统计（补充表 E4）" : "本平台 Welch 检验+BH";
}

const OFFLINE = location.protocol === "file:";
window.__AD_DATA = window.__AD_DATA || {};
function loadDataScript(url) {
  return new Promise((resolve, reject) => {
    if (url in window.__AD_DATA) return resolve(window.__AD_DATA[url]);
    const s = document.createElement("script");
    s.src = url.replace(/\.json$/, ".js");
    s.onload = () => (url in window.__AD_DATA ? resolve(window.__AD_DATA[url]) : reject(new Error(url + " 未载入")));
    s.onerror = () => reject(new Error(url + " 不存在"));
    document.head.appendChild(s);
  });
}

async function getJSON(url) {
  if (OFFLINE) return loadDataScript(url);
  const r = await fetch(url);
  if (!r.ok) throw new Error(url + " " + r.status);
  return r.json();
}

async function init() {
  const [meta, idx, samples, keysets, kegg, manifest] = await Promise.all([
    getJSON("data/meta.json"), getJSON("data/index.json"), getJSON("data/samples.json"),
    getJSON("data/keysets.json"), getJSON("data/kegg.json"), getJSON("data/manifest.json"),
  ]);
  S.timing = await getJSON("data/timing.json").catch(() => null);
  Object.assign(S, { meta, samples, keysets, kegg, manifest });
  S.index = idx.genes;
  S.alias = idx.alias;
  for (const g of S.index) {
    S.bySym.set(g[0], g);
    S.searchKeys.push([g[0].toUpperCase(), g]);
  }
  S.segAge = {};
  for (const st of ["Brunner", "Luo"]) {
    S.segAge[st] = {};
    for (const seg of ["child", "adult"]) {
      const a = samples.filter((s) => s.study === st && s.segment === seg && s.age != null).map((s) => s.age);
      S.segAge[st][seg] = a.reduce((x, y) => x + y, 0) / a.length;
    }
  }
  window.addEventListener("hashchange", route);
  document.addEventListener("mousemove", tip);
  document.addEventListener("touchstart", tip, { passive: true });
  route();
}

async function loadGenes(syms) {
  const need = new Set();
  for (const s of syms) {
    const g = S.bySym.get(s);
    if (g && !S.shards.has(g[7])) need.add(g[7]);
  }
  await Promise.all([...need].map(async (id) => S.shards.set(id, await getJSON(`data/genes/${id}.json`))));
  const out = {};
  for (const s of syms) {
    const g = S.bySym.get(s);
    out[s] = g ? S.shards.get(g[7])[s] : null;
  }
  return out;
}

function lookup(q) {
  q = (q || "").trim();
  if (!q) return null;
  const U = q.toUpperCase();
  if (S.bySym.has(q)) return q;
  const passes = [
    (g) => g[0].toUpperCase() === U,
    (g) => g[2] === q,
    (g) => g[1].toUpperCase() === U,
    (g) => g[3].toUpperCase() === U,
  ];
  for (const test of passes) {
    const hit = S.index.find(test);
    if (hit) return hit[0];
  }
  if (S.alias[U]) return S.alias[U];
  const h = S.index.find((g) => g[1].toUpperCase() === "HGNC:" + U);
  return h ? h[0] : null;
}

function suggestions(q) {
  const U = q.trim().toUpperCase();
  if (!U) return [];
  const out = [];
  for (const [k, g] of S.searchKeys) {
    if (k.startsWith(U)) out.push(g);
    if (out.length >= 12) break;
  }
  if (out.length < 12) {
    for (const g of S.index) {
      if (out.includes(g)) continue;
      if (g[1].toUpperCase().includes(U) || g[2] === U || g[3].toUpperCase().startsWith(U)) out.push(g);
      if (out.length >= 12) break;
    }
  }
  if (S.alias[U] && !out.find((g) => g[0] === S.alias[U])) out.unshift(S.bySym.get(S.alias[U]));
  return out.filter(Boolean);
}

function route() {
  const parts = location.hash.replace(/^#\/?/, "").split("/");
  const page = parts[0] || "gene";
  document.querySelectorAll("#nav a").forEach((a) => a.classList.toggle("active", a.dataset.page === page));
  hideTip();
  if (page === "gene") {
    if (parts[1]) S.gene = decodeURIComponent(parts[1]);
    renderGene();
  } else if (page === "sets") {
    if (parts[1] && SETS[parts[1]]) { if (S.setTab !== parts[1]) { S.setTab = parts[1]; S.setPage = 1; } }
    renderSets();
  } else if (page === "kegg") renderKegg();
  else if (page === "samples") renderSamples();
  else if (page === "methods") renderMethods();
}

// ------------------------------------------------------------------ tooltip
function tip(e) {
  const t = e.target.closest && e.target.closest("[data-tip]");
  const box = $("#tooltip");
  if (!t) { box.hidden = true; return; }
  const p = e.touches ? e.touches[0] : e;
  box.innerHTML = t.getAttribute("data-tip");
  box.hidden = false;
  const w = box.offsetWidth, h = box.offsetHeight;
  let x = p.clientX + 14, y = p.clientY + 14;
  if (x + w > innerWidth - 6) x = p.clientX - w - 14;
  if (y + h > innerHeight - 6) y = p.clientY - h - 14;
  box.style.left = Math.max(4, x) + "px";
  box.style.top = Math.max(4, y) + "px";
}
function hideTip() { $("#tooltip").hidden = true; }

// ------------------------------------------------------------------ CSV
function csvCell(v) {
  if (v == null) return "";
  const s = String(v);
  return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
}
function download(name, rows) {
  const text = "\ufeff" + rows.map((r) => r.map(csvCell).join(",")).join("\r\n") + "\r\n";
  const blob = new Blob([text], { type: "text/csv;charset=utf-8" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = name;
  document.body.appendChild(a);
  a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}
function wideHeader(extra = []) {
  const h = [...extra, "基因符号", "HGNC ID", "Entrez ID", "基因名称", "所属关键基因集"];
  for (const d of S.meta.deSpec) {
    const b = `${d[0]}|${groupShort(d)}|${COMP[d[3]]}`;
    h.push(b + "|差异方向", b + "|FCH", b + "|P值", b + "|FDR");
  }
  for (const e of S.meta.exprSpec) {
    const b = `${e[0]}|${groupShort(e)}|${TISSUE[e[3]]}`;
    h.push(b + "|表达均值", b + "|样本数");
  }
  return h;
}
const SETNAME = { common: "儿童与成年共同集", child: "儿童特异候选", adult: "成年特异候选", opposite: "儿童/成年方向相反" };
function wideRow(sym, rec, extra = []) {
  const g = S.bySym.get(sym);
  const row = [...extra, sym, g ? g[1] : "", g ? g[2] : "", g ? g[4] : "", g && g[6] ? SETNAME[g[6]] : ""];
  S.meta.deSpec.forEach((d, j) => {
    const v = rec ? rec.de[j] : null;
    if (!v) row.push("", "", "", "");
    else row.push(v[0] > 0 ? "上调" : v[0] < 0 ? "下调" : "", v[0], v[1], v[2]);
  });
  S.meta.exprSpec.forEach((e, j) => {
    const v = rec ? rec.ex[j] : null;
    row.push(v == null ? "" : v, v == null ? "" : e[4]);
  });
  return row;
}
async function downloadGeneList(name, syms, extraHead = [], extraFn = () => []) {
  const recs = await loadGenes(syms);
  const rows = [wideHeader(extraHead)];
  for (const s of syms) rows.push(wideRow(s, recs[s], extraFn(s)));
  download(name, rows);
}

// ------------------------------------------------------------------ gene page
function renderGene() {
  const app = $("#app");
  app.innerHTML = `
  <div class="card">
    <div class="search-bar">
      <input id="q" type="text" placeholder="输入基因符号、别名、HGNC ID、Entrez ID 或 Ensembl ID，例如 CCL17 / HGNC:10615 / 6361" autocomplete="off" value="${esc(S.gene)}">
      <button class="btn primary" id="go">查询</button>
      <span class="muted small">示例：</span>
      ${["CCL17", "FLG", "IL13", "S100A9"].map((g) => `<button class="btn ex" data-g="${g}">${g}</button>`).join("")}
      <div class="suggest" id="sug" hidden></div>
    </div>
    <div id="qerr" class="fail small" style="margin-top:6px"></div>
  </div>
  <div id="gene-body"><div class="loading">载入基因数据…</div></div>`;
  const q = $("#q"), sug = $("#sug");
  let hl = -1;
  const go = (val) => {
    const s = lookup(val);
    if (!s) { $("#qerr").textContent = `未找到「${val}」，请检查基因符号或 ID。`; return; }
    sug.hidden = true;
    location.hash = "#/gene/" + encodeURIComponent(s);
  };
  q.addEventListener("input", () => {
    const list = suggestions(q.value);
    hl = -1;
    sug.innerHTML = list.map((g) => `<div data-g="${esc(g[0])}"><b>${esc(g[0])}</b> <span class="muted small">${esc(g[1])} · Entrez ${esc(g[2])} · ${esc(g[4])}</span></div>`).join("");
    sug.hidden = !list.length;
  });
  q.addEventListener("keydown", (e) => {
    const items = [...sug.children];
    if (e.key === "ArrowDown" || e.key === "ArrowUp") {
      e.preventDefault();
      hl = (hl + (e.key === "ArrowDown" ? 1 : -1) + items.length) % items.length;
      items.forEach((x, i) => x.classList.toggle("hl", i === hl));
    } else if (e.key === "Enter") {
      go(hl >= 0 && items[hl] ? items[hl].dataset.g : q.value);
    } else if (e.key === "Escape") sug.hidden = true;
  });
  sug.addEventListener("click", (e) => { const d = e.target.closest("[data-g]"); if (d) go(d.dataset.g); });
  $("#go").onclick = () => go(q.value);
  app.querySelectorAll(".ex").forEach((b) => (b.onclick = () => go(b.dataset.g)));
  document.addEventListener("click", (e) => { if (!e.target.closest(".search-bar")) sug.hidden = true; }, { once: true });
  drawGene();
}

async function drawGene() {
  const sym = S.gene;
  const g = S.bySym.get(sym);
  const body = $("#gene-body");
  if (!g) { body.innerHTML = `<div class="card fail">未找到基因 ${esc(sym)}</div>`; return; }
  const rec = (await loadGenes([sym]))[sym];
  if (S.gene !== sym || !$("#gene-body")) return;
  const setBadge = g[6] ? `<span class="chip" onclick="location.hash='#/sets/${g[6] === "opposite" ? "common" : g[6]}'">${SETNAME[g[6]]}</span>` : '<span class="muted small">未进入关键基因集</span>';
  const avail = ["B", "L", "R"].map((k, i) => (g[5].includes(k) ? ["Brunner", "Luo", "Renert-Yuval"][i] : null)).filter(Boolean).join("、");
  body.innerHTML = `
  <div class="card gene-head" id="gene-head" data-gene="${esc(sym)}">
    <span class="sym">${esc(sym)}</span><span>${esc(g[4])}</span>
    <span class="muted small">${esc(g[1])} · Entrez ${esc(g[2] || "—")} · ${esc(g[3] || "—")}</span>
    <span class="small">数据来源：${avail || "—"}</span> ${setBadge}
  </div>
  <div class="layout">
    <div>
      <div class="card">
        <div class="row" style="justify-content:space-between">
          <h3 style="margin:0">表达随年龄变化</h3>
          <div class="row">
            <button class="btn mode ${S.mode === "seg" ? "on" : ""}" data-m="seg">两个目标年龄段</button>
            <button class="btn mode ${S.mode === "bin" ? "on" : ""}" data-m="bin">三岁分箱</button>
          </div>
        </div>
        <div class="legend"><span><i style="background:${TCOLOR.N}"></i>健康皮肤</span><span><i style="background:${TCOLOR.NL}"></i>AD正常皮肤</span><span><i style="background:${TCOLOR.LS}"></i>AD 病灶</span><span>── 病灶均值→健康皮肤均值</span><span>- - 病灶均值→AD正常皮肤均值</span></div>
        <div class="chart-wrap" id="expr-charts">${exprChart("Brunner", rec)}${exprChart("Luo", rec)}</div>
        <div class="muted small">Renert-Yuval 仅提供汇总统计（无逐样本表达），故只出现在差异图与差异表中。Luo 外部健康对照无具体年龄，仅计入两个目标年龄段，不进入三岁分箱。</div>
      </div>
      <div class="card">
        <h3>差异倍数：${COMP["LS-NL"]}</h3>
        <div class="chart-wrap" id="diff-lsnl">${diffChart("LS-NL", rec)}</div>
        <div class="muted small">Luo 队列无 AD正常皮肤样本；Renert-Yuval 使用原文 LS vs NL 结果。纵轴为对数刻度的带符号 FCH，红色为上调、蓝色为下调，虚线为 |FCH| = 2。</div>
      </div>
      <div class="card">
        <h3>差异倍数：${COMP["LS-N"]}</h3>
        <div class="chart-wrap" id="diff-lsn">${diffChart("LS-N", rec)}</div>
      </div>
    </div>
    <div class="card evidence" id="evidence">${evidenceCards(sym, rec)}</div>
  </div>
  <div class="card">
    <div class="row" style="justify-content:space-between">
      <h3 style="margin:0">差异表（${esc(sym)}）</h3>
      <button class="btn primary" id="dl-gene">下载 ${esc(sym)} 单基因 CSV</button>
    </div>
    <div class="table-wrap" style="margin-top:8px">${diffTable(rec)}</div>
  </div>`;
  body.querySelectorAll(".mode").forEach((b) => (b.onclick = () => { S.mode = b.dataset.m; drawGene(); }));
  $("#dl-gene").onclick = () => downloadSingle(sym, rec);
}

function chartWidth() {
  const body = $("#gene-body") || $("#app");
  const w = (body ? body.clientWidth : innerWidth) - (innerWidth > 1100 ? 374 : 0) - 34;
  return Math.max(300, Math.min(1100, w));
}

function exprChart(study, rec) {
  const W = chartWidth(), H = W < 500 ? 230 : 250, m = { l: 58, r: 14, t: 26, b: 40 };
  const xmax = 90;
  const specs = S.meta.exprSpec.map((e, j) => [e, j]).filter(([e]) => e[0] === study && e[1] === S.mode);
  const pts = [];
  const off = S.mode === "seg" ? 2.6 : 0.75;
  const dx = { N: -off, NL: 0, LS: off };
  for (const [e, j] of specs) {
    const v = rec ? rec.ex[j] : null;
    if (v == null) continue;
    const xc = S.mode === "seg" ? S.segAge[study][e[2]] : e[2] * 3 + 1.5;
    pts.push({ key: e[2], t: e[3], v, n: e[4], x: xc + dx[e[3]], spec: e });
  }
  const title = `<text x="${m.l}" y="16" font-size="13" font-weight="600" fill="#17362c">${STUDY[study].full}（${STUDY[study].gse}）</text>`;
  if (!pts.length) return `<svg viewBox="0 0 ${W} 70" width="${W}" height="70" role="img">${title}<text x="${m.l}" y="48" fill="#6f6a5f" font-size="12">该基因不在 ${study} 的可用基因中（数据缺失，留空）</text></svg>`;
  let lo = Math.min(...pts.map((p) => p.v)), hi = Math.max(...pts.map((p) => p.v));
  const pad = Math.max((hi - lo) * 0.12, 0.3);
  lo -= pad; hi += pad;
  const X = (x) => m.l + (x / xmax) * (W - m.l - m.r);
  const Y = (y) => m.t + (1 - (y - lo) / (hi - lo)) * (H - m.t - m.b);
  let s = `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" class="expr-chart" data-study="${study}" role="img">${title}`;
  s += `<rect x="${X(0)}" y="${m.t}" width="${X(12) - X(0)}" height="${H - m.t - m.b}" fill="#f4efe3"/>`;
  s += `<text x="${X(6)}" y="${m.t + 12}" text-anchor="middle" font-size="11" fill="#8a7d62">儿童</text><text x="${X(14)}" y="${m.t + 12}" font-size="11" fill="#8a7d62">成年 →</text>`;
  const step = niceStep(hi - lo);
  for (let y = Math.ceil(lo / step) * step; y <= hi; y += step) {
    s += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(y)}" y2="${Y(y)}" stroke="#ece6da"/><text x="${m.l - 6}" y="${Y(y) + 4}" font-size="11" text-anchor="end" fill="#6f6a5f">${+y.toFixed(2)}</text>`;
  }
  for (let x = 0; x <= xmax; x += 10) s += `<line x1="${X(x)}" x2="${X(x)}" y1="${H - m.b}" y2="${H - m.b + 4}" stroke="#999"/><text x="${X(x)}" y="${H - m.b + 16}" font-size="11" text-anchor="middle" fill="#6f6a5f">${x}</text>`;
  s += `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}" stroke="#999"/>`;
  s += `<text x="${(W + m.l) / 2}" y="${H - 6}" font-size="12" text-anchor="middle" fill="#2a2a26">年龄（岁）</text>`;
  s += `<text transform="translate(14 ${(H - m.b + m.t) / 2}) rotate(-90)" font-size="11.5" text-anchor="middle" fill="#2a2a26">基因表达值 ${STUDY[study].unit}</text>`;
  const byKey = {};
  for (const p of pts) (byKey[p.key] = byKey[p.key] || {})[p.t] = p;
  for (const k in byKey) {
    const ls = byKey[k].LS;
    if (!ls) continue;
    for (const t of ["N", "NL"]) {
      const o = byKey[k][t];
      if (o) s += `<line class="link link-${t}" x1="${X(ls.x)}" y1="${Y(ls.v)}" x2="${X(o.x)}" y2="${Y(o.v)}" stroke="${TCOLOR[t]}" stroke-width="1.6" ${t === "NL" ? 'stroke-dasharray="4 3"' : ""}/>`;
    }
  }
  for (const t of ["N", "NL", "LS"]) {
    for (const p of pts.filter((q) => q.t === t)) {
      const tipTxt = `<b>${study}</b> · ${groupLabel(p.spec)}<br>${TISSUE[t]}：均值 ${fmtE(p.v)}<br>样本数 n = ${p.n}`;
      s += `<circle class="pt" cx="${X(p.x)}" cy="${Y(p.v)}" r="${S.mode === "seg" ? 6 : 4.5}" fill="${TCOLOR[t]}" stroke="#fff" stroke-width="1.2" data-tip="${esc(tipTxt)}"/>`;
    }
  }
  return s + "</svg>";
}
function niceStep(range) {
  const raw = range / 5, p = Math.pow(10, Math.floor(Math.log10(raw)));
  const f = raw / p;
  return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
}

function diffChart(comp, rec) {
  const cats = [];
  S.meta.deSpec.forEach((d, j) => {
    if (d[3] !== comp) return;
    if (d[1] === "bin" && S.mode !== "bin") return;
    cats.push([d, j]);
  });
  const W = Math.max(chartWidth(), 70 + cats.length * 40), H = 260, m = { l: 56, r: 10, t: 14, b: 66 };
  const vals = cats.map(([d, j]) => (rec ? rec.de[j] : null));
  const lv = vals.map((v) => (v ? Math.sign(v[0]) * Math.log2(Math.abs(v[0])) : 0));
  const top = Math.max(2, Math.ceil(Math.max(...lv.map(Math.abs), 1)));
  const Y = (y) => m.t + ((top - y) / (2 * top)) * (H - m.t - m.b);
  const bw = (W - m.l - m.r) / Math.max(cats.length, 1);
  let s = `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" class="diff-chart" data-comp="${comp}" role="img">`;
  const tickStep = top > 8 ? 2 : 1;
  for (let k = -top; k <= top; k += tickStep) {
    const lab = k === 0 ? "±1" : (k > 0 ? "" : "−") + Math.pow(2, Math.abs(k));
    s += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(k)}" y2="${Y(k)}" stroke="${k === 0 ? "#888" : "#eee7da"}"/><text x="${m.l - 6}" y="${Y(k) + 4}" font-size="11" text-anchor="end" fill="#6f6a5f">${lab}</text>`;
  }
  for (const k of [1, -1]) s += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(k)}" y2="${Y(k)}" stroke="#b9ae97" stroke-dasharray="5 4"/>`;
  s += `<text transform="translate(14 ${(H - m.b + m.t) / 2}) rotate(-90)" font-size="11.5" text-anchor="middle" fill="#2a2a26">基因差异倍数（FCH，对数刻度）</text>`;
  let prev = null;
  cats.forEach(([d, j], i) => {
    const v = vals[i];
    const x = m.l + i * bw;
    if (prev !== d[0]) {
      if (i > 0) s += `<line x1="${x}" x2="${x}" y1="${m.t}" y2="${H - 22}" stroke="#d8d0c0"/>`;
      const cnt = cats.filter(([dd]) => dd[0] === d[0]).length;
      s += `<text x="${x + (cnt * bw) / 2}" y="${H - 6}" font-size="12" font-weight="600" text-anchor="middle" fill="#17362c">${d[0]}</text>`;
      prev = d[0];
    }
    s += `<text x="${x + bw / 2}" y="${H - m.b + 16}" font-size="10.5" text-anchor="middle" fill="#2a2a26">${esc(groupShort(d))}</text>`;
    s += `<text x="${x + bw / 2}" y="${H - m.b + 30}" font-size="9.5" text-anchor="middle" fill="#8a8578">n=${d[4]}/${d[5]}</text>`;
    if (!v) {
      s += `<text x="${x + bw / 2}" y="${Y(0) - 4}" font-size="10" text-anchor="middle" fill="#aaa">无数据</text>`;
      return;
    }
    const y0 = Y(0), y1 = Y(lv[i]);
    const tipTxt = `<b>${d[0]}</b> · ${groupLabel(d)}<br>${COMP[comp]}<br>FCH = ${fmtF(v[0])}<br>P = ${fmtP(v[1])}　FDR = ${fmtP(v[2])}<br>n = ${d[4]} / ${d[5]}　${methodText(d[0])}`;
    s += `<rect class="bar ${v[0] > 0 ? "pos" : "neg"}" x="${x + bw * 0.2}" width="${bw * 0.6}" y="${Math.min(y0, y1)}" height="${Math.max(1.5, Math.abs(y1 - y0))}" fill="${v[0] > 0 ? "#c0392b" : "#2e6fb5"}" opacity="${isSig(v) ? 1 : 0.55}" data-tip="${esc(tipTxt)}"/>`;
    if (isSig(v)) s += `<text x="${x + bw / 2}" y="${v[0] > 0 ? y1 - 3 : y1 + 11}" font-size="11" text-anchor="middle" fill="#2a2a26">*</text>`;
  });
  return s + `</svg><div class="muted small">* FDR &lt; 0.05 且 |FCH| ≥ 2；浅色柱为未达标。悬停（或轻触）柱子查看数值。</div>`;
}

function callText(c) {
  if (c === 1) return '<span class="up">↑ 达标</span>';
  if (c === -1) return '<span class="down">↓ 达标</span>';
  if (c === "x") return '<span class="muted">方向冲突</span>';
  if (c === 0) return '<span class="muted">未达标</span>';
  return '<span class="muted">不可检验</span>';
}
function deLine(rec, filter) {
  return S.meta.deSpec.map((d, j) => [d, j]).filter(([d]) => filter(d)).map(([d, j]) => {
    const v = rec ? rec.de[j] : null;
    const val = v ? `<span class="${isSig(v) ? (v[0] > 0 ? "up" : "down") : ""}">FCH ${fmtF(v[0])}</span>，FDR ${fmtP(v[2])}` : '<span class="muted">缺失</span>';
    return `<div class="ev-line">${groupShort(d)} · ${COMP[d[3]]}：${val}</div>`;
  }).join("");
}
function evidenceCards(sym, rec) {
  const c = rec ? rec.c : { child: {}, adult: {} };
  const cnt = S.meta.counts;
  const card = (st, info, filter) => `
    <div class="ev-study" data-study="${st}">
      <div class="ev-title">${STUDY[st].full} ${methodTag(st)}</div>
      <div class="ev-line muted">PMID <a href="https://pubmed.ncbi.nlm.nih.gov/${STUDY[st].pmid}/" target="_blank" rel="noopener">${STUDY[st].pmid}</a> · ${STUDY[st].gse}</div>
      <div class="ev-line muted">${info}</div>
      <div class="ev-line">关键集判定：儿童 ${callText(c.child[st])}；成年 ${callText(c.adult[st])}</div>
      ${deLine(rec, filter)}
    </div>`;
  const bg = cnt.brunnerGroups, lg = cnt.luoGroups, rn = cnt.ryN;
  return `<h3>三项研究证据（${esc(sym)}）</h3>
    ${card("Brunner", `微阵列 108 份皮肤；儿童 N/NL/LS = ${bg.child_N}/${bg.child_NL}/${bg.child_LS}，成年 ${bg.adult_N}/${bg.adult_NL}/${bg.adult_LS}`, (d) => d[0] === "Brunner" && d[1] === "seg")}
    ${card("Luo", `RNA-seq 29 份皮肤 + 14 份外部健康对照；儿童 LS/N = ${lg.child_LS}/${lg.child_N}，成年 ${lg.adult_LS}/${lg.adult_N}`, (d) => d[0] === "Luo" && d[1] === "seg")}
    ${card("Renert-Yuval", `补充表 E4 汇总统计；AD/对照：0–5 岁 ${rn.Infant.join("/")}，6–11 岁 ${rn.Child.join("/")}，12–17 岁 ${rn.Adolescent.join("/")}，≥18 岁 ${rn.Adult.join("/")}`, (d) => d[0] === "Renert-Yuval" && d[3] !== "NL-N")}
    <div class="muted small">判定标准：AD 病灶 − 健康皮肤 FDR &lt; 0.05 且 |FCH| ≥ 2。Renert-Yuval 的儿童段取 0–5 与 6–11 岁、成年段取 12–17 与 ≥18 岁，任一组达标即计一次。</div>`;
}

function diffTable(rec) {
  let h = `<table class="data" id="diff-table"><thead><tr><th>研究</th><th>年龄组</th><th>比较</th><th>病灶/比较组 n</th><th>对照组 n</th><th>FCH</th><th>P 值</th><th>FDR</th><th>方法</th></tr></thead><tbody>`;
  S.meta.deSpec.forEach((d, j) => {
    const v = rec ? rec.de[j] : null;
    h += `<tr class="${isSig(v) ? "sig" : ""}"><td>${d[0]}</td><td>${groupLabel(d)}</td><td>${COMP[d[3]]}</td><td class="num">${d[4]}</td><td class="num">${d[5]}</td>
      <td class="num ${v ? (v[0] > 0 ? "up" : "down") : ""}">${v ? fmtF(v[0]) : ""}</td><td class="num">${v ? fmtP(v[1]) : ""}</td><td class="num">${v ? fmtP(v[2]) : ""}</td><td>${methodTag(d[0])}</td></tr>`;
  });
  return h + "</tbody></table>";
}

function downloadSingle(sym, rec) {
  const g = S.bySym.get(sym);
  const rows = [["记录类型", "基因符号", "HGNC ID", "Entrez ID", "研究", "年龄组", "比较或组织", "差异方向", "FCH", "P值", "FDR", "表达均值", "样本数（病灶/比较组）", "样本数（对照组）", "方法"]];
  S.meta.deSpec.forEach((d, j) => {
    const v = rec ? rec.de[j] : null;
    rows.push(["差异", sym, g[1], g[2], d[0], groupLabel(d), COMP[d[3]], v ? (v[0] > 0 ? "上调" : "下调") : "", v ? v[0] : "", v ? v[1] : "", v ? v[2] : "", "", d[4], d[5], methodText(d[0])]);
  });
  S.meta.exprSpec.forEach((e, j) => {
    const v = rec ? rec.ex[j] : null;
    rows.push(["表达均值", sym, g[1], g[2], e[0], groupLabel(e), TISSUE[e[3]], "", "", "", "", v == null ? "" : v, e[4], "", STUDY[e[0]].unit]);
  });
  download(`${sym}_单基因_差异与表达.csv`, rows);
}

// ------------------------------------------------------------------ key sets
function renderSets() {
  const ks = S.keysets;
  const cards = Object.entries(SETS).map(([k, v]) => {
    const list = ks[k];
    const up = list.filter((r) => (k === "adult" ? r[2] : r[1]) > 0).length;
    return `<div class="set-card ${S.setTab === k ? "on" : ""}" data-set="${k}"><div class="small muted">${v.desc}</div><div class="cnt">${list.length}</div><div><b>${v.name}</b></div><div class="small"><span class="up">↑ ${up}</span>　<span class="down">↓ ${list.length - up}</span></div></div>`;
  }).join("");
  const list = ks[S.setTab].filter((r) => !S.setFilter || r[0].toUpperCase().includes(S.setFilter.toUpperCase()));
  const per = 20, pages = Math.max(1, Math.ceil(list.length / per));
  S.setPage = Math.min(S.setPage, pages);
  const slice = list.slice((S.setPage - 1) * per, S.setPage * per);
  const dir = (d) => (d > 0 ? '<span class="up">↑ 上调</span>' : d < 0 ? '<span class="down">↓ 下调</span>' : '<span class="muted">—</span>');
  const segName = { child: "儿童", adult: "成年" };
  $("#app").innerHTML = `
  <div class="card"><h2>三个关键基因集</h2>
    <div class="small muted">规则：每个年龄段（儿童 0–&lt;12 岁，成年 ≥12 岁）须至少两项研究同向达到 FDR &lt; 0.05 且 |FCH| ≥ 2（AD 病灶 − 健康皮肤），同一研究计一次。儿童、成年均达标且同向 → 共同集；仅儿童达标 → 儿童特异候选；仅成年达标 → 成年特异候选。另有 ${ks.opposite.length} 个基因两段均达标但方向相反，未归入任何集合。</div>
  </div>
  <div class="set-cards">${cards}</div>
  <div class="card">
    <div class="row" style="justify-content:space-between">
      <h3 style="margin:0">${SETS[S.setTab].name}（${list.length}）</h3>
      <div class="row"><input type="text" id="set-filter" placeholder="筛选基因符号" value="${esc(S.setFilter)}"><button class="btn primary" id="dl-set">下载当前集合完整名单（CSV）</button></div>
    </div>
    <div class="table-wrap" style="margin-top:8px"><table class="data" id="set-table"><thead><tr><th>#</th><th>基因</th><th>名称</th><th>儿童方向</th><th>成年方向</th><th>支持证据（研究·年龄组 FCH / FDR）</th></tr></thead><tbody>
    ${slice.map((r, i) => `<tr><td>${(S.setPage - 1) * per + i + 1}</td><td><a href="#/gene/${encodeURIComponent(r[0])}" class="gene-link"><b>${esc(r[0])}</b></a></td><td class="small">${esc((S.bySym.get(r[0]) || [])[4] || "")}</td><td>${dir(r[1])}</td><td>${dir(r[2])}</td>
      <td class="small">${r[3].map((e) => `<span class="chip" title="${e[1]} ${segName[e[0]]}">${e[1]}·${e[1] === "Renert-Yuval" ? e[2] + "岁" : segName[e[0]]} <span class="${e[3] > 0 ? "up" : "down"}">${fmtF(e[3])}</span> / ${fmtP(e[4])}</span>`).join("")}</td></tr>`).join("")}
    </tbody></table></div>
    <div class="pager"><button class="btn" id="pg-prev" ${S.setPage <= 1 ? "disabled" : ""}>上一页</button><span id="pg-info">第 ${S.setPage} / ${pages} 页</span><button class="btn" id="pg-next" ${S.setPage >= pages ? "disabled" : ""}>下一页</button></div>
  </div>`;
  document.querySelectorAll(".set-card").forEach((c) => (c.onclick = () => { S.setTab = c.dataset.set; S.setPage = 1; location.hash = "#/sets/" + c.dataset.set; }));
  $("#pg-prev").onclick = () => { S.setPage--; renderSets(); };
  $("#pg-next").onclick = () => { S.setPage++; renderSets(); };
  const f = $("#set-filter");
  f.oninput = () => { S.setFilter = f.value; S.setPage = 1; renderSets(); const nf = $("#set-filter"); nf.focus(); nf.setSelectionRange(nf.value.length, nf.value.length); };
  $("#dl-set").onclick = () => {
    const syms = ks[S.setTab].map((r) => r[0]);
    downloadGeneList(`关键基因集_${SETS[S.setTab].name}_${syms.length}基因.csv`, syms);
  };
}

// ------------------------------------------------------------------ KEGG
function keggRows(setKey) {
  const K = S.kg, q = K.q.trim().toLowerCase();
  return S.kegg.enrich[setKey].rows.filter((r) => {
    const p = S.kegg.pathways[r.id];
    if ((K.metric === "fdr" ? r.fdr : r.p) >= K.cut) return false;
    if (r.k < K.minHits) return false;
    if (q && !(p.zh.toLowerCase().includes(q) || p.en.toLowerCase().includes(q) || r.id.toLowerCase().includes(q))) return false;
    return true;
  });
}
function renderKegg() {
  const K = S.kg;
  $("#app").innerHTML = `
  <div class="card"><h2>KEGG 通路富集</h2>
    <div class="small muted">对三个关键基因集分别做单侧超几何检验；共同背景为「在两个年龄段均至少有两项研究可检验、且有 KEGG 注释」的 ${S.kegg.background} 个基因；BH 校正按集合独立进行。</div>
    <div class="filters" style="margin-top:10px">
      <label>指标 <select id="kg-metric"><option value="fdr" ${K.metric === "fdr" ? "selected" : ""}>FDR</option><option value="p" ${K.metric === "p" ? "selected" : ""}>富集 P 值</option></select></label>
      <label>阈值 &lt; <input type="number" id="kg-cut" step="0.01" min="0" max="1" value="${K.cut}" style="width:80px"></label>
      <label>最低命中数 ≥ <input type="number" id="kg-min" step="1" min="0" value="${K.minHits}" style="width:64px"></label>
      <label>通路名称 <input type="text" id="kg-q" placeholder="中文 / English / hsa ID" value="${esc(K.q)}"></label>
      <button class="btn" id="kg-reset">恢复默认（FDR &lt; 0.05，命中 ≥ 3）</button>
    </div>
  </div>
  <div class="kegg-cols" id="kegg-cols"></div>`;
  const upd = () => {
    K.metric = $("#kg-metric").value;
    K.cut = parseFloat($("#kg-cut").value);
    if (isNaN(K.cut)) K.cut = 1;
    K.minHits = parseInt($("#kg-min").value || "0", 10);
    K.q = $("#kg-q").value;
    drawKeggCols();
  };
  ["#kg-metric", "#kg-cut", "#kg-min", "#kg-q"].forEach((s) => $(s).addEventListener("input", upd));
  $("#kg-reset").onclick = () => { Object.assign(K, { metric: "fdr", cut: 0.05, minHits: 3, q: "" }); renderKegg(); };
  drawKeggCols();
}
function drawKeggCols() {
  const K = S.kg;
  $("#kegg-cols").innerHTML = Object.keys(SETS).map((sk) => {
    const E = S.kegg.enrich[sk];
    const rows = keggRows(sk);
    return `<div class="card kegg-col" data-set="${sk}">
      <h3>${SETS[sk].name} <span class="muted small">（集合 ${E.setSize} 基因，背景内 ${E.N} / ${E.M}）</span></h3>
      <div class="small muted kg-count">符合条件通路 <b>${rows.length}</b> / ${E.rows.length}</div>
      <div class="table-wrap"><table class="data"><thead><tr><th>KEGG ID</th><th>通路名称（中文 / English）</th><th>命中</th><th>P 值</th><th>FDR</th></tr></thead><tbody>
      ${rows.map((r) => {
        const p = S.kegg.pathways[r.id];
        const open = K.open && K.open[0] === sk && K.open[1] === r.id;
        let tr = `<tr class="click ${open ? "open" : ""}" data-set="${sk}" data-id="${r.id}"><td>${r.id}</td><td class="pw-name">${esc(p.zh)}<div class="small muted">${esc(p.en)}</div></td><td class="num">${r.k}/${r.n}</td><td class="num">${fmtP(r.p)}</td><td class="num">${fmtP(r.fdr)}</td></tr>`;
        if (open) tr += `<tr class="expand"><td colspan="5">
          <div class="small"><b>命中基因（${r.k}）：</b>${r.hits.map((g) => `<a class="chip" href="#/gene/${encodeURIComponent(g)}">${esc(g)}</a>`).join("")}</div>
          <div class="row" style="margin-top:8px"><select class="kg-scope"><option value="set">本集合（${SETS[sk].name}）命中基因</option><option value="union">三集合命中并集</option><option value="all">通路全部注释基因（${p.genes.length}）</option></select>
          <button class="btn primary kg-dl" data-set="${sk}" data-id="${r.id}">下载通路 CSV</button></div></td></tr>`;
        return tr;
      }).join("") || `<tr><td colspan="5" class="muted">无符合条件的通路</td></tr>`}
      </tbody></table></div></div>`;
  }).join("");
  document.querySelectorAll("#kegg-cols tr.click").forEach((tr) => (tr.onclick = () => {
    const key = [tr.dataset.set, tr.dataset.id];
    S.kg.open = S.kg.open && S.kg.open[0] === key[0] && S.kg.open[1] === key[1] ? null : key;
    drawKeggCols();
  }));
  document.querySelectorAll(".kg-dl").forEach((b) => (b.onclick = (e) => {
    e.stopPropagation();
    const scope = b.parentElement.querySelector(".kg-scope").value;
    downloadPathway(b.dataset.set, b.dataset.id, scope);
  }));
}
function downloadPathway(sk, pid, scope) {
  const p = S.kegg.pathways[pid];
  const hitsIn = {};
  for (const k of Object.keys(SETS)) {
    const r = S.kegg.enrich[k].rows.find((x) => x.id === pid);
    for (const g of r ? r.hits : []) (hitsIn[g] = hitsIn[g] || []).push(SETS[k].name);
  }
  let syms, label;
  if (scope === "set") { syms = S.kegg.enrich[sk].rows.find((x) => x.id === pid).hits; label = `${SETS[sk].name}命中`; }
  else if (scope === "union") { syms = Object.keys(hitsIn).sort(); label = "三集合命中并集"; }
  else { syms = p.genes; label = "全部注释基因"; }
  downloadGeneList(`KEGG_${pid}_${p.zh.replace(/[\\/:*?"<>|]/g, "_")}_${label}_${syms.length}基因.csv`, syms,
    ["KEGG ID", "通路中文名", "通路英文名", "下载范围", "命中的关键基因集"],
    (s) => [pid, p.zh, p.en, label, (hitsIn[s] || []).join("；")]);
}

// ------------------------------------------------------------------ samples
function renderSamples() {
  const F = S.sf;
  const bins = [...new Set(S.samples.map((s) => s.bin).filter(Boolean))].sort((a, b) => parseFloat(a) - parseFloat(b));
  const list = S.samples.filter((s) => (!F.study || s.study === F.study) && (!F.tissue || s.tissue === F.tissue || (F.tissue !== "N" && s.tissue === "LS/NL")) &&
    (!F.age || (F.age.startsWith("seg:") ? s.segment === F.age.slice(4) : s.bin === F.age.slice(4))));
  const nOf = (s) => s.n || 1;
  const summ = {};
  for (const s of list) {
    const k = `${s.study}|${s.segment}|${s.tissue}`;
    summ[k] = (summ[k] || 0) + nOf(s);
  }
  const perSample = list.filter((s) => !s.n).length;
  $("#app").innerHTML = `
  <div class="card"><h2>样本信息</h2>
    <div class="filters">
      <label>研究 <select id="sf-study"><option value="">全部</option>${["Brunner", "Luo", "Renert-Yuval"].map((s) => `<option ${F.study === s ? "selected" : ""}>${s}</option>`).join("")}</select></label>
      <label>年龄 <select id="sf-age"><option value="">全部</option><option value="seg:child" ${F.age === "seg:child" ? "selected" : ""}>儿童（0–&lt;12 岁）</option><option value="seg:adult" ${F.age === "seg:adult" ? "selected" : ""}>成年（≥12 岁）</option>
        ${bins.map((b) => `<option value="bin:${b}" ${F.age === "bin:" + b ? "selected" : ""}>三岁分箱 ${b} 岁</option>`).join("")}</select></label>
      <label>组织 <select id="sf-tissue"><option value="">全部</option>${["N", "NL", "LS"].map((t) => `<option value="${t}" ${F.tissue === t ? "selected" : ""}>${TISSUE[t]}</option>`).join("")}</select></label>
      <button class="btn" id="sf-dl">下载筛选结果 CSV</button>
    </div>
    <div class="small" style="margin-top:8px" id="sf-count">当前筛选：逐样本记录 <b>${perSample}</b> 条${list.length - perSample ? `，Renert-Yuval 汇总组 ${list.length - perSample} 行（受试者 ${list.filter((s) => s.n).reduce((a, s) => a + s.n, 0)} 人）` : ""}。</div>
    <div class="small muted">${Object.entries(summ).map(([k, v]) => { const [st, seg, t] = k.split("|"); return `${st}·${SEG[seg] || seg}·${TISSUE[t]} ${v}`; }).join("；")}</div>
  </div>
  <div class="card"><div class="table-wrap"><table class="data" id="sample-table"><thead><tr><th>研究</th><th>GSM</th><th>样本标题/矩阵列名</th><th>组织</th><th>年龄（岁）</th><th>年龄段</th><th>三岁分箱</th><th>人数</th><th>来源</th><th>平台/数据类型</th></tr></thead><tbody>
  ${list.map((s) => `<tr><td>${s.study}</td><td>${s.gsm ? `<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${s.gsm}" target="_blank" rel="noopener">${s.gsm}</a>` : ""}</td><td>${esc(s.label)}</td><td>${TISSUE[s.tissue]}</td><td class="num">${s.age ?? ""}</td><td>${SEG[s.segment]}</td><td>${s.bin}</td><td class="num">${s.n || 1}</td><td class="small">${esc(s.source)}</td><td class="small">${esc(s.platform)}</td></tr>`).join("")}
  </tbody></table></div></div>`;
  const upd = () => { F.study = $("#sf-study").value; F.age = $("#sf-age").value; F.tissue = $("#sf-tissue").value; renderSamples(); };
  ["#sf-study", "#sf-age", "#sf-tissue"].forEach((s) => ($(s).onchange = upd));
  $("#sf-dl").onclick = () => download("样本信息_筛选结果.csv", [["研究", "GSM", "样本标题/矩阵列名", "组织", "年龄（岁）", "年龄段", "三岁分箱", "人数", "来源", "平台/数据类型"],
    ...list.map((s) => [s.study, s.gsm, s.label, TISSUE[s.tissue], s.age ?? "", SEG[s.segment], s.bin, s.n || 1, s.source, s.platform])]);
}

// ------------------------------------------------------------------ methods
function renderMethods() {
  const m = S.meta, c = m.counts, M = S.manifest;
  const kb = (b) => (b == null ? "" : b > 1e6 ? (b / 1e6).toFixed(1) + " MB" : (b / 1e3).toFixed(1) + " KB");
  const T = S.timing;
  $("#app").innerHTML = `
  <div class="card"><h2>数据与方法</h2>
    <div class="notice">本平台全部数值来自下列公开文件，<b>未使用任何模拟数据</b>，因此页面与下载文件中均无「模拟数据」标记。如未来加入演示数据，将在对应位置标注「模拟数据」。</div>
  </div>
  <div class="card"><h3>实际获取的文件（${M.files.filter((f) => f.ok).length}/${M.files.length}）</h3>
    <div class="table-wrap"><table class="data" id="manifest"><thead><tr><th>类别</th><th>文件</th><th>状态</th><th>大小</th><th>SHA-256（前 16 位）</th><th>用途/备注</th></tr></thead><tbody>
    ${M.files.map((f) => `<tr><td>${f.group}</td><td><a href="${esc(f.url)}" target="_blank" rel="noopener">${esc(f.file)}</a></td><td class="${f.ok ? "ok" : "fail"}">${f.ok ? "已获取" : "缺失"}</td><td class="num">${kb(f.bytes)}</td><td class="small">${f.sha256}</td><td class="small" style="white-space:normal;min-width:260px">${esc(f.note)}</td></tr>`).join("")}
    </tbody></table></div>
    <h3 style="margin-top:12px">获取失败的尝试</h3>
    <div class="table-wrap"><table class="data"><thead><tr><th>文件</th><th>地址</th><th>报错</th></tr></thead><tbody>
    ${M.failed.map((f) => `<tr><td>${esc(f.file)}</td><td class="small">${esc(f.url)}</td><td class="small" style="white-space:normal">${esc(f.error)}</td></tr>`).join("")}
    </tbody></table></div>
  </div>
  <div class="card"><h3>纳入样本</h3>
    <ul>
      <li>Brunner GSE107361：108 份皮肤（儿童 N/NL/LS ${c.brunnerGroups.child_N}/${c.brunnerGroups.child_NL}/${c.brunnerGroups.child_LS}，成年 ${c.brunnerGroups.adult_N}/${c.brunnerGroups.adult_NL}/${c.brunnerGroups.adult_LS}；年龄取 GEO 样本特征）。</li>
      <li>Luo GSE256050：29 份皮肤（23 份 AD 病灶 + 6 份本队列健康皮肤），系列矩阵标题 ↔ GSM 对应，年龄取项目样本表；外部健康对照 GSE166861 FFPE 4 份（儿童），GSE54456 10 份（成年），具体年龄留空。核对：儿童 ${c.luoGroups.child_LS} 份病灶 vs ${c.luoGroups.child_N} 份健康；成年 ${c.luoGroups.adult_LS} 份病灶 vs ${c.luoGroups.adult_N} 份健康（6 本队列 + 10 外部）。排除的 RNAlater 记录：${m.mirizioExcluded.map((x) => x.join(" ")).join("；")}。</li>
      <li>Renert-Yuval PMC9285652：补充表 E4 汇总统计（${c.ryGenes} 个基因），AD/对照受试者数（论文 Table I）：0–5 岁 ${c.ryN.Infant.join("/")}，6–11 岁 ${c.ryN.Child.join("/")}，12–17 岁 ${c.ryN.Adolescent.join("/")}，≥18 岁 ${c.ryN.Adult.join("/")}。</li>
    </ul>
  </div>
  <div class="card"><h3>处理方法</h3>
    <ol>
      <li><b>基因统一：</b>所有来源基因符号经 HGNC（已批准符号 → 既往符号 → 别名，唯一匹配）统一；GPL570 探针优先用 Entrez ID 对应 HGNC，排除多基因探针，每基因保留平均表达最高的探针（单基因探针 ${m.mapping.Brunner.probes_single_gene} 个 → ${c.brunnerGenes} 个基因）。基因全集 ${c.universe} 个。</li>
      <li><b>年龄分组：</b>儿童 0–&lt;12 岁，成年 ≥12 岁；Brunner 与 Luo 另按 3 岁分箱（[0,3)、[3,6)…）；Renert-Yuval 用原文 0–5、6–11、12–17、≥18 岁。</li>
      <li><b>Brunner 差异：</b>在每个年龄组内对 GC-RMA log₂ 表达做双侧 Welch t 检验（AD 病灶 vs 健康皮肤、AD 病灶 vs AD正常皮肤），BH 校正；FCH 为带符号倍数（差值 d ≥ 0 时 2^d，否则 −2^−d）。三岁分箱仅在每组 ≥ 3 例时检验。</li>
      <li><b>Luo 差异（跨研究探索性检验）：</b>取 Luo、GSE166861、GSE54456 三个矩阵共同可匹配的 ${c.luoCommonGenes} 个基因，每个样本按这些基因总量缩放至 1,000,000，取 log₂(1+相对丰度)，每个年龄组内做双侧 Welch 检验并 BH 校正。外部对照与本队列平台/批次不同，结果仅作探索。</li>
      <li><b>Renert-Yuval：</b>直接读取 E4 中各年龄组 LS vs N、NL vs N、LS vs NL 的带符号 FCH、P 值、FDR。</li>
      <li><b>关键基因集：</b>每个年龄段至少两项研究同向满足 FDR &lt; 0.05 且 |FCH| ≥ 2（AD 病灶 − 健康皮肤），同一研究计一次（Renert-Yuval 在一个年龄段内的两个原文组任一达标即计一次，方向冲突不计）。共同集 ${c.sets.common}、儿童特异 ${c.sets.child}、成年特异 ${c.sets.adult}；方向相反 ${c.opposite}。</li>
      <li><b>KEGG 富集：</b>KEGG 基因 → Entrez → HGNC 符号；共同可检验背景 = 两个年龄段均至少两项研究可检验的 ${c.testable} 个基因 ∩ KEGG 注释 = ${c.keggBackground} 个；单侧超几何检验，按集合独立 BH 校正。中文通路名由本平台翻译。</li>
      <li><b>CSV：</b>UTF-8（带 BOM），每个基因一行；先列各研究与年龄组的差异方向、FCH、P 值、FDR，再列分组表达均值与样本数（最细粒度为分组均值）。</li>
    </ol>
  </div>
  <div class="card"><h3>构建日志与用时</h3>
    <div class="small">数据构建时间 ${m.built}，处理脚本运行 ${m.buildSeconds} 秒。</div>
    ${T ? `<div class="table-wrap"><table class="data" id="timing"><thead><tr><th>阶段</th><th>完成时刻（UTC）</th><th>自任务开始用时</th></tr></thead><tbody>${T.stages.map((s) => `<tr><td>${esc(s.name)}</td><td>${esc(s.at)}</td><td>${esc(s.elapsed)}</td></tr>`).join("")}</tbody></table></div>` : ""}
    <pre class="small" style="white-space:pre-wrap;background:#f6f2ea;padding:8px;border-radius:6px">${esc(m.log.join("\n"))}</pre>
  </div>`;
}

init().catch((e) => { $("#app").innerHTML = `<div class="card fail">数据载入失败：${esc(e.message)}</div>`; console.error(e); });
