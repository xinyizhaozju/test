// Acceptance test for the AD platform. Usage: node acceptance.mjs [baseUrl]
import { chromium } from "playwright";
import fs from "fs";
import path from "path";

const BASE = process.argv[2] || "http://127.0.0.1:8080/";
const SITE = path.resolve("../web/public/data");
const VID = "/tmp/ad-videos";
const DL = "/tmp/ad-downloads";
fs.rmSync(VID, { recursive: true, force: true });
fs.rmSync(DL, { recursive: true, force: true });
fs.mkdirSync(DL, { recursive: true });

const meta = JSON.parse(fs.readFileSync(`${SITE}/meta.json`));
const keysets = JSON.parse(fs.readFileSync(`${SITE}/keysets.json`));
const kegg = JSON.parse(fs.readFileSync(`${SITE}/kegg.json`));
const samples = JSON.parse(fs.readFileSync(`${SITE}/samples.json`));

const results = [];
function check(name, ok, detail = "") {
  results.push({ name, ok: !!ok, detail });
  console.log(`${ok ? "PASS" : "FAIL"}  ${name}${detail ? "  — " + detail : ""}`);
}

const CURSOR = `
  window.addEventListener('DOMContentLoaded', () => {
    const c = document.createElement('div');
    c.id = '__cursor';
    c.style.cssText = 'position:fixed;left:0;top:0;width:18px;height:18px;margin:-9px 0 0 -9px;border-radius:50%;background:rgba(255,80,40,.55);border:2px solid #fff;box-shadow:0 0 4px rgba(0,0,0,.5);pointer-events:none;z-index:99999;transition:transform .08s';
    document.body.appendChild(c);
    const mv = (x, y) => { c.style.left = x + 'px'; c.style.top = y + 'px'; };
    document.addEventListener('mousemove', e => mv(e.clientX, e.clientY), true);
    document.addEventListener('mousedown', () => c.style.transform = 'scale(.7)', true);
    document.addEventListener('mouseup', () => c.style.transform = '', true);
    document.addEventListener('touchstart', e => { const t = e.touches[0]; mv(t.clientX, t.clientY); }, true);
  });`;

function parseCSV(text) {
  text = text.replace(/^\ufeff/, "");
  const rows = [];
  let row = [], cur = "", q = false;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (q) {
      if (ch === '"' && text[i + 1] === '"') { cur += '"'; i++; }
      else if (ch === '"') q = false;
      else cur += ch;
    } else if (ch === '"') q = true;
    else if (ch === ",") { row.push(cur); cur = ""; }
    else if (ch === "\n") { row.push(cur.replace(/\r$/, "")); rows.push(row); row = []; cur = ""; }
    else cur += ch;
  }
  if (cur || row.length) { row.push(cur); rows.push(row); }
  return rows;
}

async function act(page, locator, how = "click") {
  const el = typeof locator === "string" ? page.locator(locator).first() : locator;
  await el.scrollIntoViewIfNeeded();
  const box = await el.boundingBox();
  if (box) await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2, { steps: 8 });
  await page.waitForTimeout(250);
  if (how === "click") await el.click();
  else if (how === "hover") await el.hover();
  return el;
}

async function grabDownload(page, trigger, label) {
  const [dl] = await Promise.all([page.waitForEvent("download"), trigger()]);
  const file = path.join(DL, dl.suggestedFilename());
  await dl.saveAs(file);
  const buf = fs.readFileSync(file);
  const text = buf.toString("utf8");
  return { file, name: dl.suggestedFilename(), rows: parseCSV(text), bom: buf[0] === 0xef && buf[1] === 0xbb && buf[2] === 0xbf, label };
}

function checkWide(dlres, expectSyms, label) {
  const [head, ...body] = dlres.rows;
  const syms = body.map((r) => r[head.indexOf("基因符号")]);
  const uniq = new Set(syms);
  const firstDE = head.findIndex((h) => h.endsWith("|差异方向"));
  const lastDE = head.map((h, i) => (h.endsWith("|FDR") ? i : -1)).filter((i) => i >= 0).pop();
  const firstEx = head.findIndex((h) => h.endsWith("|表达均值"));
  const orderOK = firstDE > 0 && firstEx > lastDE && head[firstDE + 1].endsWith("|FCH") && head[firstDE + 2].endsWith("|P值") && head[firstDE + 3].endsWith("|FDR") && head[firstEx + 1].endsWith("|样本数");
  const sameSet = expectSyms.length === syms.length && expectSyms.every((s) => uniq.has(s));
  check(`${label}：UTF-8 CSV 每个基因一行`, dlres.bom && uniq.size === syms.length && sameSet && body.every((r) => r.length === head.length),
    `${dlres.name}；${syms.length} 行 / 预期 ${expectSyms.length}；唯一 ${uniq.size}`);
  check(`${label}：列顺序（差异方向/FCH/P/FDR → 表达均值/样本数）`, orderOK, `差异列起于第 ${firstDE + 1} 列，表达列起于第 ${firstEx + 1} 列，共 ${head.length} 列`);
}

const browser = await chromium.launch();

// =============================================================== desktop
{
  const ctx = await browser.newContext({ viewport: { width: 1440, height: 900 }, acceptDownloads: true, recordVideo: { dir: VID + "/desktop", size: { width: 1440, height: 900 } } });
  await ctx.addInitScript(CURSOR);
  const page = await ctx.newPage();
  const errors = [];
  page.on("pageerror", (e) => errors.push(e.message));
  await page.goto(BASE + "#/gene/CCL17");
  await page.waitForSelector("#gene-head[data-gene=CCL17]");
  await page.waitForTimeout(600);

  // ---- 1. gene switching linkage
  const snap = async () => page.evaluate(() => ({
    head: document.querySelector("#gene-head").dataset.gene,
    ev: document.querySelector("#evidence h3").textContent,
    tbl: document.querySelector("#diff-table tbody").innerText,
    expr: document.querySelector("#expr-charts").innerHTML,
    lsn: document.querySelector("#diff-lsn").innerHTML,
    lsnl: document.querySelector("#diff-lsnl").innerHTML,
    dl: document.querySelector("#dl-gene").textContent,
  }));
  const a = await snap();
  const genes = ["FLG", "IL13", "S100A9"];
  let prev = a;
  for (const g of genes) {
    await act(page, `.ex[data-g=${g}]`);
    await page.waitForSelector(`#gene-head[data-gene=${g}]`);
    await page.waitForTimeout(500);
    const b = await snap();
    check(`基因切换联动 → ${g}`, b.head === g && b.ev.includes(g) && b.dl.includes(g) && b.tbl !== prev.tbl && b.expr !== prev.expr && b.lsn !== prev.lsn && b.lsnl !== prev.lsnl,
      "页眉、证据卡、差异表、表达图、两张差异图、CSV 按钮均已更新");
    prev = b;
  }
  // search by alias, Entrez ID and HGNC ID, each starting from a different gene
  for (const [q, want, label] of [["TARC", "CCL17", "按别名检索（TARC → CCL17）"], ["6280", "S100A9", "按 Entrez ID 检索（6280 → S100A9）"], ["HGNC:3748", "FLG", "按 HGNC ID 检索（HGNC:3748 → FLG）"], ["ENSG00000169194", "IL13", "按 Ensembl ID 检索（ENSG00000169194 → IL13）"]]) {
    await act(page, "#q");
    await page.fill("#q", "");
    await page.locator("#q").pressSequentially(q, { delay: 40 });
    await page.waitForTimeout(300);
    await page.keyboard.press("Enter");
    const ok = await page.waitForSelector(`#gene-head[data-gene=${want}]`, { timeout: 5000 }).then(() => true).catch(() => false);
    check(label, ok);
  }
  await act(page, ".ex[data-g=FLG]");
  await page.waitForSelector("#gene-head[data-gene=FLG]");
  await page.waitForTimeout(400);

  // ---- 2. two diff bar charts with red/blue bars + hover
  const bars = await page.evaluate(() => ["LS-NL", "LS-N"].map((c) => {
    const svg = document.querySelector(`.diff-chart[data-comp="${c}"]`);
    return { c, pos: svg.querySelectorAll("rect.bar.pos").length, neg: svg.querySelectorAll("rect.bar.neg").length, red: [...svg.querySelectorAll("rect.bar.pos")].every((r) => r.getAttribute("fill") === "#c0392b"), blue: [...svg.querySelectorAll("rect.bar.neg")].every((r) => r.getAttribute("fill") === "#2e6fb5") };
  }));
  check("差异图「AD 病灶 − AD正常皮肤」存在（FLG）", bars[0].pos + bars[0].neg > 0 && bars[0].red && bars[0].blue, JSON.stringify(bars[0]));
  check("差异图「AD 病灶 − 健康皮肤」存在且负值为蓝柱（FLG）", bars[1].neg > 0 && bars[1].blue && bars[1].red, JSON.stringify(bars[1]));
  const negBar = page.locator('.diff-chart[data-comp="LS-N"] rect.bar.neg').first();
  await act(page, negBar, "hover");
  await page.waitForTimeout(400);
  const tipText = await page.locator("#tooltip").innerText();
  check("悬停柱子显示数值", /FCH = -/.test(tipText) && /FDR/.test(tipText), tipText.replace(/\n/g, " / "));
  await act(page, ".ex[data-g=S100A9]");
  await page.waitForSelector("#gene-head[data-gene=S100A9]");
  const posBar = page.locator('.diff-chart[data-comp="LS-NL"] rect.bar.pos').first();
  await act(page, posBar, "hover");
  await page.waitForTimeout(400);
  const tip2 = await page.locator("#tooltip").innerText();
  check("正值红柱悬停（S100A9，AD 病灶 − AD正常皮肤）", /FCH = \d/.test(tip2), tip2.replace(/\n/g, " / "));
  // bins mode
  await act(page, ".mode[data-m=bin]");
  await page.waitForTimeout(500);
  const binPts = await page.locator(".expr-chart circle.pt").count();
  check("三岁分箱模式切换", binPts > 20, `表达点数 ${binPts}`);
  await act(page, ".mode[data-m=seg]");
  await page.waitForTimeout(300);
  // single-gene CSV
  const g1 = await grabDownload(page, () => act(page, "#dl-gene"), "单基因");
  check("单基因 CSV 下载（S100A9）", g1.name.startsWith("S100A9") && g1.rows.length - 1 === meta.deSpec.length + meta.exprSpec.length + (g1.rows.at(-1).join("") === "" ? 1 : 0) && g1.rows.slice(1).every((r) => r[1] === "S100A9" || r.join("") === ""), `${g1.name}，${g1.rows.length - 1} 行`);

  // ---- 3. three key sets, independent downloads
  await act(page, 'nav a[data-page=sets]');
  await page.waitForSelector(".set-card");
  const names = [];
  for (const k of ["common", "child", "adult"]) {
    await act(page, `.set-card[data-set=${k}]`);
    await page.waitForSelector(`.set-card.on[data-set=${k}]`);
    await page.waitForTimeout(300);
    const cnt = await page.locator(`.set-card[data-set=${k}] .cnt`).innerText();
    const pg = await page.locator("#pg-info").innerText();
    check(`关键基因集卡片「${k}」数量与分页`, +cnt === keysets[k].length && pg.includes(`/ ${Math.ceil(keysets[k].length / 20)}`), `数量 ${cnt}，${pg}`);
    const d = await grabDownload(page, () => act(page, "#dl-set"), k);
    names.push(d.name);
    checkWide(d, keysets[k].map((r) => r[0]), `关键基因集下载「${k}」`);
  }
  check("三个集合各自独立下载", new Set(names).size === 3, names.join(" | "));
  await act(page, "#pg-next");
  await page.waitForTimeout(300);
  check("名单翻页", (await page.locator("#pg-info").innerText()).startsWith("第 2"));
  const firstGene = await page.locator("#set-table .gene-link").first().innerText();
  await act(page, page.locator("#set-table .gene-link").first());
  await page.waitForSelector(`#gene-head[data-gene="${firstGene}"]`);
  check("点击集合基因回到基因查询", true, firstGene);

  // ---- 4. KEGG thresholds and Chinese search
  await act(page, 'nav a[data-page=kegg]');
  await page.waitForSelector(".kegg-col");
  const count = async () => page.evaluate(() => [...document.querySelectorAll(".kegg-col")].map((c) => +c.querySelector(".kg-count b").textContent));
  const expect = (metric, cut, minHits, q = "") => ["common", "child", "adult"].map((k) => kegg.enrich[k].rows.filter((r) => {
    const p = kegg.pathways[r.id];
    return (metric === "fdr" ? r.fdr : r.p) < cut && r.k >= minHits && (!q || p.zh.includes(q) || p.en.toLowerCase().includes(q.toLowerCase()) || r.id.includes(q));
  }).length);
  const c0 = await count();
  check("KEGG 默认阈值 FDR<0.05 且命中≥3", JSON.stringify(c0) === JSON.stringify(expect("fdr", 0.05, 3)), `页面 ${c0} / 预期 ${expect("fdr", 0.05, 3)}`);
  await act(page, "#kg-min");
  await page.fill("#kg-min", "1");
  await page.waitForTimeout(300);
  const c1 = await count();
  check("最低命中数改为 1 联动", JSON.stringify(c1) === JSON.stringify(expect("fdr", 0.05, 1)), `${c1}`);
  await act(page, "#kg-metric");
  await page.selectOption("#kg-metric", "p");
  await page.waitForTimeout(300);
  const c2 = await count();
  check("指标切换为富集 P 值联动", JSON.stringify(c2) === JSON.stringify(expect("p", 0.05, 1)), `${c2}`);
  await page.fill("#kg-min", "10");
  await page.waitForTimeout(300);
  const c2b = await count();
  check("P<0.05 下最低命中数改为 10 联动", JSON.stringify(c2b) === JSON.stringify(expect("p", 0.05, 10)) && c2b.some((x, i) => x < c2[i]), `${c2b}`);
  await page.fill("#kg-min", "1");
  await page.fill("#kg-cut", "0.01");
  await page.waitForTimeout(300);
  const c3 = await count();
  check("阈值改为 P<0.01 联动", JSON.stringify(c3) === JSON.stringify(expect("p", 0.01, 1)), `${c3}`);
  await act(page, "#kg-reset");
  await page.waitForTimeout(300);
  check("恢复默认阈值", JSON.stringify(await count()) === JSON.stringify(c0));
  await page.selectOption("#kg-metric", "p");
  await page.fill("#kg-cut", "1");
  await page.fill("#kg-min", "1");
  await act(page, "#kg-q");
  await page.locator("#kg-q").pressSequentially("细胞因子", { delay: 80 });
  await page.waitForTimeout(400);
  const c4 = await count();
  const zhOK = await page.evaluate(() => [...document.querySelectorAll(".kegg-col tr.click .pw-name")].every((td) => td.textContent.includes("细胞因子")));
  check("中文检索「细胞因子」", JSON.stringify(c4) === JSON.stringify(expect("p", 1, 1, "细胞因子")) && zhOK && c4.some((x) => x > 0), `${c4}`);
  await page.fill("#kg-q", "");
  await page.locator("#kg-q").pressSequentially("角化", { delay: 80 });
  await page.waitForTimeout(300);
  check("中文检索「角化」", JSON.stringify(await count()) === JSON.stringify(expect("p", 1, 1, "角化")), `${await count()}`);
  await page.fill("#kg-q", "jak-stat");
  await page.waitForTimeout(300);
  check("英文检索「jak-stat」", JSON.stringify(await count()) === JSON.stringify(expect("p", 1, 1, "jak-stat")), `${await count()}`);
  await act(page, "#kg-reset");
  await page.waitForTimeout(300);

  // ---- 5. pathway expansion and downloads
  const pid = "hsa04060";
  const row = page.locator(`.kegg-col[data-set=common] tr.click[data-id=${pid}]`);
  await act(page, row);
  await page.waitForSelector(".expand");
  const chips = await page.locator(".expand .chip").count();
  const er = kegg.enrich.common.rows.find((r) => r.id === pid);
  check("选中通路直接展开命中基因", chips === er.k, `${pid} 命中 ${chips}`);
  const union = [...new Set(["common", "child", "adult"].flatMap((k) => kegg.enrich[k].rows.find((r) => r.id === pid).hits))];
  for (const [scope, expectSyms, label] of [["set", er.hits, "通路下载·本集合命中"], ["union", union, "通路下载·三集合命中并集"], ["all", kegg.pathways[pid].genes, "通路下载·全部注释基因"]]) {
    await page.selectOption(".expand .kg-scope", scope);
    const d = await grabDownload(page, () => act(page, ".expand .kg-dl"), scope);
    checkWide(d, expectSyms, label);
  }
  // pathway in another column
  const pid2 = kegg.enrich.adult.rows[0].id;
  await act(page, `.kegg-col[data-set=adult] tr.click[data-id=${pid2}]`);
  await page.waitForSelector(".kegg-col[data-set=adult] .expand");
  check("成年列通路展开", (await page.locator(".kegg-col[data-set=adult] .expand .chip").count()) === kegg.enrich.adult.rows[0].k, pid2);

  // ---- 6. samples filter
  await act(page, 'nav a[data-page=samples]');
  await page.waitForSelector("#sample-table");
  const sCount = async () => page.locator("#sample-table tbody tr").count();
  check("样本表全部", (await sCount()) === samples.length, `${await sCount()} 行（108 Brunner + 43 Luo + 8 Renert-Yuval 汇总）`);
  await act(page, "#sf-study");
  await page.selectOption("#sf-study", "Luo");
  await page.waitForTimeout(300);
  check("筛选 Luo", (await sCount()) === 43, `${await sCount()} 行（29 本队列 + 14 外部）`);
  await page.selectOption("#sf-age", "seg:child");
  await page.waitForTimeout(300);
  check("筛选 Luo·儿童 = 5 病灶 + 4 健康", (await sCount()) === 9, `${await sCount()} 行`);
  await page.selectOption("#sf-age", "seg:adult");
  await page.waitForTimeout(300);
  check("筛选 Luo·成年 = 18 病灶 + 16 健康", (await sCount()) === 34, `${await sCount()} 行`);
  await page.selectOption("#sf-study", "Brunner");
  await page.selectOption("#sf-age", "bin:0–<3");
  await page.waitForTimeout(300);
  check("筛选 Brunner·三岁分箱 0–<3", (await sCount()) === samples.filter((s) => s.study === "Brunner" && s.bin === "0–<3").length, `${await sCount()} 行`);
  await page.selectOption("#sf-age", "");
  await page.selectOption("#sf-tissue", "NL");
  await page.waitForTimeout(300);
  check("筛选 Brunner·AD正常皮肤", (await sCount()) === 40, `${await sCount()} 行`);
  await page.selectOption("#sf-tissue", "");
  await page.selectOption("#sf-study", "");
  await act(page, 'nav a[data-page=methods]');
  await page.waitForSelector("#manifest");
  await page.waitForTimeout(800);
  check("桌面端无脚本错误", errors.length === 0, errors.join("; "));
  await ctx.close();
  fs.copyFileSync(await page.video().path(), "/tmp/ad-desktop.webm");
}

// =============================================================== mobile
{
  const ctx = await browser.newContext({ viewport: { width: 390, height: 844 }, deviceScaleFactor: 2, isMobile: true, hasTouch: true, acceptDownloads: true, recordVideo: { dir: VID + "/mobile", size: { width: 390, height: 844 } } });
  await ctx.addInitScript(CURSOR);
  const page = await ctx.newPage();
  const errors = [];
  page.on("pageerror", (e) => errors.push(e.message));
  await page.goto(BASE + "#/gene/CCL17");
  await page.waitForSelector("#gene-head[data-gene=CCL17]");
  await page.waitForTimeout(600);
  const docW = await page.evaluate(() => document.documentElement.scrollWidth);
  check("手机宽度：页面无整体横向溢出", docW <= 392, `scrollWidth ${docW}`);
  const lay = await page.evaluate(() => {
    const c = document.querySelector("#expr-charts").getBoundingClientRect(), e = document.querySelector("#evidence").getBoundingClientRect();
    return { chartsBottom: c.bottom, evTop: e.top, evW: e.width };
  });
  check("手机宽度：图表与证据卡单列排列", lay.evTop > lay.chartsBottom && lay.evW > 330, JSON.stringify(lay));
  await page.locator(".ex[data-g=IL13]").tap();
  await page.waitForSelector("#gene-head[data-gene=IL13]");
  check("手机宽度：快捷示例切换基因", true, "IL13");
  const tw = await page.evaluate(() => { const w = document.querySelector("#diff-table").parentElement; return [w.scrollWidth, w.clientWidth]; });
  check("手机宽度：差异长表可横向滚动", tw[0] > tw[1], `scrollWidth ${tw[0]} > clientWidth ${tw[1]}`);
  await page.locator("#diff-table").scrollIntoViewIfNeeded();
  await page.evaluate(() => { const w = document.querySelector("#diff-table").parentElement; w.scrollTo({ left: 300, behavior: "smooth" }); });
  await page.waitForTimeout(700);
  const sl = await page.evaluate(() => document.querySelector("#diff-table").parentElement.scrollLeft);
  check("手机宽度：差异表实际横向滚动", sl > 0, `scrollLeft ${sl}`);
  await page.locator('.diff-chart[data-comp="LS-N"] rect.bar').first().scrollIntoViewIfNeeded();
  await page.locator('.diff-chart[data-comp="LS-N"] rect.bar').first().tap();
  await page.waitForTimeout(300);
  const d = await grabDownload(page, () => page.locator("#dl-gene").tap(), "mobile");
  check("手机宽度：单基因 CSV 下载", d.name.startsWith("IL13"), d.name);
  await page.evaluate(() => window.scrollTo(0, 0));
  await page.locator('nav a[data-page=sets]').tap();
  await page.waitForSelector(".set-card");
  await page.locator(".set-card[data-set=child]").tap();
  await page.waitForSelector(".set-card.on[data-set=child]");
  const d2 = await grabDownload(page, () => page.locator("#dl-set").tap(), "mobile-set");
  check("手机宽度：切换集合并下载", d2.rows.length - 1 - (d2.rows.at(-1).join("") === "" ? 1 : 0) === keysets.child.length, d2.name);
  await page.evaluate(() => window.scrollTo(0, 0));
  await page.locator('nav a[data-page=kegg]').tap();
  await page.waitForSelector(".kegg-col");
  await page.locator("#kg-q").tap();
  await page.locator("#kg-q").pressSequentially("角化", { delay: 80 });
  await page.waitForTimeout(400);
  const kc = await page.evaluate(() => [...document.querySelectorAll(".kegg-col")].map((c) => c.getBoundingClientRect().left));
  check("手机宽度：KEGG 三列改为单列并可中文检索", kc.every((x) => Math.abs(x - kc[0]) < 2), `列左边界 ${kc.map(Math.round)}`);
  await page.locator(".kegg-col[data-set=child] tr.click").first().tap();
  await page.waitForSelector(".expand");
  check("手机宽度：轻触通路展开命中基因", (await page.locator(".expand .chip").count()) > 0);
  const nav = page.locator('nav a[data-page=methods]');
  await page.evaluate(() => window.scrollTo(0, 0));
  await nav.scrollIntoViewIfNeeded();
  await nav.tap();
  await page.waitForSelector("#manifest");
  await page.evaluate(() => window.scrollTo(0, 0));
  await page.locator('nav a[data-page=samples]').scrollIntoViewIfNeeded();
  await page.locator('nav a[data-page=samples]').tap();
  await page.waitForSelector("#sample-table");
  await page.selectOption("#sf-study", "Luo");
  await page.selectOption("#sf-age", "seg:child");
  await page.waitForTimeout(400);
  check("手机宽度：样本筛选", (await page.locator("#sample-table tbody tr").count()) === 9);
  check("手机端无脚本错误", errors.length === 0, errors.join("; "));
  await page.waitForTimeout(500);
  await ctx.close();
  fs.copyFileSync(await page.video().path(), "/tmp/ad-mobile.webm");
}
await browser.close();
const passed = results.filter((r) => r.ok).length;
console.log(`\n${passed}/${results.length} 项通过`);
fs.writeFileSync("/tmp/ad-acceptance.json", JSON.stringify({ at: new Date().toISOString(), passed, total: results.length, results }, null, 1));
process.exit(passed === results.length ? 0 : 1);
