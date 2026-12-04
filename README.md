# 多中心不同年龄特应性皮炎皮肤精准分子平台

Chinese-language research site (React + Tailwind CSS, Vite) that integrates three AD skin transcriptome studies across ages (Brunner 2018 GSE107361, Luo 2024 GSE256050 + 14 external healthy controls, Renert-Yuval 2021 Table E4). All values come from public files; no simulated data is used.

## Run

```bash
./start.sh                 # npm install (first run) + Vite dev server at http://127.0.0.1:5173/
cd web && npm run build    # static build in web/dist/
```

`web/public/data/` is pre-built and committed, so the site runs without re-downloading anything.

## ZIP for 飞书妙搭

```bash
python3 pipeline/package_zip.py    # dist/ad-skin-molecular-platform.zip
```

Follows the 妙搭「从 ZIP 文件导入」rules: a single top-level project folder with `package.json`, `src/`, `public/`; React + Tailwind; no `node_modules`, `dist` or `.env`; under 50 MB (currently about 8 MB).

## Rebuild data

```bash
pip install -r requirements.txt
./fetch_data.sh                     # downloads ~80 MB into data/raw (git-ignored)
python3 pipeline/build_data.py      # writes web/public/data/*.json (~20 s); override with AD_OUT=<dir>
python3 pipeline/manifest.py        # records obtained files / failed attempts
```

The PMC link for Table E4 returns a reCAPTCHA HTML page; `fetch_data.sh` falls back to the Internet Archive snapshot of the same PMC file.

## Acceptance test

```bash
cd tools && npm install && npx playwright install chromium
node acceptance.mjs http://127.0.0.1:5173/    # 60 checks, desktop 1440 px + mobile 390 px
```

The last report is in `tools/acceptance_report.json`.

## Layout

- `pipeline/build_data.py` – HGNC unification, grouping, Welch/BH tests, key gene sets, KEGG hypergeometric enrichment.
- `data/kegg_pathway_zh.tsv` – Chinese names for the 373 KEGG human pathways.
- `web/src/App.jsx` – header, navigation, footer; `web/src/platform.js` – page rendering, SVG charts, CSV export.
