# 多中心不同年龄特应性皮炎皮肤精准分子平台

Chinese-language static research site that integrates three AD skin transcriptome studies across ages (Brunner 2018 GSE107361, Luo 2024 GSE256050 + 14 external healthy controls, Renert-Yuval 2021 Table E4). All values come from public files; no simulated data is used.

## Run

```bash
./start.sh            # serves site/ at http://127.0.0.1:8080/
python3 pipeline/package_zip.py   # builds dist/*.zip that also opens offline via site/index.html
```

`site/data/` is pre-built and committed, so the site runs without re-downloading anything.

## Rebuild data

```bash
pip install -r requirements.txt
./fetch_data.sh                     # downloads ~80 MB into data/raw (git-ignored)
python3 pipeline/build_data.py      # writes site/data/*.json (~20 s)
python3 pipeline/manifest.py        # records obtained files / failed attempts
```

The PMC link for Table E4 returns a reCAPTCHA HTML page; `fetch_data.sh` falls back to the Internet Archive snapshot of the same PMC file.

## Acceptance test

```bash
cd tools && npm install && npx playwright install chromium
node acceptance.mjs http://127.0.0.1:8080/    # 60 checks, desktop 1440 px + mobile 390 px
```

The last report is in `tools/acceptance_report.json`.

## Layout

- `pipeline/build_data.py` – HGNC unification, grouping, Welch/BH tests, key gene sets, KEGG hypergeometric enrichment.
- `data/kegg_pathway_zh.tsv` – Chinese names for the 373 KEGG human pathways.
- `site/` – `index.html`, `style.css`, `app.js` (no dependencies, SVG charts), `data/`.
