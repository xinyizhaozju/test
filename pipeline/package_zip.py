"""Package web/ as a ZIP that follows the 飞书妙搭「从 ZIP 文件导入」requirements.

- one top-level project folder containing package.json, src/, public/
- React + Tailwind CSS (Vite), JavaScript
- no node_modules, no dist/build output, no .env files
- ZIP size must stay under 50 MB

Output: dist/ad-skin-molecular-platform.zip
"""
import os
import time
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WEB = os.path.join(ROOT, "web")
TOP = "ad-skin-molecular-platform"
DIST = os.path.join(ROOT, "dist")
ZIP = os.path.join(DIST, f"{TOP}.zip")
LIMIT = 50 * 1024 * 1024

EXCLUDE_DIRS = {"node_modules", "dist", "build", ".vite", ".git"}
WEB_FILES = ["package.json", "package-lock.json", "index.html", "vite.config.js", "tailwind.config.js", "postcss.config.js"]

README = """# 多中心不同年龄特应性皮炎皮肤精准分子平台

React + Tailwind CSS（Vite）前端项目，整合三项特应性皮炎（AD）皮肤转录组研究：
Brunner 2018（GSE107361）、Luo 2024（GSE256050 + 14 份外部健康对照）、Renert-Yuval 2021（PMC9285652 补充表 E4）。

## 运行

```bash
npm install
npm run dev       # 开发预览 http://localhost:5173/
npm run build     # 生产构建，输出 dist/
npm run preview   # 预览构建结果
```

无需环境变量，无需后端；全部数据为 `public/data/` 下的静态 JSON（基因数据按需分片加载）。

## 目录

- `src/App.jsx`：页眉、导航、页脚（React + Tailwind）。
- `src/platform.js`：五个页面（基因查询、关键基因集、通路富集、样本信息、数据与方法）的渲染、SVG 图表与 CSV 导出。
- `src/legacy.css`：页面主体样式（深墨绿页眉、暖白背景、浅边框卡片）。
- `public/data/`：由数据管线生成的数据（meta、index、keysets、kegg、samples、manifest、genes/0–127）。
- `scripts/data-pipeline/`：可选的 Python 数据管线（从公开文件重建 `public/data/`），不参与前端构建：
  ```bash
  cd scripts/data-pipeline
  pip install -r requirements.txt && ./fetch_data.sh
  AD_OUT=../../public/data python3 pipeline/build_data.py && AD_OUT=../../public/data python3 pipeline/manifest.py
  ```
- `docs/acceptance_report.json`：自动化验收结果。

## 数据说明

全部数值来自公开数据库与论文补充材料，未使用模拟数据。Luo 合并外部对照的检验为跨研究探索性检验。
文件来源、获取失败记录与处理方法见网站「数据与方法」页。
"""


def add_tree(z, src_dir, arc_dir):
    for dirpath, dirnames, files in os.walk(src_dir):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for f in sorted(files):
            if f.startswith(".env") or f == ".DS_Store" or f.endswith(".pyc"):
                continue
            p = os.path.join(dirpath, f)
            add_file(z, p, f"{arc_dir}/{os.path.relpath(p, src_dir).replace(os.sep, '/')}")


def add_file(z, path, arc, data=None):
    info = zipfile.ZipInfo(f"{TOP}/{arc}", date_time=time.localtime()[:6])
    info.compress_type = zipfile.ZIP_DEFLATED
    info.flag_bits |= 0x800
    info.external_attr = (0o755 if arc.endswith(".sh") else 0o644) << 16
    z.writestr(info, data if data is not None else open(path, "rb").read())


def main():
    os.makedirs(DIST, exist_ok=True)
    if os.path.exists(ZIP):
        os.remove(ZIP)
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in WEB_FILES:
            add_file(z, os.path.join(WEB, f), f)
        add_tree(z, os.path.join(WEB, "src"), "src")
        add_tree(z, os.path.join(WEB, "public"), "public")
        add_file(z, None, "README.md", README.encode("utf-8"))
        pipe = "scripts/data-pipeline"
        for f in ("build_data.py", "manifest.py"):
            add_file(z, os.path.join(ROOT, "pipeline", f), f"{pipe}/pipeline/{f}")
        for f in ("kegg_pathway_zh.tsv", "urls.txt"):
            add_file(z, os.path.join(ROOT, "data", f), f"{pipe}/data/{f}")
        for f in ("fetch_data.sh", "requirements.txt"):
            add_file(z, os.path.join(ROOT, f), f"{pipe}/{f}")
        report = os.path.join(ROOT, "tools", "acceptance_report.json")
        if os.path.exists(report):
            add_file(z, report, "docs/acceptance_report.json")
    size = os.path.getsize(ZIP)
    with zipfile.ZipFile(ZIP) as z:
        names = z.namelist()
    tops = {n.split("/")[0] for n in names}
    bad = [n for n in names if any(f"/{d}/" in n for d in EXCLUDE_DIRS) or "/.env" in n]
    assert tops == {TOP}, tops
    assert f"{TOP}/package.json" in names and any(n.startswith(f"{TOP}/src/") for n in names) and any(n.startswith(f"{TOP}/public/") for n in names)
    assert not bad, bad[:5]
    assert size < LIMIT, size
    print(f"{ZIP}：{len(names)} 个文件，{size / 1e6:.1f} MB（上限 50 MB）")


if __name__ == "__main__":
    main()
