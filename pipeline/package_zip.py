"""Package the site into a zip that runs locally, either by opening index.html directly or via a start script.

Output: dist/AD_skin_molecular_platform_<date>.zip
"""
import json
import os
import shutil
import time
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SITE = os.path.join(ROOT, "site")
NAME = "多中心不同年龄特应性皮炎皮肤精准分子平台"
DIST = os.path.join(ROOT, "dist")
STAMP = time.strftime("%Y%m%d")
ZIP = os.path.join(DIST, f"AD_skin_molecular_platform_{STAMP}.zip")
TOP = "AD_skin_molecular_platform"

START_BAT = r"""@echo off
chcp 65001 >nul
cd /d "%~dp0site"
echo 正在启动「多中心不同年龄特应性皮炎皮肤精准分子平台」 http://127.0.0.1:8080/
start "" http://127.0.0.1:8080/
where python >nul 2>nul && (python -m http.server 8080 --bind 127.0.0.1 & goto :eof)
where py >nul 2>nul && (py -3 -m http.server 8080 --bind 127.0.0.1 & goto :eof)
echo 未找到 Python，将直接打开离线页面。
start "" "%~dp0site\index.html"
pause
"""

START_SH = """#!/usr/bin/env bash
# macOS / Linux: serve the site at http://127.0.0.1:8080/ ; falls back to opening index.html directly.
cd "$(dirname "$0")/site"
URL=http://127.0.0.1:${PORT:-8080}/
if command -v python3 >/dev/null 2>&1; then
  ( sleep 1; (command -v open >/dev/null && open "$URL") || (command -v xdg-open >/dev/null && xdg-open "$URL") ) >/dev/null 2>&1 &
  echo "已启动：$URL  （Ctrl+C 退出）"
  exec python3 -m http.server "${PORT:-8080}" --bind 127.0.0.1
else
  (command -v open >/dev/null && open index.html) || xdg-open index.html
fi
"""

README = f"""{NAME}
================================

本压缩包为完整网站，可离线使用，无需联网、无需安装依赖。

一、打开方式（任选其一）
1. 直接打开：解压后双击 site/index.html（Chrome / Edge / Firefox / Safari 均可）。
2. 本地服务：Windows 双击「启动-Windows.bat」；macOS 双击「启动-macOS.command」；Linux 运行 ./start.sh。
   浏览器访问 http://127.0.0.1:8080/ （需本机有 Python 3；没有则自动改为直接打开页面）。

二、目录
- site/                网站本体（index.html、app.js、style.css、data/）
  - site/data/*.json   原始结构化数据（服务器模式使用）
  - site/data/*.js     同内容的离线数据（双击打开模式使用）
- pipeline/            数据处理脚本（从公开文件重建 site/data）
- data/                KEGG 中文通路名、原始文件下载清单
- fetch_data.sh        重新下载全部原始公开文件（约 80 MB）
- 验收报告.json        自动化验收结果（60/60 通过）

三、数据说明
- 三项主研究：Brunner 2018（GSE107361，108 份）、Luo 2024（GSE256050，29 份皮肤 + 14 份外部健康对照）、
  Renert-Yuval 2021（PMC9285652 补充表 E4 汇总统计）。
- 全部数值来自公开数据库与论文补充材料，未使用模拟数据。
- Luo 合并外部对照的检验为跨研究探索性检验。
- 文件来源、获取失败记录与处理方法见网站「数据与方法」页。

四、重建数据（可选）
  pip install -r requirements.txt
  ./fetch_data.sh
  python3 pipeline/build_data.py
  python3 pipeline/manifest.py

打包日期：{time.strftime("%Y-%m-%d")}
"""


def write_offline_js(stage_site):
    """Write a .js twin for every data .json so index.html works under file://."""
    data_dir = os.path.join(stage_site, "data")
    n = 0
    for dirpath, _, files in os.walk(data_dir):
        for f in files:
            if not f.endswith(".json"):
                continue
            p = os.path.join(dirpath, f)
            rel = os.path.relpath(p, stage_site).replace(os.sep, "/")
            body = open(p, encoding="utf-8").read()
            json.loads(body)
            with open(p[:-5] + ".js", "w", encoding="utf-8") as fh:
                fh.write(f"window.__AD_DATA=window.__AD_DATA||{{}};window.__AD_DATA[{json.dumps(rel)}]={body};\n")
            n += 1
    return n


def main():
    stage = os.path.join(DIST, TOP)
    shutil.rmtree(stage, ignore_errors=True)
    os.makedirs(stage)
    shutil.copytree(SITE, os.path.join(stage, "site"), ignore=shutil.ignore_patterns("*.js.map"))
    n = write_offline_js(os.path.join(stage, "site"))
    shutil.copytree(os.path.join(ROOT, "pipeline"), os.path.join(stage, "pipeline"), ignore=shutil.ignore_patterns("__pycache__"))
    os.makedirs(os.path.join(stage, "data"))
    for f in ("kegg_pathway_zh.tsv", "urls.txt"):
        shutil.copy(os.path.join(ROOT, "data", f), os.path.join(stage, "data", f))
    for f in ("fetch_data.sh", "requirements.txt"):
        shutil.copy(os.path.join(ROOT, f), os.path.join(stage, f))
    report = os.path.join(ROOT, "tools", "acceptance_report.json")
    if os.path.exists(report):
        shutil.copy(report, os.path.join(stage, "验收报告.json"))
    open(os.path.join(stage, "使用说明.txt"), "w", encoding="utf-8").write(README)
    open(os.path.join(stage, "启动-Windows.bat"), "w", encoding="utf-8", newline="\r\n").write(START_BAT)
    for f in ("start.sh", "启动-macOS.command"):
        open(os.path.join(stage, f), "w", encoding="utf-8").write(START_SH)

    if os.path.exists(ZIP):
        os.remove(ZIP)
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for dirpath, _, files in os.walk(stage):
            for f in sorted(files):
                p = os.path.join(dirpath, f)
                arc = os.path.relpath(p, DIST).replace(os.sep, "/")
                info = zipfile.ZipInfo(arc, date_time=time.localtime(os.path.getmtime(p))[:6])
                info.compress_type = zipfile.ZIP_DEFLATED
                info.flag_bits |= 0x800  # UTF-8 file names
                info.external_attr = ((0o755 if f.endswith((".sh", ".command")) else 0o644) << 16)
                z.writestr(info, open(p, "rb").read())
    print(f"离线数据脚本 {n} 个；压缩包 {ZIP}（{os.path.getsize(ZIP) / 1e6:.1f} MB）")


if __name__ == "__main__":
    main()
