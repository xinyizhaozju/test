"""Record which raw files were obtained (and which attempts failed) into site/data/manifest.json."""
import hashlib
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")

FILES = [
    ("Brunner", "GSE107361_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107361/matrix/GSE107361_series_matrix.txt.gz", "GC-RMA log₂ 表达 + 样本年龄/病灶标签"),
    ("Brunner", "GPL570.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", "探针 → 基因注释"),
    ("Luo", "GSE256050_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256050/matrix/GSE256050_series_matrix.txt.gz", "样本标题 ↔ GSM 对应"),
    ("Luo", "GSE256050_Processed_data_files.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256050/suppl/GSE256050_Processed_data_files.txt.gz", "RPKM 表达矩阵（77 列，取 29 份皮肤）"),
    ("Renert-Yuval", "Renert-Yuval_PMID33453290_SupplTableE4.xlsx", "https://pmc.ncbi.nlm.nih.gov/articles/instance/9285652/bin/NIHMS1814529-supplement-Renert-Yuval_PMID33453290_SupplTableE4.xlsx",
     "PMC 原链接返回 reCAPTCHA HTML 中间页，环境中也未找到随任务附上的工作簿；改从 Internet Archive 快照 web.archive.org/web/20240507071432id_/（同一 PMC 文件）获取原始字节，工作表 BigTab.Supp.table.csv"),
    ("Renert-Yuval", "PMC9285652.1.txt", "https://pmc-oa-opendata.s3.amazonaws.com/PMC9285652.1/PMC9285652.1.txt", "论文全文（PMC 开放数据桶），用于读取 Table I 各年龄组受试者数"),
    ("外部对照", "GSE166861_FPKM_normalized_data.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166861/suppl/GSE166861_FPKM_normalized_data.csv.gz", "Mirizio 儿童健康皮肤 FPKM（取 4 份 FFPE）"),
    ("外部对照", "GSE166861_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166861/matrix/GSE166861_series_matrix.txt.gz", "核对 FFPE / RNAlater 记录"),
    ("外部对照", "GSE54456_RPKM_samples.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54456/suppl/GSE54456_RPKM_samples.txt.gz", "Li 成年正常皮肤 RPKM（取 10 份）"),
    ("外部对照", "GSE54456_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54456/matrix/GSE54456_series_matrix.txt.gz", "核对列名 ↔ GSM 与 normal skin 标签"),
    ("注释", "hgnc_complete_set.txt", "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt", "HGNC 基因符号统一"),
    ("注释", "kegg_list_pathway_hsa.txt", "https://rest.kegg.jp/list/pathway/hsa", "KEGG 人类通路清单"),
    ("注释", "kegg_link_pathway_hsa.txt", "https://rest.kegg.jp/link/pathway/hsa", "KEGG 基因 → 通路"),
    ("注释", "kegg_conv_ncbi_hsa.txt", "https://rest.kegg.jp/conv/ncbi-geneid/hsa", "KEGG 基因 → Entrez ID"),
]

FAILED = [
    ("Renert-Yuval_PMID33453290_SupplTableE4.xlsx", "https://pmc.ncbi.nlm.nih.gov/articles/instance/9285652/bin/NIHMS1814529-supplement-Renert-Yuval_PMID33453290_SupplTableE4.xlsx", "HTTP 200 但 Content-Type text/html：Google reCAPTCHA 中间页（21,608 字节），已另存为 data/raw/E4_attempt1_pmc.html"),
    ("同上（www.ncbi.nlm.nih.gov/pmc 旧路径、无头浏览器）", "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9285652/bin/…SupplTableE4.xlsx", "同样返回 reCAPTCHA HTML"),
    ("Europe PMC 补充文件 API", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9285652/supplementaryFiles", "错误：Article with id PMC9285652 is not open access one"),
    ("Europe PMC / ScienceDirect / JACI 文章页", "europepmc.org · sciencedirect.com · jacionline.org", "HTTP 403（Cloudflare“Just a moment…”或 ScienceDirect 拒绝）"),
]

out = {"files": [], "failed": [{"file": f, "url": u, "error": e} for f, u, e in FAILED]}
for group, fname, url, note in FILES:
    path = os.path.join(RAW, fname)
    if os.path.exists(path):
        h = hashlib.sha256(open(path, "rb").read()).hexdigest()
        out["files"].append({"group": group, "file": fname, "url": url, "ok": True, "bytes": os.path.getsize(path), "sha256": h[:16], "note": note})
    else:
        out["files"].append({"group": group, "file": fname, "url": url, "ok": False, "bytes": None, "sha256": "", "note": note})
OUT = os.environ.get("AD_OUT") or os.path.join(ROOT, "web", "public", "data")
json.dump(out, open(os.path.join(OUT, "manifest.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(f"{sum(f['ok'] for f in out['files'])}/{len(out['files'])} files present")
