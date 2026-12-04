"""Build all website data from the raw public files in data/raw.

Outputs go to web/public/data/. Run: python3 pipeline/build_data.py
"""
import csv
import gzip
import hashlib
import json
import math
import os
import time
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
OUT = os.environ.get("AD_OUT") or os.path.join(ROOT, "web", "public", "data")
N_SHARDS = 128
FDR_CUT, FCH_CUT = 0.05, 2.0
os.makedirs(os.path.join(OUT, "genes"), exist_ok=True)
t_start = time.time()
log = []


def note(msg):
    print(msg, flush=True)
    log.append(msg)


# ---------------------------------------------------------------- utilities
def bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.minimum(ranked, 1.0)
    out[ok] = res
    return out


def signed_fch(log2diff):
    d = np.asarray(log2diff, dtype=float)
    return np.where(d >= 0, np.power(2.0, d), -np.power(2.0, -d))


def welch(mat_a, mat_b):
    """Row-wise two-sided Welch t-test of a vs b (genes x samples). Returns diff, p."""
    diff = np.nanmean(mat_a, axis=1) - np.nanmean(mat_b, axis=1)
    with np.errstate(all="ignore"):
        t, p = stats.ttest_ind(mat_a, mat_b, axis=1, equal_var=False)
    p = np.asarray(p, dtype=float)
    return diff, p


def r(x, nd=4):
    if x is None:
        return None
    x = float(x)
    if math.isnan(x) or math.isinf(x):
        return None
    if x == 0:
        return 0
    return float(f"{x:.{nd}g}")


def age_segment(age):
    return "child" if age < 12 else "adult"


def bin_index(age):
    return int(age // 3)


def bin_label(b):
    return f"{b*3}–<{b*3+3}"


# ---------------------------------------------------------------- HGNC
note("读取 HGNC …")
hg = pd.read_csv(os.path.join(RAW, "hgnc_complete_set.txt"), sep="\t", dtype=str, low_memory=False)
hg = hg[hg["status"] == "Approved"]
HG = {}
prev_map, alias_map, entrez_map = defaultdict(set), defaultdict(set), {}
for row in hg.itertuples(index=False):
    sym = row.symbol
    HG[sym] = {
        "s": sym,
        "h": row.hgnc_id,
        "e": row.entrez_id if isinstance(row.entrez_id, str) else "",
        "en": row.ensembl_gene_id if isinstance(row.ensembl_gene_id, str) else "",
        "n": row.name if isinstance(row.name, str) else "",
        "t": row.locus_group if isinstance(row.locus_group, str) else "",
    }
    if isinstance(row.entrez_id, str):
        entrez_map[row.entrez_id] = sym
    for col, mp in ((row.prev_symbol, prev_map), (row.alias_symbol, alias_map)):
        if isinstance(col, str):
            for a in col.split("|"):
                mp[a.strip()].add(sym)
UP = {k.upper(): k for k in HG}


def resolve(sym):
    """Map a raw symbol to an HGNC approved symbol. Returns (symbol, how)."""
    if not isinstance(sym, str):
        return None, "none"
    s = sym.strip()
    if s in HG:
        return s, "approved"
    if s.upper() in UP:
        return UP[s.upper()], "approved_case"
    if len(prev_map.get(s, ())) == 1:
        return next(iter(prev_map[s])), "previous"
    if len(alias_map.get(s, ())) == 1:
        return next(iter(alias_map[s])), "alias"
    return s, "unmapped"


# ---------------------------------------------------------------- GEO matrix helpers
def read_series_meta(path):
    meta = defaultdict(list)
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                meta[parts[0]].append([x.strip('"') for x in parts[1:]])
    return meta


def char_field(meta, key):
    for row in meta.get("!Sample_characteristics_ch1", []):
        if row and row[0].lower().startswith(key.lower() + ":"):
            return [x.split(":", 1)[1].strip() for x in row]
    return None


samples = []  # sample table rows
mapping_stats = {}

# ================================================================= Brunner GSE107361
note("处理 Brunner GSE107361 …")
bm = read_series_meta(os.path.join(RAW, "GSE107361_series_matrix.txt.gz"))
b_gsm = bm["!Sample_geo_accession"][0]
b_title = bm["!Sample_title"][0]
b_les = char_field(bm, "lesion")
b_age = [float(x) for x in char_field(bm, "age")]
b_sex = char_field(bm, "Sex")
expr = pd.read_csv(os.path.join(RAW, "GSE107361_series_matrix.txt.gz"), sep="\t", comment="!", index_col=0)
expr = expr.loc[:, b_gsm]
note(f"  Brunner 表达矩阵 {expr.shape[0]} 探针 × {expr.shape[1]} 样本")

annot = pd.read_csv(os.path.join(RAW, "GPL570.annot.gz"), sep="\t", skiprows=27, dtype=str, index_col=0)
annot = annot[["Gene symbol", "Gene ID"]].dropna()
annot = annot[~annot["Gene symbol"].str.contains("///")]
probe_gene = {}
how_counter = Counter()
for pid, row in annot.iterrows():
    gid = row["Gene ID"]
    if gid in entrez_map:
        probe_gene[pid] = entrez_map[gid]
        how_counter["entrez"] += 1
    else:
        s, how = resolve(row["Gene symbol"])
        probe_gene[pid] = s
        how_counter[how] += 1
expr = expr.loc[[p for p in expr.index if p in probe_gene]]
pm = expr.mean(axis=1)
best = {}
for pid in expr.index:
    g = probe_gene[pid]
    if g not in best or pm[pid] > pm[best[g]]:
        best[g] = pid
bexpr = expr.loc[list(best.values())]
bexpr.index = list(best.keys())
mapping_stats["Brunner"] = {
    "probes_total": int(len(pm) + 0),
    "probes_single_gene": len(probe_gene),
    "genes": len(best),
    "how": dict(how_counter),
}
note(f"  单基因探针 {len(probe_gene)}，折叠为 {len(best)} 个基因（每基因取平均表达最高的探针）")

B_TISSUE = {"N": "N", "NL": "NL", "LS": "LS"}
b_groups = defaultdict(list)  # (scope, key, tissue) -> col idx
for i, (g, t, a) in enumerate(zip(b_gsm, b_les, b_age)):
    seg = age_segment(a)
    b_groups[("seg", seg, t)].append(i)
    b_groups[("bin", bin_index(a), t)].append(i)
    samples.append({
        "study": "Brunner", "gsm": g, "label": b_title[i], "tissue": t, "age": a,
        "segment": seg, "bin": bin_label(bin_index(a)), "source": "GSE107361 本队列",
        "platform": "Affymetrix GPL570 微阵列（GC-RMA log₂）", "sex": b_sex[i] if b_sex else "",
    })
BX = bexpr.values.astype(float)
B_GENES = list(bexpr.index)

# ================================================================= Luo GSE256050 + external controls
note("处理 Luo GSE256050 及外部健康对照 …")
LUO_AGE = {
    "GSM8084712": 7, "GSM8084713": 7, "GSM8084714": 12, "GSM8084715": 12, "GSM8084716": 6,
    "GSM8084717": 9, "GSM8084718": 10, "GSM8084719": 19, "GSM8084720": 23, "GSM8084721": 27,
    "GSM8084722": 21, "GSM8084723": 23, "GSM8084724": 31, "GSM8084725": 55, "GSM8084726": 42,
    "GSM8084727": 67, "GSM8084728": 79, "GSM8084729": 86, "GSM8084730": 79, "GSM8084731": 84,
    "GSM8084732": 66, "GSM8084733": 67, "GSM8084734": 70,
    "GSM8084735": 67, "GSM8084736": 77, "GSM8084737": 68, "GSM8084738": 67, "GSM8084739": 66,
    "GSM8084740": 74,
}
lm = read_series_meta(os.path.join(RAW, "GSE256050_series_matrix.txt.gz"))
l_title2gsm = dict(zip(lm["!Sample_title"][0], lm["!Sample_geo_accession"][0]))
l_src = dict(zip(lm["!Sample_geo_accession"][0], lm["!Sample_source_name_ch1"][0]))
luo = pd.read_csv(os.path.join(RAW, "GSE256050_Processed_data_files.txt.gz"), sep="\t", index_col=0)
luo_cols = [c for c in luo.columns if l_title2gsm.get(c) in LUO_AGE]
assert all(l_src[l_title2gsm[c]] == "skin" for c in luo_cols)
note(f"  Luo 矩阵 {luo.shape[1]} 列，其中皮肤样本 {len(luo_cols)} 列（已通过系列矩阵标题↔GSM 对应）")
luo = luo[luo_cols]
luo.columns = [l_title2gsm[c] for c in luo_cols]

mir = pd.read_csv(os.path.join(RAW, "GSE166861_FPKM_normalized_data.csv.gz"), index_col=0)
MIR = {"HSK009": "GSM5087016", "HSK013": "GSM5087018", "HSK015": "GSM5087021", "HSK020": "GSM5087023"}
mm = read_series_meta(os.path.join(RAW, "GSE166861_series_matrix.txt.gz"))
mir_meta = {g: (t, s) for g, t, s in zip(mm["!Sample_geo_accession"][0], mm["!Sample_title"][0], char_field(mm, "sample type"))}
for col, g in MIR.items():
    assert mir_meta[g][1] == "FFPE", (col, g, mir_meta[g])
mir_excluded = [(g, t) for g, (t, s) in mir_meta.items() if s == "RNAlater" and t.split()[0] in ("HSK013", "HSK015", "HSK009", "HSK020")]
mir = mir[list(MIR)]
mir.columns = [MIR[c] for c in mir.columns]

li = pd.read_csv(os.path.join(RAW, "GSE54456_RPKM_samples.txt.gz"), sep="\t", index_col=0)
LI = {"M4277": "GSM1315621", "M4379": "GSM1315635", "M4459": "GSM1315639", "M4649": "GSM1315644",
      "M4689": "GSM1315645", "M4701": "GSM1315646", "M4708": "GSM1315647", "M4874": "GSM1315649",
      "M4977": "GSM1315651", "M4981": "GSM1315652"}
li = li[list(LI)]
li.columns = [LI[c] for c in li.columns]


def collapse(df, name):
    sym = [resolve(s) for s in df.index]
    mapping_stats[name] = dict(Counter(h for _, h in sym))
    df = df.copy()
    df.index = [s for s, _ in sym]
    df = df[[isinstance(i, str) for i in df.index]]
    df = df.apply(pd.to_numeric, errors="coerce").fillna(0)
    return df.groupby(level=0).sum()


luo_c, mir_c, li_c = collapse(luo, "Luo"), collapse(mir, "GSE166861"), collapse(li, "GSE54456")
common = sorted(set(luo_c.index) & set(mir_c.index) & set(li_c.index))
note(f"  HGNC 统一后基因数 Luo={len(luo_c)}，GSE166861={len(mir_c)}，GSE54456={len(li_c)}；共同可匹配基因 {len(common)}")
combo = pd.concat([luo_c.loc[common], mir_c.loc[common], li_c.loc[common]], axis=1)
rel = combo / combo.sum(axis=0) * 1e6
LX_df = np.log2(1 + rel)
L_GENES = common
LX = LX_df.values
l_cols = list(LX_df.columns)
l_groups = defaultdict(list)
for i, g in enumerate(l_cols):
    if g in LUO_AGE:
        a = LUO_AGE[g]
        t = "N" if g >= "GSM8084735" else "LS"
        seg = age_segment(a)
        l_groups[("seg", seg, t)].append(i)
        l_groups[("bin", bin_index(a), t)].append(i)
        title = [k for k, v in l_title2gsm.items() if v == g][0]
        samples.append({"study": "Luo", "gsm": g, "label": title, "tissue": t, "age": a, "segment": seg,
                        "bin": bin_label(bin_index(a)), "source": "GSE256050 本队列",
                        "platform": "RNA-seq（RPKM → 共同基因相对丰度）", "sex": ""})
    elif g in MIR.values():
        l_groups[("seg", "child", "N")].append(i)
        col = [k for k, v in MIR.items() if v == g][0]
        samples.append({"study": "Luo", "gsm": g, "label": col, "tissue": "N", "age": None, "segment": "child",
                        "bin": "", "source": "外部对照 GSE166861（Mirizio，FFPE）",
                        "platform": "RNA-seq（FPKM → 共同基因相对丰度）", "sex": ""})
    else:
        l_groups[("seg", "adult", "N")].append(i)
        col = [k for k, v in LI.items() if v == g][0]
        samples.append({"study": "Luo", "gsm": g, "label": col, "tissue": "N", "age": None, "segment": "adult",
                        "bin": "", "source": "外部对照 GSE54456（Li）",
                        "platform": "RNA-seq（RPKM → 共同基因相对丰度）", "sex": ""})
luo_counts = {f"{s}_{t}": len(l_groups[("seg", s, t)]) for s in ("child", "adult") for t in ("LS", "N")}
note(f"  Luo 年龄组样本数 {luo_counts}")
assert luo_counts == {"child_LS": 5, "child_N": 4, "adult_LS": 18, "adult_N": 16}, luo_counts

# ================================================================= Renert-Yuval E4
note("处理 Renert-Yuval 补充表 E4 …")
e4 = pd.read_excel(os.path.join(RAW, "Renert-Yuval_PMID33453290_SupplTableE4.xlsx"),
                   sheet_name="BigTab.Supp.table.csv", index_col=0)
RY_GROUPS = [("Infant", "0–5"), ("Child", "6–11"), ("Adolescent", "12–17"), ("Adult", "≥18")]
RY_COMPS = ["LS vs N", "NL vs N", "LS vs NL"]
ry_cols = {}
pos = 0
for gname, _ in RY_GROUPS:
    for comp in RY_COMPS:
        trio = list(e4.columns[pos:pos + 3])
        assert trio[0] == f"FCH {gname} AD - {comp}", trio
        assert trio[1].startswith("P values") and trio[1].endswith(comp), trio
        assert trio[2] == f"FDRs {gname} AD - {comp}", trio
        ry_cols[(gname, comp)] = trio
        pos += 3
ry_rows = {}
ry_how = Counter()
for raw_sym in e4.index:
    s, how = resolve(raw_sym)
    if s is None:
        continue
    ry_how[how] += 1
    if s in ry_rows and how != "approved":
        continue
    ry_rows[s] = raw_sym
mapping_stats["Renert-Yuval"] = dict(ry_how)
note(f"  E4 共 {len(e4)} 行，HGNC 统一后 {len(ry_rows)} 个基因")
RY_N = {"Infant": (17, 13), "Child": (10, 13), "Adolescent": (14, 5), "Adult": (13, 15)}
for (gname, lab), (nad, nc) in zip(RY_GROUPS, [RY_N[g] for g, _ in RY_GROUPS]):
    samples.append({"study": "Renert-Yuval", "gsm": "", "label": f"{lab} 岁 AD 患者（LS+NL 活检）", "tissue": "LS/NL",
                    "age": None, "segment": "child" if gname in ("Infant", "Child") else "adult", "bin": "",
                    "source": "论文 Table I 汇总（无逐样本数据）", "platform": "RNA-seq 汇总统计", "sex": "", "n": nad,
                    "rygroup": lab})
    samples.append({"study": "Renert-Yuval", "gsm": "", "label": f"{lab} 岁 健康对照", "tissue": "N", "age": None,
                    "segment": "child" if gname in ("Infant", "Child") else "adult", "bin": "",
                    "source": "论文 Table I 汇总（无逐样本数据）", "platform": "RNA-seq 汇总统计", "sex": "", "n": nc,
                    "rygroup": lab})

# ================================================================= differential tests
note("计算差异检验 …")


def group_tests(X, groups, scope_keys, comps, min_n):
    """Return dict[(scope,key,comp)] -> (fch, p, fdr arrays) and group means."""
    res, means = {}, {}
    for key in scope_keys:
        for t in ("N", "NL", "LS"):
            idx = groups.get((key[0], key[1], t), [])
            if idx:
                means[(key[0], key[1], t)] = X[:, idx].mean(axis=1)
        for a, b in comps:
            ia, ib = groups.get((key[0], key[1], a), []), groups.get((key[0], key[1], b), [])
            if len(ia) >= min_n and len(ib) >= min_n:
                diff, p = welch(X[:, ia], X[:, ib])
                res[(key[0], key[1], f"{a}-{b}")] = (signed_fch(diff), p, bh(p), len(ia), len(ib))
    return res, means


b_bins = sorted({k[1] for k in b_groups if k[0] == "bin"})
l_bins = sorted({k[1] for k in l_groups if k[0] == "bin"})
b_keys = [("seg", "child"), ("seg", "adult")] + [("bin", b) for b in b_bins]
l_keys = [("seg", "child"), ("seg", "adult")] + [("bin", b) for b in l_bins]
b_res, b_means = group_tests(BX, b_groups, b_keys, [("LS", "NL"), ("LS", "N")], 3)
l_res, l_means = group_tests(LX, l_groups, l_keys, [("LS", "N")], 3)

# ================================================================= gene universe & per-gene records
universe = sorted(set(B_GENES) | set(L_GENES) | set(ry_rows))
b_idx = {g: i for i, g in enumerate(B_GENES)}
l_idx = {g: i for i, g in enumerate(L_GENES)}
note(f"基因全集 {len(universe)}（Brunner {len(B_GENES)}，Luo 共同基因 {len(L_GENES)}，Renert-Yuval {len(ry_rows)}）")

# Column specification shared by site and CSV export
de_spec = []  # (study, scope, key, comp, nA, nB, label)
for (scope, key, comp), v in b_res.items():
    de_spec.append(("Brunner", scope, key, comp, v[3], v[4]))
for (scope, key, comp), v in l_res.items():
    de_spec.append(("Luo", scope, key, comp, v[3], v[4]))
for gname, lab in RY_GROUPS:
    nad, nc = RY_N[gname]
    de_spec.append(("Renert-Yuval", "ry", lab, "LS-NL", nad, nad))
    de_spec.append(("Renert-Yuval", "ry", lab, "LS-N", nad, nc))
    de_spec.append(("Renert-Yuval", "ry", lab, "NL-N", nad, nc))


def sort_key(s):
    study_o = {"Brunner": 0, "Luo": 1, "Renert-Yuval": 2}[s[0]]
    scope_o = {"seg": 0, "ry": 0, "bin": 1}[s[1]]
    if s[2] in ("child", "adult"):
        key_o = 0 if s[2] == "child" else 1
    elif isinstance(s[2], int):
        key_o = s[2]
    else:
        key_o = [l for _, l in RY_GROUPS].index(s[2])
    return (study_o, scope_o, key_o, s[3])


de_spec.sort(key=sort_key)
expr_spec = []  # (study, scope, key, tissue, n)
for (scope, key, t), idx in sorted(b_groups.items(), key=lambda kv: (kv[0][0] != "seg", str(kv[0][1]).zfill(3), ["N", "NL", "LS"].index(kv[0][2]))):
    expr_spec.append(("Brunner", scope, key, t, len(idx)))
for (scope, key, t), idx in sorted(l_groups.items(), key=lambda kv: (kv[0][0] != "seg", str(kv[0][1]).zfill(3), ["N", "NL", "LS"].index(kv[0][2]))):
    expr_spec.append(("Luo", scope, key, t, len(idx)))
expr_spec.sort(key=lambda s: ({"Brunner": 0, "Luo": 1}[s[0]], s[1] != "seg", {"child": 0, "adult": 1}.get(s[2], s[2]) if s[1] == "seg" else s[2], ["N", "NL", "LS"].index(s[3])))

# arrays for quick lookup
de_arrays = []
for s in de_spec:
    study, scope, key, comp = s[:4]
    if study == "Brunner":
        f, p, q = b_res[(scope, key, comp)][:3]
        de_arrays.append(("B", f, p, q))
    elif study == "Luo":
        f, p, q = l_res[(scope, key, comp)][:3]
        de_arrays.append(("L", f, p, q))
    else:
        gname = [g for g, l in RY_GROUPS if l == key][0]
        cols = ry_cols[(gname, comp.replace("-", " vs "))]
        sub = e4.loc[[ry_rows[g] for g in ry_rows], cols]
        sub = sub[~sub.index.duplicated(keep="first")]
        m = {g: sub.loc[ry_rows[g]].values.astype(float) for g in ry_rows}
        de_arrays.append(("R", m, None, None))
ex_arrays = []
for s in expr_spec:
    study, scope, key, t, _ = s
    ex_arrays.append(("B" if study == "Brunner" else "L", (b_means if study == "Brunner" else l_means)[(scope, key, t)]))


def de_value(j, g):
    kind, f, p, q = de_arrays[j]
    if kind == "B":
        i = b_idx.get(g)
        return None if i is None else (f[i], p[i], q[i])
    if kind == "L":
        i = l_idx.get(g)
        return None if i is None else (f[i], p[i], q[i])
    v = f.get(g)
    return None if v is None else tuple(v)


def ex_value(j, g):
    kind, m = ex_arrays[j]
    i = (b_idx if kind == "B" else l_idx).get(g)
    return None if i is None else m[i]


# ================================================================= key gene sets
note("判定三个关键基因集 …")
seg_de = {  # study -> segment -> list of de_spec indices (LS-N) that represent the study in that segment
    "Brunner": {s: [j for j, d in enumerate(de_spec) if d[0] == "Brunner" and d[1] == "seg" and d[2] == s and d[3] == "LS-N"] for s in ("child", "adult")},
    "Luo": {s: [j for j, d in enumerate(de_spec) if d[0] == "Luo" and d[1] == "seg" and d[2] == s and d[3] == "LS-N"] for s in ("child", "adult")},
    "Renert-Yuval": {
        "child": [j for j, d in enumerate(de_spec) if d[0] == "Renert-Yuval" and d[2] in ("0–5", "6–11") and d[3] == "LS-N"],
        "adult": [j for j, d in enumerate(de_spec) if d[0] == "Renert-Yuval" and d[2] in ("12–17", "≥18") and d[3] == "LS-N"],
    },
}


def study_call(g, study, seg):
    """+1/-1 if the study meets FDR<0.05 & |FCH|>=2 in that direction; 0 none; None untestable; 'x' conflict."""
    dirs, testable = set(), False
    for j in seg_de[study][seg]:
        v = de_value(j, g)
        if v is None or v[2] is None or (isinstance(v[2], float) and math.isnan(v[2])):
            continue
        testable = True
        f, p, q = v
        if q < FDR_CUT and abs(f) >= FCH_CUT:
            dirs.add(1 if f > 0 else -1)
    if not testable:
        return None
    if len(dirs) == 2:
        return "x"
    return dirs.pop() if dirs else 0


sets = {"common": [], "child": [], "adult": []}
opposite = []
testable_bg = []
calls_all = {}
seg_dirs = {}
for g in universe:
    calls = {seg: {st: study_call(g, st, seg) for st in seg_de} for seg in ("child", "adult")}
    calls_all[g] = calls
    seg_dir, ok_both = {}, True
    for seg in ("child", "adult"):
        c = calls[seg]
        n_test = sum(v is not None for v in c.values())
        if n_test < 2:
            ok_both = False
        up = sum(v == 1 for v in c.values())
        dn = sum(v == -1 for v in c.values())
        seg_dir[seg] = 1 if up >= 2 else (-1 if dn >= 2 else 0)
    seg_dirs[g] = seg_dir
    if ok_both:
        testable_bg.append(g)
    cd, ad = seg_dir["child"], seg_dir["adult"]
    if cd and ad:
        (sets["common"] if cd == ad else opposite).append(g)
    elif cd:
        sets["child"].append(g)
    elif ad:
        sets["adult"].append(g)
note("  基因集规模 " + ", ".join(f"{k}={len(v)}" for k, v in sets.items()) + f"；儿童/成年方向相反 {len(opposite)}")

# ================================================================= KEGG
note("KEGG 富集 …")
pw_en = {}
for line in open(os.path.join(RAW, "kegg_list_pathway_hsa.txt"), encoding="utf-8"):
    pid, name = line.rstrip("\n").split("\t")
    pw_en[pid] = name.replace(" - Homo sapiens (human)", "")
pw_zh = dict(line.rstrip("\n").split("\t") for line in open(os.path.join(ROOT, "data", "kegg_pathway_zh.tsv"), encoding="utf-8"))
missing_zh = [p for p in pw_en if p not in pw_zh]
assert not missing_zh, missing_zh
conv = {}
for line in open(os.path.join(RAW, "kegg_conv_ncbi_hsa.txt"), encoding="utf-8"):
    a, b = line.rstrip("\n").split("\t")
    conv[a] = b.replace("ncbi-geneid:", "")
pw_genes = defaultdict(set)
unmapped_kegg = set()
for line in open(os.path.join(RAW, "kegg_link_pathway_hsa.txt"), encoding="utf-8"):
    a, b = line.rstrip("\n").split("\t")
    pid = b.replace("path:", "")
    ent = conv.get(a)
    sym = entrez_map.get(ent) if ent else None
    if sym:
        pw_genes[pid].add(sym)
    else:
        unmapped_kegg.add(a)
kegg_annot = set().union(*pw_genes.values())
background = sorted(set(testable_bg) & kegg_annot)
bg_set = set(background)
note(f"  KEGG 通路 {len(pw_en)}，有注释基因 {len(kegg_annot)}；可检验背景 {len(background)}（{len(testable_bg)} 个可检验基因 ∩ KEGG）")
enrich = {}
M = len(background)
for sname, genes in sets.items():
    S = set(genes) & bg_set
    Nn = len(S)
    rows = []
    for pid in pw_en:
        P = pw_genes.get(pid, set()) & bg_set
        if not P:
            continue
        hits = sorted(P & S)
        k = len(hits)
        p = float(stats.hypergeom.sf(k - 1, M, len(P), Nn)) if k > 0 else 1.0
        rows.append({"id": pid, "k": k, "n": len(P), "p": p, "hits": hits})
    q = bh([x["p"] for x in rows])
    for x, qq in zip(rows, q):
        x["fdr"] = float(qq)
        x["ratio"] = (x["k"] / Nn) / (x["n"] / M) if Nn and x["n"] else None
    rows.sort(key=lambda x: (x["p"], -x["k"]))
    enrich[sname] = {"N": Nn, "M": M, "setSize": len(genes), "rows": [
        {**x, "p": r(x["p"]), "fdr": r(x["fdr"]), "ratio": r(x["ratio"], 3)} for x in rows]}
    sig = sum(1 for x in rows if x["fdr"] < 0.05 and x["k"] >= 3)
    note(f"  {sname}: 集合内背景基因 {Nn}，检验通路 {len(rows)}，FDR<0.05 且命中≥3 的通路 {sig}")

# ================================================================= write outputs
note("写出网站数据 …")


def shard_of(sym):
    return int(hashlib.md5(sym.encode()).hexdigest()[:6], 16) % N_SHARDS


set_of = {}
for k, v in sets.items():
    for g in v:
        set_of[g] = k
for g in opposite:
    set_of[g] = "opposite"

shards = defaultdict(dict)
index = []
for g in universe:
    info = HG.get(g, {"s": g, "h": "", "e": "", "en": "", "n": "", "t": ""})
    de = []
    for j in range(len(de_spec)):
        v = de_value(j, g)
        de.append(None if v is None or all(x is None or (isinstance(x, float) and math.isnan(x)) for x in v) else [r(v[0], 4), r(v[1], 3), r(v[2], 3)])
    ex = []
    for j in range(len(expr_spec)):
        v = ex_value(j, g)
        ex.append(None if v is None else r(v, 4))
    calls = calls_all[g]
    shards[shard_of(g)][g] = {"de": de, "ex": ex,
                              "c": {seg: {st: calls[seg][st] for st in calls[seg]} for seg in calls}}
    studies = ("B" if g in b_idx else "") + ("L" if g in l_idx else "") + ("R" if g in ry_rows else "")
    index.append([g, info["h"], info["e"], info["en"], info["n"], studies, set_of.get(g, ""), shard_of(g)])

for sid, recs in shards.items():
    with open(os.path.join(OUT, "genes", f"{sid}.json"), "w", encoding="utf-8") as fh:
        json.dump(recs, fh, ensure_ascii=False, separators=(",", ":"))

alias_index = {}
for a, ss in list(prev_map.items()) + list(alias_map.items()):
    if len(ss) == 1:
        s = next(iter(ss))
        if s in set_of or s in b_idx or s in l_idx or s in ry_rows:
            alias_index.setdefault(a.upper(), s)

with open(os.path.join(OUT, "index.json"), "w", encoding="utf-8") as fh:
    json.dump({"genes": index, "alias": alias_index}, fh, ensure_ascii=False, separators=(",", ":"))


def evidence(g):
    out = []
    for seg in ("child", "adult"):
        for st in seg_de:
            for j in seg_de[st][seg]:
                v = de_value(j, g)
                if v is None:
                    continue
                f, p, q = v
                if q is not None and not math.isnan(q) and q < FDR_CUT and abs(f) >= FCH_CUT:
                    d = de_spec[j]
                    out.append([seg, st, d[2] if st == "Renert-Yuval" else seg, r(f, 3), r(q, 3)])
    return out


sets_out = {}
for k, v in list(sets.items()) + [("opposite", opposite)]:
    sets_out[k] = [[g, seg_dirs[g]["child"], seg_dirs[g]["adult"], evidence(g)] for g in v]
with open(os.path.join(OUT, "keysets.json"), "w", encoding="utf-8") as fh:
    json.dump(sets_out, fh, ensure_ascii=False, separators=(",", ":"))

pathways = {pid: {"en": pw_en[pid], "zh": pw_zh[pid], "genes": sorted(pw_genes.get(pid, set())),
                  "nbg": len(pw_genes.get(pid, set()) & bg_set)} for pid in pw_en}
with open(os.path.join(OUT, "kegg.json"), "w", encoding="utf-8") as fh:
    json.dump({"pathways": pathways, "enrich": enrich, "background": M}, fh, ensure_ascii=False, separators=(",", ":"))

meta = {
    "deSpec": [list(s) for s in de_spec],
    "exprSpec": [list(s) for s in expr_spec],
    "binLabels": {str(b): bin_label(b) for b in sorted(set(b_bins) | set(l_bins))},
    "nShards": N_SHARDS,
    "thresholds": {"fdr": FDR_CUT, "fch": FCH_CUT},
    "counts": {
        "universe": len(universe), "brunnerGenes": len(B_GENES), "luoCommonGenes": len(L_GENES),
        "ryGenes": len(ry_rows), "testable": len(testable_bg), "keggBackground": M,
        "sets": {k: len(v) for k, v in sets.items()}, "opposite": len(opposite),
        "luoGroups": luo_counts,
        "brunnerGroups": {f"{s}_{t}": len(b_groups[("seg", s, t)]) for s in ("child", "adult") for t in ("N", "NL", "LS")},
        "ryN": RY_N,
        "samples": {"Brunner": len(b_gsm), "Luo": 29, "GSE166861": 4, "GSE54456": 10},
    },
    "mapping": mapping_stats,
    "mirizioExcluded": mir_excluded,
    "keggUnmapped": len(unmapped_kegg),
    "log": log,
    "built": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
    "buildSeconds": round(time.time() - t_start, 1),
}
with open(os.path.join(OUT, "meta.json"), "w", encoding="utf-8") as fh:
    json.dump(meta, fh, ensure_ascii=False, indent=1)
with open(os.path.join(OUT, "samples.json"), "w", encoding="utf-8") as fh:
    json.dump(samples, fh, ensure_ascii=False, separators=(",", ":"))
note(f"完成，用时 {time.time() - t_start:.1f} 秒")
