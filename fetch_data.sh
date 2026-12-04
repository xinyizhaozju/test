#!/usr/bin/env bash
# Download all raw public files into data/raw (≈80 MB).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data/raw && cd data/raw
while read -r f u; do
  [ -s "$f" ] && continue
  curl -fsSL --retry 3 -A "Mozilla/5.0" -o "$f" "$u" && echo "OK  $f" || echo "ERR $f  $u"
done < ../urls.txt
# PMC serves a reCAPTCHA page for the E4 supplement; fall back to the Internet Archive copy of the same PMC file.
E4=Renert-Yuval_PMID33453290_SupplTableE4.xlsx
if ! file "$E4" | grep -q "Excel"; then
  mv -f "$E4" E4_attempt1_pmc.html 2>/dev/null || true
  curl -fsSL --retry 3 -o "$E4" "http://web.archive.org/web/20240507071432id_/https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9285652/bin/NIHMS1814529-supplement-Renert-Yuval_PMID33453290_SupplTableE4.xlsx"
fi
curl -fsSL -o PMC9285652.1.txt "https://pmc-oa-opendata.s3.amazonaws.com/PMC9285652.1/PMC9285652.1.txt"
