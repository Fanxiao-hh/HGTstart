#!/usr/bin/env bash
set -euo pipefail

DEMO_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$DEMO_DIR/.." && pwd)"
DB_DIR="${HGTSTART_EXAMPLE_DB:-$DEMO_DIR/mini_thin_db}"
DATA_DIR="${HGTSTART_EXAMPLE_DATA:-$DEMO_DIR/data}"
OUT_DIR="${HGTSTART_EXAMPLE_OUT:-$DEMO_DIR/example_out}"
THREADS="${HGTSTART_THREADS:-2}"

echo "============================================================"
echo "HGTstart Reproducible Built-in Example Test (singlegenome + mini_thin_db)"
echo "============================================================"

echo "[1/3] Checking runtime & native nestedin13c..."
"$ROOT/hgtstart" --version
"$ROOT/hgtstart" --check-runtime

echo "[2/3] Running end-to-end singlegenome pipeline (Step 0 -> Step 1 -> Step 2)..."
rm -rf "$OUT_DIR"
"$ROOT/hgtstart" -mode singlegenome \
  -db "$DB_DIR" \
  -fl "$DATA_DIR/Ath_demo.faa" \
  -id 3702 \
  -gnm "$DATA_DIR/Ath_demo.fna" \
  -gff3 "$DATA_DIR/Ath_demo.gff3" \
  -sst mmseqs \
  -tbt FastTree \
  -cut 70 \
  -flank-n 1 \
  -minAI 10 -minHU 25 -minHBL 1 -minCH 80 \
  -th "$THREADS" \
  -workdir "$OUT_DIR"

echo "[3/3] Verifying canonical HGT positive & negative control assertions..."
RES_DIR="$OUT_DIR/results"
if [[ ! -f "$RES_DIR/HGT_final_info.txt" ]]; then
  RES_DIR="$OUT_DIR"
fi

python3 - "$RES_DIR" <<'PY'
import csv
import sys
from pathlib import Path

res = Path(sys.argv[1])
info = res / 'HGT_final_info.txt'
hgt_ids = res / 'HGTids.txt'
report = res / 'HGT_report.html'
reportdir = res / 'reportdir'

assert info.is_file(), f'Missing {info}'
assert hgt_ids.is_file(), f'Missing {hgt_ids}'
assert report.is_file(), f'Missing {report}'
assert reportdir.is_dir() and any(reportdir.glob('*.svg')), f'Missing SVG plots in {reportdir}'

ids = [ln.strip() for ln in hgt_ids.read_text().splitlines() if ln.strip()]
assert ids == ['Ath_HGT_01'], f'Expected exactly [Ath_HGT_01], got {ids}'

with info.open() as fh:
    rows = list(csv.DictReader(fh, delimiter='\t'))
assert len(rows) == 1, f'Expected 1 HGT row, got {len(rows)}'
r = rows[0]
assert r['Shortname'] == 'Ath_HGT_01', r
assert r['Role'] == 'asReceptor', f"Expected asReceptor, got {r['Role']}"
assert 'Bacteria.Bacillota' in r['DonorNode'], r['DonorNode']

ai_val, che_val = [float(x) for x in r['AI(CHE)'].rstrip(')').split('(')]
hu_val, chs_val = [float(x) for x in r['hU(CHS)'].rstrip(')').split('(')]
hbl_val, chbl_val = [float(x) for x in r['hBL(CHBL)'].rstrip(')').split('(')]

assert ai_val > 50.0, f'Expected finite high AI > 50, got {ai_val}'
assert hu_val > 100.0, f'Expected high hU > 100, got {hu_val}'
assert 50.0 <= hbl_val < 100.0, f'Expected finite non-baseline hBL in [50, 100), got {hbl_val}'
assert che_val == 100.0 and chs_val == 100.0, f'Expected CHE=100, CHS=100, got {che_val}, {chs_val}'

print(f"[PASS] Verified HGT call: {r['Shortname']} | Role={r['Role']} | "
      f"Donor={r['DonorNode']} | AI(CHE)={r['AI(CHE)']} | hU(CHS)={r['hU(CHS)']} | "
      f"hBL(CHBL)={r['hBL(CHBL)']} | Negative controls FP=0")
PY

echo "[OK] Demo outputs written to: $RES_DIR"
