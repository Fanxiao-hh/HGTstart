#!/usr/bin/env bash
set -euo pipefail

DEMO_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$DEMO_DIR/.." && pwd)"
DB_DIR="${HGTSTART_DEMO_DB:-$DEMO_DIR/mini_thin_db}"
DATA_DIR="${HGTSTART_DEMO_DATA:-$DEMO_DIR/data}"
OUT_DIR="${HGTSTART_DEMO_OUT:-$DEMO_DIR/demo_out}"
THREADS="${HGTSTART_THREADS:-2}"

echo "========================================================================"
echo "HGTstart 4-Mode Reproducible Demo (mini_thin_db micro-database)"
echo "  Modes verified: singleseq | multiseqs | singlegenome | multigenomes"
echo "  NOTE: mini_thin_db is ONLY for rapid verification. For formal analyses,"
echo "        please download the full 'thin' database at https://www.hgtstart.cn/download/"
echo "========================================================================"

echo "[0/5] Checking runtime & native nestedin13c..."
"$ROOT/hgtstart" --version
"$ROOT/hgtstart" --check-runtime

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"

COMMON_ARGS=(
  -db "$DB_DIR"
  -sst mmseqs
  -tbt FastTree
  -cut 70
  -flank-n 1
  -preset M3 -minHBL 1 -minCH 80
  -th "$THREADS"
)

echo "[1/5] Running Mode 1/4: singleseq (target: Ath_HGT_01)..."
"$ROOT/hgtstart" -mode singleseq \
  "${COMMON_ARGS[@]}" \
  -fl "$DATA_DIR/Ath_demo.faa" \
  -target Ath_HGT_01 \
  -id 3702 \
  -gnm "$DATA_DIR/Ath_demo.fna" \
  -gff3 "$DATA_DIR/Ath_demo.gff3" \
  -workdir "$OUT_DIR/01_singleseq"

echo "[2/5] Running Mode 2/4: multiseqs (targets: Ath_HGT_01 + Ath_CORE_01 negative control)..."
"$ROOT/hgtstart" -mode multiseqs \
  "${COMMON_ARGS[@]}" \
  -fl "$DATA_DIR/Ath_demo.faa" \
  -target Ath_HGT_01,Ath_CORE_01 \
  -id 3702 \
  -gnm "$DATA_DIR/Ath_demo.fna" \
  -gff3 "$DATA_DIR/Ath_demo.gff3" \
  -workdir "$OUT_DIR/02_multiseqs"

echo "[3/5] Running Mode 3/4: singlegenome (full Ath_demo proteome + genome + GFF3)..."
"$ROOT/hgtstart" -mode singlegenome \
  "${COMMON_ARGS[@]}" \
  -fl "$DATA_DIR/Ath_demo.faa" \
  -id 3702 \
  -gnm "$DATA_DIR/Ath_demo.fna" \
  -gff3 "$DATA_DIR/Ath_demo.gff3" \
  -workdir "$OUT_DIR/03_singlegenome"

echo "[4/5] Running Mode 4/4: multigenomes (2-genome batch: Ath_demo + Ath_demo_rep2)..."
cp "$DATA_DIR/Ath_demo.faa" "$OUT_DIR/Ath_demo_rep2.faa"
cp "$DATA_DIR/Ath_demo.fna" "$OUT_DIR/Ath_demo_rep2.fna"
cp "$DATA_DIR/Ath_demo.gff3" "$OUT_DIR/Ath_demo_rep2.gff3"
"$ROOT/hgtstart" -mode multigenomes \
  "${COMMON_ARGS[@]}" \
  -fl "$DATA_DIR/Ath_demo.faa,$OUT_DIR/Ath_demo_rep2.faa" \
  -id 3702,3702 \
  -gnm "$DATA_DIR/Ath_demo.fna,$OUT_DIR/Ath_demo_rep2.fna" \
  -gff3 "$DATA_DIR/Ath_demo.gff3,$OUT_DIR/Ath_demo_rep2.gff3" \
  -workdir "$OUT_DIR/04_multigenomes"

echo "[5/5] Verifying canonical HGT positive & negative control assertions across all 4 modes..."
python3 - "$OUT_DIR" <<'PY'
import csv
import sys
from pathlib import Path

out = Path(sys.argv[1])

def verify_dir(mode_name: str, base: Path, expected_rows: int = 1):
    res = base / 'results' if (base / 'results' / 'HGT_final_info.txt').is_file() else base
    info = res / 'HGT_final_info.txt'
    hgt_ids = res / 'HGTids.txt'
    report = res / 'HGT_report.html'
    assert info.is_file(), f'[{mode_name}] Missing {info}'
    assert hgt_ids.is_file(), f'[{mode_name}] Missing {hgt_ids}'
    assert report.is_file(), f'[{mode_name}] Missing {report}'
    with info.open() as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    assert len(rows) == expected_rows, f'[{mode_name}] Expected {expected_rows} HGT row(s), got {len(rows)}'
    for r in rows:
        assert r['Shortname'] == 'Ath_HGT_01', f'[{mode_name}] Unexpected HGT gene: {r["Shortname"]}'
        assert r['Role'] == 'asReceptor', f'[{mode_name}] Expected asReceptor, got {r["Role"]}'
        assert 'Bacteria.Bacillota' in r['DonorNode'], f'[{mode_name}] Unexpected donor: {r["DonorNode"]}'
    r0 = rows[0]
    print(f"[PASS] {mode_name:12s} | rows={len(rows)} | {r0['Shortname']} ({r0['Role']}) | "
          f"Donor={r0['DonorNode']} | AI(CHE)={r0['AI(CHE)']} | hU(CHS)={r0['hU(CHS)']} | FP=0")

verify_dir("singleseq", out / "01_singleseq", expected_rows=1)
verify_dir("multiseqs", out / "02_multiseqs", expected_rows=1)
verify_dir("singlegenome", out / "03_singlegenome", expected_rows=1)
verify_dir("multigenomes", out / "04_multigenomes", expected_rows=2)
print("[ALL 4 MODES PASSED] singleseq, multiseqs, singlegenome, multigenomes verified!")
PY

echo "[OK] All 4 demo mode outputs written to: $OUT_DIR"
