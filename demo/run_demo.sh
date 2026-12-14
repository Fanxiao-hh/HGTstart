#!/usr/bin/env bash
set -euo pipefail

# Both entry points use the data and output directory next to the invoked script.
DEMO_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$DEMO_DIR/.." && pwd)"
DB_DIR="${HGTSTART_DEMO_DB:-$DEMO_DIR/mini_thin_db}"
DATA_DIR="${HGTSTART_DEMO_DATA:-$DEMO_DIR/data}"
OUT_DIR="${HGTSTART_DEMO_OUT:-$DEMO_DIR/demo_out}"
THREADS="${HGTSTART_THREADS:-2}"

echo "========================================================================"
echo "HGTstart 4-Mode Reproducible Demo (mini_thin_db micro-database)"
echo "  Modes to test: singleseq | multiseqs | singlegenome | multigenomes"
echo "  NOTE: mini_thin_db is ONLY for rapid verification. For full analyses,"
echo "        please download the full 'thin' database at https://www.hgtstart.cn/ftp/02_Reference_Database_thin/"
echo "========================================================================"

echo "[0/5] Checking runtime & native nestedin13c..."
"$ROOT/hgtstart" --version
"$ROOT/hgtstart" --check-runtime

# Never remove an existing output directory, including one supplied by the caller.
if [[ -e "$OUT_DIR" || -L "$OUT_DIR" ]]; then
  if [[ -n "${HGTSTART_DEMO_OUT:-}" ]]; then
    echo "[ERR] Output path already exists. Set HGTSTART_DEMO_OUT to a new directory." >&2
    exit 2
  fi
  OUT_DIR="$(mktemp -d "$DEMO_DIR/demo_out.XXXXXXXX")"
else
  mkdir -p "$(dirname "$OUT_DIR")"
  mkdir "$OUT_DIR"
fi

# The example database contains writable SQLite indexes. Keep the checkout clean.
if [[ -z "${HGTSTART_DEMO_DB:-}" ]]; then
  scratch="$(mktemp -d "${TMPDIR:-/tmp}/hgtstart-demo.XXXXXXXX")"
  trap 'rm -rf -- "$scratch"' EXIT
  cp -R "$DB_DIR" "$scratch/db"
  DB_DIR="$scratch/db"
fi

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

echo "[4/5] Running Mode 4/4: multigenomes (2-genome batch: Ath_demo + Ath2_demo)..."
sed 's/Ath_/Ath2_/g' "$DATA_DIR/Ath_demo.faa" > "$OUT_DIR/Ath2_demo.faa"
cp "$DATA_DIR/Ath_demo.fna" "$OUT_DIR/Ath2_demo.fna"
sed 's/Ath_/Ath2_/g' "$DATA_DIR/Ath_demo.gff3" > "$OUT_DIR/Ath2_demo.gff3"
"$ROOT/hgtstart" -mode multigenomes \
  "${COMMON_ARGS[@]}" \
  -fl "$DATA_DIR/Ath_demo.faa,$OUT_DIR/Ath2_demo.faa" \
  -id 3702,3702 \
  -gnm "$DATA_DIR/Ath_demo.fna,$OUT_DIR/Ath2_demo.fna" \
  -gff3 "$DATA_DIR/Ath_demo.gff3,$OUT_DIR/Ath2_demo.gff3" \
  -workdir "$OUT_DIR/04_multigenomes"

echo "[5/5] Verifying canonical HGT positive & negative control assertions across all 4 modes..."
# Isolate the verifier from PYTHONOPTIMIZE and local module overrides.
python3 -I - "$OUT_DIR" <<'PY'
import csv
import sys
from pathlib import Path

out = Path(sys.argv[1])

def verify_dir(mode_name: str, base: Path, expected_shortnames: set[str], expected_reports: int):
    res = base / 'results' if (base / 'results' / 'HGT_final_info.txt').is_file() else base
    info = res / 'HGT_final_info.txt'
    hgt_ids = res / 'HGTids.txt'
    reports = sorted(base.rglob('HGT_report.html'))
    assert info.is_file(), f'[{mode_name}] Missing {info}'
    assert hgt_ids.is_file(), f'[{mode_name}] Missing {hgt_ids}'
    assert len(reports) == expected_reports, (
        f'[{mode_name}] Expected {expected_reports} HGT_report.html file(s) under {base}, got {len(reports)}'
    )
    svg_total = 0
    for rpt in reports:
        rdir = rpt.parent / 'reportdir'
        svgs = sorted(rdir.glob('*.svg')) if rdir.is_dir() else []
        assert len(svgs) >= 5, (
            f'[{mode_name}] Expected >=5 report SVG figures in {rdir} (requires codonw & KaKs_Calculator), '
            f'got {len(svgs)}: {[s.name for s in svgs]}'
        )
        svg_total += len(svgs)
    with info.open(encoding='utf-8') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    found = {r['Shortname'] for r in rows}
    ids = hgt_ids.read_text(encoding='utf-8').splitlines()
    if sorted(ids) != sorted(expected_shortnames) or len(rows) != len(expected_shortnames):
        sys.exit(f'[{mode_name}] Expected {sorted(expected_shortnames)}, got IDs {ids} and {len(rows)} rows')
    assert found == expected_shortnames, f'[{mode_name}] Expected {expected_shortnames}, got {found}'
    for r in rows:
        assert r['Role'] == 'asReceptor', f'[{mode_name}] Expected asReceptor, got {r["Role"]}'
        assert 'Bacteria.Bacillota' in r['DonorNode'], f'[{mode_name}] Unexpected donor: {r["DonorNode"]}'
    r0 = rows[0]
    print(f"[PASS] {mode_name:12s} | calls={sorted(found)} ({r0['Role']}) | "
          f"Donor={r0['DonorNode']} | AI(CHE)={r0['AI(CHE)']} | hU(CHS)={r0['hU(CHS)']} | "
          f"reports={len(reports)} | svgs={svg_total} | FP=0")
    return len(reports), svg_total

tot_html = 0
tot_svg = 0
for m_name, m_sub, m_exp, m_rpts in [
    ("singleseq", "01_singleseq", {"Ath_HGT_01"}, 1),
    ("multiseqs", "02_multiseqs", {"Ath_HGT_01"}, 1),
    ("singlegenome", "03_singlegenome", {"Ath_HGT_01"}, 1),
    ("multigenomes", "04_multigenomes", {"Ath_HGT_01", "Ath2_HGT_01"}, 2),
]:
    nh, ns = verify_dir(m_name, out / m_sub, m_exp, m_rpts)
    tot_html += nh
    tot_svg += ns
print(f"[ALL 4 MODES PASSED] singleseq, multiseqs, singlegenome, multigenomes verified! "
      f"(HTML reports={tot_html}, report SVGs={tot_svg})")
PY

echo "[OK] All 4 demo mode outputs written to: $OUT_DIR"
