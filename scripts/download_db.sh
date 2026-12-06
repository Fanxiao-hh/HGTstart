#!/usr/bin/env bash
set -euo pipefail

TIER="thin"
DEST=""
MIRROR="auto"
SKIP_VERIFY=0

usage() {
  cat <<'EOF'
Usage: bash scripts/download_db.sh --tier <thin|middle|fat> --dest <dir> [--mirror auto|hgtstart|zenodo|sciencedb] [--skip-verify]

Download and verify pre-built HGTstart reference databases (curated NCBI RefSeq + GTDB R232).

Options:
  --tier <name>      Database tier: thin (70% phylum), middle (80% class), or fat (90% genus). Default: thin
  --dest <dir>       Destination directory where the database archive will be unpacked (required)
  --mirror <name>    Download mirror: auto (default) | hgtstart | zenodo | sciencedb
  --skip-verify      Skip SHA-256 checksum verification (not recommended)
  -h, --help         Show this help message and exit

Database mirrors:
  1. HGTstart Portal: https://hgtstart.cn/databases/
  2. Zenodo Archive:  https://zenodo.org/records/YYYYYYY  (DOI placeholder — update upon release)
  3. ScienceDB:       https://www.scidb.cn/en/detail?dataSetId=ZZZZZZZ  (DOI placeholder)
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --tier)
      TIER="$2"; shift 2 ;;
    --dest)
      DEST="$2"; shift 2 ;;
    --mirror)
      MIRROR="$2"; shift 2 ;;
    --skip-verify)
      SKIP_VERIFY=1; shift ;;
    -h|--help)
      usage; exit 0 ;;
    *)
      echo "[ERR] Unknown option: $1" >&2
      usage >&2
      exit 2 ;;
  esac
done

case "$TIER" in
  thin|middle|fat) ;;
  *) echo "[ERR] Invalid --tier '$TIER' (choose thin, middle, or fat)" >&2; exit 2 ;;
esac

if [[ -z "$DEST" ]]; then
  echo "[ERR] --dest <dir> is required." >&2
  usage >&2
  exit 2
fi

ARCHIVE="hgtstart_db_${TIER}.tar.gz"
SHA_FILE="${ARCHIVE}.sha256"

# Multi-mirror URL catalog (replace Zenodo/ScienceDB IDs once deposited)
URL_HGTSTART="https://hgtstart.cn/databases/${ARCHIVE}"
URL_ZENODO="https://zenodo.org/records/YYYYYYY/files/${ARCHIVE}?download=1"
URL_SCIENCEDB="https://www.scidb.cn/download?file=${ARCHIVE}"

SHA_HGTSTART="https://hgtstart.cn/databases/${SHA_FILE}"
SHA_ZENODO="https://zenodo.org/records/YYYYYYY/files/${SHA_FILE}?download=1"

case "$MIRROR" in
  auto)
    URLS=("$URL_HGTSTART" "$URL_ZENODO" "$URL_SCIENCEDB")
    SHA_URLS=("$SHA_HGTSTART" "$SHA_ZENODO")
    ;;
  hgtstart)
    URLS=("$URL_HGTSTART")
    SHA_URLS=("$SHA_HGTSTART")
    ;;
  zenodo)
    URLS=("$URL_ZENODO")
    SHA_URLS=("$SHA_ZENODO")
    ;;
  sciencedb)
    URLS=("$URL_SCIENCEDB")
    SHA_URLS=("$SHA_HGTSTART" "$SHA_ZENODO")
    ;;
  *)
    echo "[ERR] Invalid --mirror '$MIRROR' (choose auto, hgtstart, zenodo, or sciencedb)" >&2
    exit 2 ;;
esac

fetch_file() {
  local url="$1"
  local out="$2"
  if command -v curl >/dev/null 2>&1; then
    curl -fL --retry 3 --connect-timeout 15 -o "$out" "$url"
  elif command -v wget >/dev/null 2>&1; then
    wget -q --show-progress -O "$out" "$url"
  else
    echo "[ERR] Neither curl nor wget is available." >&2
    return 1
  fi
}

mkdir -p "$DEST"
TMP_ARCHIVE="$DEST/$ARCHIVE"
TMP_SHA="$DEST/$SHA_FILE"

downloaded=0
for u in "${URLS[@]}"; do
  echo "[download_db] Trying mirror: $u"
  if fetch_file "$u" "$TMP_ARCHIVE"; then
    downloaded=1
    break
  fi
  echo "[download_db] Mirror failed, trying next..." >&2
done

if [[ "$downloaded" -ne 1 ]]; then
  echo "[ERR] Failed to download $ARCHIVE from all configured mirrors." >&2
  echo "      For offline or quick local testing, use the bundled miniature database in demo/mini_thin_db." >&2
  exit 1
fi

if [[ "$SKIP_VERIFY" -eq 0 ]]; then
  sha_ok=0
  for su in "${SHA_URLS[@]}"; do
    if fetch_file "$su" "$TMP_SHA" 2>/dev/null; then
      sha_ok=1
      break
    fi
  done
  if [[ "$sha_ok" -eq 1 ]]; then
    echo "[download_db] Verifying SHA-256 checksum..."
    if command -v sha256sum >/dev/null 2>&1; then
      (cd "$DEST" && sha256sum -c "$SHA_FILE")
    elif command -v shasum >/dev/null 2>&1; then
      (cd "$DEST" && shasum -a 256 -c "$SHA_FILE")
    else
      echo "[WARN] Neither sha256sum nor shasum found; skipping checksum verification." >&2
    fi
  else
    echo "[WARN] Checksum file not available on mirror; skipping SHA-256 check." >&2
  fi
fi

echo "[download_db] Extracting $ARCHIVE into $DEST ..."
tar -xzf "$TMP_ARCHIVE" -C "$DEST"
echo "[download_db] Done. Database ready under: $DEST"
