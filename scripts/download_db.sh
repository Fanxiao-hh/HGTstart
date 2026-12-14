#!/usr/bin/env bash
# Fetch a published archive only when the distributor supplies its digest.
set -euo pipefail

usage() {
  cat <<'HELP'
Usage: bash scripts/download_db.sh --tier thin --dest NEW_DIR --url HTTPS_URL --sha256 DIGEST

The public thin database is distributed as a directory:
  https://www.hgtstart.cn/ftp/02_Reference_Database_thin/thin_database/

For a tar.gz distribution, supply its published HTTPS URL and SHA-256 digest.
--tier accepts thin (default), middle or fat. The destination must be new.
The four examples use the included mini_thin_db and need no download.
HELP
}
tier=thin
dest=''
url=''
digest=''
while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help) usage; exit 0 ;;
    --tier|--dest|--url|--sha256)
      if [[ $# -lt 2 || -z "$2" ]]; then
        echo "Missing value for $1" >&2
        exit 2
      fi
      case "$1" in
        --tier) tier="$2" ;;
        --dest) dest="$2" ;;
        --url) url="$2" ;;
        --sha256) digest="$2" ;;
      esac
      shift 2 ;;
    *) echo "Unsupported option: $1" >&2; usage >&2; exit 2 ;;
  esac
done
case "$tier" in
  thin|middle|fat) ;;
  *) echo "Unknown database tier: $tier" >&2; exit 2 ;;
esac
if [[ -z "$dest" || "$url" != https://* || ! "$digest" =~ ^[0-9a-fA-F]{64}$ ]]; then
  usage >&2
  exit 2
fi
if [[ -e "$dest" || -L "$dest" ]]; then
  echo "Destination already exists: $dest" >&2
  exit 2
fi
mkdir -p "$(dirname "$dest")"
scratch=$(mktemp -d "$(dirname "$dest")/.hgt-download.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
archive="$scratch/$tier.tar.gz"
if command -v curl >/dev/null 2>&1; then
  curl -fL --proto '=https' --retry 3 --connect-timeout 15 -o "$archive" "$url"
else
  wget --https-only -O "$archive" "$url"
fi
if command -v sha256sum >/dev/null 2>&1; then
  actual=$(sha256sum < "$archive")
else
  actual=$(shasum -a 256 < "$archive")
fi
if [[ "$(printf '%s' "$actual" | awk '{print $1}')" != "$(printf '%s' "$digest" | tr '[:upper:]' '[:lower:]')" ]]; then
  echo "SHA-256 mismatch. No files extracted." >&2
  exit 1
fi
mkdir "$scratch/data"
tar -xzf "$archive" -C "$scratch/data"
mv "$scratch/data" "$dest"
echo "Verified and extracted the $tier archive to $dest"
