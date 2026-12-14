#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OS="$(uname -s)"
case "$OS" in
  Darwin) PLAT="mac" ;;
  Linux)  PLAT="linux" ;;
  *) echo "[ERR] Unsupported OS: $OS" >&2; exit 1 ;;
esac

EXTRA_BIN_DIRS=()
EXTRA_LIB_DIRS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --extra-bin-dir)
      EXTRA_BIN_DIRS+=("$2")
      shift 2
      ;;
    --extra-lib-dir)
      EXTRA_LIB_DIRS+=("$2")
      shift 2
      ;;
    -h|--help)
      echo "Usage: bash scripts/install_deps.sh [--extra-bin-dir DIR ...] [--extra-lib-dir DIR ...]"
      echo "  Compiles native nestedin13c and links active Conda/PATH bioinformatics tools into vendor/$PLAT/."
      exit 0
      ;;
    *)
      echo "[ERR] Unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

EXTRA_LIB_PATH=""
if [[ ${#EXTRA_LIB_DIRS[@]} -gt 0 ]]; then
  for d in "${EXTRA_LIB_DIRS[@]}"; do
    if [[ -d "$d" ]]; then
      EXTRA_LIB_PATH="${EXTRA_LIB_PATH:+$EXTRA_LIB_PATH:}$d"
    fi
  done
fi

SEARCH_PATH="$PATH"
if [[ ${#EXTRA_BIN_DIRS[@]} -gt 0 ]]; then
  for d in "${EXTRA_BIN_DIRS[@]}"; do
    if [[ -d "$d" ]]; then
      SEARCH_PATH="$d:$SEARCH_PATH"
    fi
  done
fi

echo "[install_deps] Platform: $PLAT"

# 1. Compile native nestedin13c from blocks/nestedin13c_src/
SRC_DIR="$ROOT/blocks/nestedin13c_src"
NATIVE_DIR="$ROOT/blocks/native/$PLAT"
mkdir -p "$NATIVE_DIR"
if command -v make >/dev/null 2>&1 && (command -v cc >/dev/null 2>&1 || command -v gcc >/dev/null 2>&1); then
  echo "[install_deps] Compiling nestedin13c from source..."
  make -C "$SRC_DIR" clean >/dev/null 2>&1 || true
  make -C "$SRC_DIR"
  rm -f "$NATIVE_DIR/nestedin13c"
  cp "$SRC_DIR/nestedin13c" "$NATIVE_DIR/nestedin13c"
  chmod 0755 "$NATIVE_DIR/nestedin13c"
  make -C "$SRC_DIR" clean >/dev/null 2>&1 || true
  echo "[install_deps] nestedin13c OK: $("$NATIVE_DIR/nestedin13c" -version)"
else
  echo "[install_deps] Compiler/make not found; keeping prebuilt $NATIVE_DIR/nestedin13c"
fi

# 2. Populate lightweight vendor/<platform>/ tool shims from active Conda/PATH
VENDOR_PLAT="$ROOT/vendor/$PLAT"
mkdir -p "$VENDOR_PLAT"

find_in_path() {
  local cand
  for cand in "$@"; do
    local p
    p=$(PATH="$SEARCH_PATH" command -v "$cand" 2>/dev/null || true)
    if [[ -n "$p" && -x "$p" ]]; then
      echo "$p"
      return 0
    fi
  done
  return 1
}

write_shim() {
  local name="$1"
  local target="$2"
  local target_dir
  target_dir="$(dirname "$target")"
  local shim="$VENDOR_PLAT/$name"
  rm -f "$shim"
  if [[ -n "$EXTRA_LIB_PATH" ]]; then
    if [[ "$PLAT" == "mac" ]]; then
      cat > "$shim" <<EOF
#!/bin/sh
export PATH="$target_dir\${PATH:+:\$PATH}"
export DYLD_LIBRARY_PATH="$EXTRA_LIB_PATH\${DYLD_LIBRARY_PATH:+:\$DYLD_LIBRARY_PATH}"
exec "$target" "\$@"
EOF
    else
      cat > "$shim" <<EOF
#!/bin/sh
export PATH="$target_dir\${PATH:+:\$PATH}"
export LD_LIBRARY_PATH="$EXTRA_LIB_PATH\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
exec "$target" "\$@"
EOF
    fi
  else
    cat > "$shim" <<EOF
#!/bin/sh
export PATH="$target_dir\${PATH:+:\$PATH}"
exec "$target" "\$@"
EOF
  fi
  chmod 0755 "$shim"
}

CORE_TOOLS=(
  "diamond:diamond"
  "mmseqs:mmseqs"
  "hmmscan:hmmscan"
  "hmmsearch:hmmsearch"
  "hmmpress:hmmpress"
  "hmmbuild:hmmbuild"
  "FastTree:FastTree,fasttree"
  "iqtree:iqtree,iqtree2"
  "mafft:mafft"
  "muscle:muscle"
  "famsa:famsa"
  "trimal:trimal"
  "treePL:treePL,treepl"
  "blastp:blastp"
  "blastn:blastn"
  "makeblastdb:makeblastdb"
  "codonw:codonw"
  "KaKs_Calculator:KaKs_Calculator,KaKs_Calculator2"
  "omamer:omamer"
)

linked=0
missing=()
for spec in "${CORE_TOOLS[@]}"; do
  name="${spec%%:*}"
  IFS=',' read -ra cands <<< "${spec#*:}"
  if resolved=$(find_in_path "${cands[@]}"); then
    write_shim "$name" "$resolved"
    linked=$((linked + 1))
  else
    missing+=("$name")
  fi
done

echo "[install_deps] Linked $linked tools into $VENDOR_PLAT/"
if [[ ${#missing[@]} -gt 0 ]]; then
  echo "[install_deps] Optional/uninstalled tools not found on PATH: ${missing[*]}"
fi

echo "[install_deps] Running runtime check..."
if ! "$ROOT/hgtstart" --check-runtime; then
  echo "[ERR] Runtime check returned incomplete/partial status; terminating installation acceptance." >&2
  echo "[ERR] Verify required core dependencies (including muscle=3.8.1551, trimal, codonw, kakscalculator2) before proceeding." >&2
  exit 1
fi
