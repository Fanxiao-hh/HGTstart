#!/bin/bash
set -eu
vendor="$(cd "$(/usr/bin/dirname "$0")/.." && pwd)/vendor"
unset PYTHONHOME PYTHONPATH LD_PRELOAD LD_LIBRARY_PATH DYLD_LIBRARY_PATH BUSCO_CONFIG_FILE MAFFT_BINARIES
if [[ "$(/usr/bin/uname -s)" == Darwin ]]; then
    platform=mac
    version=3.12
    python="$vendor/mac/py_env/bin/python$version"
else
    platform=linux
    version=3.11
    python="$vendor/linux/busco_env/bin/python$version"
fi
packages="$vendor/$platform/busco_env/lib/python$version/site-packages"
if [[ ! -x "$python" || ! -f "$packages/busco/run_BUSCO.py" ]]; then
    echo "Missing bundled BUSCO runtime for $platform; host fallback disabled" >&2
    exit 1
fi
export PATH="${python%/*}:$vendor/$platform:$vendor:/usr/bin:/bin"
export PYTHONNOUSERSITE=1
exec "$python" -I -c 'import runpy, sys; sys.path.append(sys.argv.pop(1)); runpy.run_module("busco.run_BUSCO", run_name="__main__")' "$packages" "$@"
