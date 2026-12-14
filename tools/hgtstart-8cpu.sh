#!/bin/sh
# Eight cores within one scheduler task. Pass the ordinary scientific arguments.
set -eu
root=$(CDPATH="" cd -P "$(dirname "$0")/.." && pwd)
for arg in "$@"; do
    case "$arg" in
        -th|--th|-pj|--pj|-th=*|--th=*|-pj=*|--pj=*)
            echo 'This entry sets -th 1 -pj 8. Use hgtstart directly for other layouts.' >&2
            exit 2 ;;
    esac
done
if [ "${SLURM_CPUS_PER_TASK:-8}" -lt 8 ]; then
    echo 'Request --cpus-per-task=8 for this entry.' >&2
    exit 2
fi
exec "$root/hgtstart" "$@" -th 1 -pj 8
