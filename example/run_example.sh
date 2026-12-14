#!/usr/bin/env bash
set -euo pipefail

# Source the shared runner so $0 keeps this example's data and output paths.
# shellcheck source=demo/run_demo.sh
source "$(cd "$(dirname "$0")/.." && pwd)/demo/run_demo.sh"
