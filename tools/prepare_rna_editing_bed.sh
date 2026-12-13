#!/usr/bin/env bash
set -Eeuo pipefail

pipeline_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
export PYTHONPATH="$pipeline_dir${PYTHONPATH:+:$PYTHONPATH}"
exec python3 -P -m tools.prepare_rna_editing_bed "$@"
