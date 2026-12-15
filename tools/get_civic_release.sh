#!/usr/bin/env bash
set -Eeuo pipefail

pipeline_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
source "$pipeline_dir/pipeline_common.sh"
(($# == 0)) || cli_error 'Configure CIVIC_RELEASE and CIVIC_DIR in rna-mutect-local.env and run without arguments.'
load_pipeline_env "${RNA_MUTECT_BASE:-$pipeline_dir}/rna-mutect-local.env"

[[ -n "${CIVIC_DIR:-}" ]] || cli_error 'Set CIVIC_DIR in rna-mutect-local.env.'
[[ "${CIVIC_RELEASE:-}" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] ||
    cli_error 'Set CIVIC_RELEASE to the dated CIViC release (YYYY-MM-DD).'
release_prefix=$(LC_ALL=C date -d "$CIVIC_RELEASE" +%d-%b-%Y) ||
    cli_error 'Invalid CIViC release date: %q' "$CIVIC_RELEASE"

parent=$(dirname -- "$CIVIC_DIR")
mkdir -p -- "$parent"
# Serialize publication to this reference directory, including concurrent reruns.
exec {release_lock}<"$parent"
flock "$release_lock"

check_or_publish() {
    python3 -B - "$pipeline_dir" "$1" "${2-}" <<'PY_CHECK'
import importlib
from pathlib import Path
import sys

sys.path.insert(0, sys.argv[1])
stage = importlib.import_module('7_run_onco_markers')
source = Path(sys.argv[2])
try:
    stage.validate_civic_export(source)
    if sys.argv[3]:
        source.rename(sys.argv[3])
except (OSError, ValueError) as error:
    sys.exit(f'ERROR: {error}')
PY_CHECK
}

if [[ -e "$CIVIC_DIR" || -L "$CIVIC_DIR" ]]; then
    check_or_publish "$CIVIC_DIR"
    printf 'CIViC release already prepared: %s\n' "$CIVIC_DIR"
    exit 0
fi

scratch=$(mktemp -d /home/codexuser/tmp/civic-download.XXXXXXXX)
trap 'rm -rf -- "$scratch"' EXIT
download_base="https://civicdb.org/downloads/$release_prefix/$release_prefix"
for name in VariantSummaries MolecularProfileSummaries ClinicalEvidenceSummaries; do
    remote_name=$name
    if [[ "$name" == ClinicalEvidenceSummaries ]]; then remote_name=AcceptedClinicalEvidenceSummaries; fi
    wget --tries=3 --timeout=30 --output-document="$scratch/$name.tsv" -- "$download_base-$remote_name.tsv"
done

# Rename the validated snapshot in one operation. A cross-filesystem rename
# fails without exposing a partially copied release.
check_or_publish "$scratch" "$CIVIC_DIR"
printf 'CIViC release prepared: %s\n' "$CIVIC_DIR"
