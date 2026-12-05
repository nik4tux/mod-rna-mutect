#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
source "$script_dir/pipeline_common.sh"
(( $# == 0 )) || cli_error 'rna-mutect-check.sh takes no arguments. Set RNA_MUTECT_BASE when running outside the project.'

load_pipeline_env "${RNA_MUTECT_BASE:-$script_dir}/rna-mutect.env"

# Send the shared diagnostic messages to stderr and the version report to stdout.
exec 3>&2 4>/dev/null
trap 'status=$?; log "ERROR [$step] command failed (exit $status, line $LINENO)"; exit "$status"' ERR
check_environment
log "Complete. Environment checks passed."
