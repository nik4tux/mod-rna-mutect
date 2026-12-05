#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage: apply_funcotator_gencode_v43_patch.sh SOURCE_BUNDLE

Builds <source-name>.PATCHED in ref_base from the fork's rna-mutect.env.
After rebuilding the index, asks whether to update FUNCOTATOR_SOURCES there.
Requires gatk in PATH and room for a copy of the source bundle in ~/tmp.
USAGE
}

error() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

if [[ "${1:-}" == -h || "${1:-}" == --help ]]; then
    usage
    exit 0
fi
(($# == 1)) && [[ -n "$1" ]] || error "Expected one SOURCE_BUNDLE argument. See --help."
command -v gatk >/dev/null || error "gatk is required in PATH."

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
config_file="$(dirname -- "$script_dir")/rna-mutect.env"
patch_file="$script_dir/funcotator-gencode-v43.patch"
[[ -r "$config_file" ]] || error "Cannot read configuration: $config_file"
source "$config_file"
[[ -n "${ref_base:-}" ]] || error "Set ref_base in $config_file."
source_bundle=$(realpath -e -- "$1") || error "Cannot read source bundle: $1"
destination_parent=$(realpath -e -- "$ref_base") || error "Cannot read ref_base directory: $ref_base"
destination="$destination_parent/${source_bundle##*/}.PATCHED"
gtf_rel=gencode/hg38/gencode.v43.annotation.REORDERED.gtf

[[ -d "$destination_parent" ]] || error "Destination parent is not a directory: $destination_parent"
[[ ! -e "$destination" && ! -L "$destination" ]] || error "Destination already exists: $destination"
[[ -f "$patch_file" && -s "$source_bundle/$gtf_rel" ]] || error "Missing patch or original GENCODE v43 GTF."
for path in gencode gencode/hg38 "$gtf_rel"; do
    [[ ! -L "$source_bundle/$path" ]] || error "Expected a standalone source bundle. Found a symlink: $source_bundle/$path"
done

# Check both hunks before copying the bundle. Skip reversed or partially applied patches.
patch_options=(--batch --forward --fuzz=0 -p1 -i "$patch_file")
patch --dry-run "${patch_options[@]}" -d "$source_bundle"

mkdir -p -- "$HOME/tmp"
scratch=$(mktemp -d "$HOME/tmp/funcotator-gencode-v43.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
export TMPDIR="$scratch"
staging="$scratch/bundle"
printf 'Copying Funcotator sources to prepare %s\n' "$destination"
mkdir -- "$staging"
cp -a --reflink=auto -- "$source_bundle/." "$staging/"
patch "${patch_options[@]}" -d "$staging"

gtf="$staging/$gtf_rel"
if grep -Eq 'transcript_id "(ENST00000525184\.1|ENST00000571253\.1)"' "$gtf"; then
    error "The patched GTF still contains APOL3-215 or GABARAP-204."
else
    status=$?
    ((status == 1)) || error "Cannot validate the patched GTF: $gtf"
fi
rm -f -- "$gtf.idx"
gatk IndexFeatureFile -I "$gtf"
[[ -s "$gtf.idx" ]] || error "GATK did not create a nonempty GTF index."

# Keep any existing output if another invocation publishes first.
mv -nT -- "$staging" "$destination"
[[ ! -e "$staging" ]] || error "Destination already exists: $destination"
printf 'Patched Funcotator sources: %s\n' "$destination"

printf '\nUpdate FUNCOTATOR_SOURCES in %s?\n  Current: %s\n  New:     %s\n[y/N] ' \
    "$config_file" "${FUNCOTATOR_SOURCES:-<unset>}" "$destination" >&2
IFS= read -r answer || answer=
case "$answer" in
    y|Y|[Yy][Ee][Ss]|д|Д|[Дд][Аа]) ;;
    *) printf 'Configuration left unchanged.\n'; exit 0 ;;
esac

# Match a single shell assignment and preserve its indentation, export and inline comment.
assignment_pattern="^([[:blank:]]*(export[[:blank:]]+)?FUNCOTATOR_SOURCES=)(\"([^\"\\\\]|\\\\.)*\"|'[^']*'|[^[:blank:]#]*)([[:blank:]]*(#.*)?)$"
[[ -f "$config_file" && ! -L "$config_file" ]] || error "Expected a regular configuration file: $config_file"
mapfile -t settings < <(grep -E -- "$assignment_pattern" "$config_file")
(("${#settings[@]}" == 1)) || error "Expected one FUNCOTATOR_SOURCES assignment in $config_file."
bundle_name=$(printf '%s' "${destination##*/}" | sed 's/[\\"$`]/\\&/g')
replacement=$(printf '"${ref_base}/%s"' "$bundle_name" | sed 's/[\\&~]/\\&/g')
sed -E -i "s~$assignment_pattern~\\1$replacement\\5~" "$config_file"
printf 'Updated FUNCOTATOR_SOURCES in %s.\n' "$config_file"
