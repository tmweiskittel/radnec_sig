#!/usr/bin/env bash
set -euo pipefail

# Upload CONTENTS of results/cfdna_report to the existing bucket report prefix.
# No archive, raw-data upload, or deletion of unmatched remote objects.
# Usage: bash scripts/21.upload_cfdna_report.sh [--dry-run]
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != "--dry-run" ) ]]; then
    printf 'Usage: bash scripts/21.upload_cfdna_report.sh [--dry-run]\n' >&2
    exit 2
fi
repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source_dir="${repo_root}/results/cfdna_report"
destination='gs://weiskittel-projects1/radnecrosis/klughammer_data/results/cfdna_report/'
command -v gcloud >/dev/null 2>&1 || { printf 'gcloud is not installed/on PATH.\n' >&2; exit 1; }
for name in concordance_summary.tsv tissue_signature_availability.tsv tissue_cfdna_set_overlap.tsv annotation_concordance_report.txt; do
    [[ -s "${source_dir}/${name}" ]] || { printf 'Missing output: %s. Finish script 19 first.\n' "${source_dir}/${name}" >&2; exit 1; }
done
[[ -f "${source_dir}/independent_availability/COMPLETE" ]] || { printf 'Complete the independent availability audit (script 20) first.\n' >&2; exit 1; }
printf 'Source:      %s\nDestination: %s\n' "$source_dir" "$destination"
args=(storage rsync "$source_dir" "$destination" --recursive --checksums-only)
if [[ $# -eq 1 ]]; then
    args+=(--dry-run)
    printf 'Preview only: no uploads or deletions.\n'
else
    printf 'Uploading changed/new files; matching object names may be overwritten. No remote files are deleted.\n'
fi
gcloud "${args[@]}"
