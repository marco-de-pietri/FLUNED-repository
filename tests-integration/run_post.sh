#!/bin/bash

set -e

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
manifest_file="$script_dir/cases_manifest.txt"

# Each manifest row contains a case directory and optional flags, separated by |.
while IFS='|' read -r case_dir options || [[ -n "$case_dir" || -n "$options" ]]; do
  if [[ "$case_dir" =~ ^[[:space:]]*$ || "$case_dir" =~ ^[[:space:]]*# ]]; then
    continue
  fi

  # Split the space-separated flags into individual arguments.
  read -r -a args <<< "$options"

  # Run inside the case directory so fluned-post can find the simulation files.
  (
    cd "$script_dir/cases$case_dir"
    fluned-post "${args[@]}"
  )
done <"$manifest_file"
