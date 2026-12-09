#!/usr/bin/env bash
# Where the pipeline publishes outputs for long-term storage: Oak if it is available (on Sherlock),
# otherwise the workspace given as the first argument (or the default workspace), alongside the work
# dir.
script_dir=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
if [[ -n "${OAK:-}" ]]; then
    echo "$OAK/$USER/igvf_pseudobulking"
elif [[ -n "${1:-}" ]]; then
    echo "$1"
else
    "$script_dir/get-default-workspace.sh"
fi
