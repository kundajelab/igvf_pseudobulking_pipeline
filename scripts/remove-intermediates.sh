#!/usr/bin/env bash
set -euo pipefail

script_dir=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
repo_dir=$(dirname "$script_dir")

function usage {
    cat << EOF
Usage: $0 [ARGS] -- ANALYSIS_ACCESSION

Remove all intermediate files of a finished project.

A project whose outputs were published to OUTPUT_DIR as it ran (see run-pipeline.sh --output) has its
nextflow logs and metadata file copied there, then its workspace folder is removed. A project whose
outputs are still in its workspace folder has the symlinks in its output replaced with regular files,
then the folder is moved into OUTPUT_DIR without its work dir.

If ANALYSIS_ACCESSION is "all", do this for every project folder.

A project folder whose .nextflow.log changed in the last ACTIVE_MINUTES is assumed to have a run in
progress, and is skipped. So is one whose most recent pipeline run did not succeed.

ARGS:
    -h|--help: show this message and exit.
    -w|--workspace: Use this as the root workspace instead of default.
    -o|--output: Where projects' outputs are published, or are moved to. Default: ${default_output_dir:-(none: \$OAK is not set)}
    -a|--active-minutes: Skip folders whose nextflow log changed this recently. Default: $active_minutes
    -f|--force: Process folders for runs that failed.
EOF
}

workspace="$("$script_dir/get-default-workspace.sh")"
default_output_dir=""
if [[ -n "${OAK:-}" ]]; then
    default_output_dir="$("$script_dir/get-default-publish-root.sh")"
fi
output_dir="$default_output_dir"
# NOTE: while tasks are running, nextflow writes its pending-task list to the log every 5 minutes
active_minutes=30
force="false"
while [[ "$#" -ge 1 ]]; do
    case "$1" in
        "-h" | "--help")
            usage
            exit 0
            ;;
        "-w" | "--workspace")
            workspace="$2"
            shift 2
            ;;
        "-o" | "--output")
            output_dir="$2"
            shift 2
            ;;
        "-a" | "--active-minutes")
            active_minutes="$2"
            shift 2
            ;;
        "-f" | "--force")
            force="true"
            shift 1
            ;;
        "--")
            shift 1
            break
            ;;
        *)
            break
            ;;
    esac
done

function fix_link {
    local -r link_path="$1"
    original_path=$(readlink -f "$link_path")
    rm "$link_path"
    cp -f "$original_path" "$link_path"
}

function clear_workspace {
    local -r project_dir="$1"
    case "$(basename "$project_dir")" in
        apptainer_cache|conda_cache)
            return  # don't clear the common container and environment caches
            ;;
    esac
    # run-pipeline.sh launches nextflow from inside the project folder, so its log is written here
    if [[ -n "$(find "$project_dir" -maxdepth 1 -name .nextflow.log -mmin "-$active_minutes")" ]]; then
        1>&2 echo "Skipping $project_dir: its nextflow log changed in the last $active_minutes minutes, so a run may be in progress"
        return
    fi
    if [[ ! -d "$project_dir/output" && ! -f "$project_dir/.nextflow/history" ]]; then
        # this is not a project folder, remove the whole thing
        1>&2 echo "Removing $project_dir"
        rm -rf "$project_dir"
        return
    fi

    if [[ "$force" == "false" ]]; then
        # Nextflow records each run launched from the project folder in .nextflow/history, with its
        # status in the fourth column: OK, ERR, or "-" for a run that never finished. Only the most
        # recent run matters, as it is the one whose results are in the output folder.
        # NOTE: awk reads the whole file, where tail | cut could fail the pipeline through SIGPIPE.
        local last_status
        last_status=$(awk -F'\t' 'END {print $4}' "$project_dir/.nextflow/history" 2> /dev/null || true)
        if [[ "$last_status" != "OK" ]]; then
            1>&2 echo "Skipping $project_dir because it did not succeed"
            return
        fi
    fi
    local -r destination="$output_dir/$(basename "$project_dir")"
    if [[ -d "$project_dir/output" ]]; then
        move_project "$project_dir" "$destination"
    else
        remove_published_project "$project_dir" "$destination"
    fi
}

function remove_published_project {
    # The outputs were published to the destination as the pipeline ran: keep the files nextflow
    # did not publish, then remove the workspace folder.
    local -r project_dir="$1"
    local -r destination="$2"
    if [[ ! -d "$destination/output" ]]; then
        1>&2 echo "Skipping $project_dir because its outputs are not in $destination/output"
        return
    fi
    1>&2 echo "Copying nextflow logs and metadata from $project_dir to $destination"
    # NOTE: run-pipeline.sh copies these too, but not if its job was killed before nextflow exited.
    # The metadata is the only .tsv.gz that run-pipeline.sh puts directly in the project folder.
    find "$project_dir" -maxdepth 1 -type f \( -name '.nextflow.log*' -o -name '*.tsv.gz' \) \
        -exec cp -p {} "$destination/" \;
    1>&2 echo "Removing $project_dir"
    rm -rf "$project_dir"
}

function move_project {
    # The outputs are in the workspace folder: replace their symlinks with the files, then move the
    # folder, without its work dir, to the destination.
    local -r project_dir="$1"
    local -r destination="$2"
    # NOTE: check before clearing, so a folder that cannot be moved is left untouched. mv would put
    # it inside an existing destination folder rather than replacing it.
    if [[ -e "$destination" ]]; then
        1>&2 echo "Skipping $project_dir because $destination already exists"
        return
    fi

    1>&2 echo "Clearing $project_dir"
    find "$project_dir/output" -type l \
    | while read -r link_path; do
        fix_link "$link_path"
    done

    rm -rf "$project_dir/work"

    1>&2 echo "Moving $project_dir to $destination"
    mkdir -p "$output_dir"
    # copy first then remove, to prevent corruption if move is interrupted
    cp -r "$project_dir" "$destination"
    rm -r "$project_dir"
}

if [[ "$#" -lt 1 ]]; then
    1>&2 usage
    exit 1
fi
if [[ -z "$output_dir" ]]; then
    1>&2 echo "No output folder: \$OAK is not set, so specify one with --output."
    exit 1
fi

if [[ "$1" == "all" ]]; then
    find "$workspace" -mindepth 1 -maxdepth 1 -type d \
        | while read -r project_dir; do
            clear_workspace "$project_dir"
        done
    rm -rf "$repo_dir/.nextflow"*
else
    clear_workspace "$workspace/$1"
fi
