#!/usr/bin/env bash
set -euo pipefail

script_dir=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
repo_dir=$(dirname "$script_dir")
# note where we were called from, so relative paths in the arguments can be resolved against it
caller_dir="$PWD"
pushd &> /dev/null "$repo_dir"

queue="owners"
partition="normal"
profile="$(scripts/get-default-profile.sh)"
workspace="$(scripts/get-default-workspace.sh)"
# NOTE: empty until the arguments are parsed, since it defaults to the workspace when $OAK is unset
publish_root=""
mode="prod"
igvf_dry_run="true"

function usage {
    cat << EOF
Usage: $0 [ARGS] -- [metadata] [nextflow_args]

Run the pipeline with specified metadata.
* If metadata is specified by alias or accession ID, download it and infer principal analysis accession if needed.
* If metadata is specified by file path, accession must be specified.
* If no metadata is specified, run small(ish) test set.
* Any additional items after metadata are passed directly to nextflow

ARGS:
    -h|--help: Show this message and exit.
    -p|--profile: Use comma-separated nextflow profiles. Defaults to inferred from environment ($profile)
    -P|--partition: Partition to run non-preemptible jobs on. Default: $partition
    -q|--queue: If running via SLURM, use this queue. Default: $queue
    -w|--workspace: Where to put the work dir, downloads, and nextflow's own files. Defaults to inferred from
      environment ($workspace)
    -o|--output: Publish outputs, trace files, the metadata file, and the nextflow logs here, in a folder per
      principal analysis. If it is not the workspace, outputs are copied rather than symlinked. Defaults to
      inferred from environment ($(scripts/get-default-publish-root.sh "<workspace>"))
    -a|--principal-analysis: Specify the accession of the principal analysis set
    -m|--mode: Specify IGVF server: "prod or "staging" ($mode)
    --dry-run/--no-dry-run: Turn on/off igvf_dry_run. With dry-run *on* no changes to the IGVF portal are made.
      With dry-run *off* records are posted/patched and files are uploaded. Default: $igvf_dry_run
EOF
}

principal_analysis=""
while [[ "$#" -ge 1 ]]; do
    case "$1" in
        "-h" | "--help")
            usage
            exit 0
            ;;
        "-p" | "--profile")
            profile="$2"
            shift 2
            ;;
        "-w" | "--workspace")
            workspace="$2"
            shift 2
            ;;
        "-o" | "--output")
            publish_root="$2"
            shift 2
            ;;
        "-q" | "--queue")
            queue="$2"
            shift 2
            ;;
        "-P" | "--partition")
            partition="$2"
            shift 2
            ;;
        "-a" | "--principal-analysis")
            principal_analysis="$2"
            shift 2
            ;;
        "-m" | "--mode")
            mode="$2"
            case "$mode" in
                prod|staging)
                    ;;
                *)
                    1>&2 echo "Invalid IGVF portal mode: $mode"
                    exit 1
                    ;;
            esac
            shift 2
            ;;
        "--dry-run")
            igvf_dry_run="true"
            shift 1
            ;;
        "--no-dry-run")
            igvf_dry_run="false"
            shift 1
            ;;
        "--")
            shift 1
            break
            ;;
        "--"?*)
            1>&2 echo "Unknown argument: $1"
            exit 1
            ;;
        *)
            break
            ;;
    esac
done

if [[ -z "$publish_root" ]]; then
    publish_root="$(scripts/get-default-publish-root.sh "$workspace")"
fi
# Make the workspace absolute: nextflow is launched from inside the run folder, where a relative
# workspace would resolve to a nested copy of itself.
if [[ "$workspace" != /* ]]; then
    workspace="$caller_dir/$workspace"
fi
if [[ "$publish_root" != /* ]]; then
    publish_root="$caller_dir/$publish_root"
fi

pushd "$repo_dir" &> /dev/null

metadata="${1:-"$repo_dir/test_metadata.tsv"}"
if [[ "$#" -ge 1 ]]; then
    shift 1
fi
if [[ "$metadata" =~ \.tsv(\.gz)?$ ]]; then
    metadata_file="$metadata"
    # resolve a relative path against where we were called from, because nextflow is launched from
    # inside the run folder
    if [[ "$metadata_file" != /* ]]; then
        metadata_file="$caller_dir/$metadata_file"
    fi
    # ensure we have the principal analysis accession
    if [[ -z "$principal_analysis" ]]; then
        if [[ "$metadata_file" =~ test_metadata\.tsv$ ]]; then
            principal_analysis=IGVFDS5417HJRJ,IGVFDS6430MYNQ
        else
            1>&2 echo "Must specify metadata accession, or metadata file and principal analysis accession"
            exit 1
        fi
    fi
    run_folder="$workspace/${principal_analysis//,/-}"
    mkdir -p "$run_folder"
else
    # ensure we have the principal analysis accession
    if [[ -z "$principal_analysis" ]]; then
        metadata_record=$(pixi run --manifest-path igvf_portal igvf-portal lookup-record "$metadata" --igvf-mode "$mode")
        content_type=$(pixi run yq -r '.content_type' <<< "$metadata_record")
        if [[ "$content_type" != "cell annotations" ]]; then
            1>&2 echo "Got wrong content type ($content_type) for $metadata".
            exit 1
        fi
        principal_analysis=$(pixi run yq -r '.file_set.accession' <<< "$metadata_record")
        if [[ "$principal_analysis" == "null" ]]; then
            1>&2 echo "Unable to find principal analysis for $metadata."
            exit 1
        fi
    fi
    run_folder="$workspace/${principal_analysis//,/-}"
    metadata_file="$run_folder/${metadata}.tsv.gz"
    if [[ -f "$metadata_file" ]]; then
        # metadata file already exists, check if it's the same
        local_hash=$(md5sum < "$metadata_file" | awk '{print $1}')
        remote_hash=$(pixi run lookup "$metadata" -- --igvf-mode "$mode" | pixi run yq -r '.md5sum')
        if [[ "$local_hash" != "$remote_hash" ]]; then
            # the file has changed, delete it and trigger re-download
            rm -f "$metadata_file"
        fi
    fi
    if [[ ! -f "$metadata_file" ]]; then
        pixi run --manifest-path igvf_portal igvf-portal download-file "$metadata" --output "$metadata_file" --igvf-mode "$mode"
    fi
fi

# Publish outside the workspace if requested. A symlink there would point into the work dir, which
# is removed once the run is done with, so copy instead.
publish_folder="$publish_root/${principal_analysis//,/-}"
publish_args=()
if [[ "$publish_folder" != "$run_folder" ]]; then
    mkdir -p "$publish_folder"
    cp -p "$metadata_file" "$publish_folder/"
    # NOTE: before the passed-through nextflow args, so those can override them
    publish_args=(--publish_root "$publish_root" --publish_mode copy)
fi

# move to the run folder for this workflow so that nextflow logs and folder are stored there
pushd "$run_folder" &> /dev/null

nextflow run "$repo_dir/main.nf" \
    --metadata_file "$metadata_file" \
    --principal_analysis "$principal_analysis" \
    --workspace "$workspace" \
    --slurm_queue "$queue" \
    --non_preemptable_queue "$partition" \
    -profile "$profile" \
    --igvf_mode "$mode" \
    --igvf_dry_run "$igvf_dry_run" \
    ${publish_args[@]+"${publish_args[@]}"} \
    "${@}" \
|| status=$?

# Keep the nextflow logs with the outputs, whether or not the run succeeded. They are only complete
# once nextflow has exited.
if [[ "$publish_folder" != "$run_folder" ]]; then
    cp -p "$run_folder"/.nextflow.log* "$publish_folder/"
fi
exit "${status:-0}"
