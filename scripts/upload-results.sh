#!/usr/bin/env bash
set -euo pipefail

script_dir=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
repo_dir=$(dirname "$script_dir")
pushd &> /dev/null "$repo_dir"

queue="normal"
profile="$(scripts/get-default-profile.sh)"
workspace="$(scripts/get-default-workspace.sh)"
# NOTE: empty until the arguments are parsed, since it defaults to the workspace when $OAK is unset
publish_root=""
time_limit="1-00:00:00"
cpus=2
mem="8G"
log_dir="$HOME/logs"

function usage {
    cat << EOF
Usage: $0 [ARGS] -- [metadata]

For a pipeline that succeeded with --dry-run for uploads to the IGVF portal, actually perform the upload.
Note: this uses scripts/run-in-container.sh which currently only works with apptainer, so it must be run
on sherlock.

The upload goes to the IGVF portal (prod or staging) that the dry run was generated for, because the files
it refers to only exist on that one.

ARGS:
    -h|--help: Show this message and exit.
    -p|--profile: Use comma-separated nextflow profiles. Defaults to inferred from environment ($profile)
    -q|--queue: If running via SLURM, use this queue. Default: $queue
    -w|--workspace: Where the pipeline put its work dir and downloads. Defaults to inferred from environment
      ($workspace)
    -o|--output: Where the pipeline published its outputs, if not in the workspace. Defaults to inferred from
      environment ($(scripts/get-default-publish-root.sh "<workspace>"))
    -a|--principal-analysis: Specify the accession of the principal analysis set. Otherwise it is found
      from the run folder in the workspace holding the downloaded metadata.
EOF
}

principal_analysis=""
while [[ "$#" -ge 1 ]]; do
    case "$1" in
        "-h" | "--help")
            usage
            exit 0
            ;;
        "-T" | "--time")
            time_limit="$2"
            shift 2
            ;;
        "-C" | "--cpus")
            cpus="$2"
            shift 2
            ;;
        "-M" | "--mem")
            mem="$2"
            shift 2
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
        "-a" | "--principal-analysis")
            principal_analysis="$2"
            shift 2
            ;;
        "--")
            shift 1
            break
            ;;
        "-"?*)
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

pushd "$repo_dir" &> /dev/null

metadata="$1"
# Outputs are published to publish_root, or were left in the workspace by older runs and local ones.
roots=("$publish_root")
if [[ "$workspace" != "$publish_root" ]]; then
    roots+=("$workspace")
fi
if [[ "$metadata" =~ \.tsv(\.gz)?$ ]]; then
    metadata_file="$metadata"
    # ensure we have the principal analysis accession
    if [[ -z "$principal_analysis" ]]; then
        1>&2 echo "Must specify metadata accession, or metadata file and principal analysis accession"
        exit 1
    fi
else
    if [[ -z "$principal_analysis" ]]; then
        # Find the run folder from the metadata that run-pipeline.sh downloaded into it, rather than
        # asking the portal, which would need to know which portal the dry run was made for. The
        # metadata is in both the workspace and the published folder, so match on folder name.
        mapfile -t run_names < <(
            for root in "${roots[@]}"; do
                if [[ -d "$root" ]]; then
                    find "$root" -mindepth 2 -maxdepth 2 -type f -name "${metadata}.tsv.gz" \
                        -exec dirname {} \;
                fi
            done | xargs -r -n 1 basename | sort -u
        )
        if [[ "${#run_names[@]}" -ne 1 ]]; then
            1>&2 echo "Expected one run folder in '${roots[*]}' holding '${metadata}.tsv.gz', found ${#run_names[@]}."
            1>&2 echo "Specify the principal analysis with --principal-analysis."
            exit 1
        fi
        # NOTE: the folder name has "-" in place of the "," between multiple accessions
        principal_analysis="${run_names[0]}"
    fi
    metadata_file=""
    for root in "${roots[@]}"; do
        if [[ -f "$root/${principal_analysis//,/-}/${metadata}.tsv.gz" ]]; then
            metadata_file="$root/${principal_analysis//,/-}/${metadata}.tsv.gz"
            break
        fi
    done
fi
if [[ ! -f "$metadata_file" ]]; then
    1>&2 echo "Unable to find metadata file '${metadata_file:-${metadata}.tsv.gz}'."
    exit 1
fi

output_folder=""
for root in "${roots[@]}"; do
    if [[ -f "$root/${principal_analysis//,/-}/output/upload.sh" ]]; then
        output_folder="$root/${principal_analysis//,/-}/output"
        break
    fi
done
if [[ -z "$output_folder" ]]; then
    1>&2 echo "Unable to find dry-run upload script output/upload.sh for ${principal_analysis} in '${roots[*]}'."
    exit 1
fi
dry_run_upload_script="$output_folder/upload.sh"
earnest_upload_script="$output_folder/upload-no-dry-run.sh"
if [[ ! -f "$dry_run_upload_script" ]]; then
    1>&2 echo "Unable to find dry-run upload script '$dry_run_upload_script'."
    exit 1
fi
# The upload script targets the portal it was generated for, and the files it uploads only exist on
# that one. Report which it is.
mode=$(sed -n 's/^igvf_mode="\(.*\)"$/\1/p' "$dry_run_upload_script")
if [[ -z "$mode" ]]; then
    1>&2 echo "Unable to find the IGVF portal mode in '$dry_run_upload_script'."
    exit 1
fi
sed 's/^dry_run_arg=".*"$/dry_run_arg=""/' "$dry_run_upload_script" > "$earnest_upload_script"
chmod u+x "$earnest_upload_script"

# Run the upload on a non-preemptible queue rather than the login node. Requeueing would restart a
# failed upload from the beginning, so leave restarts to a manual resubmission.
1>&2 echo "Uploading to the $mode IGVF portal."
pixi run run-in-container \
    --project igvf_portal \
    --queue "$queue" \
    --time "$time_limit" \
    --cpus "$cpus" \
    --mem "$mem" \
    --log-dir "$log_dir" \
    --name "igvf-upload/$principal_analysis" \
    --no-requeue \
    --work-dir "$output_folder" \
    -- \
    "$earnest_upload_script"
