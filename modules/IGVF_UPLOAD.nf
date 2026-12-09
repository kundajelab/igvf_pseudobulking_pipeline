include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

process IGVF_UPLOAD {
    secret 'IGVF_API_KEY'
    secret 'IGVF_SECRET_KEY'
    cpus 2
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/IGVF_PORTAL.yaml"
    container "${dotenv('IGVF_PORTAL_IMAGE')}"
    // A real upload should not be preempted part-way through, so send it to a queue that does not
    // preempt; a dry run only checks schema compliance and can take the usual queue.
    queue { dry_run ? params.slurm_queue : params.non_preemptable_queue }
    publishDir "${params.publish_root}/${params.principal_analysis.replace(",", "-")}/output/",
        pattern: "${upload_script}",
        mode: params.publish_mode
    publishDir "${params.publish_root}/${params.principal_analysis.replace(",", "-")}/output/",
        pattern: "${upload_tsvs_dir}/*.tsv",
        mode: params.publish_mode
    // Always link upload.sh from the run folder in the workspace too, so re-upload-results.sh can
    // find this task's work dir, where the upload's inputs are staged, wherever outputs are published.
    publishDir "${params.workspace}/${params.principal_analysis.replace(",", "-")}/igvf_upload/",
        pattern: "${upload_script}",
        mode: "symlink"

    input:
        tuple val(principal_analysis), val(dry_run), val(igvf_mode)
        path(metadata_file, arity: "1")
        path(cell_name_to_annotation_mapping, name: "./*", arity: "1")
        path(pseudobulk_counts, name: "pseudobulks/*", arity: "0..*")
        path(pseudobulk_h5ads, name: "pseudobulks/*", arity: "0..*")
        path(fragments, name: "pseudobulks/*", arity: "0..*")
        path(fragments_bigbed, name: "pseudobulks/*", arity: "0..*")
        path(peaks_bigwig, name: "pseudobulks/*", arity: "0..*")
        path(peaks_narrowpeak, name: "pseudobulks/*", arity: "0..*")
        path(peaks_pval_bigwig, name: "pseudobulks/*", arity: "0..*")
        path(peaks_bigbed, name: "pseudobulks/*", arity: "0..*")
        path(pseudobulk_qc, name: "pseudobulks/*", arity: "1..*")
        path(combined_pseudobulk_qc, name: "./pseudobulk_qc.tsv.gz", arity: "1")
        path(accession_qcs, name: "analysis_accession_qc_reports/*", arity: "1..*")
    output:
        tuple path(upload_script), path("${upload_tsvs_dir}/*.tsv"), emit: upload_out

    script:
    baseMem = 8.GB
    // longest realtime in past runs (n=108) was 9.5 h, for three dry runs at once while the Portal
    // was slow; how long it takes depends more on the Portal than on the files
    baseTime = paddedTime(9.5.h)
    upload_script = "upload.sh"
    upload_tsvs_dir = "upload_tsvs"
    """
    # first need to restore the pseudobulk sub-folder structure

    # make function to restore each individual pseudobulk folder by pseudobulk_id
    function restore_pseudobulk_dir {
        # move files from /pseudobulks/[pseudobulk_id].[name] to /pseudobulks/[pseudobulk_id]/[name]
        local -r pseudobulk_id=\$1
        local -r folder="pseudobulks/\$pseudobulk_id"
        mkdir -p "\$folder"
        find -L "pseudobulks" -maxdepth 1 -name "\$pseudobulk_id.*" -type f \
        | while read -r fname; do
            new_name=\$(basename "\$fname" | sed "s/^\$pseudobulk_id\\.//")
            mv "\$fname" "\$folder/\$new_name"
        done
        if [[ -f "\$folder/sorted.tsv.gz" ]]; then
            # the fragments file needs to be renamed
            mv "\$folder/sorted.tsv.gz" "\$folder/fragments.tsv.gz"
        fi
    }

    # find pseudobulk IDs by search for QC files and restore each one
    # NOTE: list the QC files before moving anything. Streaming find into the loop races with the
    # moves: find can stat a file that was already moved and exit 1, failing the task via pipefail.
    mapfile -t qc_files < <(find -L pseudobulks -maxdepth 1 -name '*.per_cell_qc.tsv.gz' -type f)
    for qc_file in "\${qc_files[@]}"; do
        pseudobulk_id=\$(basename "\$qc_file" .per_cell_qc.tsv.gz)
        restore_pseudobulk_dir "\$pseudobulk_id"
    done
    # ensure there are no remaining files in the pseudobulks folder
    num_remaining_files=\$(find -L pseudobulks -maxdepth 1 -type f | wc -l)
    if [[ "\$num_remaining_files" -ne 0 ]]; then
        echo "Error: found \$num_remaining_files in pseudobulks folder not assigned to any pseudobulk ID."
        exit 1
    fi

    # write the upload script
    igvf-portal gen-upload-script \
        . \
        --input-file-sets "${principal_analysis}" \
        --metadata-file "${metadata_file}" \
        --annotations-tsv "${cell_name_to_annotation_mapping}" \
        ${dry_run ? "--dry-run" : "--no-dry-run"} \
        --igvf-mode "${igvf_mode}"

    1>&2 echo "Running upload script:"
    ./upload.sh
    """
}
