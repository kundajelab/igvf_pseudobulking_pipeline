include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

process UPLOAD_FIXED_BEDS {
    secret 'IGVF_API_KEY'
    secret 'IGVF_SECRET_KEY'
    cpus 2
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/IGVF_PORTAL.yaml"
    container "${dotenv('IGVF_PORTAL_IMAGE')}"
    // Keep real uploads on a queue that does not preempt.
    queue { dry_run ? params.slurm_queue : params.non_preemptable_queue }
    publishDir "${params.workspace}/fix_bad_beds/output", pattern: "fixed_beds_summary.tsv", mode: "copy"

    input:
        tuple val(bed_accessions),
            path(bed_files, arity: '0..*'),
            path(big_bed_files, arity: '0..*'),
            path(bed_jsons, name: 'input_jsons/*', arity: '0..*'),
            path(big_bed_jsons, name: 'input_jsons/*', arity: '0..*')
        val(dry_run)
        val(igvf_mode)
    output:
        path('tabular_files.json'), emit: tabular_files
        path('fixed_beds_summary.tsv'), emit: summary

    script:
    baseMem = 4.GB
    // no traces of past runs to fit; the default walltime of Sherlock's partitions
    baseTime = 2.h
    tabular_files_json = "tabular_files.json"
    summary_tsv = "fixed_beds_summary.tsv"
    """
    cat input_jsons/* > "${tabular_files_json}"

    igvf-portal register \
        ${dry_run ? "--dry-run" : "--no-dry-run"} \
        --drop-extra-fields \
        --expect-patch \
        --igvf-mode "${igvf_mode}" \
        --profile-id tabular_file \
        --infile "${tabular_files_json}" \
        --log-changes "${summary_tsv}"
    """
}
