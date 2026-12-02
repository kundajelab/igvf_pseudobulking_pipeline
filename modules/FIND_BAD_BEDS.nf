include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

process FIND_BAD_BEDS {
    secret 'IGVF_API_KEY'
    secret 'IGVF_SECRET_KEY'
    cpus 1
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    container "${dotenv('IGVF_PORTAL_IMAGE')}"

    input:
        val(igvf_mode)
        val(max_pseudobulks)
        val(lab)
    output:
        path("*.bed.json"), optional: true, emit: bed_records
        path("*.bb.json"), optional: true, emit: big_bed_records
        path("*.ref.txt"), optional: true, emit: ref_accession_files

    script:
    baseMem = 4.GB
    // no traces of past runs to fit; the default walltime of Sherlock's partitions
    baseTime = 2.h
    max_pseudobulks_arg = max_pseudobulks == "" ? "" : "--max-pseudobulks ${max_pseudobulks}"
    """
    igvf-portal find-bad-beds \
        --output . \
        --igvf-mode "${igvf_mode}" \
        --lab "${lab}" \
        ${max_pseudobulks_arg}
    """
}
