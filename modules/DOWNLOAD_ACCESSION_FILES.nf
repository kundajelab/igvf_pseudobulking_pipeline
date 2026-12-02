include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

// Use aria2c to download all accession files in parallel
process DOWNLOAD_ACCESSION_FILES {
    secret 'IGVF_API_KEY'
    secret 'IGVF_SECRET_KEY'
    cpus 1
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/IGVF_PORTAL.yaml"
    container "${dotenv('IGVF_PORTAL_IMAGE')}"
    cache "lenient"
    maxForks 1
    publishDir "${params.workspace}/${params.principal_analysis.replace(",", "-")}/raw_rna", pattern: "*.h5ad", mode: params.publish_mode
    publishDir "${params.workspace}/${params.principal_analysis.replace(",", "-")}/raw_fragments", pattern: "*.bed.gz", mode: params.publish_mode

    input:
        val(accessions)
        val(igvf_mode)
    output:
        path("*.bed.gz"), optional: true, emit: fragments_files
        path("*.h5ad"), optional: true, emit: counts_matrix_files
        // Note that peaks files are only called from the fix_bad_beds.nf workflow
        path("*.tsv.gz"), optional: true, emit: peaks_files
        path("*.fasta.gz"), optional: true, emit: fasta_files

    script:
    baseMem = 8.GB
    // longest realtime in past runs (n=199) was 22.4 min. How much it downloads is not known
    // until it asks the Portal, and the number of accessions made no measurable difference.
    baseTime = paddedTime(23.min)
    aria2c_input_file = "aria2c_input.txt"
    """
    # get the download URLs (already redirected into S3) for files in each accession, and write to an aria2c input file
    # NOTE: the accessions must be quoted individually. They may be "<input>;<output>" tuples, and an
    # unquoted ";" would end the for statement rather than being passed through to get-url.
    for accession in "${accessions.join('" "')}"; do
        igvf-portal get-url "\$accession" \
            --output "${aria2c_input_file}" \
            --igvf-mode "${igvf_mode}"
    done
    if [[ ! -s "${aria2c_input_file}" ]]; then
        1>&2 echo "Did not find any files to download."
        exit 1
    fi

    # download the files:
    # - get URLs and downloaded file names from the aria2c input_file
    # - split each download into 16 parts that can be downloaded independently
    # - download via at most 16 simultaneous connections per server
    # - download at most 8 files at once
    # - respect the system's open file limit
    aria2c \
        --input-file="${aria2c_input_file}" \
        --max-connection-per-server=16 \
        --split=16 \
        --max-concurrent-downloads=8 \
        --rlimit-nofile \$(ulimit -n)
    """
}
