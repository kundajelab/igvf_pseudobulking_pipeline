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
        val(accession_content_types)
        val(igvf_mode)
        val(output_required)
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
    // Each of accession_content_types is an [accession, content type] pair. The content type is a
    // get-url ContentType name (e.g. MATRIX or FRAGMENTS): only that file is looked up for an
    // analysis set, and a file named directly must be of that type. With a null content type, an
    // analysis set is looked up for both a matrix and fragments.
    // NOTE: each accession is quoted. It may be an "<input>;<output>" tuple, and an unquoted ";"
    // would end the command rather than being passed through to get-url.
    url_required = output_required ? "--url-required" : "--no-url-required"
    get_urls = accession_content_types.collect { accession, content_type ->
        def content_type_option = content_type ? " --content-type ${content_type}" : ""
        "igvf-portal get-url \"${accession}\"${content_type_option} ${url_required} " +
            "--output \"${aria2c_input_file}\" --igvf-mode \"${igvf_mode}\""
    }.join("\n")
    """
    # get the download URLs (already redirected into S3) for files in each accession, and write to an aria2c input file
    touch "${aria2c_input_file}"
    ${get_urls}
    # NOTE: finding nothing is not an error here. get-url raises for a missing file when one is
    # required, and otherwise the workflow checks which analysis sets got no files at all.
    if [[ ! -s "${aria2c_input_file}" ]]; then
        1>&2 echo "Did not find any files to download."
        exit 0
    fi

    # download the files:
    # - get URLs and downloaded file names from the aria2c input_file
    # - split each download into 16 parts that can be downloaded independently
    # - download via at most 16 simultaneous connections per server
    # - download at most 8 files at once
    # - respect the system's open file limit
    # - resume partial files and skip complete ones (--continue), for the reruns below
    # NOTE: on failure, rerun aria2c a few times after a pause. Sherlock nodes have lost their
    # route to S3 for minutes at a time ("No route to host"), longer than aria2c's own retries
    # last, and aria2c exits 1 for that, which the retry policy does not retry. The URLs stay
    # valid for days, so the same input file is reused.
    max_attempts=3
    attempt=1
    until aria2c \
        --input-file="${aria2c_input_file}" \
        --max-connection-per-server=16 \
        --split=16 \
        --max-concurrent-downloads=8 \
        --rlimit-nofile \$(ulimit -n) \
        --continue=true
    do
        status=\$?
        if (( attempt >= max_attempts )); then
            1>&2 echo "aria2c failed with exit status \${status} on all \${max_attempts} attempts."
            exit "\${status}"
        fi
        wait_seconds=\$(( 60 * attempt ))
        1>&2 echo "aria2c failed with exit status \${status} (attempt \${attempt} of \${max_attempts}); retrying in \${wait_seconds} s."
        sleep "\${wait_seconds}"
        attempt=\$(( attempt + 1 ))
    done
    """
}
