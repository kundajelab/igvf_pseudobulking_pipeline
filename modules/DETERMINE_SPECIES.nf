include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

// Use aria2c to download all accession files in parallel
process DETERMINE_SPECIES {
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

    input:
        val(accessions)
        val(igvf_mode)
    output:
        stdout emit: species

    script:
    baseMem = 8.GB
    // longest realtime in past runs (n=160) was 6 min, waiting on the Portal
    baseTime = paddedTime(6.min)
    // NOTE: get-species splits its argument on commas, so the accessions have to be joined rather
    // than interpolated as a list: "${accessions}" would render a groovy List as "[A, B]" and the
    // brackets would end up in the first and last accession it tries to look up.
    """
    igvf-portal get-species "${accessions.join(',')}" --igvf-mode "${igvf_mode}"
    """
}
