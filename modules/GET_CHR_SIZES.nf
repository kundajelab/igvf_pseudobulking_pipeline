include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

process GET_CHR_SIZES {
    cpus 2
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/CALL_PEAKS.yaml"
    container "${dotenv('CALL_PEAKS_IMAGE')}"

    input:
        path(fasta)
    output:
        tuple val(fasta.simpleName), path(chr_sizes), emit: chr_sizes

    script:
    baseMem = 8.GB
    // no traces of past runs to fit; the default walltime of Sherlock's partitions
    baseTime = 2.h
    fasta_name = fasta.simpleName
    chr_sizes = "${fasta_name}.chr_sizes.tsv"
    """
    bgzip -cd --threads ${task.cpus} "${fasta}" \
    | samtools faidx --threads ${task.cpus} --fai-idx /dev/stdout - \
    | cut -f 1,2 \
    > "${chr_sizes}"
    """
}
