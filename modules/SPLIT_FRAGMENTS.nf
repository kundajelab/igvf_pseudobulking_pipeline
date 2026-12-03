include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'
include { metadataLoadMemory } from './file_sizes.nf'

process SPLIT_FRAGMENTS {
    // -in environments with high contention, only use 5 cpus (any more will actually be *SLOWER*)
    // -in environments with low contention, use 8 cpus (finishes in a reasonable amount of time)
    cpus params.split_fragments_parallel ? 8 : 5
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/PSEUDOBULK.yaml"
    container "${dotenv('PSEUDOBULK_IMAGE')}"

    input:
        tuple path(fragments_file), val(num_unique_barcodes), val(num_kept_fragments)
        path(metadata_file)
        path(chrom_sizes)
        path(tss_tsv)
    output:
        path("${local_output_folder}/separated_pseudorep1/*.tsv"), optional: true, emit: pseudorep_1
        path("${local_output_folder}/separated_pseudorep2/*.tsv"), optional: true, emit: pseudorep_2
        path("${local_output_folder}/separated_pseudorepT/*.tsv"), optional: true, emit: pseudorep_t
        path("${local_output_folder}/separated_fragments/*.tsv"), optional: true, emit: separated_fragments
        tuple val(analysis_set_accession), path("${local_output_folder}/atac_qc_reports/${analysis_set_accession}.tsv"), emit: atac_qc_reports
        tuple val(analysis_set_accession), path("${local_output_folder}/atac_qc_reports/${analysis_set_accession}_tss_matrix.npz"), emit: tss_matrix
        path("${local_output_folder}/atac_qc_reports/*"), emit: atac_qc_files

    script:
    analysis_set_accession = fragments_file.getSimpleName()
    local_output_folder = "output"
    // Three things scale with the input:
    // - the whole metadata file is loaded (see metadataLoadMemory)
    // - QC data is held in memory for every barcode (dominated by transcription start sites array)
    // - every pseudobulked fragment is held as a Fragment object, and they are all live at once
    //   because no pseudobulk is written out until all of them have been collected, along with an
    //   integer key for each to sort them by
    // COUNT_BARCODES counts the barcodes and fragments.
    // NOTE: per fragment, retained heap measures ~197 bytes for the slotted object, its uncached
    // np.int32 start and end, and its share of the contig and barcode strings, plus ~79 bytes for its
    // sort key. Fragment.from_line interns those two strings so that all the fragments in a file
    // share one object per distinct value; without that the object measures ~346 bytes instead.
    // A fit of peak RSS over 8 tasks of one run (2.7-3.5 million barcodes, 24-606 million fragments)
    // gave 0.63 GB + 8.5 KB per barcode + 269 B per fragment, with the metadata in the intercept and
    // the barcode term, as every task loaded the same metadata.
    baseMem = 1.GB + metadataLoadMemory(metadata_file) + 12.KB * num_unique_barcodes +
        300.B * num_kept_fragments
    // 99th percentile of realtime in past runs with 8 cpus (n=589): 436 s + 483 s per GB of the
    // compressed fragments file (reading all of it) + 23 s per million kept fragments (sorting and
    // writing them). Kept fragments alone fit poorly: a file whose barcodes are mostly dropped is
    // still slow to read.
    baseTime = paddedTime(
        1.s * (440 + 485 * fragments_file.size() / 2 ** 30 + 23 * num_kept_fragments / 1e6)
    )
    """
    1>&2 echo "Requested ${task.memory} and ${task.time} to process ${num_unique_barcodes} unique barcodes and ${num_kept_fragments} fragments."
    export PYTHON_GIL=0
    export PYTHON_JIT=1
    pseudobulk split-fragments \
        --fragments-file "${fragments_file}" \
        --output-dir "${local_output_folder}" \
        --metadata-loc "${metadata_file}" \
        --chrom-sizes "${chrom_sizes}" \
        --tss-tsv "${tss_tsv}" \
        --num-threads ${task.cpus}
    """
}
