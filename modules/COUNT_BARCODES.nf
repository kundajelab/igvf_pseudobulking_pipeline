include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

process COUNT_UNIQUE_BARCODES {
    cpus 2
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/CALL_PEAKS.yaml"
    container "${dotenv('CALL_PEAKS_IMAGE')}"

    input:
        path(fragments, arity: "1")
        path(metadata_file, arity: "1")
    output:
        tuple path(fragments), stdout, emit: fragments_and_counts

    script:
    // The fragments file is named after its analysis set. Only that analysis set's barcodes are
    // kept, as split-fragments does: the metadata can cover many analysis sets and millions of
    // cells, and holding all of their barcodes is what used to run out of memory.
    analysis_set_accession = fragments.getSimpleName()
    // awk holds every distinct barcode in the fragments file, and the kept barcodes. Neither is
    // known before reading the files, so start from a fixed estimate and grow on running out.
    baseMem = 2.GB
    // 99th percentile of realtime in past runs (n=626): 11 s + 158 s per GB of the compressed
    // fragments file; the metadata file made no measurable difference
    baseTime = paddedTime(1.s * (15 + 160 * fragments.size() / 2 ** 30))
    // The metadata may or may not be compressed, and bgzip exits non-zero on plain input
    // ("not a compressed file -- ignored") rather than passing it through. awk cannot read it
    // compressed, so decompress it to a file first, and delete that on exit: it can be several GB.
    metadata_is_compressed = metadata_file.name.endsWith('.gz')
    metadata_tsv = metadata_is_compressed ? "decompressed_metadata.tsv" : "${metadata_file}"
    decompress_metadata = metadata_is_compressed
        ? """
        trap 'rm -f "${metadata_tsv}"' EXIT
        bgzip -cd -@ ${task.cpus} "${metadata_file}" > "${metadata_tsv}"
        """
        : ""
    // NOTE: neither input is read through a process substitution: bash ignores the exit status of
    // those, so a reader that died part-way would silently truncate its input. The metadata goes
    // through a file and the fragments through a pipe, where pipefail catches a failure.
    // NOTE: awk's close() cannot be used to check the exit status of a command that reads the
    // metadata instead: macOS's awk returns 0 from close() even when the command failed.
    // NOTE: FS must be set to tab. Metadata columns such as cell_description hold values containing
    // spaces, and with the default separator those would be split into several fields, shifting
    // every column after them.
    // NOTE: num_codes and num_fragments are initialised so that a fragments file with no records
    // prints "0\t0" rather than empty fields, which could not be converted to integers.
    // NOTE: exit before END still runs END, so a failure sets "failed" for END to exit on, rather
    // than going on to report 0 fragments.
    """
    ${decompress_metadata}
    bgzip -cd -@ ${task.cpus} "${fragments}" \
    | awk \
        -v analysis_set='${analysis_set_accession}' \
        '
        function fail(message) {
            print message | "cat >&2"
            failed = 1
            exit 1
        }
        BEGIN {FS="\\t"; num_codes=0; num_fragments=0}
        # the first file is the metadata: note which barcodes of this analysis set are kept for
        # pseudobulking
        NR == FNR {
            if(FNR == 1) {
                for(i=1; i<=NF; ++i) {
                    if(\$i == "barcode_sample") {barcode_idx=i}
                    if(\$i == "analysis_set_accession") {analysis_set_idx=i}
                }
                if(!barcode_idx || !analysis_set_idx) {
                    fail("Metadata needs columns barcode_sample and analysis_set_accession")
                }
                next
            }
            if(\$analysis_set_idx == analysis_set) {keep_barcodes[\$barcode_idx]=""}
            next
        }
        # the second file is the fragments: count distinct barcodes, and the fragments that
        # split-fragments will hold in memory (only those whose barcode is kept)
        {
            if(!(\$4 in codes)) {codes[\$4]=""; ++num_codes}
            if(\$4 in keep_barcodes) {++num_fragments}
        }
        END {
            if(failed) {exit 1}
            if(num_fragments == 0) {
                fail("Found 0 fragments of analysis set " analysis_set " to pseudobulk in ${fragments}")
            }
            print num_codes "\\t" num_fragments
        }
        ' \
        "${metadata_tsv}" \
        -
    """
}

// Count the unique barcodes in each fragments file, and how many of its fragments will be held in
// memory, emitting tuples of (fragments_file, num_unique_barcodes, num_kept_fragments).
// NOTE: the counts have to be captured with the "stdout" qualifier, which yields the whole output as
// one String, so the process is wrapped to split that single tab-separated line and emit the two
// counts as Longs. An Integer would overflow in arithmetic on the counts, such as a time estimate
// of 23 s per million fragments, for files of a few hundred million fragments.
workflow COUNT_BARCODES {
    take:
        fragments_files
        metadata_file
    main:
        COUNT_UNIQUE_BARCODES(fragments_files, metadata_file)
    emit:
        fragments_and_counts = COUNT_UNIQUE_BARCODES.out.fragments_and_counts
            .map { fragments, counts ->
                def (num_unique_barcodes, num_kept_fragments) = counts
                    .trim()
                    .tokenize('\t')
                    .collect { count -> count as Long }
                [fragments, num_unique_barcodes, num_kept_fragments]
            }
}
