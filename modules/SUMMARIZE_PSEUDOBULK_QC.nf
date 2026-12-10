include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'
include { metadataLoadMemory ; uncompressedSize } from './file_sizes.nf'

// How much memory an ATAC QC file takes once loaded. A TSS matrix .npz is compressed, and loading it
// expands it to the total size of the arrays inside, which the zip index records, so it is read
// without decompressing anything. A QC table is taken at its size on disk.
def loadedQcSize(qc_file) {
    if (!qc_file.name.endsWith(".npz")) {
        return qc_file.size()
    }
    try {
        // NOTE: toRealPath() reaches the file behind a staged input. toFile() would give its staged
        // name, which does not exist from where nextflow evaluates directives.
        return new java.util.zip.ZipFile(qc_file.toRealPath().toFile()).withCloseable { zip ->
            zip.entries().toList().sum { entry -> entry.size >= 0 ? entry.size : 4 * entry.compressedSize } ?: 0
        }
    } catch (IOException _exception) {
        // the largest TSS matrix measured expanded to 3.2x its size on disk
        return 4 * qc_file.size()
    }
}

// Memory that the largest single analysis set's ATAC QC (its table, plus its TSS matrix as loaded)
// takes. summarize-pseudobulk-qc loads one analysis set at a time and keeps only the pseudobulk's
// cells. Which analysis sets a pseudobulk loads is not known here, so take the largest of all of
// them, which every batch stages.
def largestQcLoad(atac_qc_files) {
    atac_qc_files
        .groupBy { qc_file -> qc_file.name.replaceAll(/(_tss_matrix\.npz|\.tsv)$/, "") }
        .collect { _analysis_set, qc_files -> qc_files.collect { qc_file -> loadedQcSize(qc_file) }.sum() }
        .max() ?: 0
}

// The largest total size of one pseudobulk's own QC inputs (its RNA QC, counts, and per-cell FRiP
// tables) in a batch. These grow with the number of cells in the pseudobulk.
def largestPseudobulkInputs(manifest, qc_inputs) {
    def sizes = qc_inputs.collectEntries { qc_file -> [qc_file.name, qc_file.size()] }
    manifest.collect { row -> row[1..5].sum { file_name -> sizes.get(file_name, 0) } }.max() ?: 0
}

// Starting memory for a batch. Pseudobulks in a batch run one after another, so the largest one sets
// the peak, which adds up:
// - loading the whole metadata file for every pseudobulk (see metadataLoadMemory), which is freed
//   once subset to the pseudobulk, though not all of it is returned to the OS;
// - loading the largest single analysis set's ATAC QC (largestQcLoad). Fitted to 147 completed
//   tasks and 39 that ran out of memory, from runs with small metadata files: peak RSS was 0.10 GB +
//   0.92 x largestQcLoad (R^2 0.79);
// - the share of that ATAC QC kept for the pseudobulk, and the pseudobulk's own QC tables, which
//   both grow with its number of cells, as do the pseudobulk's QC inputs (largestPseudobulkInputs).
//   In a run where each pseudobulk took every cell of one analysis set, a batch peaked at 16.9 GB,
//   and an attempt with 14 GB ran out of memory loading the largest analysis set's ATAC QC, after
//   loading the metadata. Allowing 10x the pseudobulk's QC inputs gives 16.9 GB for that batch.
//   That peak was with a metadata loader that took 3x the memory of the current one, so this
//   should leave a margin.
def summarizeQcMemory(manifest, qc_inputs, atac_qc_files, metadata_file) {
    return 1.5.GB + metadataLoadMemory(metadata_file) +
        1.B * ((largestQcLoad(atac_qc_files) + 10 * largestPseudobulkInputs(manifest, qc_inputs)) as long)
}

// Time for a batch. 99th percentile of realtime in past runs of batches (n=2179): 91 s + 8 s per
// pseudobulk + 3.9 s per pseudobulk per GB of the largest analysis set's ATAC QC (largestQcLoad).
// Those runs had small metadata files and pseudobulks. Two terms are added from a run that had
// neither, a 3.6 GB metadata file and pseudobulks of whole analysis sets: loading the metadata took
// 36 s per GB uncompressed for every pseudobulk, and the rest of the work 180-245 s per GB of the
// pseudobulk's own QC inputs. The metadata loader has since become 2.2x as fast (measured on
// Sherlock), so allow 20 s per GB.
// On rare occasions jobs can hang due to the workdir not having files updated; a hang costs a retry
// of the whole batch, with twice the time (see retry.nf).
def summarizeQcTime(manifest, qc_inputs, atac_qc_files, metadata_file) {
    def numPseudobulks = manifest.size()
    def largestQcLoadGb = largestQcLoad(atac_qc_files) / 2 ** 30
    def metadataGb = uncompressedSize(metadata_file) / 2 ** 30
    def qcInputsGb = (qc_inputs.sum { qc_file -> qc_file.size() } ?: 0) / 2 ** 30
    paddedTime(
        1.s * (95 + numPseudobulks * (8 + 4 * largestQcLoadGb + 20 * metadataGb) + 250 * qcInputsGb)
    )
}

// Group a channel of per-pseudobulk tuples of the form
//   (pseudobulk_id, rna_qc, pseudobulk_counts, frip_per_cell, fragments_per_cell, fragments_in_peaks_per_cell)
// with an empty list standing in for each missing file, into batches of batch_size pseudobulks for
// SUMMARIZE_PSEUDOBULK_QC. Yields tuples of (manifest, files), where the manifest has one row of file
// names per pseudobulk ("" for missing files) and files are all the files of the batch.
// NOTE: the input channel emits in whatever order the upstream tasks finish, so sort by
// pseudobulk_id first to make the batches the same on every run; otherwise -resume would re-run
// most of them. This waits for every upstream task before the first batch is emitted.
def batchPseudobulkQcInputs(qc_inputs_ch, batch_size) {
    return qc_inputs_ch
        .toSortedList { a, b -> a[0] <=> b[0] }
        .flatMap()
        .buffer(size: batch_size, remainder: true)
        .map { batch ->
            def manifest = batch.collect { tup ->
                [tup[0]] + tup[1..5].collect { qc_file -> (qc_file instanceof List) ? "" : qc_file.name }
            }
            def files = batch.collectMany { tup -> tup[1..5].findAll { qc_file -> !(qc_file instanceof List) } }
            [manifest, files]
        }
}

// Summarize the QC for a batch of pseudobulks, one after another. The manifest has one row per
// pseudobulk of the form:
//   [pseudobulk_id, rna_qc, pseudobulk_counts, frip_per_cell, fragments_per_cell, fragments_in_peaks_per_cell]
// where each file is the name of a file in qc_inputs, or "" if that file is missing. Every input
// file name starts with its pseudobulk ID, so the files of a whole batch can be staged together.
// NOTE: missing files are written to the manifest TSV as "-" because tab is an IFS whitespace
// character, so "read" would collapse consecutive tabs and shift the later fields.
process SUMMARIZE_PSEUDOBULK_QC {
    cpus 1
    // see summarizeQcMemory and summarizeQcTime for the models, and retry.nf for growing them on retry
    // NOTE: computed in the directives rather than the script block, so that stub runs get them too.
    memory { oomMemoryOf(task, summarizeQcMemory(manifest, qc_inputs, atac_qc_files, metadata_file)) }
    time { retryTimeOf(task, summarizeQcTime(manifest, qc_inputs, atac_qc_files, metadata_file)) }
    errorStrategy {
        retryErrorStrategy(
            task,
            summarizeQcMemory(manifest, qc_inputs, atac_qc_files, metadata_file),
            summarizeQcTime(manifest, qc_inputs, atac_qc_files, metadata_file)
        )
    }
    maxRetries { retryMaxRetries() }
    conda "environments/PSEUDOBULK.yaml"
    container "${dotenv('PSEUDOBULK_IMAGE')}"
    publishDir "${params.publish_root}/${params.principal_analysis.replace(",", "-")}/output/pseudobulks",
        pattern: "*.per_cell_qc.tsv.gz",
        saveAs: { file_name -> "${file_name.tokenize("/")[-1].tokenize(".")[0]}/per_cell_qc.tsv.gz" },
        mode: params.publish_mode

    input:
        tuple val(manifest), path(qc_inputs, name: "qc_inputs/*", arity: "0..*")
        path(atac_qc_files, name: "atac_qc_dir/*", arity: "0..*")
        path(metadata_file)
    output:
        path "*.per_cell_qc.tsv.gz", arity: "1..*", emit: pseudobulk_qc_out
        path "*.pseudobulk_qc.tsv", arity: "1..*", emit: qc_summary_out

    script:
    manifest_tsv = manifest.collect { row -> row.collect { field -> field ?: "-" }.join("\t") }.join("\n")
    """
    export PYTHON_GIL=1
    cat > manifest.tsv << 'EOF'
${manifest_tsv}
EOF

    while IFS=\$'\\t' read -r pseudobulk_id rna_qc pseudobulk_counts frip_per_cell fragments_per_cell fragments_in_peaks_per_cell; do
        # NOTE: nextflow runs with "bash -u", under which bash < 4.4 treats expanding an empty array as
        # an unbound variable, hence the "+" guard where optional_args is expanded below.
        optional_args=()
        if [[ "\$rna_qc" != "-" ]]; then
            optional_args+=(--rna-qc "qc_inputs/\$rna_qc")
        fi
        if [[ "\$pseudobulk_counts" != "-" ]]; then
            optional_args+=(--pseudobulk-counts "qc_inputs/\$pseudobulk_counts")
        fi
        if [[ "\$frip_per_cell" != "-" ]]; then
            optional_args+=(--frip-per-cell "qc_inputs/\$frip_per_cell")
        fi
        if [[ "\$fragments_per_cell" != "-" ]]; then
            optional_args+=(--fragments-per-cell "qc_inputs/\$fragments_per_cell")
        fi
        if [[ "\$fragments_in_peaks_per_cell" != "-" ]]; then
            optional_args+=(--fragments-in-peaks-per-cell "qc_inputs/\$fragments_in_peaks_per_cell")
        fi
        1>&2 echo "Summarizing QC for \$pseudobulk_id"
        pseudobulk summarize-pseudobulk-qc \\
            --pseudobulk "\$pseudobulk_id" \\
            --metadata-loc "${metadata_file}" \\
            --atac-qc-dir "atac_qc_dir" \\
            \${optional_args[@]+"\${optional_args[@]}"} \\
            --pseudobulk-qc-out "\$pseudobulk_id.per_cell_qc.tsv.gz" \\
            --qc-summary-out "\$pseudobulk_id.pseudobulk_qc.tsv" \\
        < /dev/null
    done < manifest.tsv
    """

    stub:
    manifest_tsv = manifest.collect { row -> row.collect { field -> field ?: "-" }.join("\t") }.join("\n")
    """
    cat > manifest.tsv << 'EOF'
${manifest_tsv}
EOF

    while IFS=\$'\\t' read -r pseudobulk_id _rest; do
        touch "\$pseudobulk_id.per_cell_qc.tsv.gz" "\$pseudobulk_id.pseudobulk_qc.tsv"
    done < manifest.tsv
    """
}
