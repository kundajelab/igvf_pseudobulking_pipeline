include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'
include { metadataLoadMemory ; uncompressedSize } from './file_sizes.nf'

process PSEUDOBULK_RNA {
    cpus 16
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/PSEUDOBULK.yaml"
    container "${dotenv('PSEUDOBULK_IMAGE')}"
    cache "deep"
    publishDir "${params.publish_root}/${params.principal_analysis.replace(",", "-")}/output/pseudobulks",
        pattern: "pseudobulks/*",
        saveAs: { file_name ->
            def pseudobulk_id = file_name.tokenize("/")[-1].tokenize(".")[0]
            file_name.endsWith(".h5ad") ?
                "${pseudobulk_id}/rna_counts_mtx.h5ad" :
                "${pseudobulk_id}/pseudobulk_expression.tsv.gz"
        },
        mode: params.publish_mode

    input:
        path(h5ads, name: "input_dir/*", arity: "1..*")
        path(metadata_file)
        path(gene_info)
    output:
        path("rna_qc_reports/*.scRNA_all_cells_QC_metrics.tsv"), emit: all_cell_rna_qc_reports
        path("rna_qc_reports/*.pseudobulked_cell_QC_metrics.tsv"), emit: pseudobulked_rna_qc_reports
        path("pseudobulks/*.tsv.gz"), emit: pseudobulk_counts
        path("pseudobulks/*.h5ad"), emit: pseudobulk_h5ads

    script:
    // Memory model, fitted to the measured peak anonymous memory of the whole process tree over 11
    // runs spanning 1-8 workers and 166 MB - 7.1 GB of input:
    //
    //     peak = PARENT_OVERHEAD + RATIO * totalSize + workers * PER_WORKER
    //
    // Each worker holds one whole h5ad at a time, so the data-proportional term is the sum of the
    // sizes of the largest `workers` inputs rather than a multiple of the largest one: the input
    // sizes are badly skewed, and one big h5ad next to three small ones needs far less than four
    // big ones. Each worker is a separate process and holds the gene reference and slimmed metadata,
    // measured at ~460 MB.
    //
    // Those runs had small metadata files. Each worker loads the metadata itself as it starts, and
    // one starts for each h5ad at once, so with a large metadata file their loads add up
    // (see metadataLoadMemory). With a 16.5 million row metadata file, 8 h5ads and 16 cpus, a first
    // attempt with 44 GB ran out of memory 25 s in, while the workers were starting, and the retry
    // peaked at 64.7 GB. That was with a metadata loader that took 3x the memory of the current one.
    totalSize = h5ads.collect { h5ad -> h5ad.size() }
        .sort{ s -> -s }.take(Math.min(task.cpus, h5ads.size())).sum()
    baseMem = 1.MB * ((1024 + 7.5 * totalSize / 2 ** 20 + 512 * task.cpus) as long) +
        metadataLoadMemory(metadata_file) * Math.min(task.cpus, h5ads.size())
    // 99th percentile of realtime in past runs with 16 cpus (n=62): 23 s + 117 s per GB of totalSize,
    // plus the workers loading the metadata at the same time (see summarizeQcTime)
    baseTime = paddedTime(
        1.s * (25 + 118 * totalSize / 2 ** 30 + 20 * uncompressedSize(metadata_file) / 2 ** 30)
    )
    """
    export PYTHON_GIL=1
    pseudobulk pseudobulk-rna \
        --rna-input input_dir \
        --output-dir . \
        --metadata-loc "${metadata_file}" \
        --gene-info "${gene_info}" \
        --num-workers ${task.cpus}
    """
}
