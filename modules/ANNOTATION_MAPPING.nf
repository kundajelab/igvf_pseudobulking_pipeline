include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'

// Write the mapping from cell name to annotation that IGVF_UPLOAD needs. It only depends on the
// metadata, so unlike the rest of the pseudobulking it is made whether or not there is RNA data.
process ANNOTATION_MAPPING {
    cpus 1
    memory { oomMemoryOf(task, baseMem) }
    time { retryTimeOf(task, baseTime) }
    errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
    maxRetries { retryMaxRetries() }
    conda "environments/PSEUDOBULK.yaml"
    container "${dotenv('PSEUDOBULK_IMAGE')}"
    publishDir "${params.workspace}/${params.principal_analysis.replace(",", "-")}/output",
        pattern: "${annotation_mapping}",
        mode: params.publish_mode

    input:
        path(metadata_file, arity: "1")
    output:
        path(annotation_mapping), emit: cell_name_to_annotation_mapping

    script:
    annotation_mapping = "cell_name_to_annotation_mapping.tsv"
    // Every metadata row is held in memory. Measured peak: ~0.42 GB per million rows, which was
    // ~95 bytes per byte of a compressed metadata file of 16.5 million rows, or ~1.85 bytes per byte
    // uncompressed. Compression ratios vary between files, so allow some margin; running out of
    // memory still retries with more.
    bytesPerInputByte = metadata_file.name.endsWith('.gz') ? 100 : 2
    baseMem = 2.GB + 1.B * bytesPerInputByte * metadata_file.size()
    // longest realtime in past runs (n=72) was 12 s
    baseTime = paddedTime(1.min)
    """
    export PYTHON_GIL=1
    pseudobulk annotation-mapping \
        --metadata-loc "${metadata_file}" \
        --output "${annotation_mapping}"
    """
}
