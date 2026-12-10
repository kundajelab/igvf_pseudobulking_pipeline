include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'
include { metadataLoadMemory } from './file_sizes.nf'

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
    publishDir "${params.publish_root}/${params.principal_analysis.replace(",", "-")}/output",
        pattern: "${annotation_mapping}",
        mode: params.publish_mode

    input:
        path(metadata_file, arity: "1")
    output:
        path(annotation_mapping), emit: cell_name_to_annotation_mapping

    script:
    annotation_mapping = "cell_name_to_annotation_mapping.tsv"
    // Every metadata row is held in memory (see metadataLoadMemory). With the columns read here, the
    // load measures ~0.25 bytes per byte of uncompressed metadata, but allow for all of them.
    baseMem = 2.GB + metadataLoadMemory(metadata_file)
    // longest realtime in past runs (n=72) was 12 s
    baseTime = paddedTime(1.min)
    """
    export PYTHON_GIL=1
    pseudobulk annotation-mapping \
        --metadata-loc "${metadata_file}" \
        --output "${annotation_mapping}"
    """
}
