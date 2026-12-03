// Sizes of input files, for estimating the resources that loading them needs.

// Loading a metadata file (pseudobulk's utils.load_metadata) peaks at ~0.75 bytes per byte of
// uncompressed TSV, of which ~0.45 bytes per byte are retained. Measured on Sherlock, on 2 and 4
// million row subsets and the whole of a 16.5 million row, 3.85 GB file: 0.12 GB + 0.15 GB per
// million rows (2.6 GB for the whole file) with all the columns or the 3 that the pseudobulk-rna
// workers read, and 0.9 GB for the whole file with the columns of annotation-mapping.
// NOTE: estimate from the uncompressed size, not the compressed one: compression ratios of
// metadata files range from 6x to 52x.
def metadataLoadMemory(metadata_file) {
    1.B * ((0.75 * uncompressedSize(metadata_file)) as long)
}

// Size of a file once decompressed (assuming a ".gz" file is compressed and any other is not). A
// gzip file records its uncompressed size in its last 4 bytes (ISIZE), so it is read without
// decompressing anything.
// NOTE: ISIZE only describes the last gzip member, and only modulo 2^32. In a multi-member file
// such as BGZF, the last member is an empty end-of-file block, so ISIZE is smaller than the
// compressed file; then fall back to a compression ratio of 50, near the highest seen for metadata
// (52x). A single-member file over 4 GiB uncompressed is underestimated, and is left to the retry
// on running out of memory.
def uncompressedSize(file) {
    def compressedSize = file.size()
    if (!file.name.endsWith(".gz")) {
        return compressedSize
    }
    def fallbackSize = 50 * compressedSize
    try {
        // NOTE: toRealPath() reaches the file behind a staged input. toFile() would give its staged
        // name, which does not exist from where nextflow evaluates directives.
        return new RandomAccessFile(file.toRealPath().toFile(), "r").withCloseable { gzipFile ->
            if (gzipFile.length() < 4) {
                return fallbackSize
            }
            gzipFile.seek(gzipFile.length() - 4)
            // ISIZE is little-endian, and readInt reads big-endian
            def isize = Integer.toUnsignedLong(Integer.reverseBytes(gzipFile.readInt()))
            isize >= compressedSize ? isize : fallbackSize
        }
    } catch (IOException | UnsupportedOperationException _exception) {
        return fallbackSize
    }
}
