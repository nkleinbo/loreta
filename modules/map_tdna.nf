// Fast alternative to the chunked BLAST search (--tdna_search minimap2): map all reads to the
// T-DNA sequences and keep reads with >= params.tdna_min_matches matching bases.
process MAP_TDNA {
    tag "${meta.id}"
    label 'process_high'
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0'

    input:
    tuple val(meta), path(reads)
    path tdna

    output:
    tuple val(meta), path("${meta.id}.tdna_hits.paf"), emit: hits
    tuple val("${task.process}"), val('minimap2'), eval('minimap2 --version'), topic: versions

    script:
    """
    minimap2 -t ${task.cpus} -x ${params.minimap2_preset} --secondary=no ${tdna} ${reads} \\
        | awk -F'\\t' '\$10 >= ${params.tdna_min_matches}' > ${meta.id}.tdna_hits.paf
    """
}
