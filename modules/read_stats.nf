process READ_STATS {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.read_stats.tsv"), emit: stats
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/seqkit v//'"), topic: versions

    script:
    """
    seqkit stats -a -T -j ${task.cpus} ${reads} > ${meta.id}.read_stats.tsv
    """
}
