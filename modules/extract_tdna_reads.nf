process EXTRACT_TDNA_READS {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    tuple val(meta), path(hits, stageAs: 'hits/*'), path(reads)

    output:
    tuple val(meta), path("${meta.id}.tdna_reads.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.tdna_reads.stats.tsv"), emit: stats
    tuple val(meta), path("${meta.id}.tdna_hits.tsv"), emit: hits
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/seqkit v//'"), topic: versions

    script:
    """
    cat hits/* > ${meta.id}.tdna_hits.tsv  # BLAST table or PAF: column 1 = read ID
    cut -f1 ${meta.id}.tdna_hits.tsv | sort -u > ids.txt
    seqkit grep -j ${task.cpus} -f ids.txt ${reads} -o ${meta.id}.tdna_reads.fastq.gz
    seqkit stats -a -T ${meta.id}.tdna_reads.fastq.gz > ${meta.id}.tdna_reads.stats.tsv
    """
}
