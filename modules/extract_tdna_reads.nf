process EXTRACT_TDNA_READS {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    tuple val(meta), path(hits, stageAs: 'hits/*'), path(reads)

    output:
    tuple val(meta), path("${meta.id}.tdna_reads.fast[aq].gz"), emit: reads
    tuple val(meta), path("${meta.id}.tdna_reads.stats.tsv"), emit: stats
    tuple val(meta), path("${meta.id}.tdna_hits.tsv"), emit: hits
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/seqkit v//'"), topic: versions

    script:
    """
    cat hits/* > ${meta.id}.tdna_hits.tsv  # BLAST table or PAF: column 1 = read ID
    cut -f1 ${meta.id}.tdna_hits.tsv | sort -u > ids.txt
    # keep the input format (FASTQ or FASTA reads): Flye recognises it by the file extension
    if [ "\$(seqkit head -n 1 ${reads} | head -c 1)" = ">" ]; then fmt=fasta; else fmt=fastq; fi
    seqkit grep -j ${task.cpus} -f ids.txt ${reads} -o ${meta.id}.tdna_reads.\$fmt.gz
    seqkit stats -a -T ${meta.id}.tdna_reads.\$fmt.gz > ${meta.id}.tdna_reads.stats.tsv
    """
}
