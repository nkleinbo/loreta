// Split reads into FASTA chunks of about params.blast_chunk_size bases so the T-DNA search
// runs as many independent BLAST jobs (cluster nodes / all local cores).
process SPLIT_READS {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('chunks/*.fasta.gz'), emit: chunks
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/seqkit v//'"), topic: versions

    script:
    """
    seqkit fq2fa -j ${task.cpus} ${reads} \\
        | seqkit split2 -j ${task.cpus} --by-length ${params.blast_chunk_size} -O chunks -e .gz
    # no reads: one empty chunk, so the sample is reported with 0 T-DNA reads instead of failing
    if ! ls chunks/*.fasta.gz > /dev/null 2>&1; then
        mkdir -p chunks
        printf '' | gzip > chunks/empty.part_001.fasta.gz
    fi
    """
}
