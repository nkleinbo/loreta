// BLAST a FASTQ/FASTA (optionally gzipped) against a database from PREPARE_DB.
// Used for read chunks/assembly vs. T-DNA and contigs/reads vs. all references.
// meta.chunk (if set) makes output names of read chunks unique.
process BLASTN {
    tag "${meta.id}:${name}${meta.chunk ? " ${meta.chunk}/${meta.chunks}" : ''}"
    label 'process_high'
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_3'

    input:
    tuple val(meta), path(query)
    path db
    val name
    val args

    output:
    tuple val(meta), path("${meta.chunk ? "${meta.id}.${meta.chunk}" : meta.id}.${name}.tsv"), emit: hits
    tuple val("${task.process}"), val('blast'), eval("blastn -version | head -1 | sed 's/blastn: //'"), topic: versions

    script:
    def prefix = meta.chunk ? "${meta.id}.${meta.chunk}" : meta.id
    """
    if [[ ${query} == *.gz ]]; then reader=zcat; else reader=cat; fi
    if [ -z "\$(\$reader ${query} | head -c 1 || true)" ]; then
        touch ${prefix}.${name}.tsv
    else
        \$reader ${query} \\
            | awk 'NR == 1 && /^@/ { fq = 1 }
                   fq { if (NR % 4 == 1) print ">" substr(\$1, 2); else if (NR % 4 == 2) print; next }
                   { print }' \\
            | blastn -query - -db ${db}/ref \\
                -outfmt '6 qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen' \\
                -num_threads ${task.cpus} -mt_mode 1 ${args} > ${prefix}.${name}.tsv
    fi
    """
}
