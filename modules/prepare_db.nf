process PREPARE_DB {
    tag "${fasta.name}"
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_3'

    input:
    path fasta

    output:
    path 'db', emit: db
    tuple val("${task.process}"), val('blast'), eval("blastn -version | head -1 | sed 's/blastn: //'"), topic: versions

    script:
    """
    mkdir db
    if [[ ${fasta} == *.gz ]]; then zcat ${fasta} > db/ref.fa; else cp ${fasta} db/ref.fa; fi
    makeblastdb -in db/ref.fa -dbtype nucl -out db/ref
    """
}
