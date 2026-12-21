// Assembly mode: cut regions around T-DNA hits (+ flanks) out of an existing genome assembly.
process EXTRACT_REGIONS {
    tag "${meta.id}"
    container 'quay.io/biocontainers/python:3.13.7'

    input:
    tuple val(meta), path(hits, stageAs: 'hits/*'), path(assembly)

    output:
    tuple val(meta), path("${meta.id}.regions.fasta"), emit: contigs
    tuple val(meta), path("${meta.id}.tdna_hits.tsv"), emit: hits
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions

    script:
    """
    cat hits/* > ${meta.id}.tdna_hits.tsv
    loreta.py regions --assembly ${assembly} --hits ${meta.id}.tdna_hits.tsv --out ${meta.id}.regions.fasta \\
        --flank ${params.region_flank}
    """
}
