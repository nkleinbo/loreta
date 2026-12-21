process REPORT {
    tag "${meta.id}"
    container 'quay.io/biocontainers/python:3.13.7'

    input:
    tuple val(meta), path(read_stats), path(contigs), path(contig_hits), path(mappings),
          path(tdna_stats), path(read_hits), path(assembly_info)
    path feature_map
    path css

    output:
    tuple val(meta), path("${meta.id}.report.html"), path("${meta.id}.*.tsv"), emit: report
    path "${meta.id}.summary.json", emit: json
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions

    script:
    def optional = (tdna_stats ? "--tdna-stats ${tdna_stats} " : '') +
        (read_hits ? "--read-hits ${read_hits} " : '') +
        (assembly_info ? "--assembly-info ${assembly_info}" : '')
    """
    loreta.py report --sample ${meta.id} --mode ${meta.mode} \\
        --read-stats ${read_stats} --contigs ${contigs} --contig-hits ${contig_hits} --mappings ${mappings} \\
        ${optional} \\
        --feature-map ${feature_map} --css ${css} \\
        --min-identity ${params.min_identity} --max-overlap ${params.max_overlap} \\
        --min-mapq ${params.min_mapq} --min-map-len ${params.min_map_len} \\
        --max-junction-gap ${params.max_junction_gap} --junction-window ${params.junction_window} \\
        --locus-window ${params.locus_window} --min-support ${params.min_support} \\
        --genome-size ${params.genome_size}
    """
}

process SUMMARY {
    container 'quay.io/biocontainers/python:3.13.7'

    input:
    path jsons, stageAs: 'json/*'
    path versions
    path css

    output:
    path 'index.html', emit: html
    path 'loci.tsv', emit: loci

    script:
    """
    loreta.py summary --json ${jsons} --versions ${versions} --css ${css}
    """
}
