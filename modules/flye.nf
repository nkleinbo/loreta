// Local assembly of the T-DNA reads. Few reads can legitimately be too little for Flye:
// in that case empty files are emitted and the report states that no contigs were built.
process FLYE {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'

    input:
    tuple val(meta), path(reads), path(stats)

    output:
    tuple val(meta), path("${meta.id}.contigs.fasta"), emit: contigs
    tuple val(meta), path("${meta.id}.assembly_info.txt"), emit: info
    tuple val(meta), path("${meta.id}.flye.log"), emit: log
    tuple val("${task.process}"), val('flye'), eval('flye --version'), topic: versions

    script:
    """
    mode=${params.flye_mode}
    if [ "\$mode" = auto ]; then   # Q13+ (<5% error, R10.4 / recent basecallers) -> nano-hq
        q=\$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if (\$i == "AvgQual") c = i } NR == 2 { print int(\$c) }' ${stats})
        if [ "\${q:-0}" -ge 13 ]; then mode=nano-hq; else mode=nano-raw; fi
        echo "mean read quality Q\${q:-?}: using --\$mode" >&2
    fi
    flye --\$mode ${reads} --out-dir flye --threads ${task.cpus} ${params.flye_args} \\
        || echo "Flye finished without assembly (exit code \$?)" >&2
    if [ -s flye/assembly.fasta ]; then
        cp flye/assembly.fasta ${meta.id}.contigs.fasta
        cp flye/assembly_info.txt ${meta.id}.assembly_info.txt
    else
        touch ${meta.id}.contigs.fasta ${meta.id}.assembly_info.txt
    fi
    cp flye/flye.log ${meta.id}.flye.log 2>/dev/null || touch ${meta.id}.flye.log
    """
}
