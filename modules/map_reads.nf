process MAP_READS {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0'

    input:
    tuple val(meta), path(contigs), path(reads)

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam, optional: true
    tuple val(meta), path("${meta.id}.mappings.sam"), emit: sam
    tuple val("${task.process}"), val('minimap2'), eval('minimap2 --version'), topic: versions
    tuple val("${task.process}"), val('samtools'), eval("samtools --version | head -1 | sed 's/samtools //'"), topic: versions

    script:
    """
    if [ -s ${contigs} ]; then
        minimap2 -ax ${params.minimap2_preset} -t ${task.cpus} ${contigs} ${reads} \\
            | samtools view -b -F 4 - \\
            | samtools sort -@ 2 -o ${meta.id}.bam -
        samtools index ${meta.id}.bam
        samtools view -F 0x104 ${meta.id}.bam > ${meta.id}.mappings.sam
    else
        touch ${meta.id}.mappings.sam
    fi
    """
}
