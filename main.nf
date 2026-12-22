#!/usr/bin/env nextflow
/*
 * LORETA – Long Read-based T-DNA insertion Analysis
 * https://github.com/nkleinbo/loreta
 *
 * Read mode (default):  reads -> chunks -> BLAST vs T-DNA -> T-DNA reads -> Flye -> annotate/map -> report
 * Assembly mode:        assembly -> BLAST vs T-DNA -> regions (+flanks) -> annotate/map all reads -> report
 */

include { PREPARE_DB as PREPARE_TDNA_DB } from './modules/prepare_db'
include { PREPARE_DB as PREPARE_REF_DB  } from './modules/prepare_db'
include { BLASTN as BLAST_TDNA          } from './modules/blastn'
include { BLASTN as BLAST_CONTIGS       } from './modules/blastn'
include { BLASTN as BLAST_READS         } from './modules/blastn'
include { READ_STATS                    } from './modules/read_stats'
include { SPLIT_READS                   } from './modules/split_reads'
include { MAP_TDNA                      } from './modules/map_tdna'
include { EXTRACT_TDNA_READS            } from './modules/extract_tdna_reads'
include { FLYE                          } from './modules/flye'
include { EXTRACT_REGIONS               } from './modules/extract_regions'
include { MAP_READS                     } from './modules/map_reads'
include { REPORT ; SUMMARY              } from './modules/report'

// samplesheet row -> [meta, reads, assembly or []]
def sampleFromRow(row) {
    if (!row.sample || !row.fastq) {
        error("Samplesheet needs the columns 'sample' and 'fastq' (optional: 'assembly'), got: ${row}")
    }
    def asm = row.assembly ? file(row.assembly, checkIfExists: true) : []
    return [[id: row.sample, mode: asm ? 'assembly' : 'reads'], file(row.fastq, checkIfExists: true), asm]
}

// samplesheet as CSV or TSV: the separator is taken from the header line, not from the file name
def readSamplesheet(path) {
    def sheet = file(path, checkIfExists: true)
    def sep = sheet.readLines()[0].contains('\t') ? '\t' : ','
    return sheet.splitCsv(header: true, sep: sep)
        .findAll { row -> row.values().any { v -> v?.trim() } }
        .collect { row -> sampleFromRow(row) }
}

workflow {
    main:
    if (!(params.tdna_search in ['blast', 'minimap2'])) {
        error("--tdna_search must be 'blast' or 'minimap2', got: ${params.tdna_search}")
    }
    if (!params.input == !params.samplesheet) {
        error("Please provide either --input (a FASTQ/FASTA file or glob) or --samplesheet (CSV/TSV with sample,fastq[,assembly])")
    }
    def sheet = params.samplesheet ?: (params.input.toString() =~ /\.(csv|tsv)$/ ? params.input : null)
    def inputs = sheet
        ? readSamplesheet(sheet)
        : files(params.input, checkIfExists: true).collect { fq -> [[id: fq.simpleName, mode: 'reads'], fq, []] }
    def duplicates = inputs.countBy { s -> s[0].id }.findAll { _id, n -> n > 1 }.keySet()
    if (duplicates) {
        error("Sample names must be unique, found more than once: ${duplicates.join(', ')}")
    }
    samples = channel.fromList(inputs)

    css = file("${projectDir}/assets/report.css")
    tdna_db = PREPARE_TDNA_DB(file(params.tdna, checkIfExists: true)).db
    ref_db = PREPARE_REF_DB(file(params.references, checkIfExists: true)).db

    reads = samples.map { meta, fq, _asm -> [meta, fq] }
    READ_STATS(reads)

    // find T-DNA: in read chunks (read mode) or in the given assembly (assembly mode)
    reads_mode = reads.filter { meta, _fq -> meta.mode == 'reads' }
    use_minimap2 = params.tdna_search == 'minimap2'
    MAP_TDNA(reads_mode.filter { _meta, _fq -> use_minimap2 }, file(params.tdna, checkIfExists: true))
    SPLIT_READS(reads_mode.filter { _meta, _fq -> !use_minimap2 })
    read_chunks = SPLIT_READS.out.chunks.flatMap { meta, files ->
        def list = files instanceof List ? files : [files]
        list.withIndex().collect { f, i -> [meta + [chunk: i + 1, chunks: list.size()], f] }
    }
    assembly_query = samples
        .filter { meta, _fq, _asm -> meta.mode == 'assembly' }
        .map { meta, _fq, asm -> [meta + [chunk: 0, chunks: 1], asm] }
    BLAST_TDNA(read_chunks.mix(assembly_query), tdna_db, 'tdna_hits', params.blast_tdna_args)

    // collect the hits of all chunks of a sample (groupKey: emit as soon as a sample is complete)
    tdna_hits = BLAST_TDNA.out.hits
        .map { meta, tsv -> [groupKey(meta.subMap(['id', 'mode']), meta.chunks), tsv] }
        .groupTuple()
        .map { key, tsvs -> [key.getGroupTarget(), tsvs] }
        .mix(MAP_TDNA.out.hits.map { meta, paf -> [meta, [paf]] })
        .branch { meta, _tsvs ->
            assembly: meta.mode == 'assembly'
            reads: true
        }

    // read mode: extract T-DNA reads and assemble them locally
    EXTRACT_TDNA_READS(tdna_hits.reads.join(reads))
    FLYE(EXTRACT_TDNA_READS.out.reads.join(EXTRACT_TDNA_READS.out.stats))
    BLAST_READS(EXTRACT_TDNA_READS.out.reads, ref_db, 'reads_vs_refs', params.blast_annotate_args)

    // assembly mode: regions around T-DNA hits
    EXTRACT_REGIONS(tdna_hits.assembly.join(samples.map { meta, _fq, asm -> [meta, asm] }))

    // both modes: annotate contigs/regions and map reads back to them
    contigs = FLYE.out.contigs.mix(EXTRACT_REGIONS.out.contigs)
    BLAST_CONTIGS(contigs, ref_db, 'contigs_vs_refs', params.blast_annotate_args)
    map_reads = EXTRACT_TDNA_READS.out.reads.mix(reads.filter { meta, _fq -> meta.mode == 'assembly' })
    MAP_READS(contigs.join(map_reads))

    report_input = READ_STATS.out.stats
        .join(contigs)
        .join(BLAST_CONTIGS.out.hits)
        .join(MAP_READS.out.sam)
        .join(EXTRACT_TDNA_READS.out.stats, remainder: true)
        .join(BLAST_READS.out.hits, remainder: true)
        .join(FLYE.out.info, remainder: true)
        .map { row -> row.collect { v -> v == null ? [] : v } }
    REPORT(report_input, file(params.feature_map, checkIfExists: true), css)

    versions = channel.topic('versions')
        .map { _process, tool, version -> "${tool}\t${version}" }
        .unique()
        .collectFile(name: 'software_versions.tsv', newLine: true, sort: true)
    SUMMARY(REPORT.out.json.collect(), versions, css)

    publish:
    report = REPORT.out.report
    tdna_reads = EXTRACT_TDNA_READS.out.reads
    assembly = FLYE.out.contigs.join(FLYE.out.info).join(FLYE.out.log)
    regions = EXTRACT_REGIONS.out.contigs
    bam = MAP_READS.out.bam
    blast = EXTRACT_TDNA_READS.out.hits.mix(EXTRACT_REGIONS.out.hits, BLAST_CONTIGS.out.hits, BLAST_READS.out.hits)
    overview = SUMMARY.out.html.mix(SUMMARY.out.loci)
    versions = versions
}

output {
    report {
        path { meta, _html, _tsv -> "${meta.id}" }
    }
    tdna_reads {
        path { meta, _fq -> "${meta.id}" }
    }
    assembly {
        path { meta, _fa, _info, _log -> "${meta.id}/assembly" }
    }
    regions {
        path { meta, _fa -> "${meta.id}/assembly" }
    }
    bam {
        path { meta, _bam, _bai -> "${meta.id}/mapping" }
    }
    blast {
        path { meta, _tsv -> "${meta.id}/blast" }
    }
    overview {
        path '.'
    }
    versions {
        path 'pipeline_info'
    }
}
