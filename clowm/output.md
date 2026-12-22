# LORETA: Output

## Overview

* `index.html`: overview of all lines with read statistics, number of T-DNA reads, contigs and insertion
  loci, links to the reports of the lines, and the software versions.
* `loci.tsv`: all insertion loci of all lines (sample, locus, chromosome, start, end, supporting reads and
  contigs, linked loci, junctions).

## Per line (`<sample>/`)

### Report
`<sample>.report.html`: report of the line, self-contained (can be downloaded and opened in any browser).

* **Insertion loci**: junctions between host genome and insert, clustered into loci. A simple insertion
  shows up as one locus with two junctions a few bp apart: `genome|insert` (the insert follows the
  position) and `insert|genome` (the insert precedes it). Loci that share a contig are marked as possible
  rearrangements (inversion, translocation, duplication).
* **Contigs**: each contig with its annotation (coloured arrows, hover for details) and the reads mapped
  to it, one row per read. A read is shown only on the contig of its best (primary) alignment, with all
  of its alignments on that contig (dark) and the rest of the read (light). All alignments, including
  those to other contigs, are in the BAM file.
* **T-DNA reads**: every read with a T-DNA hit, annotated individually; reads with a junction first.

### Tables
* `<sample>.junctions.tsv`: all genome/insert junctions with position, orientation, adjacent insert
  elements and the names of supporting reads and contigs (also junctions below the support threshold).
* `<sample>.features.tsv`: annotation of contigs and reads (selected, non-overlapping BLAST hits).

### Reads
* `<sample>.tdna_reads.fastq.gz` (`.fasta.gz` for FASTA input): all reads containing T-DNA.

### Assembly (`assembly/`)
* `<sample>.contigs.fasta`, `<sample>.assembly_info.txt`, `<sample>.flye.log`: Flye assembly of the T-DNA
  reads (read mode).
* `<sample>.regions.fasta`: regions around T-DNA hits cut out of the given assembly (assembly mode).

### Mapping (`mapping/`)
* `<sample>.bam`, `<sample>.bam.bai`: reads mapped to the contigs/regions, e.g. for IGV.

### Search results (`blast/`)
* `<sample>.tdna_hits.tsv`: hits of the T-DNA search (BLAST tabular format, or PAF with
  `--tdna_search minimap2`).
* `<sample>.contigs_vs_refs.tsv`, `<sample>.reads_vs_refs.tsv`: BLAST hits of contigs and reads against
  the annotation references (BLAST tabular format plus query length).

## Pipeline information (`pipeline_info/`)
* `software_versions.tsv`, `execution_report.html`, `timeline.html`.
