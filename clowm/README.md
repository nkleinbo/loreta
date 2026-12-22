# LORETA – Long Read-based T-DNA insertion Analysis

[![DOI:10.1186/s12864-021-07877-8](http://img.shields.io/badge/DOI-10.1186/s12864--021--07877--8-B31B1B.svg)](https://doi.org/10.1186/s12864-021-07877-8)

LORETA finds and characterises T-DNA insertions in whole-genome Oxford Nanopore sequencing data of plant
T-DNA insertion lines. From a complete sequencing run it picks the few reads that contain T-DNA, assembles
them locally, annotates contigs and individual reads against all sequences you expect (host genome,
organelles, T-DNA, vector backbone, *Agrobacterium*) and calls the junctions between host genome and insert.

The result is an HTML report per line with

* the **insertion loci** (genome position, orientation, adjacent T-DNA element, supporting reads and contigs),
* hints to **rearrangements** (loci joined by the same contig, e.g. inversions or translocations),
* the **annotated contigs** with the reads mapped to them, and
* every **T-DNA read** annotated individually,

so that complex insertions (inverted repeats, vector backbone, chromosome fusions) can be inspected.

## Workflow

| Step | Tools |
|---|---|
| Read statistics | seqkit |
| Search for T-DNA reads | BLAST+ (default, reads split into chunks) or minimap2 |
| Local assembly of the T-DNA reads | Flye |
| Annotation of contigs and reads | BLAST+ |
| Mapping of reads to the contigs | minimap2, samtools |
| Junctions, insertion loci, reports | Python |

If a genome assembly of the line is given, LORETA searches it for T-DNA instead, cuts out the regions
±50 kb around the hits and maps all reads to them (*assembly mode*).

## References

By default the references for *Arabidopsis thaliana* [GABI-Kat](https://www.gabi-kat.de/) and SALK lines
are used: T-DNA and vector sequences of the common constructs, the *A. thaliana* chromosomes, chloroplast,
mitochondria and *Agrobacterium tumefaciens*. For other species or constructs upload your own files
(see Usage).

## Documentation

Source code and further documentation: [github.com/nkleinbo/loreta](https://github.com/nkleinbo/loreta)

## Citation

If you use LORETA, please cite:

Pucker B, Kleinbölting N, Weisshaar B (2021). Large scale genomic rearrangements in selected
*Arabidopsis thaliana* T-DNA lines are caused by T-DNA insertion mutagenesis. *BMC Genomics* 22:599.
https://doi.org/10.1186/s12864-021-07877-8
