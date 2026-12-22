# Changelog

## 2.1.0

* New parameter `samplesheet` (CSV or TSV, separator detected from the header line); `input` is for reads
* Exactly one of `input` and `samplesheet` must be given

## 2.0.0

* Rewritten as Nextflow workflow with one container per tool
* Flye replaces canu for the local assembly
* Chunked BLAST search for T-DNA reads, minimap2 as fast alternative
* New junction calling and insertion loci, hints to rearrangements
* New HTML reports and overview page

The complete changelog is available on [GitHub](https://github.com/nkleinbo/loreta/releases).
