# LORETA: Usage

## Input

The input is either a **single reads file** (*Reads*, one plant line) or a **samplesheet** (*Samplesheet*,
CSV or TSV) for several lines; give only one of the two. Reads can be FASTQ or FASTA, gzipped or not. If you have uploaded your files to a bucket in CloWM, use S3 links; publicly
hosted files can be given as HTTPS links.

### Single reads file

Select the reads file of one line, e.g. `s3://my-bucket/path/to/GK-038B07.fastq.gz`. The file name without
extension becomes the sample name (`GK-038B07`).

### Samplesheet

A CSV or TSV file (comma- or tab-separated) with the columns `sample` and `fastq` and an optional column
`assembly`:

```
sample,fastq,assembly
GK-038B07,s3://my-bucket/path/to/GK-038B07.fastq.gz,
GK-040A12,s3://my-bucket/path/to/GK-040A12.fastq.gz,s3://my-bucket/assemblies/GK-040A12.fasta
```

where

* `my-bucket` is the bucket created in the CloWM service,
* `/path/to` is the path to the files in the bucket,
* `assembly` (optional) is a genome assembly (FASTA) of the line. Lines with an assembly are analysed in
  *assembly mode*: the assembly is searched for T-DNA instead of assembling the T-DNA reads.

Sample names must be unique. Reads can be FASTQ or FASTA, gzipped or not; FASTQ is preferred, because
without base qualities the *Flye read type* `auto` falls back to `nano-raw`.

## Data type

LORETA is made for whole-genome Oxford Nanopore sequencing of single lines. A coverage of about 10–20× of
the host genome is sufficient. Older (R9.4) and current (R10.4) data are supported; the Flye mode is chosen
automatically from the read quality (*Flye read type*: `auto`).

## References

By default the bundled references for *A. thaliana* GABI-Kat and SALK lines are used. For other species
or T-DNA constructs upload three files and select them in the *References* section:

* **T-DNA sequences** (FASTA): the T-DNA(s) of your construct, used to find the T-DNA reads.
* **Annotation references** (FASTA): everything expected in the reads, i.e. host genome, organelles,
  T-DNA, vector backbone, *Agrobacterium*.
* **Feature map** (tab-separated, `sequence<TAB>type`): one line per sequence of the annotation
  references. Types: `plant` (host genome), `tdna`, `vector`, `LB`, `RB`, `agrobac`, `chloroplast`,
  `mitochondria`, `adapter`. Junctions are called between `plant` and `tdna`/`vector`/`LB`/`RB`.

```
At_Chr1	plant
Chloroplast	chloroplast
pGABI1_tdna	tdna
pGABI1_vec	vector
```

## Loci without a contig

Flye assembles only the T-DNA reads, so a locus can end up without a contig even with good read support.
The usual reason is a long T-DNA array that occurs twice, e.g. at both breakpoints of an inversion: Flye
collapses the copies into one repeat and stops the contigs there. The reads of such a locus are still
annotated individually in the report (section *T-DNA reads*). A second run of the affected sample with
*Flye additional parameters* set to `--meta --keep-haplotypes` (keeps alternative paths) or left empty
(without `--meta`) can resolve such loci; in our tests no setting was better for all loci, so `--meta`
stays the default.

## T-DNA search

* `blast` (default): sensitive search with BLAST.
* `minimap2`: about 50× less CPU time. In tests it found the same insertion loci as BLAST, but it can
  miss reads that contain only short or divergent T-DNA fragments (fewer than ~100 matching bases), so a
  locus may be supported by fewer reads or contigs. Only used for read mode; assemblies are always
  searched with BLAST.
