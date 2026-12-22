# LORETA

**Lo**ng **Re**ad-based **T**-DNA insertion **A**nalysis – a Nextflow workflow that finds and characterises
T-DNA insertions in whole-genome Oxford Nanopore data of plant insertion lines.

LORETA picks the few reads that contain T-DNA out of a full sequencing run, assembles them locally,
annotates contigs and reads against all sequences you expect (host genome, organelles, T-DNA, vector
backbone, *Agrobacterium*), and calls the junctions between host genome and insert. The result is an HTML
report per line with the insertion loci, annotated contigs with the reads mapped to them, and every
T-DNA read annotated individually – so complex cases (inverted repeats, vector backbone, chromosome
fusions) can be inspected.

## Workflow

```
reads ──chunks──BLAST vs T-DNA──> T-DNA reads ──Flye──> contigs ──BLAST vs references──┐
  │                                │                     └── minimap2 (T-DNA reads) ───┼──> junctions, loci, report
  │                                └──────────── BLAST vs references ──────────────────┘
  └── seqkit stats
```

The T-DNA search is the most expensive step. The reads are split into chunks of `--blast_chunk_size`
bases (default 500M) that are searched as independent jobs, so the search spreads over all cores of a
machine or over the nodes of a cluster. With `--tdna_search minimap2` the reads are mapped to the T-DNA
with minimap2 instead: about 50× less CPU time and the same insertion loci in our tests, but reads that
contain only short or divergent T-DNA fragments (< ~100 matching bases) can be missed.

With an existing genome assembly (*assembly mode*), the assembly is searched for T-DNA instead,
regions ±50 kb around the hits are cut out, annotated, and all reads are mapped to them.

| Step | Tool | Container |
|---|---|---|
| read statistics, read extraction | seqkit 2.14 | `quay.io/biocontainers/seqkit` |
| T-DNA search, annotation | BLAST+ 2.17 | `quay.io/biocontainers/blast` |
| local assembly | Flye 2.9.7 | `quay.io/biocontainers/flye` |
| read mapping | minimap2 2.31, samtools 1.24 | `quay.io/biocontainers/mulled-v2-…` |
| regions, junctions, reports | Python 3.13 (standard library only) | `quay.io/biocontainers/python` |

## Quick start

Requirements: [Nextflow](https://www.nextflow.io/) ≥ 26.10 and Docker or Apptainer/Singularity.

```bash
# self-test with a small bundled data set
nextflow run nkleinbo/loreta -profile test,docker

# all FASTQ files in a folder, one line per file (file name = sample name)
nextflow run nkleinbo/loreta -profile docker --input 'data/*.fastq.gz' --outdir results

# samplesheet
nextflow run nkleinbo/loreta -profile docker --samplesheet samples.csv --outdir results
```

Add `-resume` to continue an interrupted run without repeating finished steps.

### Samplesheet

```csv
sample,fastq,assembly
GK-038B07,data/GK-038B07.fastq.gz,
GK-040A12,data/GK-040A12.fastq.gz,assemblies/GK-040A12.fasta
```

CSV or TSV (the separator is detected from the header line). `assembly` is optional. If given, the sample runs in assembly mode (no read assembly). Sample names must
be unique. Reads can be FASTQ or FASTA, gzipped or not; FASTQ is preferred, because without base
qualities `--flye_mode auto` falls back to `nano-raw`.

### Execution profiles

| Profile | Use |
|---|---|
| `docker` | containers with Docker |
| `apptainer` / `singularity` | containers with Apptainer/Singularity (HPC) |
| `slurm` | submit jobs to SLURM (`--slurm_queue` to choose a partition) |
| `test` | small bundled data set |

Combine them, e.g. `-profile slurm,apptainer`. Without `slurm` everything runs on the local machine.
Limit resources with `--max_cpus`, `--max_memory` and `--max_time` (defaults: 16, 64.GB, 48.h). For
Apptainer, set `NXF_APPTAINER_CACHEDIR` to a shared folder so images are downloaded only once.

## References

The defaults are for [GABI-Kat](https://www.gabi-kat.de/) and SALK lines in *A. thaliana* and are
included in `assets/references`:

* `--tdna` – T-DNA sequences used to find reads (`tdna.fas.gz`)
* `--references` – all sequences expected in the reads, used for annotation (`all_fasta.fas.gz`:
  T-DNAs, vector backbones, *A. thaliana* chromosomes, chloroplast, mitochondria, and the
  *A. fabrum* (*A. tumefaciens*) C58 genome: both chromosomes and plasmid pAtC58, without the Ti plasmid;
  NC_003062.2, NC_003063.2, NC_003064.2)
* `--feature_map` – tab-separated `sequence<TAB>type` table that assigns each reference sequence a type
  (`plant`, `tdna`, `vector`, `LB`, `RB`, `agrobac`, `chloroplast`, `mitochondria`, `adapter`). The type
  determines the colour in the report and which junctions are called (between `plant` and
  `tdna`/`vector`/`LB`/`RB`). Sequences without an entry are shown as `other`.

For other species or constructs provide your own files with these options; the sequence names in
`--references` must match the first column of `--feature_map`.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--input` | – | reads: FASTQ/FASTA file or glob, one sample per file (file name = sample name) |
| `--samplesheet` | – | instead of `--input`: CSV/TSV with `sample,fastq[,assembly]` |
| `--outdir` | `results` | output folder |
| `--flye_mode` | `auto` | Flye read type without `--` (`nano-raw`, `nano-hq`, …); `auto` uses `nano-hq` if the T-DNA reads have a mean quality ≥ Q13 (<5 % error, e.g. R10.4), otherwise `nano-raw` |
| `--flye_args` | `--meta` | additional Flye options (see [Loci without a contig](#loci-without-a-contig)) |
| `--tdna_search` | `blast` | how T-DNA reads are found: `blast` or `minimap2` (≈50× less CPU time, less sensitive for short T-DNA fragments; read mode only) |
| `--tdna_min_matches` | 100 | minimap2 search: min. matching bases between read and T-DNA |
| `--blast_chunk_size` | `500M` | bases per BLAST job in the T-DNA search |
| `--blast_tdna_args` | `-word_size 7 -perc_identity 70 -evalue 1e-50` | BLAST options for the T-DNA search |
| `--blast_annotate_args` | `-word_size 11 -perc_identity 70 -evalue 1e-50` | BLAST options for the annotation |
| `--min_identity` | 80 | minimum identity of annotation hits |
| `--max_overlap` | 20 | allowed overlap (bp) between annotation hits on a contig/read |
| `--min_mapq` / `--min_map_len` | 20 / 200 | filters for reads mapped to contigs |
| `--max_junction_gap` | 500 | max. unannotated gap between genome and insert hit |
| `--junction_window` | 100 | junctions closer than this are clustered |
| `--locus_window` | 50000 | junction clusters closer than this form one locus |
| `--min_support` | 2 | reads + contigs needed for a junction to count |
| `--region_flank` | 50000 | assembly mode: flanks around T-DNA hits |
| `--genome_size` | 135000000 | used for the coverage estimate only |

## Output

```
results/
├── index.html                  overview of all samples and insertion loci
├── loci.tsv                    all insertion loci
├── <sample>/
│   ├── <sample>.report.html    report: loci, annotated contigs with mapped reads, annotated T-DNA reads
│   ├── <sample>.junctions.tsv  all genome/insert junctions with supporting reads and contigs
│   ├── <sample>.features.tsv   annotation of contigs and reads (non-overlapping BLAST hits)
│   ├── <sample>.tdna_reads.fastq.gz   (.fasta.gz for FASTA input)
│   ├── assembly/               Flye contigs, assembly_info, log (or regions in assembly mode)
│   ├── mapping/                reads mapped to the contigs (BAM, for IGV)
│   └── blast/                  raw BLAST tables
└── pipeline_info/              software versions, execution report and timeline
```

Junction orientation `genome|insert` means the insert follows the reported genome position (towards
higher coordinates), `insert|genome` that it precedes it. A simple insertion therefore shows up as a
locus with one junction of each orientation a few bp apart.

## Interpretation

Simple T-DNA insertions are usually fully explained by the contig and the individual reads. Inverted
T-DNA repeats are harder: often only one copy is of good quality, and reads running through both copies
are needed to resolve them. Larger inversions, duplications or translocations (several loci on different
chromosomes sharing the same contig or reads) may need a look at the complete sequencing run or a
whole-genome assembly (assembly mode).

### Loci without a contig

Flye assembles only the T-DNA reads, so a locus can end up without a contig even with good read support.
The usual reason is a long T-DNA array that occurs twice at (nearly) the same sequence, e.g. at both
breakpoints of an inversion: Flye collapses the copies into one repeat and stops the contigs there. The
reads of such a locus are still annotated individually in the report (section *T-DNA reads*) and usually
show the structure directly. A different Flye mode can resolve such loci, but in our tests every setting
lost contigs at some other locus, so it is worth a second run for the samples concerned:

```bash
--flye_args '--meta --keep-haplotypes'   # keeps alternative paths instead of collapsing them
--flye_args ''                           # without --meta (uniform coverage model)
```

## CloWM

The folder `clowm/` contains the parameter schema (`nextflow_schema.json`) and the descriptions used to
offer LORETA in [CloWM](https://clowm.bi.denbi.de).

## Citation

Pucker B, Kleinbölting N, Weisshaar B (2021) Large scale genomic rearrangements in selected
*Arabidopsis thaliana* T-DNA lines are caused by T-DNA insertion mutagenesis. *BMC Genomics* 22:599.
https://doi.org/10.1186/s12864-021-07877-8

## License

GPL-3.0-or-later, see [LICENSE](LICENSE).
