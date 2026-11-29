# ttf-emu

Full-Length 16S Profiling (Emu 3.5.1) — a lean Nextflow DSL2 pipeline maintained by TreeTopUnder.

**Research use only. Not for clinical or diagnostic use.**

Version `0.1.1` profiles full-length ONT or PacBio HiFi 16S reads with Emu 3.5.1: NanoPlot quality control, optional Chopper length and quality filtering, Emu abundance, combined tables, optional phyloseq RDS (compatible with the ampliseq v2.0.0 hosted notebook) and Krona plots, and MultiQC.

## What it does

1. Assess long-read quality with NanoPlot.
2. Optionally filter reads with Chopper. Defaults target full-length 16S: quality 10, length 1200–1800 bp.
3. Estimate species-level abundances with Emu against the default Emu 16S database (or a path you pass).
4. Combine per-sample tables, optionally build a phyloseq RDS and Krona charts, and write a MultiQC report.

## Inputs

`--input` samplesheet CSV (required):

```csv
sample,fastq_1,fastq_2
SAMPLE_ONT,/path/to/SAMPLE_ONT.fastq.gz,
SAMPLE_HIFI,/path/to/SAMPLE_HIFI.fastq.gz,
```

- Single-end long reads only (ONT 16S or PacBio HiFi 16S).
- `fastq_2` is optional and ignored; it is accepted so the samplesheet schema matches other TreeTopFlow pipelines.
- Paths may be absolute or relative to the launch directory or pipeline root.

Optional `--metadata` TSV for phyloseq `sample_data` and a published `sample_metadata.tsv`. The first column must be `ID` or `sample` and must match samplesheet sample IDs:

```tsv
sample	condition	batch
SAMPLE_ONT	control	1
SAMPLE_HIFI	treatment	1
```

## Outputs

```
outdir/
  qc/nanoplot/<sample>/*.txt
  qc/nanoplot/<sample>/*.html
  qc/chopper/<sample>/*.log
  emu/*_rel-abundance.tsv
  emu/emu-combined-abundance-species.tsv
  emu/emu-combined-abundance-species-counts.tsv
  emu/emu-combined-abundance-genus.tsv
  phyloseq/emu_phyloseq.rds
  sample_metadata.tsv
  krona/krona_combined.html
  krona/<sample>.krona.html
  multiqc/multiqc_report.html
  multiqc/multiqc_data/multiqc_general_stats.txt
  pipeline_info/software_versions.yml
```

`phyloseq/emu_phyloseq.rds` is compatible with the `nf-core/ampliseq` v2.0.0 hosted RStudio notebook (`ttf-rstudio-ampliseq`):

- `otu_table`: integer estimated read counts (`taxa_are_rows = TRUE`, rounded from Emu `estimated counts`, rows = `tax_id`, columns = sample ID)
- `tax_table`: `Kingdom, Phylum, Class, Order, Family, Genus, Species` (Emu `superkingdom` mapped to `Kingdom`)
- `sample_data`: attached from `--metadata` when provided
- `phy_tree`: omitted (`ttfampliseq` v2.0.0 falls back from weighted UniFrac to Bray-Curtis)

## Requirements

- Nextflow 23.10.0 or later (the pipeline manifest requires `>=23.10.0`).
- Docker, Singularity, or Conda. The documented command-line path uses `-profile docker` (images from quay.io / Biocontainers).
- An Emu 16S database (default below).

The commands below pin `-r v0.1.1`. That tag is not on the repository yet (checked 29 November 2026); it must be created from the current `0.1.1` code before these commands will resolve.

## Quick start

```bash
nextflow run TreeTopUnder/ttf-emu -r v0.1.1 \
  --input samplesheet.csv \
  --outdir results \
  -profile docker
```

Optional metadata:

```bash
nextflow run TreeTopUnder/ttf-emu -r v0.1.1 \
  --input samplesheet.csv \
  --outdir results \
  --metadata metadata.tsv \
  -profile docker
```

The S3 default below is used unless you pass `--emu_db`. If you cannot read `s3://codonyat/refdb/public/emu/default`, pass the HTTPS mirror or a local path:

```bash
nextflow run TreeTopUnder/ttf-emu -r v0.1.1 \
  --input samplesheet.csv \
  --outdir results \
  --emu_db https://refdb.treetopunder.com/emu/default/ \
  -profile docker
```

AWS Batch (TreeTopFlow controllers pass the worker config with `-c`; do not require `--aws_queue`):

```bash
nextflow run TreeTopUnder/ttf-emu -r v0.1.1 \
  -profile awsbatch \
  -c /path/to/worker/awsbatch.config \
  -work-dir s3://bucket/work \
  --input samplesheet.csv \
  --outdir s3://bucket/results
```

Stub-run (DAG compile, no containers required), from a clone:

```bash
nextflow run . -profile test -stub-run --outdir results_chopper
nextflow run . -profile test -stub-run --skip_chopper true --outdir results_nochopper
```

Helper-script tests:

```bash
python tests/test_scripts.py
```

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV |
| `--outdir` | required | Output directory (local or `s3://`) |
| `--metadata` | `null` | Optional sample metadata TSV |
| `--emu_db` | `s3://codonyat/refdb/public/emu/default` | Unpacked Emu default 16S directory (or `.tar`/`.tar.gz`). HTTPS: `https://refdb.treetopunder.com/emu/default/` |
| `--skip_chopper` | `false` | Skip Chopper length/quality filtering |
| `--min_length` | `1200` | Chopper `--minlength` (full-length 16S) |
| `--max_length` | `1800` | Chopper `--maxlength` (full-length 16S) |
| `--min_quality` | `10` | Chopper `--quality` (`-q`) |
| `--emu_min_abundance` | `0.0001` | Emu `--min-abundance` |
| `--emu_max_secondary` | `50` | Emu `--N` (max minimap2 secondary alignments per read). Lower values (e.g. 20) are faster and use less RAM; 50 is Emu's accuracy/cost default |
| `--emu_keep_read_assignments` | `false` | Emu `--keep-read-assignments`. Writes a large per-read likelihood TSV and adds runtime. Phyloseq and Krona use `*_rel-abundance.tsv` and do not need it |
| `--skip_krona` | `false` | Skip Krona plots |
| `--skip_phyloseq` | `false` | Skip phyloseq RDS |

Chopper is wired through `ext.args2` as `--minlength`, `--maxlength`, and `--quality`. Filter stats are written to `qc/chopper/<sample>/*.log`.

`EMU_ABUNDANCE` uses `label: process_high` (16 CPUs / 32 GB / 12 h, capped by `--max_cpus` / `--max_memory`) and passes `--threads ${task.cpus}`.

`--emu_db` may be an unpacked directory (local or `s3://`, trailing slash optional) or a `.tar` / `.tar.gz` archive.

## Reference database

The default is an unpacked prefix on S3 (`s3://codonyat/refdb/public/emu/default`), mirrored at `https://refdb.treetopunder.com`. Override with `--emu_db` for a local copy or a `.tar`/`.tar.gz` archive. `-profile test` points `--emu_db` at `tests/fixtures/emu_db` so stub-runs stay offline.

| Resource | Default S3 prefix | HTTPS mirror | Contents |
|---|---|---|---|
| Emu default 16S | `s3://codonyat/refdb/public/emu/default` | https://refdb.treetopunder.com/emu/default/ | Unpacked dir: `species_taxid.fasta`, `taxonomy.tsv` |

Emu’s documentation states that its default database (v3.0 and later) combines rrnDB v5.6 and NCBI 16S RefSeq from 17 September 2020, with taxonomy from NCBI on the same date.

## Citations

- Curry KD, Wang Q, Nute MG, *et al.* Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. *Nature Methods* (2022) 19:845–853. https://doi.org/10.1038/s41592-022-01520-4
- De Coster W, Rademakers R. NanoPack2: population-scale evaluation of long-read sequencing data. *Bioinformatics* (2023) 39:btad311. https://doi.org/10.1093/bioinformatics/btad311 (Chopper)
- De Coster W, D’Hert S, Schultz DT, Cruts M, Van Broeckhoven C. NanoPack: visualizing and processing long-read sequencing data. *Bioinformatics* (2018) 34:2666–2669. https://doi.org/10.1093/bioinformatics/bty149 (NanoPlot)
- Ondov BD, Bergman NH, Phillippy AM. Interactive metagenomic visualization in a Web browser. *BMC Bioinformatics* (2011) 12:385. https://doi.org/10.1186/1471-2105-12-385
- Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* (2016) 32:3047–3048. https://doi.org/10.1093/bioinformatics/btw354
- McMurdie PJ, Holmes S. phyloseq: an R package for reproducible interactive analysis and graphics of microbiome census data. *PLOS ONE* (2013) 8:e61217. https://doi.org/10.1371/journal.pone.0061217
- Di Tommaso P, *et al.* Nextflow enables reproducible computational workflows. *Nature Biotechnology* (2017) 35:316–319. https://doi.org/10.1038/nbt.3820
- Ewels P, *et al.* The nf-core framework for community-curated bioinformatics pipelines. *Nature Biotechnology* (2020) 38:276–278. https://doi.org/10.1038/s41587-020-0439-x

## Maintained by TreeTopUnder

This pipeline is maintained by TreeTopUnder.

https://treetopunder.com

## Available in TreeTopFlow

You can run this analysis in TreeTopFlow without using the command line, when the pipeline is enabled for your team.

TreeTopFlow: https://flow.treetopunder.com

In TreeTopFlow it is listed as **Full-Length 16S Profiling (Emu 3.5.1)**.

## Third-party tools and licences

The MIT licence below covers this pipeline’s Nextflow workflow, configuration, and local helper scripts. It does not cover the tools the pipeline calls or the default Emu database. Those keep their own terms. The pipeline invokes the tools as separate programs in containers; it does not bundle their source.

| Component | Version in this pipeline | Licence (software) | Notes |
|---|---|---|---|
| Emu | 3.5.1 (`biocontainers/emu:3.5.1--hdfd78af_0`) | MIT | https://github.com/treangenlab/emu |
| Emu default 16S database | default `--emu_db` | Not a single stated licence | Built from rrnDB v5.6 and NCBI 16S RefSeq (17 September 2020), per Emu’s documentation. See the note below |
| minimap2 | 2.28 (Emu module dependency) | MIT | Called by Emu |
| Chopper | 0.9.0 | MIT | https://github.com/wdecoster/chopper |
| NanoPlot | 1.44.1 | GPL-3.0 | |
| Krona Tools | 2.8.1 | BSD-3-Clause-style (Battelle National Biodefense Institute), with a separate KRONA trademark restriction | https://github.com/marbl/Krona |
| MultiQC | 1.29 (`biocontainers/multiqc:1.29--pyhdfd78af_0`) | GPL-3.0 | |
| phyloseq | 1.46.0 | AGPL-3.0 | Optional RDS output |
| nf-core modules | vendored in `modules/nf-core` | MIT | |
| Nextflow | required `>=23.10.0` | Apache-2.0 | |

**Emu default database.** NCBI sequence data is generally available without a restrictive licence. The current rrnDB download pages reviewed for this draft do not state a clear licence. Confirm rrnDB terms before redistributing the combined default database (including the mirror at `https://refdb.treetopunder.com/emu/default/`) as part of a commercial service.

Users are responsible for complying with the licences of the tools and data they run.

## Licence

This pipeline’s code is released under the MIT Licence. Copyright (c) 2026 TreeTopUnder. See [LICENSE](LICENSE).
