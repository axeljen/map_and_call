# map\_and\_call

1. [Description](#description)
2. [Quick start on Dardel (TL;DR)](#quick-start-on-dardel.pdc.kth.se)
3. [Input](#input)
4. [Output](#output)
5. [Working example](#working-example)
6. [Workflow parameters](#workflow-parameters)
7. [Storage considerations and nf-boost](#storage-considerations-and-nf-boost)

## Description

Mapping and variant calling pipeline developed to handle everything from raw
fastq read input files, to filtered SNPs and indels ready for analysis. The
pipeline is built using [Nextflow](https://www.nextflow.io/) and handles all
dependencies internally using [Singularity](https://sylabs.io/singularity/) containers by default
(or [Conda](https://conda.org/) environments with `-profile <name>,conda`). It was
designed specifically for smooth running on
[Dardel](https://www.pdc.kth.se/hpc-services/computing-systems/dardel-hpc-system/about-the-dardel-system-1.1053338)
(the compute cluster currently most frequently used at the [Swedish Museum of
Natural History](https://www.nrm.se)), but should be easy enough to adapt to
other environments.

Main steps include

- filtering fastq files using [fastp](https://github.com/opengene/fastp)
- short-read alignment using [bwa mem](https://github.com/lh3/bwa)
- variant calling using [bcftools](https://samtools.github.io/bcftools/) or
  [freebayes](https://github.com/freebayes/freebayes)
- summary statistics using [multiqc](https://seqera.io/multiqc/) and
  [qualimap](http://qualimap.conesalab.org/)
- *and more...*

## Quick start on dardel.pdc.kth.se
 
### 1. Clone the repository to a suitable place in your dardel project, and navigate to the directory

```
$ git clone https://github.com/axeljen/map_and_call.git
$ cd map_and_call
```

### 2. Prepare an input sample sheet

The sample sheet contains one row per sequencing read pair to include, and must
have five columns with headers: `sample_id`, `library`, `data_type`, `read_1`,
and `read_2`. Recommended format is tab-separated, but any whitespace,
semicolon, or comma should also work will also be detected automatically.

| sample_id | library | data_type | read_1              | read_2              |
|-----------|---------|-----------|----------------------|----------------------|
| sample_1  | lib1    | 1         | sample_1_R1.fq.gz    | sample_1_R2.fq.gz    |
| sample_2  | lib1    | 2         | sample_2_R1.fq.gz    | sample_2_R2.fq.gz    |

Where:

**sample_id** is a unique identifier for each sample.

**library** is used to differentiate between different libraries sequenced from
the same sample. These well be merged prior to deduplication. If the same
library was sequenced across different lanes, simply add one row per read pair
with the same library name, and the pipeline will handle merging per library
after mapping.

**data_type** is either `1` for modern sequencing data, or `2` for historical dna
(expecting shorter reads and more damage).

**read_1/read_2** points to the paths for the fastq files for this sequencing
run. Either specify the full path to the reads, or -- to keep the input file a
bit cleaner -- put all reads (or links to them) in a common directory, and point
to this directory with the `--reads_dir` argument when running the pipeline.
Alternatively, put an SRA run accession (`SRR`, `ERR`, or `DRR` followed by digits)
in `read_1` and leave `read_2` empty or set it to `null`. These runs are downloaded
through `DOWNLOAD_READS` before QC, preprocessing, and mapping; `--reads_dir`
is not applied to accessions. Local read pairs and SRA runs can be mixed in the
same sheet, including multiple runs for the same sample/library. For example:

```csv
sample_id,library,data_type,read_1,read_2
sample_1,lib1,1,SRR123456,
sample_2,lib1,2,ERR123456,null
```

Use comma-, semicolon-, or tab-separated sheets to preserve empty fields.
By default, `--read_download_method fastq-dl` downloads compressed paired FASTQs
from ENA over HTTPS for public `SRR`, `ERR`, and `DRR` accessions. `fastq-dl`
validates ENA MD5 checksums and allows up to four attempts per task execution
(Nextflow may retry the task according to the selected profile). Files are staged in
the configured scratch directory when `--use_scratch` is enabled, otherwise in
a private task work directory; both compressed mates must fit there. Validated
FASTQs are moved to the shared work directory for downstream processing.

Alternatively, `--read_download_method sratools` uses SRA Toolkit's `prefetch`
and `fasterq-dump`, followed by `pigz`. This may be faster but requires space
for the downloaded archive, temporary data and uncompressed FASTQs. The chosen
method fails explicitly if it cannot download a run; there is no automatic
fallback. Both methods expect paired-end runs. Local FASTQ inputs still require
both read files.

For example:

Start by creating symbolic links from all reads to a common directory:

```
$ mkdir reads
$ for read in $(find /dir/with/raw_data -name "*.fq.gz"); do
    ln -s "$read" reads/
  done
```

then use the basedir of the reads when running the pipeline, with `--reads_dir
reads`.

### 3. Edit the relevant variables in the [`run_on_dardel.sh`](run_on_dardel.sh) slurm script

As a minimum, you need to provide the CPU-account number (replace `<NAISS_COMPUTE_PROJECT>`),
and the paths to your sample sheet (`INPUT_CSV`), reference genome (`REFERENCE`).

### 4. Submit the pipeline to slurm using `sbatch`

```
$ sbatch --test-only run_on_dardel.sh
$ sbatch run_on_dardel.sh
```

## Input

Input files:

1. **Reference genome** (nt sequences) in FASTA format. Can be compressed (gzip) or not. Alternatively, supply an NCBI genome assembly accession, for example `--reference GCF_000001405.40`. If the reference does not exist as a path, the pipeline attempts to download it with NCBI Datasets and uses the downloaded, bgzip-compressed FASTA throughout the pipeline. Invalid accessions fail at the download step.
2. **Paired-end sequencing reads** in FASTQ format. Can be compressed (gzip) or
not. Files need to have the suffix `.fq`, `.fastq`, `.fq.gz`, or `.fastq.gz`.

Furthermore, information about **sample names**, **library names**, and
**sample type** ("modern" or "historical") needs to be provided. See [Prepare
an input sample sheet](#2-prepare-an-input-sample-sheet) for details.

In addition, workflow parameters can be changed by editing the config file
([nextflow.config](nextflow.config)) or by using command-line options (see
[Workflow parameters](#workflow-parameters)).

## Output

If all goes well, the output directory should look something like:

    .
    ├── 00_input_data
    │   └── 00_reference_genome
    ├── 01_reports
    │   ├── 00_fastqc
    │   ├── 01_qualimap
    │   ├── 02_variantstats
    │   └── 03_damage_profiles
    ├── 02_bamfiles
    │   └── dedup_metrics
    ├── 03_genotypes
    │   ├── 00_raw_variants
    │   ├── 01_filtered_variants
    │   └── 02_maskfiles
    └── pipeline_info

### 00\_input\_data

Contains the indexed reference genome, and if --store_cleanreads 

### 01\_reports

Contains a number different QC reports for reads, mapped bam files and variants.

### 02\_bamfiles

Contains the final, mapped and processed bam/cram files for each sample, as
well as a deduplication metrics file for each sample.

### 03\_genotypes

#### 00\_raw\_variants

Contains the raw variants in vcf format.

#### 01\_filtered\_variants

Filtered SNPs and indels in vcf format, ready for downstream analyses.

#### 02\_maskfiles

Contains three bedfiles per sample:

- `<sample_id>_mappability_mask.bed` --- Callability mask across the genome,
  that is, this file contains genomic regions where we're confident in our
  ability to call genotypes
- `<sample_id>_homref_invariants.bed` --- This file contains all intervals in
  the reference genomes with sufficient read coverage for variant calling, but
  where no variants were called. That is, one can assume that these sites are
  homozygous reference for the particular sample.
- `<sample_id>_snp_mask.bed` --- Callability mask for SNPs: that is, this file
  contains genomic regions where we're confident in our ability to call SNPs if
  present. Any sites with indels will be excluded in this file.

## Working example

I have prepared a fully working example including a toy dataset. This can be
useful to test the pipeline in your environment, to ensure that everything
works as expected.

See also <https://github.com/axeljen/mapcall_tutorial> for more details.

To follow the working example, download the dataset:

```bash
  # download and unarchive the example data
  curl -L https://osf.io/download/d8gqw/ -o example_data.tar
  tar -xf example_data.tar
  rm example_data.tar
```

Now `example_data` contains everything you need for a complete run from reads
to variants, which should take ~10-20 minutes. See the included readme file for
instructions.

## Workflow parameters

Workflow parameters can be changed by editing the configuration file
([nextflow.config](nextflow.config)) or by using command-line options.
Cluster-specific resources and executors are defined in one file per profile
under [conf/](conf/) (e.g. [conf/arrhenius.config](conf/arrhenius.config)),
selected with `-profile <name>`. To add a new cluster, copy one of these files
and register it in the `profiles` block of `nextflow.config`.

### Required inputs

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--input` | path | `null` | Path to the input CSV. Expected columns: `sample_id;lane;datatype;library;read_1;read_2`. |
| `--reference` | path/accession | `null` | Existing reference FASTA path or NCBI genome assembly accession to download. |

### Run naming and output

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--name` | string | `output` | Run name used for output directory and file naming. |
| `--outdir` | path | `output` | Output directory for workflow results. |

### Input-related optional parameters

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--popfile` | path | `null` | Optional population file (`sample_id;population`) for joint genotyping. |
| `--reads_dir` | path | `null` | Optional directory prepended to read paths in the input CSV. |
| `--bamfiles` | path | `null` | Text file listing BAM paths, one per line, for `call_variants.nf`. Sample IDs are extracted from read groups. |
| `--cleanreads_dir` | path | `null` | Directory containing clean reads for `read_qc.nf`. Supports glob patterns like `${sample_id}*{_R1,_R2,_1,_2,_paired,_merged}*.{fq,fastq}.gz`. |

### Workflow mode

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--mode` | string | `map_and_call` | Workflow mode: `map_and_call`, `map_only`, `call_variants`, `filter_variants`, `preprocess_reads`, or `read_qc`. |
| `--mapper` | string | `bwa_mem` | Read mapper to use. Currently only `bwa_mem` is supported. |
| `--variant_caller` | string | `bcftools` | Variant caller to use. Supported values: `freebayes`, `bcftools`. |
| `--skip_variant_calling` | boolean | `false` | Stop after BAM/CRAM processing and skip variant calling and filtering. |
| `--map_historical_pairs` | boolean | `true` | Map paired-end reads from historical samples in addition to collapsed/singleton reads. |

### Preprocessing

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--min_readlength` | integer | `30` | Minimum read length after trimming. |
| `--trim_front` | integer | `0` | Bases to hard-trim from the start of reads with `fastp`. |
| `--trim_tail` | integer | `0` | Bases to hard-trim from the end of reads with `fastp`. |
| `--store_cleanreads` | boolean | `false` | Store trimmed/filtered reads in addition to final BAMs. Useful for debugging and downstream analyses of unmapped reads. |
| `--skip_premapping_dedup` | boolean | `false` | Skip pre-mapping deduplication. |
| `--premapping_dedup` | boolean | derived | Runs BBMap `clumpify` before mapping unless `--skip_premapping_dedup` is set. |
| `--skip_postmapping_dedup` | boolean | `false` | Skip post-mapping deduplication. |
| `--postmapping_dedup` | boolean | derived | Runs `samtools markdup` after mapping unless `--skip_postmapping_dedup` is set. |
| `--store_crams` | boolean | `true` | Store mapped reads in CRAM format instead of BAM. |
| `--min_mapqual` | integer | `30` | Minimum mapping quality. |
| `--min_basequal` | integer | `20` | Minimum base quality. |
| `--store_sample_fastqc` | boolean | `true` | Store FastQC reports for individual samples in addition to the MultiQC report. |

### Sex chromosome configuration

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--x_scaffolds` | string or list | `null` | Scaffold name(s) for the X chromosome. |
| `--y_scaffolds` | string or list | `null` | Scaffold name(s) for the Y chromosome. |
| `--z_scaffolds` | string or list | `null` | Scaffold name(s) for the Z chromosome. |
| `--w_scaffolds` | string or list | `null` | Scaffold name(s) for the W chromosome. |
| `--sex_assignment_lower_threshold` | float | `0.25` | Coverage ratio below which a sample is called hemizygous. |
| `--sex_assignment_upper_threshold` | float | `0.75` | Coverage ratio above which a sample is called homozygous. |

### Scaffold selection and masking

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--scaffold_list` | path | `null` | File with one scaffold per line. If unset, all scaffolds are used. |
| `--reference_mask` | BED path | `null` | BED file with regions excluded from callable sites, e.g. repeats or low-complexity regions. |

### Mapping configuration

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--modern_mapper` | string | `minibwa` | Mapper used for modern samples: `minibwa` or `bwa_mem`. |
| `--short_reads_threshold` | integer | `70` | Reads of this length or shorter are mapped with `bwa aln`; longer reads with `bwa mem`. Ignored unless the historical mapper is split. |
| `--historical_mapper` | string | `bwa_mem` | Historical read mapper mode. Supported values include `split`, `bwa_mem`, and `bwa_aln`. |
| `--bwa_aln_flags` | string | `''` | Optional flags passed to `bwa aln` for historical/ancient samples. Ignored if `bwa_mem` is used. |

### Variant calling

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--chunk_size` | integer | `20` | Genomic interval size for parallel calling, in Mb. |
| `--ploidy` | integer | `2` | Expected ploidy. |
| `--min_base_quality` | integer | `20` | Minimum base quality used during variant calling. |
| `--store_raw_vcf` | boolean | `true` | Keep the unfiltered VCF in the output. |

### Variant filtering

Depth-related thresholds can be expressed as either:

- a float, interpreted as a fraction of the sample’s mean autosomal depth
- an integer, interpreted as an absolute read depth

If a fractional value falls below the minimum sensible depth, it is clamped automatically.

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--min_depth` | float or integer | `0.3` | Minimum depth to retain a genotype call. |
| `--max_depth` | float or integer | `2.0` | Maximum depth to retain a genotype call. |
| `--maf_threshold` | float | `0.0` | Minor allele frequency filter. `0.0` disables it. |
| `--fmiss_threshold` | float | `1.0` | Maximum fraction of missing genotypes. `1.0` disables it. |
| `--min_allele_balance` | float | `0.15` | Minimum allele balance for heterozygous calls. |
| `--min_global_dp` | integer | `null` | Minimum total read depth across all genotypes at a site to keep it. |
| `--max_global_dp` | integer | `null` | Maximum total read depth across all genotypes at a site to keep it. |
| `--snp_filter_expression` | string | `null` | Custom hard-filter expression for SNPs. If unset, caller-specific defaults are used. |
| `--indel_filter_expression` | string | `null` | Custom hard-filter expression for indels. If unset, caller-specific defaults are used. |

### Downsampling

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--downsample_bams` | boolean | `false` | Downsample BAMs before variant calling. |
| `--downsample_bams_coverage` | integer | `-1` | Target coverage for downsampling. `-1` means downsample to the shallowest sample in the dataset. |

### Historical DNA

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--damageprofiler_rescale` | boolean | `false` | Rescale base qualities using mapDamage for historical samples. |

### Advanced caller-specific defaults

These are internal defaults used when custom filter expressions are not provided.

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--snp_filter_expression_bcftools` | string | `QUAL<30 \|\| MQ<30` | Default SNP filter for `bcftools`. |
| `--indel_filter_expression_bcftools` | string | `QUAL<30 \|\| MQ<30` | Default indel filter for `bcftools`. |
| `--snp_filter_expression_freebayes` | string | `QUAL<30 \|\| MQM<30 \|\| MQMR<30` | Default SNP filter for `freebayes`. |
| `--indel_filter_expression_freebayes` | string | `QUAL<30 \|\| MQM<30 \|\| MQMR<30` | Default indel filter for `freebayes`. |
| `--snp_filter_expression_gatk` | string | `QD < 2.0 \|\| FS > 60.0 \|\| MQ < 40.0 \|\| MQRankSum < -12.5 \|\| ReadPosRankSum < -8.0` | Default SNP filter for GATK-style filtering. |
| `--indel_filter_expression_gatk` | string | `QD < 2.0 \|\| FS > 200.0 \|\| ReadPosRankSum < -20.0` | Default indel filter for GATK-style filtering. |

### HPC and execution tuning

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--slurm_account` | string | `null` | SLURM account string for cluster execution profiles. |
| `--read_download_method` | string | `fastq-dl` | Accession downloader: `fastq-dl` (compressed ENA FASTQs) or `sratools` (SRA extraction). |
| `--max_memory` | string | `512.GB` | Hard memory ceiling across all processes. |
| `--max_cpus` | integer | `64` | Hard CPU ceiling across all processes. |
| `--max_time` | string | `96.h` | Hard time ceiling across all processes. |
| `--bwa_threads` | integer | `30` | CPU threads for BWA MEM alignment. |
| `--clumpify_threads` | integer | `8` | CPU threads for BBMap `clumpify` deduplication. |

### Containers, Conda and environment management

Singularity is the default software runtime for all profiles. Apptainer works too, since it provides the `singularity` command. Add the `conda` profile (e.g. `-profile arrhenius,conda`) to use Conda environments instead.

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--with_singularity` | boolean | `true` | Run processes in Singularity/Apptainer containers. Disabled automatically with `-profile conda` or `--with_conda`. |
| `--with_conda` | boolean | `false` | Use Conda environments instead of Singularity (same as adding `-profile conda`). |
| `--singularity_cachedir` | path | `"$projectDir/.singularity"` | Cache directory for Singularity images. |
| `--use_mamba` | boolean | `false` | Use Mamba instead of Conda when supported by the selected profile. |
| `--conda_cachedir` | path | `"$projectDir/.envs"` | Conda cache directory. Also used for the package cache. |

### Output and cleanup behavior

| Option | Type | Default | Description |
|---|---:|---:|---|
| `--progressive_cleanup` | boolean | `false` | Progressively clean work directories while the workflow runs. Experimental and breaks resumability. |
| `--use_scratch` | boolean | `false` | Put substantial process-private temporary data on scratch. Tasks and declared outputs remain in the normal Nextflow work directory. |
| `--scratch_dir` | path | profile-dependent | Existing writable scratch root used with `--use_scratch`. Set explicitly if the selected profile does not define it. Supports compute-node environment variables, e.g. `--scratch_dir '$SLURM_TMPDIR'`. |
| `--boost_cleanup` | boolean | `false` | Enable nf-boost cleanup of the work directory during execution. |
| `--boost_cleanup_interval` | duration | `180s` | Cleanup interval used by nf-boost. |
| `--publish_mode` | string | `link` | How final outputs are placed in `--outdir`: `link` (hard links; requires the work directory and `--outdir` on the same filesystem), or `copy` (use when they are on different filesystems). Keep `link` on Lustre systems such as Arrhenius, see [Truncated BAM/CRAM outputs on Lustre](#truncated-bamcram-outputs-on-lustre). |

Place the Nextflow work directory on shared storage. Whole-task Nextflow
`scratch` is disabled: required FASTQs, alignments, VCFs, masks and indexes are
written directly to the work directory rather than copied back from scratch,
except fastq-dl downloads, which stage compressed FASTQs privately before
validation and transfer to the work directory. This policy applies to all
profiles and workflow aliases.

With `--use_scratch`, the following private data uses a unique temporary
directory under `--scratch_dir`:

- BWA/minibwa mapping: sorting spill files and BWA ALN's `.sai` file.
- Samtools duplicate removal: collation, sorting and markdup temporary files.
- Clumpify: intermediate read partitions when multiple groups are needed.
- fastq-dl downloads: compressed FASTQs pending MD5 validation and transfer.
- SRA extraction: downloaded archives, extraction workspace and uncompressed
  FASTQs; compressed FASTQs are written directly to shared storage.
- NCBI Datasets: the downloaded ZIP and extracted genome directory.
- AdapterRemoval: undeclared auxiliary outputs, including discarded reads and
  collapsed-truncated reads. The existing downstream FASTQ outputs are unchanged.
- Damage rescaling: the intermediate rescaled BAM and sort workspace.
- Qualimap with CRAM input: its temporary BAM.
- Mask generation, callability filtering, allele-balance/depth
  filtering and BED combination: private BEDs and per-sample VCFs.
- FreeBayes with a compressed reference: the uncompressed reference copy.
- Variant-statistics plotting: copied inputs and the report-rendering workspace.

Depth generation and aggregation stream compressed BED outputs without writing
uncompressed BED intermediates. Fastp, read/BAM/VCF concatenation and merging,
BAM-to-CRAM conversion, downsampling, reference indexing, streaming variant
calling/filtering and other small-report tasks do not use task scratch.

Temporary directories are removed on success and ordinary task failure. With
`--use_scratch false`, the same managed temporary directories use the work
directory instead. A missing/unwritable scratch root fails explicitly; there is
no automatic fallback to shared storage. Forced termination (e.g. SIGKILL) can
leave temporary directories for the cluster's scratch cleanup.

The `arrhenius` profile uses `/scratch/local`; `dardel` uses `$PDC_TMP`. Other
profiles require an explicit `--scratch_dir` when enabling scratch.
Singularity binds the configured root into containers,
expanding environment variables on the compute node.

On Arrhenius, local scratch is approximately 6.7 GB per allocated CPU. Required
outputs no longer consume that allocation, but private temporary data can still
exceed it, particularly SRA extraction, CRAM-to-BAM conversion, sorting and
mask processing. Size the allocation appropriately, choose a
larger scratch root, or disable scratch for the run. This reduces peak shared
storage usage, not the space required for outputs consumed by later processes.

Scratch regression tests can be run with
`python -m pytest -q bin/tests/test_scratch.py`. The helper tests run locally;
module compilation requires Nextflow, and integration tests additionally require
Singularity and the relevant images already present in `.singularity/`.
Integration tests run small real tasks with scratch enabled and disabled, check
output contents and placement, and verify temporary-workspace cleanup. Download
providers are simulated; no SRA/genome downloads are made by these tests.

### Notes

- The workflow uses `manifest.nextflowVersion = '>=23.04.0'`.
- The default output directory is controlled by `--outdir`.
- Some parameters are derived internally, such as:
  - `--premapping_dedup`
  - `--postmapping_dedup`

  These are toggled indirectly by the corresponding `--skip_*` flags.
Now `example_data` contains everything you need for a complete run from reads to variants, which should take ~10-20 minutes. See the included readme file for instructions.

# Running different parts of the pipeline

The --mode parameter controls the start and end point of the pipeline, allowing you to run only specific parts of it. By default, mode is set to 'map_and_call', and will run the entire mapping and variant calling from beginning to end. Other options are:

  --mode read_qc

This will run only the read quality control part of the pipeline. Takes exactly the same input as the full 'map_and_call' mode.

  --mode preprocess_reads

This will run only the read preprocessing part of the pipeline, including trimming and deduplication of reads. Takes exactly the same input as the full 'map_and_call' mode.

  --mode map_only

This runs read preprocessing, mapping, and BAM/CRAM processing without variant calling or filtering. It takes the same inputs as `map_and_call` and enforces the same behavior as `--skip_variant_calling`, even if that flag is explicitly set to false.

  --mode call_variants

This will run only the variant calling part of the pipeline, starting from existing BAM/CRAM files. With this switched on, the input is simply a list of bam files, one per line, provided via the `--bamfiles` parameter.

  --mode filter_variants

This will run only the variant filtering part of the pipeline, starting from raw VCF files. Input is a single vcf file, provided via the `--vcf` parameter, together with a list of bamfiles used to estimate coverage depths for filtering, provided via the `--bamfiles` parameter.


# Storage considerations and nf-boost

The pipeline has a tendency to generate very large, intermediate files, that are staged in the work directory. If you are working on a system with limited storage availability, I recommend that you try running the pipeline with the [nf-boost cleanup plugin](https://github.com/bentsherman/nf-boost) enabled. This plugin progressively deletes intermediate files as they are not needed by downstream processes, and dramatically reduces storage usage. Below is a comparison of the size of the work directory over the course of the pipeline between one default run and one run with nf-boost enabled. The input data in this case was a small simulated dataset, totalling to ~2.5 Gb. Without nf-boost, the work directory grows to ~10 Gb, i.e., four times the size of the input data, whereas the run with nf-boost peaks at around 180 % of the input data size, and then stabilizes at ~60% of the input data size.

![Storage usage comparison](./figures/work_dir_usage.png)

The big caveat of enabling nf-boost is that this disables the ability to use the -resume function, so if your pipeline fails halfway through, you need to start from scratch (or, if some steps succeeded you might be able to restart the pipeline from a different step using the --mode parameter). Nevertheless, for shared storage systems etc., this function can be very useful and it might be worth sacrificing resumability for reduced storage usage.

## Truncated BAM/CRAM outputs on Lustre

On Arrhenius (Lustre 2.15 client), BAM/CRAM files larger than 4 GiB could be
published to `--outdir` truncated at exactly 4,294,967,296 bytes, without any
error in the logs. The cause is not nf-boost: Java's `Files.copy`, which
Nextflow uses for `copy` publishing, does the copy in the kernel
(`copy_file_range`/`sendfile`). For a file that another node has just written,
that copy stops at the boundary of the first Lustre striping component, which
ends at 4 GiB in the default layout (`lfs getstripe <file>`). Plain read/write
copies (`cp`, `cat`) are not affected. nf-boost makes the damage permanent,
because it deletes the intact work-dir copy once the file has been "published".

`--publish_mode link` is the default, so keep it when the work directory and
`--outdir` are on the same filesystem. Hard links copy no
data, so they cannot be truncated, and nf-boost deleting the work-dir path
leaves the published file intact. To check existing outputs, run
`samtools quickcheck -v <outdir>/02_bamfiles/*.{bam,cram}`.