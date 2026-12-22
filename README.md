# SameDifference

[![CI](https://github.com/artorias111/SameDifference/actions/workflows/ci.yml/badge.svg)](https://github.com/artorias111/SameDifference/actions/workflows/ci.yml)

Nextflow pipeline (Singularity/Docker compatible) for population genomics with low-coverage whole-genome sequencing.

- Takes paired-end reads from many individuals and a reference genome.
- Gives SFS, F_ST, nucleotide diversity and PCA for the groups you define.
- Works on genotype likelihoods (ANGSD). Does not do hard genotype calls. 
- Flags collapsed paralogs with ngsParalog. (Optional, can be tweaked). 

## Workflow

Two stages, run separately. You pick depth caps and groups between them.

```mermaid
flowchart TB
    subgraph align ["--stage align"]
        reads[/reads/] --> TRIM_READS
        ref[/reference/] --> PREP_REFERENCE
        TRIM_READS --> SEQKIT_STATS
        TRIM_READS --> MAP
        PREP_REFERENCE --> MAP
        MAP --> CLIP_OVERLAP --> INDEX_BAM
        INDEX_BAM --> SAMTOOLS_STATS
        INDEX_BAM --> MOSDEPTH
    end
    subgraph gl ["--stage gl, per group and chromosome"]
        bams[/BAMs and groups/] --> DEPTH_DIST
        bams --> BEAGLE --> PCANGSD
        bams --> SNP_DISCOVERY --> NGSPARALOG --> PARALOG_FILTER
        bams --> SAF
        PARALOG_FILTER -. "if paralog_mask" .-> SAF
        SAF --> REALSFS --> THETAS
        SAF --> THETAS
        SAF --> FST
    end
    INDEX_BAM --> bams
```

| Process | Tool | Does |
|---|---|---|
| `TRIM_READS` | fastp | adapters, poly-G tails, reads under 35 bp |
| `MAP` | bwa-mem2, samtools | map, sort, mark duplicates |
| `CLIP_OVERLAP` | bamUtil | clip overlapping mates so bases aren't counted twice |
| `SEQKIT_STATS`, `SAMTOOLS_STATS`, `MOSDEPTH` | seqkit, samtools, mosdepth | read, mapping and depth QC |
| `DEPTH_DIST` | ANGSD | depth distribution, for picking `max_depth` |
| `SNP_DISCOVERY` | ANGSD | SNPs per paralog group |
| `NGSPARALOG`, `PARALOG_FILTER` | ngsParalog, ANGSD | likelihood ratio per SNP, list of sites to keep |
| `SAF`, `REALSFS` | ANGSD | allele frequency likelihoods, folded SFS |
| `THETAS` | ANGSD | theta estimates and neutrality stats, per chromosome and 50 kb window |
| `FST` | ANGSD | 2D SFS and Hudson F_ST per pair |
| `BEAGLE`, `PCANGSD` | ANGSD, PCAngsd | genotype likelihoods, covariance matrix for PCA |

## Quick start

Needs Nextflow 26.10.0 or newer, and Docker or Singularity.

The test data is simulated: 8 samples in 2 groups, 2 contigs of 100 kb, about 6x. Run from the repo root, in this order. The `gl` test reads the BAMs that `align` makes.

```bash
docker build --platform linux/amd64 -t ngsparalog:4334089 containers/ngsparalog
nextflow run main.nf -profile test,docker --stage align
touch tests/data/test_ref.fa.fai
nextflow run main.nf -profile test,docker --stage gl
bash tests/check_results.sh
```

The `touch` is needed because git doesn't keep timestamps, and ANGSD stops if the `.fai` looks older than the fasta.

CI runs these same steps on every push.

## Usage

Each stage has its own params file. Copy the templates in `params/` and edit them.

### 1. Align

```bash
nextflow run main.nf -profile singularity -params-file params/my_align.yaml
```

`samplesheet` is a csv:

```
sample,fastq_1,fastq_2
fish1,/path/fish1_R1.fastq.gz,/path/fish1_R2.fastq.gz
```

### 2. Genotype likelihoods

```bash
nextflow run main.nf -profile singularity -params-file params/my_gl.yaml
```

`bams` is a csv. A BAM can be in more than one group, one row each. Every BAM needs a `.bai`, and the reference needs a `.fai` that is newer than the fasta.

```
sample,group,bam
fish1,all,/path/fish1.clipped.bam
fish1,species1,/path/fish1.clipped.bam
```

| Param | Default | Meaning |
|---|---|---|
| `ref` | | reference fasta |
| `bams` | | BAM sheet, above |
| `chroms` | | text file, one chromosome per line |
| `max_depth` | | summed depth cap for each group, needed for every group in the sheet |
| `paralog_groups` | | groups to run ngsParalog on, one per species (or population group) |
| `paralog_lr` | `9.55` | likelihood ratio above which a SNP is flagged |
| `paralog_mask` | `true` | drop flagged sites from the SAF step. Set it in the yaml, not on the command line |
| `fst_pairs` | none | pairs of groups for F_ST |
| `pca_group` | `all` | group used for the PCA |
| `outdir` | `results` | output directory |

- Picking `max_depth`: caps are needed to start the stage, so begin with loose ones. Look at `depth/*.depthGlobal`, set the real caps, and rerun with `-resume`.
- `paralog_mask` changes SAF, SFS, thetas and F_ST. The PCA doesn't use the mask.

### Running on a cluster

- The `singularity` profile caps the run at 128 cpus and 512 GB. Change it in `nextflow.config`.
- ngsParalog has no public container. Build it from `containers/ngsparalog/Dockerfile`, and point `withName: 'NGSPARALOG'` in `nextflow.config` to your `.sif`.

## Filters

- Reads: MAPQ 30, base quality 20, unique, properly paired.
- Individuals with data: 75% of the group for SNP discovery and PCA, 50% for SAF.
- SNPs: p < 1e-6. PCA also needs minor allele frequency of at least 0.05.
- No BAQ.
- The SFS is folded, since the reference is used in place of an ancestral sequence.

## Outputs

| Directory | Contents |
|---|---|
| `fastp/`, `seqkit/`, `markdup/`, `clipoverlap/`, `samtools_stats/`, `mosdepth/` | QC |
| `reference/` | reference indexes |
| `bams/` | final BAMs |
| `depth/` | depth distributions |
| `snps/` | SNPs per paralog group |
| `paralog/` | likelihood ratios, flagged sites, sites kept |
| `saf/`, `sfs/` | allele frequency likelihoods, 1D SFS |
| `fst/` | 2D SFS, per-site F_ST, summary per pair |
| `thetas/` | diversity per chromosome and window |
| `beagle/`, `pca/` | genotype likelihoods, covariance matrix, sample order |
| `software_versions.tsv` | tool versions |
