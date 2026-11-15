# Germline Variant Calling Pipeline

A Bash pipeline for germline short-variant discovery (SNVs and indels) from paired-end WES/WGS FASTQ files on the hg38 reference. It follows the GATK best-practices structure: per-sample GVCFs with HaplotypeCaller, joint genotyping across the cohort, and variant quality score recalibration (VQSR) or hard filtering, followed by splitting the cohort VCF into per-sample VCFs.

For a containerised, parallel version of the same analysis (plus somatic calling), see [ngs-automation-nextflow](https://github.com/bioinfosourabh/ngs-automation-nextflow).

## Workflow

Script: [`Scripts/germline-variant-calling.sh`](Scripts/germline-variant-calling.sh)

**Per sample**

| Step | Tool |
|---|---|
| Read QC and trimming (Phred 30 qualified-base threshold) | `fastp` |
| Alignment with read groups, sorting, indexing | `bwa mem -M`, `samtools sort`, `samtools index` |
| Alignment statistics | `samtools flagstat` |
| Duplicate marking | `gatk MarkDuplicatesSpark` |
| Base quality score recalibration | `gatk BaseRecalibrator`, `gatk ApplyBQSR` (dbSNP and known-indel sites) |
| Variant calling in GVCF mode | `gatk HaplotypeCaller -ERC GVCF` |

**Cohort**

| Step | Tool |
|---|---|
| Merge GVCFs | `gatk CombineGVCFs` |
| Joint genotyping | `gatk GenotypeGVCFs` |
| Filtering, `filter_mode="vqsr"` | `gatk VariantRecalibrator` + `ApplyVQSR` for SNPs (HapMap truth set, optional Omni and 1000G, dbSNP known) and indels (Mills truth set, dbSNP known) |
| Filtering, `filter_mode="hard"` | `gatk SelectVariants` + `VariantFiltration` with the GATK generic thresholds, `MergeVcfs` |
| Per-sample VCFs | `bcftools view -s <sample> --min-ac 1` |

## Requirements

- BWA, samtools, fastp, bcftools, tabix (htslib)
- GATK 4.x and Java 17
- hg38 reference FASTA with BWA and samtools indexes and a sequence dictionary
- dbSNP VCF (indexed) for BQSR; optionally known-indel VCFs
- for VQSR: HapMap SNP and Mills indel resource VCFs (Omni and 1000G SNPs recommended)

Example installation on Ubuntu:

```sh
sudo apt update && sudo apt install -y bwa samtools fastp bcftools tabix openjdk-17-jre-headless
wget https://github.com/broadinstitute/gatk/releases/download/4.6.1.0/gatk-4.6.1.0.zip
unzip gatk-4.6.1.0.zip && sudo mv gatk-4.6.1.0 /opt/gatk
export PATH=/opt/gatk:$PATH
```

[`Pre-requisites/Pre-requisites`](Pre-requisites/Pre-requisites) lists download commands for the reference genome and resource files.

## Configuration

All paths and resources are set in a configuration file, [`config.sh`](config.sh), which the script sources. Copy it, fill in the paths, and pass it with `-c`:

```bash
file_ref="/data/ref/hg38.fa"
known_site="/data/ref/Homo_sapiens_assembly38.dbsnp138.vcf"
known_indels=("/data/ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz")
intervals=""                      # exome/panel BED; empty for WGS
filter_mode="vqsr"                # or "hard"
training_set_snps="/data/ref/hapmap_3.3.hg38.vcf.gz"
training_set_indels="/data/ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
```

Before anything runs, the script checks that the tools are on `PATH`, that the reference has its `.fai`, `.dict` and BWA index, and that every resource VCF exists and is indexed (`.tbi` for `.vcf.gz`, `.idx` for `.vcf`). The VQSR resources are only required with `filter_mode="vqsr"`.

## Input

Paired-end, gzipped FASTQ files in one directory, named `<sample>_1.fastq.gz` and `<sample>_2.fastq.gz`. The sample name is everything before `_1.fastq.gz`, so it may contain underscores. Samples without a `_2` file are skipped with a warning.

## Usage

```sh
bash Scripts/germline-variant-calling.sh -i /path/to/fastq_files -o /path/to/results -c my_config.sh -t 16
```

| Option | Description |
|---|---|
| `-i DIR` | FASTQ directory (required) |
| `-o DIR` | output directory (required) |
| `-c FILE` | configuration file (default: `config.sh` in the repository) |
| `-t N` | threads (default 8) |
| `-s LIST` | comma-separated subset of samples |
| `-n` | dry run: check inputs and list the steps that would run |
| `-f` | force: re-run all steps |

**Resuming.** Each completed step writes a marker in `<outdir>/.steps/<sample>/` (or `.steps/cohort/`). Running the same command again skips completed steps, so an interrupted run continues where it stopped. When a step is re-run, the later steps of that sample are re-run too, and the joint steps re-run when the set of samples changes.

**Failures.** A sample whose step fails is reported (with the end of the step log) and left out of joint genotyping; the other samples continue, and the script exits with status 1 at the end.

## Output

```
<outdir>/
├── filtered_qc_report/   fastp-filtered FASTQ files, HTML and JSON reports
├── Mapsam/               BAMs, flagstat summaries, duplicate metrics, BQSR tables, recalibrated BAMs
├── GVCFs/                <sample>.g.vcf.gz
├── Germline_VCF/         combined.g.vcf.gz, cohort_raw.vcf.gz, cohort_filtered.vcf.gz
├── VQSR/                 recalibration and tranches files (filter_mode="vqsr")
├── Final_VCF/            <sample>_filtered.vcf.gz (+ .tbi): variant sites of each sample, FILTER column kept
├── logs/                 pipeline_<timestamp>.log and one log per sample and step
└── .steps/               completion markers used for resuming
```

## Notes

- VQSR needs enough variants to train its model (roughly 30 or more exomes, or whole genomes). For smaller exome cohorts set `filter_mode="hard"`.
- Per-sample VCFs keep filtered records with their FILTER value; use `bcftools view -f PASS` for PASS-only calls.
- No functional annotation step is included.
- Version 2.0 of the script moved all settings to `config.sh`, added argument parsing, input checks, logging and resumable steps, and fixed the following problems of the earlier version: the VQSR variables (`training_set_snps`, `training_set_indels`, `dir_vqsr`, `dir_annotated`) were used but never defined, the fastp output folder `filtered_qc_report/` was not created, sample names were cut at the first underscore, and the separate `AddOrReplaceReadGroups` step (now part of the BWA read group) re-wrote every BAM.

## License

MIT, see [LICENSE](LICENSE).

## Author

Sourabh Kumar · [bioinfosourabh@gmail.com](mailto:bioinfosourabh@gmail.com) · [bioinfosourabh.netlify.app](https://bioinfosourabh.netlify.app) · ORCID [0009-0009-5840-9830](https://orcid.org/0009-0009-5840-9830)
