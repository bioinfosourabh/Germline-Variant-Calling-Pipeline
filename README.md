# Germline Variant Calling Pipeline

A Bash pipeline for germline short-variant discovery (SNVs and indels) from paired-end WES/WGS FASTQ files on the hg38 reference. It follows the GATK best-practices structure: per-sample GVCFs with HaplotypeCaller, joint genotyping across the cohort, and variant quality score recalibration (VQSR), followed by splitting the cohort VCF into per-sample VCFs.

## Workflow

Script: [`Scripts/germiline-variant-calling.sh`](Scripts/germiline-variant-calling.sh)

**Per sample**

| Step | Tool |
|---|---|
| Read QC and trimming (Phred 30 qualified-base threshold) | `fastp` |
| Alignment and sorting | `bwa mem -M` with read groups, `samtools sort` |
| Alignment statistics | `samtools flagstat` |
| Read-group assignment | `gatk AddOrReplaceReadGroups` |
| Duplicate marking | `gatk MarkDuplicatesSpark` |
| Base quality score recalibration | `gatk BaseRecalibrator`, `gatk ApplyBQSR` (dbSNP known sites) |
| Variant calling in GVCF mode | `gatk HaplotypeCaller -ERC GVCF` |

**Cohort**

| Step | Tool |
|---|---|
| Merge GVCFs | `gatk CombineGVCFs` |
| Joint genotyping | `gatk GenotypeGVCFs` |
| SNP recalibration (HapMap training set) | `gatk VariantRecalibrator`, `gatk ApplyVQSR` (99.0% truth sensitivity) |
| Indel recalibration (Mills training set) | `gatk VariantRecalibrator`, `gatk ApplyVQSR` (99.0% truth sensitivity) |
| Per-sample VCFs | `bcftools view -s <sample>` |

## Requirements

- BWA, samtools, fastp, bcftools
- GATK 4.x
- hg38 reference FASTA with BWA and samtools indexes and a sequence dictionary
- dbSNP VCF (indexed) for BQSR
- HapMap SNP and Mills indel resource VCFs for VQSR

Example installation on Ubuntu:

```sh
sudo apt update && sudo apt install -y bwa samtools fastp bcftools
wget https://github.com/broadinstitute/gatk/releases/download/4.2.6.1/gatk-4.2.6.1.zip
unzip gatk-4.2.6.1.zip && mv gatk-4.2.6.1 /opt/gatk
export PATH=/opt/gatk:$PATH
```

[`Pre-requisites/Pre-requisites`](Pre-requisites/Pre-requisites) lists download commands for the reference genome and resource files.

## Configuration

Edit the variables at the top of the script. `file_ref` and `known_site` are defined there already. The VQSR and splitting steps also use the following variables, which are **not** defined in the script and must be added before running:

```bash
training_set_snps="/path/to/hapmap_3.3.hg38.vcf.gz"
training_set_indels="/path/to/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
dir_vqsr="$inputDir/VQSR"
dir_annotated="$inputDir/Final_VCF"
mkdir -p "$dir_fastp" "$dir_vqsr" "$dir_annotated"
```

The `mkdir` line is needed because the script creates `Mapsam/`, `Germline_VCF/` and `GVCFs/` but not the fastp output folder.

## Input

Paired-end, gzipped FASTQ files in one directory, named `<sample>_1.fastq.gz` and `<sample>_2.fastq.gz`. The sample name is taken as the text before the first underscore, so sample names must not contain underscores.

## Usage

The script works on the **current working directory**:

```sh
cd /path/to/fastq_files
bash /path/to/germiline-variant-calling.sh
```

## Output

```
filtered_qc_report/          fastp-filtered FASTQ files and HTML reports
Mapsam/                      BAMs, flagstat summaries, BQSR tables, recalibrated BAMs
GVCFs/                       <sample>.g.vcf.gz
Germline_VCF/                combined.g.vcf.gz, cohort_raw.vcf.gz, cohort_vqsr.vcf.gz
$dir_vqsr                    VQSR recalibration and tranches files, SNP-recalibrated VCF
$dir_annotated               <sample>_filtered.vcf.gz (per-sample VCFs split from the cohort VCF)
log_<timestamp>.txt, terminal_log_<timestamp>.txt
```

## Notes

- The script continues past errors (`set +e`); check the logs after each run.
- VQSR needs enough variants to train its model; for small exome cohorts, hard filtering may be more appropriate.
- No functional annotation step is included.

## License

MIT, see [LICENSE](LICENSE).

## Author

Sourabh Kumar · [bioinfosourabh@gmail.com](mailto:bioinfosourabh@gmail.com) · [bioinfosourabh.netlify.app](https://bioinfosourabh.netlify.app) · ORCID [0009-0009-5840-9830](https://orcid.org/0009-0009-5840-9830)
