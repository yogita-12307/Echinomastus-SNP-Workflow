# Cactus SNP Pipeline (PARAM Shakti)

A reproducible HPC workflow for SNP and small-InDel discovery and functional annotation from a single archived shallow whole-genome sequencing (WGS) run. It was developed on the **PARAM Shakti** supercomputer (National Supercomputing Mission) for the cactus *Echinomastus erectocentrus* var. *erectocentrus* (NCBI SRA run **SRR9698580**, BioProject PRJNA554465), aligned to the *Carnegiea gigantea* reference genome.

The pipeline is one Bash script. It goes from an SRA accession to an annotated variant call set, and it records every parameter and software version.

> **Status:** research code accompanying an unpublished manuscript. See [Citation](#citation).

---

## Contents

| File | Description |
|---|---|
| `cactus_snp_pipeline_paramshakti.sh` | The complete pipeline (SRA download to annotated variants and summary tables) |
| `README.md` | This file |
| `LICENSE` | MIT Licence |

---

## Workflow

```
SRA run ──► FASTQ ──► FastQC / MultiQC ──► fastp trimming ──► FastQC / MultiQC
                                                    │
Reference FASTA + GFF ──► BWA / SAMtools / Picard indexes
                                                    ▼
                          BWA-MEM ──► sorted BAM ──► flagstat / stats / idxstats / coverage
                                                    │
                                    Picard MarkDuplicates (REMOVE_DUPLICATES=true)
                                                    ▼
                          bcftools mpileup | call -mv ──► raw VCF
                                                    ▼
              bcftools filter (sites with QUAL < 30 removed) ──► filtered VCF
                                                    ▼
          bcftools stats / plot-vcfstats        SnpEff build + annotate ──► ANN VCF + tables
                                                    ▼
                               Statistics/manuscript_summary.txt
```

| Step | Tool | Main output |
|---|---|---|
| 1. Download and FASTQ | SRA Toolkit (`prefetch`, `fasterq-dump`) | `Raw_Data/*_1.fastq.gz`, `*_2.fastq.gz` |
| 2. Raw-read QC | FastQC, MultiQC | `QC/`, `MultiQC/multiqc_report.html` |
| 3. Trimming | fastp (default settings) | `Trimmed/*.trim_{1,2}.fastq.gz` |
| 4. Reference | NCBI FTP, BWA, SAMtools, Picard | `Reference/` and index files |
| 5. Alignment | BWA-MEM, SAMtools | `Alignment/*.sorted.bam`, `Statistics/*.flagstat.txt`, `*.stats.txt`, `*.idxstats.txt` |
| 6. Duplicates | Picard MarkDuplicates | `Alignment/*.rmdup.bam` |
| 7. Variant calling | BCFtools | `Variants/*.raw.vcf.gz` |
| 8. Filtering | BCFtools | `Variants/*.filtered.vcf.gz` |
| 9. Statistics | bcftools stats, plot-vcfstats, bedtools | `Statistics/`, `Figures/` |
| 10. Annotation | SnpEff, SnpSift | `SNP_Calling/*.ann.vcf`, `*.annotation.tsv`, impact and effect tables |
| 11. Summary | BCFtools, awk | `Statistics/manuscript_summary.txt` |

---

## Requirements

- Linux with Bash 4 or later and an environment-module system (or the tools on your `PATH`)
-
