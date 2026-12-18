# Alignment Quality Control Results

## Overview

This directory contains alignment quality-control (QC) reports for the whole-genome sequencing (WGS) dataset of *Echinomastus erectocentrus var. erectocentrus*.

The reports were generated using **SAMtools v1.20** from the sorted BAM alignment file for sequencing run **SRR9698580**.

These files summarize read alignment statistics, mapping distribution across reference sequences, and read-pair alignment information.

## Sample Information

| Parameter | Details |
|---|---|
| Sample / SRA accession | SRR9698580 |
| Data type | Whole-genome sequencing (WGS) |
| Alignment file | SRR9698580.sorted.bam |
| QC software | SAMtools v1.20 |

## Files in This Directory

| File | Description |
|---|---|
| `SRR9698580.stats.txt` | Detailed alignment statistics, including total reads, mapped reads, properly paired reads, mismatch information, and sequencing quality. |
| `SRR9698580.idxstats.txt` | Mapping statistics for individual reference sequences, including sequence lengths and mapped/unmapped read counts. |
| `SRR9698580.flagstat.txt` | Summary of alignment statistics, including total alignments, mapped reads, unmapped reads, and properly paired reads. |

## Summary of Alignment Statistics

The following key statistics were obtained from the SAMtools reports:

| Metric | Result |
|---|---:|
| Total primary sequences | 12,527,382 |
| Primary mapped reads | 9,376,306 |
| Primary mapping percentage | 74.85% |
| Properly paired reads | 6,365,410 |
| Properly paired percentage | 50.81% |
| Average read length | 151 bp |
| Average base quality | 38.7 |

*Note: The flagstat report also includes supplementary alignments. Therefore, its total alignment count and overall mapped count differ from the primary-read counts.*

## Software

- SAMtools v1.20

## Purpose

These QC reports provide information about the quality and distribution of sequence alignments against the reference genome. They can be used to assess mapping performance and document the alignment stage of the SNP and InDel discovery workflow.

## Reproducibility

The reports can be generated from the sorted BAM file using:

```bash
samtools stats SRR9698580.sorted.bam > SRR9698580.stats.txt

sam
