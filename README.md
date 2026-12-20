# Cactus SNP Pipeline (PARAM Shakti)

A reproducible HPC workflow for SNP and small-InDel discovery and functional annotation from a single archived shallow whole-genome sequencing (WGS) run. It was developed on the **PARAM Shakti** supercomputer (National Supercomputing Mission) for the cactus *Echinomastus erectocentrus* var. *erectocentrus* (NCBI SRA run **SRR9698580**, BioProject PRJNA554465), aligned to the *Carnegiea gigantea* reference genome.

The pipeline is one Bash script. It goes from an SRA accession to an annotated variant call set, and it records every parameter and software version.

> **Status:** research code accompanying a manuscript in preparation. See [Citation](#citation).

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
              bcftools filter (QUAL < 30 or DP < 10 flagged LOWQUAL) ──► filtered VCF + PASS-only VCF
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
| 8. Filtering | BCFtools | `Variants/*.filtered.vcf.gz`, `*.filtered.pass.vcf.gz` |
| 9. Statistics | bcftools stats, plot-vcfstats, bedtools | `Statistics/`, `Figures/` |
| 10. Annotation | SnpEff, SnpSift | `SNP_Calling/*.ann.vcf`, `*.annotation.tsv`, impact and effect tables |
| 11. Summary | BCFtools, awk | `Statistics/manuscript_summary.txt` |

---

## Requirements

- Linux with Bash 4 or later and an environment-module system (or the tools on your `PATH`)
- SRA Toolkit, FastQC, MultiQC, fastp, BWA, SAMtools, BCFtools (with `plot-vcfstats`), Picard, bedtools, `tabix`, `wget`
- Java 21 or later (SnpEff and SnpSift)
- Python 3 with matplotlib (for `plot-vcfstats`)
- Roughly 16 cores, 64 GB RAM and a few hundred GB of scratch space for one shallow run

Module names differ between clusters. Edit the `MODULES` list near the top of the script to match `module avail` on your system. The script records the versions it actually finds in `Logs/software_versions.txt`.

---

## Quick start

```bash
git clone https://github.com/<your-username>/<repository-name>.git
cd <repository-name>

# Run on the login/interactive node (or inside an allocation)
bash cactus_snp_pipeline_paramshakti.sh              # default sample SRR9698580

# Another paired-end SRA run
bash cactus_snp_pipeline_paramshakti.sh SRRxxxxxxx

# As a SLURM job: remove one '#' from the #SBATCH lines at the top, then
sbatch cactus_snp_pipeline_paramshakti.sh
```

Settings can be overridden from the environment:

```bash
THREADS=32 PROJECT_DIR=/scratch/$USER/cactus SNPEFF_MEM=32g \
  bash cactus_snp_pipeline_paramshakti.sh
```

| Variable | Default | Meaning |
|---|---|---|
| `PROJECT_DIR` | `$HOME/Cactus_SNP_Project` | Where all outputs are written |
| `SOFTWARE_DIR` | `$HOME/software` | Where SRA Toolkit and SnpEff are installed if missing |
| `THREADS` | `16` | CPU threads |
| `SNPEFF_MEM` | `24g` | Java memory for SnpEff |
| `MIN_QUAL`, `MIN_DP` | `30`, `10` | Filter thresholds (sites below either are flagged `LOWQUAL`) |
| `ANNOTATE_PASS_ONLY` | `0` | `1` annotates only `PASS` calls |
| `REF_FASTA_URL`, `REF_GFF_URL` | NCBI FTP paths | Reference sources (check them before use) |
| `WRITE_DEPTH_TSV` | `0` | `1` also writes the large per-site depth file |

Steps whose outputs already exist are skipped, so an interrupted run can be resumed by running the script again.

---

## Output layout

```
Cactus_SNP_Project/
├── Raw_Data/      SRA and FASTQ files
├── QC/            FastQC and fastp reports
├── MultiQC/       aggregated QC report
├── Trimmed/       trimmed reads
├── Reference/     genome FASTA, GFF and indexes
├── Alignment/     sorted and de-duplicated BAM files
├── Variants/      raw, filtered and PASS-only VCFs
├── SNP_Calling/   SnpEff-annotated VCF and annotation tables
├── Statistics/    mapping, depth, variant and impact statistics
├── Figures/       plot-vcfstats figures
├── BED/ CSV/      windows for SNP density and CSV versions of tables
└── Logs/          run log and software_versions.txt
```

---

## Results snapshot (SRR9698580)

These numbers come from the run described in the accompanying manuscript.

| Measure | Value |
|---|---|
| Read pairs (2 × 151 bp) | 6,263,691 |
| Reads mapped | 74.9% |
| Properly paired reads | 50.8% |
| Mean depth | 0.82× |
| Reference covered at ≥ 5× | 3.0% |
| Filtered call set | 533,851 variants (531,103 SNPs; 2,748 small InDels) |

The call set comes from a shallow run aligned to a genome of a different genus, so it should be used with care (see below).

---

## Limitations

- **Low depth.** At a mean depth below 1×, many heterozygous sites are sampled from one allele and called homozygous. Observed heterozygosity is a lower bound.
- **Divergent reference.** Reads were aligned to *Carnegiea gigantea*. Many homozygous-alternate calls are expected to mark fixed differences between the genera, not within-species polymorphism.
- **One individual.** The data support no population-genetic inference.
- **Soft filtering.** `bcftools filter -s` flags low-quality sites and does not remove them. Use `*.filtered.pass.vcf.gz` (or `ANNOTATE_PASS_ONLY=1`) when you need PASS-only calls.
- **Gene models.** The SnpEff database is built with `-noCheckCds -noCheckProtein`, so moderate- and high-impact calls are candidates only and need independent confirmation.

---

## Reproducibility notes

- Mapping and depth statistics are computed on the sorted BAM before duplicate removal. Variant calling uses the de-duplicated BAM.
- `mpileup` runs with BCFtools default settings. No maximum-depth or mapping-quality filter is applied.
- Each run writes a timestamped log and `Logs/software_versions.txt`. Report those versions, not the latest releases, when you cite results.

---

## Data availability

Raw sequence data are public in the NCBI Sequence Read Archive under run **SRR9698580** (experiment SRX6456820, BioSample SAMN12268376, BioProject PRJNA554465). Archived outputs (VCF and SnpEff annotation): `[repository and accession to be added]`.

---

## Citation

If you use this workflow, please cite the accompanying manuscript: `[authors, title, journal, year, DOI]` (to be added after publication). A Zenodo archive of this repository: `[DOI to be added]`.

---

## Licence

Released under the [MIT Licence](LICENSE). Copyright (c) 2026 Preenon Bagchi.

---

## Contact

Preenon Bagchi, `[institution and email to be added]`. Please open a GitHub issue for questions and bug reports.
