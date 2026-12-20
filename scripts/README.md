# Cactus SNP pipeline for PARAM Shakti

A single Bash script that goes from an NCBI SRA run to an annotated SNP and small-InDel call set on an HPC cluster. It was written for one archived shallow whole-genome run of *Echinomastus erectocentrus* var. *erectocentrus* (SRR9698580, BioProject PRJNA554465), aligned to the *Carnegiea gigantea* reference genome.

## Run

```bash
bash cactus_snp_pipeline_paramshakti.sh            # default run: SRR9698580
bash cactus_snp_pipeline_paramshakti.sh SRRxxxxxxx # another paired-end run
sbatch cactus_snp_pipeline_paramshakti.sh          # as a SLURM job (see the #SBATCH lines at the top)
```

Settings (`PROJECT_DIR`, `THREADS`, `MIN_QUAL`, `MIN_DP`, `SNPEFF_MEM`, reference URLs) can be changed from the environment. Steps with existing output are skipped, so an interrupted run can be resumed.

## Requirements

SRA Toolkit, FastQC, MultiQC, fastp, BWA, SAMtools, BCFtools (with `plot-vcfstats`), Picard, bedtools, Java 21 or later (for SnpEff and SnpSift), `wget`, `tabix`. Edit the `MODULES` list at the top of the script to match `module avail` on your cluster.

## Steps

1. SRA download and FASTQ conversion
2. FastQC and MultiQC on raw reads
3. fastp trimming (default settings) and re-QC
4. Reference download and indexing
5. BWA-MEM alignment, sorting, mapping statistics
6. Duplicate removal (Picard MarkDuplicates)
7. BCFtools mpileup and call (`-mv`)
8. Filtering: calls with QUAL < 30 or DP < 10 are flagged `LOWQUAL`; a PASS-only VCF is also written
9. Variant statistics, plots, SNP density
10. SnpEff database build and annotation, annotation tables
11. `Statistics/manuscript_summary.txt` with mapping, depth, Ts/Tv, genotype classes and SnpEff impact classes

## Things to know

- `bcftools filter -s` only **flags** low-quality sites. They remain in `*.filtered.vcf.gz`. Use `*.filtered.pass.vcf.gz` for PASS-only counts, or set `ANNOTATE_PASS_ONLY=1`.
- Mapping and depth statistics are computed on the sorted BAM before duplicate removal; variant calling uses the de-duplicated BAM.
- The versions actually used are written to `Logs/software_versions.txt` on each run. Cite those, not the latest releases.
- Check the reference accession and URLs near the top of the script before use.

## Output layout

```
Raw_Data/ QC/ MultiQC/ Trimmed/ Reference/ Alignment/ Variants/
SNP_Calling/ Statistics/ Figures/ BED/ CSV/ Logs/
```

## Licence 
Licence

Released under the MIT Licence (see LICENSE).

## Citation

If you use this workflow, please cite the associated manuscript: [authors, title, journal, year, DOI].
