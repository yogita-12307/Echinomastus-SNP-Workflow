#!/usr/bin/env bash
# =============================================================================
# cactus_snp_pipeline_paramshakti.sh
#
# SNP / small-InDel discovery and SnpEff annotation from one archived shallow
# whole-genome sequencing (WGS) run, for the HPC system PARAM Shakti.
#
#   Case study : Echinomastus erectocentrus var. erectocentrus
#                NCBI SRA run SRR9698580 (BioProject PRJNA554465)
#   Reference  : Carnegiea gigantea (assembly Cgig_v2)
#
# Steps
#    1  Project folders and software versions log
#    2  SRA download (prefetch) and conversion to FASTQ (fasterq-dump)
#    3  Raw-read QC (FastQC, MultiQC)
#    4  Adapter / quality trimming (fastp, default settings) and re-QC
#    5  Reference download and indexing (BWA, SAMtools, Picard)
#    6  Alignment (BWA-MEM), sorting, indexing, mapping statistics
#    7  Duplicate removal (Picard MarkDuplicates)
#    8  Variant calling (BCFtools mpileup + call -mv)
#    9  Variant filtering (QUAL < 30 or DP < 10 flagged LOWQUAL) + PASS-only VCF
#   10  Variant statistics and plots (bcftools stats, plot-vcfstats)
#   11  SnpEff database build and annotation, annotation tables
#   12  Summary tables for the manuscript (Ts/Tv, genotype classes, impact classes)
#
# USAGE
#   bash cactus_snp_pipeline_paramshakti.sh [SRA_RUN]        # default SRR9698580
#   sbatch cactus_snp_pipeline_paramshakti.sh                # as a SLURM job
#
# Every setting below can be overridden from the environment, for example:
#   THREADS=32 PROJECT_DIR=/scratch/$USER/cactus bash cactus_snp_pipeline_paramshakti.sh
#
# Steps whose output already exists are skipped, so the script can be re-run
# after an interruption.
#
# BEFORE YOU RUN
#   * Module names differ between clusters. Check them with `module avail` and
#     edit the MODULES list below. Tools that are already on your PATH do not
#     need a module.
#   * SnpEff needs Java 21 or later.
#   * Check REF_FASTA_URL / REF_GFF_URL. If you already have the reference,
#     put it in $PROJECT_DIR/Reference/Carnegiea_gigantea_reference.fa and
#     Carnegiea_gigantea.gff and the download is skipped.
# =============================================================================

## Optional SLURM settings (remove one # to activate; adjust to your allocation)
##SBATCH --job-name=cactus_snp
##SBATCH --nodes=1
##SBATCH --ntasks=1
##SBATCH --cpus-per-task=16
##SBATCH --mem=64G
##SBATCH --time=48:00:00
##SBATCH --output=cactus_snp_%j.out

set -Eeuo pipefail
trap 'echo "ERROR: command failed at line ${LINENO} (exit code $?). Stopping." >&2' ERR

# ------------------------------ CONFIGURATION --------------------------------
SAMPLE="${1:-SRR9698580}"
PROJECT_DIR="${PROJECT_DIR:-$HOME/Cactus_SNP_Project}"
SOFTWARE_DIR="${SOFTWARE_DIR:-$HOME/software}"
THREADS="${THREADS:-16}"
SNPEFF_MEM="${SNPEFF_MEM:-24g}"

# Reference genome (as used in the manuscript; verify the accession and URL)
SNPEFF_DB="Carnegiea_gigantea"
REF_BASE_URL="${REF_BASE_URL:-https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/019/204/675/GCF_019204675.1_Cgig_v2}"
REF_FASTA_URL="${REF_FASTA_URL:-$REF_BASE_URL/GCF_019204675.1_Cgig_v2_genomic.fna.gz}"
REF_GFF_URL="${REF_GFF_URL:-$REF_BASE_URL/GCF_019204675.1_Cgig_v2_genomic.gff.gz}"

# Filtering thresholds (flagged as LOWQUAL when QUAL < MIN_QUAL or DP < MIN_DP)
MIN_QUAL="${MIN_QUAL:-30}"
MIN_DP="${MIN_DP:-10}"

# 1 = annotate only PASS calls; 0 = annotate the full filtered VCF (documented default)
ANNOTATE_PASS_ONLY="${ANNOTATE_PASS_ONLY:-0}"

# Environment modules to load (edit to match `module avail` on PARAM Shakti)
MODULES=(fastqc fastp bwa samtools bcftools picard bedtools java python)

SRATOOLKIT_URL="https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz"
SNPEFF_URL="https://snpeff.blob.core.windows.net/versions/snpEff_latest_core.zip"

# --------------------------------- PATHS -------------------------------------
RAW="$PROJECT_DIR/Raw_Data";      QC="$PROJECT_DIR/QC";           TRIM="$PROJECT_DIR/Trimmed"
REFDIR="$PROJECT_DIR/Reference";  ALN="$PROJECT_DIR/Alignment";   VAR="$PROJECT_DIR/Variants"
SNPC="$PROJECT_DIR/SNP_Calling";  STAT="$PROJECT_DIR/Statistics"; MQC="$PROJECT_DIR/MultiQC"
LOGS="$PROJECT_DIR/Logs";         FIG="$PROJECT_DIR/Figures";     BED="$PROJECT_DIR/BED"
CSV="$PROJECT_DIR/CSV"

REF="$REFDIR/Carnegiea_gigantea_reference.fa"
GFF="$REFDIR/Carnegiea_gigantea.gff"
SNPEFF_DIR="$SOFTWARE_DIR/snpEff"

# ------------------------------- HELPERS -------------------------------------
log()  { printf '\n[%s] %s\n' "$(date '+%F %T')" "$*"; }
warn() { printf '[WARNING] %s\n' "$*" >&2; }
have() { command -v "$1" >/dev/null 2>&1; }
need() { have "$1" || { echo "ERROR: '$1' not found. Load or install it first." >&2; exit 1; }; }

# ------------------------- 1. FOLDERS, LOG, VERSIONS -------------------------
mkdir -p "$RAW" "$QC" "$TRIM" "$REFDIR" "$ALN" "$VAR" "$SNPC" "$STAT" "$MQC" \
         "$LOGS" "$FIG" "$BED" "$CSV" "$SOFTWARE_DIR"
exec > >(tee -a "$LOGS/pipeline_${SAMPLE}_$(date +%Y%m%d_%H%M%S).log") 2>&1
log "Pipeline start: sample=$SAMPLE project=$PROJECT_DIR threads=$THREADS"

# `module` is a shell function that can trip `set -u`, so relax it briefly.
if have module || type module >/dev/null 2>&1; then
  set +u
  for m in "${MODULES[@]}"; do
    module load "$m" 2>/dev/null || warn "module '$m' not available; relying on PATH"
  done
  set -u
fi
export PATH="$PATH:$HOME/.local/bin"

# ------------------ SRA Toolkit (install only if missing) --------------------
if ! have prefetch || ! have fasterq-dump; then
  log "Installing SRA Toolkit into $SOFTWARE_DIR"
  ( cd "$SOFTWARE_DIR" && wget -q "$SRATOOLKIT_URL" && tar -xzf sratoolkit.current-ubuntu64.tar.gz )
  SRABIN="$(ls -d "$SOFTWARE_DIR"/sratoolkit.*/bin | head -n1)"
  export PATH="$PATH:$SRABIN"
  echo "NOTE: run 'vdb-config --interactive' once if prefetch asks for configuration."
fi
for t in prefetch fasterq-dump fastqc fastp bwa samtools bcftools tabix java; do need "$t"; done

log "Recording software versions"
{
  echo "# Software versions used, recorded $(date '+%F %T') on $(hostname)"
  echo "samtools:   $(samtools --version | head -n1)"
  echo "bcftools:   $(bcftools --version | head -n1)"
  echo "bwa:        $(bwa 2>&1 | grep -i '^Version' || true)"
  echo "fastp:      $(fastp --version 2>&1 | head -n1)"
  echo "fastqc:     $(fastqc --version 2>&1 | head -n1)"
  echo "multiqc:    $(multiqc --version 2>&1 | head -n1 || true)"
  echo "sra-tools:  $(fasterq-dump --version 2>&1 | grep -i 'version' | head -n1 || true)"
  echo "picard:     $(picard MarkDuplicates --version 2>&1 | tail -n1 || true)"
  echo "bedtools:   $(bedtools --version 2>&1 | head -n1 || true)"
  echo "java:       $(java -version 2>&1 | head -n1)"
  echo "python:     $(python3 --version 2>&1 || true)"
} > "$LOGS/software_versions.txt"
cat "$LOGS/software_versions.txt"

# ------------------------- 2. DOWNLOAD + FASTQ -------------------------------
R1="$RAW/${SAMPLE}_1.fastq.gz"; R2="$RAW/${SAMPLE}_2.fastq.gz"
if [[ ! -s $R1 || ! -s $R2 ]]; then
  log "Downloading $SAMPLE"
  prefetch -O "$RAW" "$SAMPLE"
  log "Converting to paired FASTQ"
  fasterq-dump "$RAW/$SAMPLE/$SAMPLE.sra" --split-3 -e "$THREADS" -O "$RAW"
  if have pigz; then pigz -p "$THREADS" "$RAW/${SAMPLE}"_*.fastq
  else gzip "$RAW/${SAMPLE}"_*.fastq; fi
fi
gzip -t "$R1"; gzip -t "$R2"
echo "Read pairs: $(( $(zcat "$R1" | wc -l) / 4 ))"

# ------------------------------- 3. RAW QC -----------------------------------
if [[ ! -s $MQC/multiqc_report.html ]]; then
  log "FastQC on raw reads"
  fastqc -t "$THREADS" "$R1" "$R2" -o "$QC"
  if have multiqc || pip install --user multiqc; then
    ( cd "$QC" && multiqc . -o "$MQC" )
  else warn "MultiQC unavailable; skipping aggregate report"; fi
fi

# ------------------------------ 4. TRIMMING ----------------------------------
T1="$TRIM/${SAMPLE}.trim_1.fastq.gz"; T2="$TRIM/${SAMPLE}.trim_2.fastq.gz"
if [[ ! -s $T1 || ! -s $T2 ]]; then
  log "fastp (default settings)"
  fastp -w "$THREADS" -i "$R1" -I "$R2" -o "$T1" -O "$T2" \
        -h "$QC/${SAMPLE}.fastp.html" -j "$QC/${SAMPLE}.fastp.json"
  fastqc -t "$THREADS" "$T1" "$T2" -o "$QC"
  if have multiqc; then ( cd "$QC" && multiqc . -f -o "$MQC" ); fi
fi

# --------------------------- 5. REFERENCE + INDEXES --------------------------
if [[ ! -s $REF ]]; then
  log "Downloading reference genome"
  wget -q -O "$REF.gz" "$REF_FASTA_URL" && gunzip -f "$REF.gz"
fi
if [[ ! -s $GFF ]]; then
  log "Downloading reference annotation"
  wget -q -O "$GFF.gz" "$REF_GFF_URL" && gunzip -f "$GFF.gz"
fi
[[ -s $REF.bwt ]] || { log "bwa index"; bwa index "$REF"; }
[[ -s $REF.fai ]] || samtools faidx "$REF"
DICT="${REF%.fa}.dict"
if [[ ! -s $DICT ]] && have picard; then
  picard CreateSequenceDictionary R="$REF" O="$DICT"
fi

# ----------------------- 6. ALIGNMENT + MAPPING STATS ------------------------
SORTED="$ALN/${SAMPLE}.sorted.bam"
if [[ ! -s $SORTED ]]; then
  log "bwa mem | samtools sort"
  bwa mem -t "$THREADS" "$REF" "$T1" "$T2" \
    | samtools sort -@ "$THREADS" -o "$SORTED" -
  samtools index -@ "$THREADS" "$SORTED"
fi
log "Mapping statistics (on the sorted BAM, before duplicate removal)"
samtools flagstat -@ "$THREADS" "$SORTED" > "$STAT/${SAMPLE}.flagstat.txt"
samtools stats    -@ "$THREADS" "$SORTED" > "$STAT/${SAMPLE}.stats.txt"
samtools idxstats "$SORTED"               > "$STAT/${SAMPLE}.idxstats.txt"
samtools coverage "$SORTED"               > "$STAT/${SAMPLE}.coverage.tsv"
# Per-site depth is large; keep it optional.
if [[ "${WRITE_DEPTH_TSV:-0}" == 1 ]]; then
  samtools depth -a "$SORTED" > "$STAT/${SAMPLE}.depth.tsv"
fi

# ---------------------------- 7. DUPLICATE REMOVAL ---------------------------
RMDUP="$ALN/${SAMPLE}.rmdup.bam"
if [[ ! -s $RMDUP ]]; then
  need picard
  log "Picard MarkDuplicates (REMOVE_DUPLICATES=true)"
  picard MarkDuplicates \
    I="$SORTED" O="$RMDUP" M="$STAT/${SAMPLE}.dup_metrics.txt" REMOVE_DUPLICATES=true
  samtools index -@ "$THREADS" "$RMDUP"
fi

# ----------------------------- 8. VARIANT CALLING ----------------------------
RAWVCF="$VAR/${SAMPLE}.raw.vcf.gz"
if [[ ! -s $RAWVCF ]]; then
  log "bcftools mpileup | call -mv (default mpileup settings)"
  bcftools mpileup -f "$REF" "$RMDUP" -Ou \
    | bcftools call -mv -Oz -o "$RAWVCF"
  tabix -f -p vcf "$RAWVCF"
fi

# ----------------------------- 9. VARIANT FILTERING --------------------------
FILT="$VAR/${SAMPLE}.filtered.vcf.gz"
PASS="$VAR/${SAMPLE}.filtered.pass.vcf.gz"
if [[ ! -s $FILT ]]; then
  log "bcftools filter: flag QUAL<$MIN_QUAL or DP<$MIN_DP as LOWQUAL"
  # NOTE: -s only FLAGS sites in the FILTER column. They stay in the file.
  bcftools filter -s LOWQUAL -e "%QUAL<${MIN_QUAL} || DP<${MIN_DP}" \
    "$RAWVCF" -Oz -o "$FILT"
  tabix -f -p vcf "$FILT"
fi
if [[ ! -s $PASS ]]; then
  bcftools view -f PASS "$FILT" -Oz -o "$PASS"
  tabix -f -p vcf "$PASS"
fi
echo "Records in filtered VCF (all, incl. LOWQUAL-flagged): $(bcftools view -H "$FILT" | wc -l)"
echo "Records with FILTER = PASS:                          $(bcftools view -H "$PASS" | wc -l)"

# --------------------------- 10. VARIANT STATISTICS --------------------------
log "bcftools stats and plots"
bcftools stats "$FILT" > "$STAT/${SAMPLE}.filtered.bcftools.stats"
bcftools stats "$PASS" > "$STAT/${SAMPLE}.pass.bcftools.stats"
grep '^TSTV' "$STAT/${SAMPLE}.filtered.bcftools.stats" > "$STAT/TsTv.tsv" || true
if have plot-vcfstats; then
  plot-vcfstats -p "$FIG/vcfstats" "$STAT/${SAMPLE}.filtered.bcftools.stats" \
    || warn "plot-vcfstats failed (it needs python3 matplotlib); the .stats file is still written"
else warn "plot-vcfstats not found; skipping plots"; fi

bcftools query -f '%CHROM\n' "$FILT" | sort | uniq -c | sort -nr > "$STAT/Chromosome_SNP_Counts.tsv"
bcftools query -f '%DP\n'   "$FILT" > "$STAT/depth_distribution.tsv"
bcftools query -f '%QUAL\n' "$FILT" > "$STAT/quality_distribution.tsv"

if have bedtools; then
  cut -f1,2 "$REF.fai" > "$BED/genome.txt"
  bedtools makewindows -g "$BED/genome.txt" -w 10000 > "$BED/windows10kb.bed"
  bedtools intersect -a "$BED/windows10kb.bed" -b "$FILT" -c > "$STAT/SNP_density_10kb.tsv"
else warn "bedtools not found; skipping SNP density"; fi

# ------------------------------ 11. SnpEff -----------------------------------
if [[ ! -s $SNPEFF_DIR/snpEff.jar ]]; then
  log "Installing SnpEff (latest core release)"
  ( cd "$SOFTWARE_DIR" && wget -q "$SNPEFF_URL" -O snpEff_latest_core.zip && unzip -q -o snpEff_latest_core.zip )
fi
mkdir -p "$SNPEFF_DIR/data/$SNPEFF_DB"
cp -f "$REF" "$SNPEFF_DIR/data/$SNPEFF_DB/sequences.fa"
cp -f "$GFF" "$SNPEFF_DIR/data/$SNPEFF_DB/genes.gff"
grep -q "^${SNPEFF_DB}.genome" "$SNPEFF_DIR/snpEff.config" \
  || echo "${SNPEFF_DB}.genome : Carnegiea gigantea" >> "$SNPEFF_DIR/snpEff.config"

if [[ ! -s $SNPEFF_DIR/data/$SNPEFF_DB/snpEffectPredictor.bin ]]; then
  log "Building SnpEff database"
  ( cd "$SNPEFF_DIR" && java -Xmx"$SNPEFF_MEM" -jar snpEff.jar build \
      -gff3 -noCheckCds -noCheckProtein -v "$SNPEFF_DB" )
fi
echo "SnpEff: $(java -jar "$SNPEFF_DIR/snpEff.jar" -version 2>&1 | tail -n1)" >> "$LOGS/software_versions.txt"

ANN_IN="$FILT"; [[ $ANNOTATE_PASS_ONLY == 1 ]] && ANN_IN="$PASS"
ANN="$SNPC/${SAMPLE}.filtered.ann.vcf"
TSV="$SNPC/${SAMPLE}.filtered.annotation.tsv"
log "SnpEff annotation of $(basename "$ANN_IN")"
( cd "$SNPEFF_DIR" && java -Xmx"$SNPEFF_MEM" -jar snpEff.jar -v \
    -stats "$SNPC/${SAMPLE}.snpEff_summary.html" "$SNPEFF_DB" "$ANN_IN" > "$ANN" )

# Annotation table. Columns: 1 CHROM 2 POS 3 REF 4 ALT 5 QUAL 6 FILTER 7 ALLELE
# 8 EFFECT 9 IMPACT 10 GENE 11 FEATUREID 12 BIOTYPE 13 HGVS_C 14 HGVS_P
( cd "$SNPEFF_DIR" && java -jar SnpSift.jar extractFields "$ANN" \
    CHROM POS REF ALT QUAL FILTER \
    "ANN[*].ALLELE" "ANN[*].EFFECT" "ANN[*].IMPACT" "ANN[*].GENE" \
    "ANN[*].FEATUREID" "ANN[*].BIOTYPE" "ANN[*].HGVS_C" "ANN[*].HGVS_P" > "$TSV" )

grep -P "\tHIGH\t"     "$TSV" > "$SNPC/HIGH_impact_variants.tsv"  || true
grep -P "\tMODERATE\t" "$TSV" > "$SNPC/MODERATE_variants.tsv"     || true
grep -P "\tLOW\t"      "$TSV" > "$SNPC/LOW_variants.tsv"          || true
grep -P "\tMODIFIER\t" "$TSV" > "$SNPC/MODIFIER_variants.tsv"     || true
grep stop_gained       "$TSV" > "$SNPC/stop_gained_genes.tsv"     || true
grep missense_variant  "$TSV" > "$SNPC/missense_variants.tsv"     || true
grep synonymous_variant "$TSV" > "$SNPC/synonymous_variants.tsv"  || true

cut -f8  "$TSV" | grep -v '^#' | sort | uniq -c | sort -nr > "$STAT/variant_effect_summary.tsv"
cut -f9  "$TSV" | grep -v '^#' | sort | uniq -c | sort -nr > "$STAT/Impact_Counts.tsv"
# Column 10 = GENE (the earlier notes used column 11, which is FEATUREID)
cut -f10 "$TSV" | grep -v '^#' | sort | uniq -c | sort -nr > "$STAT/Gene_SNP_Counts.tsv"

for f in variant_effect_summary Gene_SNP_Counts Impact_Counts Chromosome_SNP_Counts SNP_density_10kb; do
  [[ -s $STAT/$f.tsv ]] && tr '\t' ',' < "$STAT/$f.tsv" > "$CSV/$f.csv"
done
tr '\t' ',' < "$TSV" > "$CSV/${SAMPLE}.filtered.annotation.csv"

# ------------------------ 12. MANUSCRIPT SUMMARY -----------------------------
SUMMARY="$STAT/manuscript_summary.txt"
log "Writing $SUMMARY"
summarise_vcf() {   # $1 = label, $2 = VCF
  echo; echo "===== $1 ====="
  echo "Total records: $(bcftools view -H "$2" | wc -l)"
  echo "SNPs:          $(bcftools view -H -v snps   "$2" | wc -l)"
  echo "InDels:        $(bcftools view -H -v indels "$2" | wc -l)"
  echo "-- Ts/Tv (all SNPs)";           bcftools view -v snps "$2" | bcftools stats - | grep '^TSTV'
  echo "-- Ts/Tv (heterozygous SNPs)";  bcftools view -v snps -g het "$2" | bcftools stats - | grep '^TSTV'
  echo "-- Ts/Tv (hom-alt SNPs)";       bcftools view -v snps -g hom "$2" | bcftools stats - | grep '^TSTV'
  echo "-- SNP genotype classes (count, genotype)"
  bcftools view -v snps "$2" | bcftools query -f '[%GT]\n' | sort | uniq -c | sort -k1,1nr
}
{
  echo "Sample: $SAMPLE    generated: $(date '+%F %T')"
  echo; echo "===== MAPPING (samtools flagstat) ====="; cat "$STAT/${SAMPLE}.flagstat.txt"
  echo; echo "===== DEPTH ====="
  L=$(awk '$1!="*"{s+=$2} END{print s}' "$STAT/${SAMPLE}.idxstats.txt")
  B=$(grep '^SN' "$STAT/${SAMPLE}.stats.txt" | grep 'bases mapped (cigar)' | cut -f3)
  echo "Reference length (bp): $L"
  echo "Mean depth (bases mapped (cigar) / reference length): $(awk -v b="$B" -v l="$L" 'BEGIN{printf "%.3f", b/l}')"
  grep '^COV' "$STAT/${SAMPLE}.stats.txt" | awk -v l="$L" \
    '{c=$4; a=$3; t1+=c; if(a>=5)t5+=c; if(a>=10)t10+=c}
     END{printf "Breadth >=1x: %.2f%%  >=5x: %.2f%%  >=10x: %.2f%%\n",100*t1/l,100*t5/l,100*t10/l}'
  summarise_vcf "ALL FILTERED CALLS (incl. LOWQUAL-flagged)" "$FILT"
  summarise_vcf "PASS CALLS ONLY"                           "$PASS"
  echo; echo "===== SnpEff IMPACT CLASSES (all ANN entries of the annotated VCF) ====="
  bcftools query -f '%INFO/ANN\n' "$ANN" | tr ',' '\n' \
    | awk -F'|' 'NF>2{c[$3]++; t++} END{for(k in c) printf "%s\t%d\t%.2f%%\n",k,c[k],100*c[k]/t; printf "TOTAL\t%d\n",t}' \
    | sort -k2,2nr
} > "$SUMMARY"

log "Done. Key outputs:"
echo "  $FILT  and  $PASS"
echo "  $ANN"
echo "  $SUMMARY   (numbers for the manuscript)"
echo "  $LOGS/software_versions.txt"
