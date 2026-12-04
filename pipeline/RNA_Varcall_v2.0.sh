#!/usr/bin/env bash
set -Eeuo pipefail
ok=1  # init success flag for nounset safety
trap 'echo "[FATAL] Line $LINENO: last command: $BASH_COMMAND" >&2' ERR
### Conda Installation:
# conda env create -f environment.yml
## Debug mode:
# TERM=dumb ./RNA_Varcall_v2.0.sh #2>&1 \
#  | stdbuf -oL -eL tr -d '\r' \
#  | tee run.log
#
## Resume after STAR (reuse your existing STAR index and BAMs):
# RESUME_AFTER_STAR=1 bash RNA_Varcall_v2.0.sh
#
### ------------------ USER CONFIG ------------------
# Input FASTQs
# Prefer a samplesheet (CSV: sample,r1,r2). Override path with SAMPLESHEET=/path/to.csv
SAMPLESHEET="${SAMPLESHEET:-samplesheet.csv}"

if [[ -f "$SAMPLESHEET" ]]; then
  echo "[INFO] Loading samples from $SAMPLESHEET"
  declare -a SAMPLES=()
  declare -a R1s=()
  declare -a R2s=()
  while IFS=, read -r sample r1 r2; do
    # skip header, blanks, comments
    [[ -z "${sample// }" ]] && continue
    [[ "${sample,,}" == "sample" ]] && continue
    [[ "${sample:0:1}" == "#" ]] && continue
    # trim quotes and spaces
    sample="${sample%\"}"; sample="${sample#\"}"; sample="$(echo "$sample" | sed 's/^[ \t]*//;s/[ \t]*$//')"
    r1="${r1%\"}"; r1="${r1#\"}"; r1="$(echo "$r1" | sed 's/^[ \t]*//;s/[ \t]*$//')"
    r2="${r2%\"}"; r2="${r2#\"}"; r2="$(echo "$r2" | sed 's/^[ \t]*//;s/[ \t]*$//')"
    SAMPLES+=("$sample"); R1s+=("$r1"); R2s+=("$r2")
  done < "$SAMPLESHEET"

    # Use all samples from the samplesheet as-is (no name enforcement/reorder)
  if [[ ${#SAMPLES[@]} -lt 1 ]]; then
    echo "[ERROR] No samples found in $SAMPLESHEET (expect CSV: sample,r1,r2)." >&2
    exit 1
  fi
else
  echo "[ERROR] No samplesheet.csv provided; set SAMPLESHEET=/path/to/samplesheet.csv" >&2
  exit 1
fi

# Reference
REF_FASTA="ToxoDB-67_TgondiiGT1_Genome.fasta"
REF_GTF="ToxoDB-67_TgondiiGT1_gffread.gtf"
SNPEFF_GENOME_KEY="TgondiiGT1_ToxoDB67"

# Threads and perf
THREADS=${THREADS:-80}
JOBS=${JOBS:-8}                  # parallel alignments to launch
STAR_THREADS=$(( THREADS / JOBS ))
# Cap JOBS to number of samples; ensure STAR_THREADS>=1
(( JOBS > ${#SAMPLES[@]} )) && JOBS=${#SAMPLES[@]}
(( STAR_THREADS < 1 )) && STAR_THREADS=1
# Optional: autoscale samtools sort memory per thread if MEM_GB is set
if [[ -n "${MEM_GB:-}" ]]; then
  per_thr_bytes=$(( (MEM_GB * 1073741824 * 8 / 10) / (JOBS * STAR_THREADS) ))
  per_thr_mb=$(( per_thr_bytes / 1048576 ))
  (( per_thr_mb < 256 )) && per_thr_mb=256
  SORT_MEM="${per_thr_mb}M"
fi
SORT_MEM=${SORT_MEM:-2G}
SPARK_DUP=${SPARK_DUP:-0}        # 0 = Picard MarkDuplicates; 1 = Spark (needs cores/RAM)
PLOIDY=1                         # haploid T. gondii
TMPROOT="${TMPROOT:-rna_varcall_tgondii/tmp_shm}"

# Paths (use conda env in PATH)
CONDA_PREFIX="${CONDA_PREFIX:-}"
## snpEff/SnpSift robust jar discovery (respects user overrides)
: "${SNPEFF_JAR:=$(compgen -G "${CONDA_PREFIX}/share/snpeff-*/snpEff.jar" | sort -V | tail -n1)}"
: "${SNPSIFT_JAR:=$(compgen -G "${CONDA_PREFIX}/share/snpsift-*/SnpSift.jar" | sort -V | tail -n1)}"
if [[ -z "$SNPEFF_JAR" || ! -s "$SNPEFF_JAR" ]]; then
  echo "[ERROR] snpEff.jar not found under ${CONDA_PREFIX}/share/snpeff-*/" >&2; exit 1;
fi
if [[ -z "$SNPSIFT_JAR" || ! -s "$SNPSIFT_JAR" ]]; then
  echo "[ERROR] SnpSift.jar not found under ${CONDA_PREFIX}/share/snpsift-*/" >&2; exit 1;
fi
SNPEFF_DIR="$(dirname "$SNPEFF_JAR")"
SNPEFF_CONF="${SNPEFF_DIR}/snpEff.config"
SNPEFF_DATA_DIR="${SNPEFF_DIR}/data/${SNPEFF_GENOME_KEY}"
SNPEFF_EXTRA_FLAGS=""

WORKDIR="rna_varcall_tgondii"
LOGDIR="$WORKDIR/logs"
ALNDIR="$WORKDIR/align"
GATKDIR="$WORKDIR/gatk"
REPDIR="$WORKDIR/report"
STAR_INDEX="$WORKDIR/star_index_GT1"

mkdir -p "$LOGDIR" "$ALNDIR" "$GATKDIR" "$REPDIR" "$TMPROOT"

# -------- Progress dashboard (TUI) --------
PROG_BAR_W=${PROG_BAR_W:-26}
SAMPLE_STEP_MAX=5   # STAR, SORT, DUP, SPLIT, HC
GLOBAL_STEP_MAX=9   # INDEX, COMBINE, FILTER, SNPEFF, SNPSIFT, REPORT

progress_file_sample() { echo "$LOGDIR/.prog_${1}.txt"; }
progress_file_global() { echo "$LOGDIR/.prog__GLOBAL.txt"; }

progress_mark_sample() {  # sample idx label
  printf "%s|%s|%s\n" "$2" "$3" "$(date +%H:%M:%S)" > "$(progress_file_sample "$1")"
}
progress_mark_global() {  # idx label
  printf "%s|%s|%s\n" "$1" "$2" "$(date +%H:%M:%S)" > "$(progress_file_global)"
}

progress_draw_line() {  # title idx max label
  local title="$1" idx="$2" max="$3" label="$4"
  (( idx<0 )) && idx=0
  (( idx>max )) && idx=max
  local filled=$(( (idx*PROG_BAR_W)/max ))
  local empty=$(( PROG_BAR_W - filled ))
  printf "%-13s [" "$title"
  printf '%0.s#' $(seq 1 $filled)
  printf '%0.s.' $(seq 1 $empty)
  printf "] (%d/%d) %s\n" "$idx" "$max" "$label"
}

# Additional: per-sample check boxes row (green box with red check for completed steps)

# Human-readable names for each per-sample step (must match SAMPLE_STEP_MAX order)
TASK_NAMES=("STAR align" "samtools sort+index" "mark duplicates" "SplitNCigarReads" "HaplotypeCaller (gVCF)")
GLOBAL_TASK_NAMES=("INDEX" "COMBINE" "gatk VariantFiltration" "gatk SelectVariants" "variant Filter" "ANNOTATE (snpEff)" "Annotate PASS calls" "SNPSIFT" "REPORT")

progress_draw_boxes() {  # idx max
  local idx="$1" max="$2"
  local RESET=$'\033[0m'
  local FGRED=$'\033[31m'
  local BGGRN=$'\033[42m'
  local DIM=$'\033[2m'
  local i
  printf "%-13s " ""
  for ((i=1;i<=max;i++)); do
    if (( i <= idx )); then
      printf "${BGGRN}[${FGRED}✓${RESET}${BGGRN}]${RESET} %s  " "${TASK_NAMES[$((i-1))]}"
    else
      printf "${DIM}[ ]${RESET} %s  " "${TASK_NAMES[$((i-1))]}"
    fi
  done
  printf "\n"
}
progress_draw_global_boxes() {  # idx max
  local idx="$1" max="$2"
  local RESET=$'\033[0m'
  local FGRED=$'\033[31m'
  local BGGRN=$'\033[42m'
  local DIM=$'\033[2m'
  local i
  printf "%-13s " ""
  for ((i=1;i<=max;i++)); do
    if (( i <= idx )); then
      printf "${BGGRN}[${FGRED}✓${RESET}${BGGRN}]${RESET} %s  " "${GLOBAL_TASK_NAMES[$((i-1))]}"
    else
      printf "${DIM}[ ]${RESET} %s  " "${GLOBAL_TASK_NAMES[$((i-1))]}"
    fi
  done
  printf "\n"
}

progress_dashboard() {
  tput civis 2>/dev/null || true
  trap 'tput cnorm 2>/dev/null || true' EXIT
  while :; do
    printf "\033[H\033[2J"
    echo "== RNA-seq SNV Pipeline Progress =="
    if [[ -f "$(progress_file_global)" ]]; then IFS='|' read -r gi glab gts < "$(progress_file_global)"; else gi=0; glab=""; fi
    progress_draw_line "GLOBAL" "${gi:-0}" "$GLOBAL_STEP_MAX" "${glab:-}"
    progress_draw_global_boxes "${gi:-0}" "$GLOBAL_STEP_MAX"
    echo "------------------------------------"
    for s in "${SAMPLES[@]}"; do
      pf="$(progress_file_sample "$s")"
      if [[ -f "$pf" ]]; then IFS='|' read -r si slab sts < "$pf"; else si=0; slab=""; fi
      progress_draw_line "$s" "${si:-0}" "$SAMPLE_STEP_MAX" "${slab:-}"
      progress_draw_boxes "${si:-0}" "$SAMPLE_STEP_MAX"
    done
    [[ -f "$LOGDIR/.progress_done" ]] && break
    sleep 0.5
  done
  echo "------------------------------------"
  echo "All tasks finished."
  tput cnorm 2>/dev/null || true
}
# -------- End: Progress dashboard --------
echo "[START] $(date)"
START_TS=$(date +%s)
echo "[INFO] TMPROOT: $TMPROOT"

# Clean env for Java tools (avoid weird LD_LIBRARY_PATH issues)
CLEAN_ENV=(env -i PATH="${CONDA_PREFIX:+$CONDA_PREFIX/bin:}/usr/bin:/bin" JAVA_HOME="${CONDA_PREFIX}" LC_ALL=C LANG=C)

### ------------------ HELPERS ------------------
need() { command -v "$1" >/dev/null 2>&1 || { echo "[ERROR] need $1" >&2; exit 1; }; }

have_pigz() { command -v pigz >/dev/null 2>&1 && echo 1 || echo 0; }
decompress_cmd() {
  if [[ $(have_pigz) -eq 1 ]]; then
    # pigz uses threads ~ STAR_THREADS
    echo "pigz -dc -p ${STAR_THREADS}"
  else
    echo "zcat"
  fi
}

get_readlen(){
  local fq="$1" dc seq
  dc=$(decompress_cmd)
  { IFS= read -r _; IFS= read -r seq; } < <($dc "$fq")
  echo "${#seq}"
}

### ------------------ CHECKS ------------------
echo "[INFO] Java: $(java -version 2>&1 | head -n1)"
echo "[INFO] Checking tools..."
for t in STAR gatk samtools bgzip tabix bcftools java awk; do need "$t"; done

for f in "${R1s[@]}" "${R2s[@]}" "$REF_FASTA" "$REF_GTF"; do
  [[ -f $f ]] || { echo "[ERROR] Missing input: $f" >&2; exit 1; }
done

# Read length → sjdbOverhang
READLEN="$(get_readlen "${R1s[0]}")"
[[ -n "${READLEN:-}" && "$READLEN" -gt 1 ]] || { echo "[ERROR] Could not infer read length." >&2; exit 1; }
SJDB_OVERHANG=$(( READLEN - 1 ))
echo "[INFO] Readlen≈${READLEN} → sjdbOverhang=${SJDB_OVERHANG}"

# Build STAR index if missing
if [[ ! -f "$STAR_INDEX/genomeParameters.txt" ]]; then
  echo "[INFO] Building STAR index..."
  STAR --runThreadN "$THREADS" \
       --runMode genomeGenerate \
       --genomeDir "$STAR_INDEX" \
       --genomeFastaFiles "$REF_FASTA" \
       --sjdbGTFfile "$REF_GTF" \
       --sjdbOverhang "$SJDB_OVERHANG" \
       --genomeSAindexNbases 11
else
  echo "[INFO] STAR index exists → $STAR_INDEX"
fi

progress_mark_global 1 "STAR index"

# Reference indexes required by GATK
[[ -f "${REF_FASTA}.fai" ]] || samtools faidx "$REF_FASTA"
REF_DIR="$(dirname "$(readlink -f "$REF_FASTA")")"
REF_STEM="$(basename "$REF_FASTA" .fasta | sed 's/\.fa$//')"
REF_DICT="$REF_DIR/${REF_STEM}.dict"
[[ -f "$REF_DICT" ]] || "${CLEAN_ENV[@]}" gatk CreateSequenceDictionary -R "$REF_FASTA" -O "$REF_DICT" >/dev/null

# snpEff genome stanza (if missing)
if ! grep -q "^${SNPEFF_GENOME_KEY}\\.genome=" "$SNPEFF_CONF"; then
  echo "[INFO] Adding ${SNPEFF_GENOME_KEY} to snpEff.config"
  echo "${SNPEFF_GENOME_KEY}.genome: Toxoplasma_gondii_GT1_ToxoDB67" >> "$SNPEFF_CONF"
fi
[[ -d "$SNPEFF_DATA_DIR" ]] || mkdir -p "$SNPEFF_DATA_DIR"

# Thread/pigz summary
echo "[INFO] THREADS=${THREADS}, JOBS=${JOBS}, STAR_THREADS=${STAR_THREADS}, SORT_MEM=${SORT_MEM}, SPARK_DUP=${SPARK_DUP}, PIGZ=$(have_pigz)"

( progress_dashboard ) & PROG_DASH_PID=$!
### ------------------ 1) ALIGN + PREP (per-sample) ------------------
# --- BEGIN: semaphore-based per-sample parallel launcher (extra safe) ---
# Limit concurrency with a FIFO semaphore (portable; no wait -n / jobs)
: "${JOBS:=1}"
(( JOBS > ${#SAMPLES[@]} )) && JOBS=${#SAMPLES[@]}

_sema_fifo="${TMPROOT}/.sema.$$"
rm -f "$_sema_fifo" || true
mkfifo "$_sema_fifo"
exec 3<>"$_sema_fifo"
rm -f "$_sema_fifo" || true
for ((t=0; t<JOBS; t++)); do printf '%s\n' . >&3; done

pids=()
for i in "${!SAMPLES[@]}"; do
  # Acquire a token
  IFS= read -r -u 3 _
  SAMPLE="${SAMPLES[$i]}"
  R1="${R1s[$i]}"
  R2="${R2s[$i]}"
  PREFIX="${ALNDIR}/${SAMPLE}"
(
    set -Eeuo pipefail
    trap 'printf "%s
" . >&3' EXIT
    LOG="$LOGDIR/${SAMPLE}.log"
    exec > >(tee -a "$LOG") 2>&1
    echo "[INFO] >>> $SAMPLE (PID $$)"

    TMPD="$TMPROOT/${SAMPLE}"
    rm -rf "${TMPD}_STARtmp" || true
    mkdir -p "$TMPD"

    RDCMD=( $(decompress_cmd) )

    # STAR (unsorted BAM → samtools sort; keeps STAR memory low and lets samtools sort)
        # --- STAR alignment (with resume support) ---
    if [[ "${RESUME_AFTER_STAR:-0}" -eq 1 ]]; then
      if [[ -s "${ALNDIR}/${SAMPLE}.star.sorted.bam" ]]; then
        echo "[RESUME] ${SAMPLE}: using existing ${ALNDIR}/${SAMPLE}.star.sorted.bam"
      elif [[ -s "${ALNDIR}/${SAMPLE}.Aligned.out.bam" ]]; then
        echo "[RESUME] ${SAMPLE}: found ${ALNDIR}/${SAMPLE}.Aligned.out.bam → sorting/indexing"
        samtools sort -@ "${STAR_THREADS}" -m "${SORT_MEM}" -o "${ALNDIR}/${SAMPLE}.star.sorted.bam" "${ALNDIR}/${SAMPLE}.Aligned.out.bam"
        samtools index -@ 4 "${ALNDIR}/${SAMPLE}.star.sorted.bam"
        progress_mark_sample "$SAMPLE" 2 "samtools sort+index"
        rm -f "${ALNDIR}/${SAMPLE}.Aligned.out.bam"
      else
        echo "[RESUME] ${SAMPLE}: no aligned BAMs found; running STAR"
        STAR --runThreadN "${STAR_THREADS}" --genomeDir "${STAR_INDEX}" --readFilesIn "${R1}" "${R2}" --readFilesCommand "${RDCMD[@]}" --twopassMode Basic --outSAMtype BAM Unsorted --alignIntronMax 5000 --sjdbGTFfile "${REF_GTF}" --outSAMattrRGline ID:${SAMPLE} LB:lib1 PL:ILLUMINA PU:unit1 SM:${SAMPLE} --outTmpDir "${TMPD}_STARtmp" --outFileNamePrefix "${PREFIX}."
        progress_mark_sample "$SAMPLE" 1 "STAR complete"
        samtools sort -@ "${STAR_THREADS}" -m "${SORT_MEM}" -o "${ALNDIR}/${SAMPLE}.star.sorted.bam" "${ALNDIR}/${SAMPLE}.Aligned.out.bam"
        samtools index -@ 4 "${ALNDIR}/${SAMPLE}.star.sorted.bam"
        progress_mark_sample "$SAMPLE" 2 "samtools sort+index"
        rm -f "${ALNDIR}/${SAMPLE}.Aligned.out.bam"
      fi
    else
      STAR --runThreadN "${STAR_THREADS}" --genomeDir "${STAR_INDEX}" --readFilesIn "${R1}" "${R2}" --readFilesCommand "${RDCMD[@]}" --twopassMode Basic --outSAMtype BAM Unsorted --alignIntronMax 5000 --sjdbGTFfile "${REF_GTF}" --outSAMattrRGline ID:${SAMPLE} LB:lib1 PL:ILLUMINA PU:unit1 SM:${SAMPLE} --outTmpDir "${TMPD}_STARtmp" --outFileNamePrefix "${PREFIX}."
      progress_mark_sample "$SAMPLE" 1 "STAR complete"
      samtools sort -@ "${STAR_THREADS}" -m "${SORT_MEM}" -o "${ALNDIR}/${SAMPLE}.star.sorted.bam" "${ALNDIR}/${SAMPLE}.Aligned.out.bam"
      samtools index -@ 4 "${ALNDIR}/${SAMPLE}.star.sorted.bam"
      progress_mark_sample "$SAMPLE" 2 "samtools sort+index"
      rm -f "${ALNDIR}/${SAMPLE}.Aligned.out.bam"
    fi
    rm -f "${ALNDIR}/${SAMPLE}.Aligned.out.bam"

    # duplicates (Picard or Spark)
    if [[ "${SPARK_DUP}" -eq 1 ]]; then
      "${CLEAN_ENV[@]}" gatk --java-options "-Xms1g -Xmx6g" MarkDuplicatesSpark \
        -I "${ALNDIR}/${SAMPLE}.star.sorted.bam" \
        -O "${GATKDIR}/${SAMPLE}.dedup.bam" \
        --tmp-dir "${TMPD}"
      samtools index -@ 4 "${GATKDIR}/${SAMPLE}.dedup.bam"
      mv -f "${ALNDIR}/${SAMPLE}.star.sorted.bam" "${ALNDIR}/${SAMPLE}.star.sorted.bam.bak" || true
    else
      "${CLEAN_ENV[@]}" gatk --java-options "-Xms1g -Xmx6g" MarkDuplicates \
        -I "${ALNDIR}/${SAMPLE}.star.sorted.bam" \
        -O "${GATKDIR}/${SAMPLE}.dedup.bam" \
        -M "${GATKDIR}/${SAMPLE}.dedup.metrics.txt" \
        --CREATE_INDEX true \
        --TMP_DIR "${TMPD}"
    fi

    # SplitNCigarReads
    progress_mark_sample "$SAMPLE" 3 "mark duplicates"
    "${CLEAN_ENV[@]}" gatk --java-options "-Xms1g -Xmx6g" SplitNCigarReads \
      -R "${REF_FASTA}" \
      -I "${GATKDIR}/${SAMPLE}.dedup.bam" \
      -O "${GATKDIR}/${SAMPLE}.split.bam"


    progress_mark_sample "$SAMPLE" 4 "SplitNCigarReads"
    # HaplotypeCaller → gVCF (haploid)
    "${CLEAN_ENV[@]}" gatk --java-options "-Xms2g -Xmx8g" HaplotypeCaller \
      -R "${REF_FASTA}" \
      -I "${GATKDIR}/${SAMPLE}.split.bam" \
      -O "${GATKDIR}/${SAMPLE}.g.vcf.gz" \
      -ERC GVCF \
      --sample-ploidy "${PLOIDY}" \
      --native-pair-hmm-threads "${STAR_THREADS}" \
      --dont-use-soft-clipped-bases true


    progress_mark_sample "$SAMPLE" 5 "HaplotypeCaller (gVCF)"
    echo "[OK] $SAMPLE finished"
  ) & pid=$!
  # Return token only after the sample actually finishes; propagate exit
  echo "[LAUNCH] $(date +%H:%M:%S) ${SAMPLE} pid=$pid"
  pids+=( "$pid" )
done

# Wait for all samples
fail=0
for pid in "${pids[@]}"; do
  if ! wait "$pid"; then fail=1; fi
done
# Close semaphore
exec 3>&- 3<&-
(( fail == 0 )) || { echo "[ERROR] One or more samples failed. See per-sample logs in ${LOGDIR}"; exit 1; }
# --- END: semaphore-based per-sample parallel launcher (extra safe) ---

if [[ $ok -ne 1 ]]; then
  echo "[ERROR] One or more samples failed. See per-sample logs in $LOGDIR" >&2
  exit 1
fi

### ------------------ 2) JOINT GENOTYPING ------------------
# GenomicsDB or CombineGVCFs → GenotypeGVCFs
gvcfs=()
for s in "${SAMPLES[@]}"; do
  gvcfs+=( "-V" "${GATKDIR}/${s}.g.vcf.gz" )
done

# Plain Combine + Genotype (small cohort)
"${CLEAN_ENV[@]}" gatk --java-options "-Xms2g -Xmx8g" CombineGVCFs \
  -R "${REF_FASTA}" \
  "${gvcfs[@]}" \
  -O "${GATKDIR}/cohort.g.vcf.gz"

"${CLEAN_ENV[@]}" gatk --java-options "-Xms2g -Xmx8g" GenotypeGVCFs \
  -R "${REF_FASTA}" \
  -V "${GATKDIR}/cohort.g.vcf.gz" \
  -O "${GATKDIR}/combined.raw.vcf.gz"

progress_mark_global 2 "CombineGVCFs"
tabix -f "${GATKDIR}/combined.raw.vcf.gz" || true

### ------------------ 3) HARD FILTER (RNA-friendly, no MQRankSum) ------------------
"${CLEAN_ENV[@]}" gatk VariantFiltration \
  -V "${GATKDIR}/combined.raw.vcf.gz" \
  --filter-expression 'QD < 1.0 || FS > 60.0 || SOR > 4.0 || ReadPosRankSum < -12.5' \
  --filter-name rna_hard \
  -O "${GATKDIR}/combined.filt.vcf.gz"
progress_mark_global 3 "gatk VariantFiltration"


"${CLEAN_ENV[@]}" gatk SelectVariants \
  -V "${GATKDIR}/combined.filt.vcf.gz" \
  --exclude-filtered true \
  -O "${GATKDIR}/combined.pass.vcf.gz"
progress_mark_global 4 "gatk SelectVariants"

progress_mark_global 5 "variant Filter"
tabix -f "${GATKDIR}/combined.pass.vcf.gz" || true

### ------------------ 4) ANNOTATE (snpEff) ------------------
# Ensure snpEff DB present (offline build if needed)
if [[ ! -s "${SNPEFF_DATA_DIR}/snpEffectPredictor.bin" ]]; then
  echo "[INFO] Building snpEff DB locally..."
  # Expecting genes.gtf and sequences.fa in SNPEFF_DATA_DIR (you populated earlier).
  # If not already there, link/copy from your REF files:
  ln -sf "$(readlink -f "$REF_GTF")" "${SNPEFF_DATA_DIR}/genes.gtf"
  ln -sf "$(readlink -f "$REF_FASTA")" "${SNPEFF_DATA_DIR}/sequences.fa"
\
  # Auto-generate cds.fa and protein.fa if missing (required for snpEff DB checks)
  if [[ ! -s "${SNPEFF_DATA_DIR}/cds.fa" || ! -s "${SNPEFF_DATA_DIR}/protein.fa" ]]; then
    if command -v gffread >/dev/null 2>&1; then
      echo "[INFO] Generating cds.fa and protein.fa with gffread..."
      gffread -g "${REF_FASTA}" -x "${SNPEFF_DATA_DIR}/cds.fa" -y "${SNPEFF_DATA_DIR}/protein.fa" "${REF_GTF}" || {
        echo "[WARN] gffread failed to produce cds/protein FASTAs; snpEff will skip CDS/protein checks." >&2
        SNPEFF_EXTRA_FLAGS="${SNPEFF_EXTRA_FLAGS} -noCheckCds -noCheckProtein"
      }
    else
      echo "[WARN] gffread not found; snpEff will skip CDS/protein checks." >&2
      SNPEFF_EXTRA_FLAGS="${SNPEFF_EXTRA_FLAGS} -noCheckCds -noCheckProtein"
    fi
  fi
  java -Xmx8g -jar "$SNPEFF_JAR" build -gtf22 -v "$SNPEFF_GENOME_KEY"
fi

progress_mark_global 6 "ANNOTATE (snpEff)"

# Annotate PASS calls
"${CLEAN_ENV[@]}" java -Xmx6g -jar "$SNPEFF_JAR" -v -canon $SNPEFF_EXTRA_FLAGS "$SNPEFF_GENOME_KEY" \
  "${GATKDIR}/combined.pass.vcf.gz" \
  | bgzip -c > "${GATKDIR}/combined.ann.vcf.gz"

tabix -f "${GATKDIR}/combined.ann.vcf.gz" || true

progress_mark_global 7 "Annotate PASS calls"
### ------------------ 5) WIDE TABLE (SnpSift extract) ------------------
# Build dynamic field list from SAMPLES in the same order as samplesheet

# Derive sample names and order directly from the VCF to ensure headers match genotypes
ORDERED_SAMPLES=($(bcftools query -l "${GATKDIR}/combined.ann.vcf.gz"))
NS=${#ORDERED_SAMPLES[@]}
# Sanity check: if bcftools failed or no samples, fall back to SAMPLES
if (( NS == 0 )); then
  echo "[WARN] bcftools query -l returned 0 samples; falling back to samplesheet order." >&2
  ORDERED_SAMPLES=("${SAMPLES[@]}")
  NS=${#ORDERED_SAMPLES[@]}
fi

# Core fields first, then blocks in a fixed order: GT[*], AD[*], DP[*], QUAL, GQ[*]
FIELDS=(CHROM POS REF ALT "ANN[0].GENE" "ANN[0].EFFECT" "ANN[0].IMPACT" "ANN[0].BIOTYPE" "ANN[0].HGVS_C" "ANN[0].HGVS_P")
for ((i=0;i<NS;i++)); do FIELDS+=("GEN[$i].GT"); done
for ((i=0;i<NS;i++)); do FIELDS+=("GEN[$i].AD"); done
for ((i=0;i<NS;i++)); do FIELDS+=("GEN[$i].DP"); done
FIELDS+=(QUAL)
for ((i=0;i<NS;i++)); do FIELDS+=("GEN[$i].GQ"); done
# Also pull allele-specific HGVS_P for all alleles (pipe-separated lists), used below
FIELDS+=("ANN[*].ALLELE" "ANN[*].HGVS_P")

# Raw table; here we keep list separator as "|" so we can align per-allele lists safely
"${CLEAN_ENV[@]}" java -Xmx2g -jar "$SNPSIFT_JAR" extractFields -e . -s '|'   "${GATKDIR}/combined.ann.vcf.gz" "${FIELDS[@]}" > "${REPDIR}/combined.wide.raw.tsv"

progress_mark_global 8 "SnpSift extractFields"

### ------------------ 6) REPORT (wide + AA-per-sample)  ------------------
# Positional indexing (no header parsing): 10 core, then GT[ns], AD[ns], DP[ns], QUAL[1], GQ[ns], ANN[*].ALLELE, ANN[*].HGVS_P
# Also: AA_<sample> from HGVS_P for that sample’s ALT, and nt_<sample>=REF>ALT_k based on GT
samples_csv="$(IFS=,; echo "${ORDERED_SAMPLES[*]}")"
awk -v OFS='\t' -v samples="$samples_csv" '
  function alt_index(gt,   t,n,i) { gsub(/[\|\/]/, " ", gt); n=split(gt,t," "); for(i=1;i<=n;i++) if (t[i] ~ /^[1-9][0-9]*$/) return t[i]; return 0 }
  # FIX: recognize any non-zero ALT allele, not just “1”
  function has_alt(gt) { return (alt_index(gt) > 0) }
  function fix_ad(ad, gt, numAlts,   a,n,i,s) {
    if (ad == "." || ad == "") return ".";
    n = split(ad, a, ",");
    if (n == 1) { if (has_alt(gt)) return ".," a[1]; else return a[1] ",."; }
    if (n < numAlts+1) {
      s = a[1];
      for (i=2;i<=n;i++) s = s "," a[i];
      for (i=n+1;i<=numAlts+1;i++) s = s ",.";
      return s;
    }
    return ad;
  }
  BEGIN {
    ns = split(samples, S, ",");
    printf "chrom\tpos\tref\talt\tgene\teffect\timpact\tbiotype\thgvs_c\thgvs_p";
    for (i=1;i<=ns;i++) printf "\tGT_%s", S[i];
    for (i=1;i<=ns;i++) printf "\tAD_%s", S[i];
    for (i=1;i<=ns;i++) printf "\tDP_%s", S[i];
    printf "\tQUAL";
    for (i=1;i<=ns;i++) printf "\tGQ_%s", S[i];
    for (i=1;i<=ns;i++) printf "\tAA_%s", S[i];
    for (i=1;i<=ns;i++) printf "\tnt_%s", S[i];
    printf "\n";
  }
  NR==1 {
    GT0  = 11;              # first per-sample GT
    AD0  = GT0+ns;          # first AD
    DP0  = AD0+ns;          # first DP
    QUALc= DP0+ns;          # QUAL
    GQ0  = QUALc+1;         # first GQ
    AA_ALLELEc = GQ0 + ns;  # ANN[*].ALLELE
    AA_HGVSPc  = AA_ALLELEc + 1; # ANN[*].HGVS_P
    next;
  }
  NR>1 {
    # core 10 fields
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6,$7,$8,$9,$10;

    # GT
    for (i=0;i<ns;i++) printf "\t%s", $(GT0+i);

    # AD robust against single-value fields and short lists
    nALT = split($4, ALTS, ",");
    for (i=0;i<ns;i++) { gt=$(GT0+i); printf "\t%s", fix_ad($(AD0+i), gt, nALT); }

    # DP
    for (i=0;i<ns;i++) printf "\t%s", $(DP0+i);

    # QUAL
    printf "\t%s", $(QUALc);

    # GQ
    for (i=0;i<ns;i++) printf "\t%s", $(GQ0+i);

    # Per-allele HGVS_P mapping using ANN lists aligned by allele
    mA = split($(AA_ALLELEc), AA_AL_LIST, /\|/);
    mP = split($(AA_HGVSPc), AA_HP_LIST, /\|/);
    for (i=0;i<ns;i++) {
      gt=$(GT0+i);
      if (!has_alt(gt)) { printf "\t%s", "."; continue; }
      ai = alt_index(gt);
      if (ai < 1 || ai > nALT) { printf "\t%s", "."; continue; }
      allele = ALTS[ai];
      val = ".";
      for (j=1;j<=mA; j++) {
        if (AA_AL_LIST[j] == allele) { val = (j<=mP ? AA_HP_LIST[j] : "."); break; }
      }
      printf "\t%s", val;
    }

    # nt REF>ALT_k per sample
    for (i=0;i<ns;i++) {
      gt=$(GT0+i); ai=alt_index(gt);
      if (ai>=1 && ai<=nALT) printf "\t%s", ($3 ">" ALTS[ai]); else printf "\t.";
    }

    printf "\n";
  }
' "${REPDIR}/combined.wide.raw.tsv" > "${REPDIR}/combined.wide.tsv"

progress_mark_global 9 "Report (final table)"
: > "$LOGDIR/.progress_done"
if [[ -n "${PROG_DASH_PID:-}" ]]; then
  for _i in {1..20}; do kill -0 "$PROG_DASH_PID" 2>/dev/null || break; sleep 0.1; done
  wait "$PROG_DASH_PID" 2>/dev/null || true
fi
echo "[OK] Wrote ${REPDIR}/combined.wide.tsv"
echo "[DONE] $(date)"
END_TS=$(date +%s)
ELAPSED=$((END_TS - START_TS))
H=$((ELAPSED/3600)); M=$(((ELAPSED%3600)/60)); S=$((ELAPSED%60))
printf "[RUNTIME] Total elapsed: %02d:%02d:%02d\n" "$H" "$M" "$S"
# --- Reorder sample-specific columns in combined.wide.tsv to match samplesheet order ---
# Build a comma-separated list of samples from the samplesheet order
SAMPSTR=$(printf "%s," "${SAMPLES[@]}"); SAMPSTR=${SAMPSTR%,}

awk -v SAMPSTR="$SAMPSTR" '
BEGIN{
  FS=OFS="\t";
  ns = split(SAMPSTR, samples, ",");
}
NR==1{
  N = NF;

  # Collect non-sample columns and sample-prefixed columns
  # Allowed prefixes to reorder:
  #   GT_, AD_, DP_, GQ_, nt_, AA_
  # We also learn the prefix order from the header itself.
  for (i=1; i<=N; i++) {
    if (match($i, /^(GT|AD|DP|GQ|nt|AA)_/)) {
      split($i, a, "_");
      pre = a[1];
      sname = substr($i, length(pre)+2); # after "pre_"
      if (!(pre in seenPre)) {
        preOrder[++np] = pre;
        seenPre[pre] = 1;
      }
      idx[pre "_" sname] = i;
    } else {
      base[++nb] = i;
    }
  }

  # Build new column order: keep base fields first, then for each prefix,
  # append columns in the order of samples from the samplesheet.
  outCount = 0;
  for (i=1; i<=nb; i++) order[++outCount] = base[i];
  for (p=1; p<=np; p++) {
    pre = preOrder[p];
    for (k=1; k<=ns; k++) {
      key = pre "_" samples[k];
      if (key in idx) {
        order[++outCount] = idx[key];
      } else {
        missing[key] = 1; # warn later if a column is absent
      }
    }
  }

  # Print reordered header
  for (i=1; i<=outCount; i++) {
    printf "%s%s", $(order[i]), (i<outCount?OFS:ORS);
  }
  next;
}

# Print reordered rows
{
  for (i=1; i<=outCount; i++) {
    printf "%s%s", $(order[i]), (i<outCount?OFS:ORS);
  }
}
END{
  for (k in missing) {
    if (missing[k]) {
      printf "[WARN] Missing column for %s\n", k > "/dev/stderr";
    }
  }
}
' "${REPDIR}/combined.wide.tsv" > "${REPDIR}/combined.wide.tsv.reordered" && mv "${REPDIR}/combined.wide.tsv.reordered" "${REPDIR}/combined.wide.tsv"
# --- end reorder block ---

###############################################################################
# [NEW] Gene counts (featureCounts) + TPM conversion (append-only block)
###############################################################################
{
  echo "==============================="
  echo "[STEP] Gene quantification (featureCounts) and TPM"
  echo "==============================="

  # --- sanity checks ---
  if ! command -v featureCounts >/dev/null 2>&1; then
    echo "[ERROR] featureCounts (Subread) is not in PATH. e.g. 'conda install -c bioconda subread'." >&2
    exit 1
  fi
  if ! command -v samtools >/dev/null 2>&1; then
    echo "[ERROR] samtools is required." >&2
    exit 1
  fi

  COUNTDIR="$WORKDIR/counts"
  mkdir -p "$COUNTDIR"

  # Prefer REF_GTF (defined earlier). Fall back to GTF/ANNOT_GTF if present.
  GTF_FILE="${REF_GTF:-${GTF:-${ANNOT_GTF:-}}}"
  if [[ -z "${GTF_FILE:-}" || ! -s "$GTF_FILE" ]]; then
    echo "[ERROR] GTF not found (REF_GTF/GTF/ANNOT_GTF). REF_GTF='${REF_GTF:-}'" >&2
    exit 1
  fi

  # Build BAMs in SAMPLES order; check usual candidates
  BAMS=()
  for SAMPLE in "${SAMPLES[@]}"; do
    cand1="${ALNDIR}/${SAMPLE}.star.sorted.bam"
    cand2="${GATKDIR}/${SAMPLE}.dedup.bam"
    cand3="${GATKDIR}/${SAMPLE}.split.bam"
    if   [[ -s "$cand1" ]]; then BAMS+=("$cand1")
    elif [[ -s "$cand2" ]]; then BAMS+=("$cand2")
    elif [[ -s "$cand3" ]]; then BAMS+=("$cand3")
    else
      echo "[WARN] No BAM for '${SAMPLE}' (checked: $cand1|$cand2|$cand3) — skipping."
    fi
  done
  if [[ ${#BAMS[@]} -eq 0 ]]; then
    echo "[ERROR] No BAMs available for counting." >&2
    exit 1
  fi

  # Paired-end check on the first BAM
  FIRST_BAM="${BAMS[0]}"
  PAIR_COUNT=$(samtools view -c -f 1 "$FIRST_BAM" || echo 0)
  if [[ "${PAIR_COUNT:-0}" -gt 0 ]]; then
    PAIRED=1; echo "[INFO] Library appears paired-end (samtools -f 1: $PAIR_COUNT)."
  else
    PAIRED=0; echo "[INFO] Library appears single-end."
  fi

  # --- Strandedness inference (fast) ---
  echo "[INFO] Inferring strandedness from: $FIRST_BAM"
  SUBSET_BAM="$COUNTDIR/_subset.bam"
  TOTAL_READS=$(samtools view -c "$FIRST_BAM" || echo 0)
  if [[ "${TOTAL_READS:-0}" -eq 0 ]]; then
    echo "[WARN] Zero reads in first BAM; defaulting to -s 0."
    FC_STRAND=0
  else
    # target <=200k reads; clamp fraction between 0.5% and 20%
    FRAC=$(LC_ALL=C awk -v t="$TOTAL_READS" 'BEGIN{
      f=200000.0/t; if(f<0.005) f=0.005; if(f>0.20) f=0.20; if(f>0.999) f=0.999;
      printf "%.6f", f;
    }')
    echo "[INFO] Subsampling fraction for inference: ${FRAC} (total: ${TOTAL_READS})"
    samtools view -@ 4 -s 42."${FRAC#0.}" -b "$FIRST_BAM" -o "$SUBSET_BAM" || true
    [[ -s "$SUBSET_BAM" ]] || SUBSET_BAM="$FIRST_BAM"

    for s in 0 1 2; do
      out="$COUNTDIR/_infer_s${s}.txt"; sum="$out.summary"
      if [[ $PAIRED -eq 1 ]]; then
        "${CLEAN_ENV[@]}" featureCounts -T 4 -s "$s" -a "$GTF_FILE" -t exon -g gene_id -p -B -C -o "$out" "$SUBSET_BAM" >/dev/null 2>&1 || true
      else
        "${CLEAN_ENV[@]}" featureCounts -T 4 -s "$s" -a "$GTF_FILE" -t exon -g gene_id        -o "$out" "$SUBSET_BAM" >/dev/null 2>&1 || true
      fi
      # take "Assigned" from the summary
      ASSIGNED[$s]=$(awk '$1=="Assigned"{print $2; found=1} END{if(!found) print 0}' "$sum" 2>/dev/null || echo 0)
      echo "[DEBUG] s=$s → Assigned=${ASSIGNED[$s]:-0}"
      rm -f "$out" "$sum" 2>/dev/null || true
    done

    # pick best; prefer unstranded if within 10% of best
    best_s=0; best_val=${ASSIGNED[0]:-0}
    for s in 1 2; do (( ${ASSIGNED[$s]:-0} > best_val )) && { best_val=${ASSIGNED[$s]}; best_s=$s; }; done
    s0=${ASSIGNED[0]:-0}
    if (( best_val > 0 )) && awk -v s0="$s0" -v b="$best_val" 'BEGIN{exit !(s0 >= 0.9*b)}'; then
      FC_STRAND=0; echo "[INFO] Inference: UNSTRANDED (-s 0). s0=$s0, best=$best_val"
    else
      FC_STRAND=$best_s
      [[ "$best_s" -eq 1 ]] && echo "[INFO] Inference: STRANDED forward (-s 1)." || echo "[INFO] Inference: STRANDED reverse (-s 2)."
    fi
    rm -f "$SUBSET_BAM" || true
  fi

  # --- Run featureCounts on all BAMs (cap threads to 64) ---
  echo "[INFO] Running featureCounts on ${#BAMS[@]} BAM(s) with -s ${FC_STRAND}"
  FC_THREADS="${THREADS:-$(command -v nproc >/dev/null 2>&1 && nproc || echo 4)}"
  (( FC_THREADS < 1 )) && FC_THREADS=1
  (( FC_THREADS > 64 )) && FC_THREADS=64
  FC_ARGS=(-T "${FC_THREADS}" -a "$GTF_FILE" -t exon -g gene_id -s "${FC_STRAND}")
  [[ $PAIRED -eq 1 ]] && FC_ARGS+=(-p -B -C)

  FC_TABLE="$COUNTDIR/gene_counts.txt"
  "${CLEAN_ENV[@]}" featureCounts "${FC_ARGS[@]}" -o "$FC_TABLE" "${BAMS[@]}"
  if [[ ! -s "$FC_TABLE" ]]; then
    echo "[ERROR] featureCounts did not produce $FC_TABLE" >&2
    exit 1
  fi

  # --- Clean counts matrix (gene_id × samples) ---
  COUNTS_TSV="$COUNTDIR/gene_counts.matrix.tsv"
  {
    printf "gene_id"
    for s in "${SAMPLES[@]}"; do printf "\t%s" "$s"; done
    printf "\n"
    awk 'BEGIN{OFS="\t"} !/^#/ && NR>1 { printf "%s", $1; for(i=7;i<=NF;i++) printf OFS "%s", $i; printf "\n" }' "$FC_TABLE"
  } > "$COUNTS_TSV"
  echo "[OK] Counts matrix → $COUNTS_TSV"

  # --- TPM from featureCounts Length column (col 6; length in bp) ---
  TPM_TSV="$COUNTDIR/gene_tpm.matrix.tsv"
  {
    printf "gene_id"
    for s in "${SAMPLES[@]}"; do printf "\t%s" "$s"; done
    printf "\n"
    awk -v OFS="  " '
      /^#/ { next } ($1=="Geneid") { next } ($1=="") { next }
      {

        g=$1; len_kb=$6/1000.0; if(len_kb<=0) len_kb=1.0;
        for(i=7;i<=NF;i++){ rpk[i]=$i/len_kb; denom[i]+=rpk[i]; store[g,i]=rpk[i] }
        genes[++n]=g; maxcol=NF
      }
      END {
        for(gi=1; gi<=n; gi++){
          g=genes[gi]; printf "%s", g
          for(i=7;i<=maxcol;i++){
            tpm=(denom[i]>0)?(store[g,i]/denom[i]*1000000.0):0.0
            printf OFS "%.6f", tpm
          }
          printf "\n"
        }
      }
    ' "$FC_TABLE"
  } > "$TPM_TSV"
  echo "[OK] TPM matrix → $TPM_TSV"
  echo "[DONE] Gene counting + TPM complete."
}
###############################################################################
# End of appended gene quantification block
###############################################################################
