
#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Пайплайн NGS HG001 с распределением инструментов по conda-окружениям:
#   col               -> fastqc, ngm, samtools, gatk, qualimap, (col6 bcftools), tabix
#   col2              -> cutadapt
#   col4              -> octopus
#   mycobacterium_env -> multiqc
# ==============================================================================

# --- 1. НАСТРОЙКИ ОКРУЖЕНИЙ И ПАРАМЕТРОВ ---
ENV_MAIN="col"
ENV_TRIM="col2"
ENV_CALL="col4"
ENV_MULTIQC="mycobacterium_env"
ENV_BCF="col5"
ENV_TABIX="col6"

THREADS=8
SAMPLE="HG001"
REGION="20" # Оставьте пустым "" для всего генома или укажите регион, напр. "chr20"
TARGET_REGION="${REGION}"

# Входные файлы (проверьте, лежат ли они в текущей папке или в data/, ref/, giab/)
RAW_R1="HG001_R1.fastq.gz"
RAW_R2="HG001_R2.fastq.gz"
REF="GRCh38.fa"
DBSNP="Homo_sapiens_assembly38.dbsnp138.chr.vcf.gz"


# Эталонные файлы GIAB
GIAB_BAM="HG001_giab_truth.bam" # Оставьте пустым "", если эталонный BAM не используется
GIAB_VCF="HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
GIAB_BED="HG001_GRCh38_1_22_v4.2.1_benchmark.bed"

# Настраиваемые параметры для оптимизации под GIAB
CUTADAPT_Q="20,20"
CUTADAPT_MIN_LEN=50
NGM_MIN_IDENTITY=0.80
NGM_SENSITIVITY=0.85
OCTOPUS_MIN_MAPQ=20
OCTOPUS_MIN_BASEQ=20
FILTER_EXPR='QUAL < 15 || INFO/DP < 3'


# Структура выходных папок
OUTDIR="results_${SAMPLE}"
LOGDIR="${OUTDIR}/logs"
mkdir -p "${OUTDIR}"/{01_fastqc_raw,02_trimmed,03_fastqc_trim,04_aligned,05_gatk,06_qualimap_my,07_bam_compare,08_variants,09_giab_eval,10_multiqc} "${LOGDIR}"

MAIN_LOG="${LOGDIR}/pipeline_$(date +%Y%m%d_%H%M%S).log"


TRIM_R1="${OUTDIR}/02_trimmed/${SAMPLE}_R1.trimmed.fastq.gz"
TRIM_R2="${OUTDIR}/02_trimmed/${SAMPLE}_R2.trimmed.fastq.gz"
SAM_FILE="${OUTDIR}/04_aligned/${SAMPLE}.sam"
SORTED_BAM="${OUTDIR}/04_aligned/${SAMPLE}.sorted.bam"

DEDUP_BAM="${OUTDIR}/05_gatk/${SAMPLE}.dedup.bam"
DEDUP_METRICS="${OUTDIR}/05_gatk/${SAMPLE}.markdup_metrics.txt"
RECAL_TABLE="${OUTDIR}/05_gatk/${SAMPLE}.recal_data.table"
RECAL_BAM="${OUTDIR}/05_gatk/${SAMPLE}.recal.bam"

# --- 2. ФУНКЦИИ ЛОГИРОВАНИЯ И ПРОВЕРОК ---
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${MAIN_LOG}"
}

error_exit() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] ОШИБКА: $*" | tee -a "${MAIN_LOG}" >&2
    exit 1
}

run_in_env() {
    local env_name="$1"
    shift
    conda run --no-capture-output -n "${env_name}" "$@"
}

check_tool_in_env() {
    local env_name="$1"
    local tool="$2"
    run_in_env "${env_name}" command -v "${tool}" >/dev/null 2>&1 || \
        error_exit "Программа '${tool}' не найдена в окружении '${env_name}'."
}

check_file() {
    [[ -f "$1" ]] || error_exit "Обязательный файл не найден: $1"
}

# --- 3. ПРОВЕРКА ОКРУЖЕНИЙ И ВХОДНЫХ ФАЙЛОВ ---
log "=== Старт пайплайна для образца ${SAMPLE} ==="
command -v conda >/dev/null 2>&1 || error_exit "Conda не найдена в PATH."

log "Проверка инструментов в окружениях..."
for tool in fastqc ngm samtools gatk qualimap bcftools tabix; do
    check_tool_in_env "${ENV_MAIN}" "${tool}"
done
check_tool_in_env "${ENV_TRIM}" "cutadapt"
check_tool_in_env "${ENV_CALL}" "octopus"
check_tool_in_env "${ENV_MULTIQC}" "multiqc"

log "Проверка входных файлов..."
for file in "${RAW_R1}" "${RAW_R2}" "${REF}" "${DBSNP}" "${GIAB_VCF}" "${GIAB_BED}"; do
    check_file "${file}"
done

# Индексация референса при необходимости
if [[ ! -f "${REF}.fai" ]]; then
    log "Создание индекса референса (samtools faidx)..."
    run_in_env "${ENV_MAIN}" samtools faidx "${REF}"
fi

DICT_FILE="${REF%.*}.dict"
if [[ ! -f "${DICT_FILE}" ]]; then
    log "Создание словаря референса (gatk CreateSequenceDictionary)..."
    run_in_env "${ENV_MAIN}" gatk CreateSequenceDictionary -R "${REF}" -O "${DICT_FILE}" >> "${MAIN_LOG}" 2>&1
fi

 
# --- 4. КОНТРОЛЬ КАЧЕСТВА И ТРИММИНГ (COL + COL2) ---
log "Этап 1: FastQC сырых прочтений (окружение ${ENV_MAIN})..."
run_in_env "${ENV_MAIN}" fastqc -t "${THREADS}" -o "${OUTDIR}/01_fastqc_raw" "${RAW_R1}" "${RAW_R2}" >> "${LOGDIR}/01_fastqc_raw.log" 2>&1

TRIM_R1="${OUTDIR}/02_trimmed/${SAMPLE}_R1.trimmed.fastq.gz"
TRIM_R2="${OUTDIR}/02_trimmed/${SAMPLE}_R2.trimmed.fastq.gz"

log "Этап 2: Тримминг адаптеров и качества с помощью cutadapt (окружение ${ENV_TRIM})..."
run_in_env "${ENV_TRIM}" cutadapt \
    -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
    -q "${CUTADAPT_Q}" \
    --minimum-length "${CUTADAPT_MIN_LEN}" \
    -j "${THREADS}" \
    -o "${TRIM_R1}" \
    -p "${TRIM_R2}" \
    "${RAW_R1}" "${RAW_R2}" > "${LOGDIR}/02_cutadapt.log" 2>&1

log "Этап 3: FastQC очищенных прочтений (окружение ${ENV_MAIN})..."
run_in_env "${ENV_MAIN}" fastqc -t "${THREADS}" -o "${OUTDIR}/03_fastqc_trim" "${TRIM_R1}" "${TRIM_R2}" >> "${LOGDIR}/03_fastqc_trim.log" 2>&1

# --- 5. КАРТИРОВАНИЕ (NEXTGENMAP В COL) ---
SAM_FILE="${OUTDIR}/04_aligned/${SAMPLE}.sam"
SORTED_BAM="${OUTDIR}/04_aligned/${SAMPLE}.sorted.bam"

log "Этап 4: Картирование ридов NextGenMap (окружение ${ENV_MAIN})..."
run_in_env "${ENV_MAIN}" ngm \
    -r "${REF}" \
    -1 "${TRIM_R1}" \
    -2 "${TRIM_R2}" \
    -o "${SAM_FILE}" \
    -t "${THREADS}" \
    --min-identity "${NGM_MIN_IDENTITY}" \
    -s "${NGM_SENSITIVITY}" \
    --rg-id "${SAMPLE}" \
    --rg-sm "${SAMPLE}" \
    --rg-pl ILLUMINA \
    --rg-lb "lib_${SAMPLE}" > "${LOGDIR}/04_nextgenmap.log" 2>&1

log "Сортировка BAM и удаление промежуточного SAM (окружение ${ENV_MAIN})..."
run_in_env "${ENV_MAIN}" bash -c "samtools view -bS '${SAM_FILE}' | samtools sort -@ '${THREADS}' -o '${SORTED_BAM}'"
run_in_env "${ENV_MAIN}" samtools index "${SORTED_BAM}"
rm -f "${SAM_FILE}" "${TRIM_R1}" "${TRIM_R2}"


# --- 6. ПОСТОБРАБОТКА BAM (MARKDUPLICATES + BQSR В COL) ---
DEDUP_BAM="${OUTDIR}/05_gatk/${SAMPLE}.dedup.bam"
DEDUP_METRICS="${OUTDIR}/05_gatk/${SAMPLE}.markdup_metrics.txt"
RECAL_TABLE="${OUTDIR}/05_gatk/${SAMPLE}.recal_data.table"
RECAL_BAM="${OUTDIR}/05_gatk/${SAMPLE}.recal.bam"

# --- 5. МАРКИРОВКА ПЦР-ДУПЛИКАТОВ (GATK MARKDUPLICATES) ---
log "Этап 5: Маркировка ПЦР-дупликатов GATK MarkDuplicates (окружение ${ENV_MAIN})..."
TMP_GATK="${LOGDIR}/tmp_gatk"
mkdir -p "${TMP_GATK}"

run_in_env "${ENV_MAIN}" gatk --java-options "-Xmx16g -Djava.io.tmpdir=${TMP_GATK}" MarkDuplicates \
    -I "${SORTED_BAM}" \
    -O "${DEDUP_BAM}" \
    -M "${DEDUP_METRICS}" \
    --TMP_DIR "${TMP_GATK}" > "${LOGDIR}/05_markduplicates.log" 2>&1

rm -rf "${TMP_GATK:?}"/*
run_in_env "${ENV_MAIN}" samtools index "${DEDUP_BAM}"


# --- 6. РЕКАЛИБРОВКА КАЧЕСТВА ОСНОВАНИЙ (GATK BQSR) ---
log "Этап 6: Рекалибровка качества оснований GATK BQSR (окружение ${ENV_MAIN})..."

run_in_env "${ENV_MAIN}" gatk --java-options "-Xmx8g -Djava.io.tmpdir=${TMP_GATK}" BaseRecalibrator \
    -I "${DEDUP_BAM}" \
    -R "${REF}" \
    --known-sites "${DBSNP}" \
    -O "${RECAL_TABLE}" > "${LOGDIR}/06_bqsr.log" 2>&1

run_in_env "${ENV_MAIN}" gatk --java-options "-Xmx8g -Djava.io.tmpdir=${TMP_GATK}" ApplyBQSR \
    -R "${REF}" \
    -I "${DEDUP_BAM}" \
    --bqsr-recal-file "${RECAL_TABLE}" \
    -O "${RECAL_BAM}" >> "${LOGDIR}/06_bqsr.log" 2>&1

rm -rf "${TMP_GATK}"


# --- 7. ОЦЕНКА И СРАВНЕНИЕ BAM С ЭТАЛОНОМ GIAB (COL) ---
log "Этап 7: Qualimap и samtools для итогового recal.bam (окружение ${ENV_MAIN})..."
mkdir -p "${OUTDIR}/07_bam_compare"
TMP_QUALIMAP="${LOGDIR}/tmp_qualimap"
mkdir -p "${TMP_QUALIMAP}"

JAVA_OPTS="-Djava.io.tmpdir=${TMP_QUALIMAP}" run_in_env "${ENV_MAIN}" qualimap bamqc \
    -bam "${RECAL_BAM}" \
    -outdir "${OUTDIR}/06_qualimap_my" \
    -nt "${THREADS}" \
    --java-mem-size=8G > "${LOGDIR}/07_qualimap_my.log" 2>&1

run_in_env "${ENV_MAIN}" samtools flagstat "${RECAL_BAM}" > "${OUTDIR}/07_bam_compare/my_recal.flagstat.txt"
run_in_env "${ENV_MAIN}" samtools stats "${RECAL_BAM}" > "${OUTDIR}/07_bam_compare/my_recal.stats.txt"

if [[ -n "${GIAB_BAM}" && -f "${GIAB_BAM}" ]]; then
    log "Этап 7б: Сравнение recal.bam с эталонным BAM из GIAB (окружение ${ENV_MAIN})..."
    run_in_env "${ENV_MAIN}" samtools flagstat "${GIAB_BAM}" > "${OUTDIR}/07_bam_compare/giab_truth.flagstat.txt"
    run_in_env "${ENV_MAIN}" samtools stats "${GIAB_BAM}" > "${OUTDIR}/07_bam_compare/giab_truth.stats.txt"

    {
        echo "=== МОЙ ПАЙПЛАЙН (NextGenMap + BQSR) ==="
        grep "^SN" "${OUTDIR}/07_bam_compare/my_recal.stats.txt" | cut -f 2,3
        echo -e "\n=== ЭТАЛОН GIAB ==="
        grep "^SN" "${OUTDIR}/07_bam_compare/giab_truth.stats.txt" | cut -f 2,3
    } > "${OUTDIR}/07_bam_compare/bam_summary_diff.txt"

    JAVA_OPTS="-Djava.io.tmpdir=${TMP_QUALIMAP}" run_in_env "${ENV_MAIN}" qualimap bamqc \
        -bam "${GIAB_BAM}" \
        -outdir "${OUTDIR}/07_bam_compare/qualimap_giab_truth" \
        -nt "${THREADS}" \
        --java-mem-size=8G > "${LOGDIR}/07_qualimap_giab.log" 2>&1

cat << EOF > "${OUTDIR}/07_bam_compare/multi_bamqc_config.txt"
My_Pipeline_NGM	$(realpath "${OUTDIR}/06_qualimap_my")
GIAB_Truth_BAM	$(realpath "${OUTDIR}/07_bam_compare/qualimap_giab_truth")
EOF

    JAVA_OPTS="-Djava.io.tmpdir=${TMP_QUALIMAP}" run_in_env "${ENV_MAIN}" qualimap multi-bamqc \
        -d "${OUTDIR}/07_bam_compare/multi_bamqc_config.txt" \
        -outdir "${OUTDIR}/07_bam_compare/qualimap_multi_report" \
        --java-mem-size=8G >> "${LOGDIR}/07_qualimap_giab.log" 2>&1
else
    log "Эталонный BAM не указан или не найден — шаг сравнения BAM пропущен."
fi

rm -rf "${TMP_QUALIMAP}"


# --- 8. КОЛЛИНГ И ФИЛЬТРАЦИЯ ВАРИАНТОВ (OCTOPUS В COL4 + BCFTOOLS В COL) ---
mkdir -p "${OUTDIR}/08_variants"
RAW_VCF="${OUTDIR}/08_variants/${SAMPLE}.raw.vcf.gz"
FILT_VCF="${OUTDIR}/08_variants/${SAMPLE}.filtered.vcf.gz"
PASS_VCF="${OUTDIR}/08_variants/${SAMPLE}.pass.vcf.gz"

REGION_ARG=()
if [[ -n "${REGION}" ]]; then
    TARGET_REGION="${REGION}"
    if [[ -f "${REF}.fai" ]]; then
        CONTIG_NAME="${TARGET_REGION%%:*}"
        if ! grep -q "^${CONTIG_NAME}[[:space:]]" "${REF}.fai"; then
            if grep -q "^chr${CONTIG_NAME}[[:space:]]" "${REF}.fai"; then
                TARGET_REGION="chr${TARGET_REGION}"
            elif [[ "${CONTIG_NAME}" == chr* ]] && grep -q "^${CONTIG_NAME#chr}[[:space:]]" "${REF}.fai"; then
                TARGET_REGION="${TARGET_REGION#chr}"
            fi
        fi
    fi
    REGION_ARG=(-T "${TARGET_REGION}")
fi

log "Этап 8: Поиск вариантов коллером Octopus (окружение ${ENV_CALL})..."
TMP_OCTOPUS="${LOGDIR}/tmp_octopus"
mkdir -p "${TMP_OCTOPUS}"

run_in_env "${ENV_CALL}" octopus \
    -R "${REF}" \
    -I "${RECAL_BAM}" \
    -o "${RAW_VCF}" \
    --temp-directory-prefix "${TMP_OCTOPUS}/octo" \
    --min-mapping-quality "${OCTOPUS_MIN_MAPQ}" \
    --min-pileup-base-quality "${OCTOPUS_MIN_BASEQ}" \
    --threads "${THREADS}" \
    "${REGION_ARG[@]}" > "${LOGDIR}/08_octopus.log" 2>&1

rm -rf "${TMP_OCTOPUS}"


log "Этап 9: Фильтрация вариантов и статистика VCF (bcftools в ${ENV_BCF}, tabix в ${ENV_TABIX})..."
run_in_env "${ENV_BCF}" bcftools filter \
    -s LowQual \
    -e "${FILTER_EXPR}" \
    "${RAW_VCF}" -Oz -o "${FILT_VCF}"
run_in_env "${ENV_TABIX}" tabix -p vcf "${FILT_VCF}"

# Оставляем только варианты со статусом PASS и нормализуем мультиаллельные сайты через временный файл
PASS_TMP_BCF="${OUTDIR}/08_variants/${SAMPLE}.pass.tmp.bcf"
run_in_env "${ENV_BCF}" bcftools view -f PASS -Ob -o "${PASS_TMP_BCF}" "${FILT_VCF}"
run_in_env "${ENV_BCF}" bcftools norm -m -both -f "${REF}" -Oz -o "${PASS_VCF}" "${PASS_TMP_BCF}"
rm -f "${PASS_TMP_BCF}"
run_in_env "${ENV_TABIX}" tabix -p vcf "${PASS_VCF}"

run_in_env "${ENV_BCF}" bcftools stats "${FILT_VCF}" > "${OUTDIR}/08_variants/${SAMPLE}.vcf_stats.txt"


# --- 9. ВАЛИДАЦИЯ VCF ПО ЭТАЛОНУ GIAB ЧЕРЕЗ BCFTOOLS ISEC ---
log "Этап 10: Валидация VCF по эталону GIAB с помощью bcftools isec..."
ISEC_DIR="${OUTDIR}/09_giab_eval/isec_out"
METRICS_FILE="${OUTDIR}/09_giab_eval/${SAMPLE}_giab_metrics.txt"
mkdir -p "${ISEC_DIR}"

# Подготовка BED-файла (если задан REGION, оставляем только нужную хромосому/участок)
EVAL_BED="${GIAB_BED}"
ACTIVE_REGION="${TARGET_REGION:-${REGION:-${CHROM:-${CHR:-}}}}"

if [[ -n "${ACTIVE_REGION}" ]]; then
    GIAB_REGION="${ACTIVE_REGION}"
    GIAB_CONTIGS=$(run_in_env "${ENV_TABIX}" tabix -l "${GIAB_VCF}" 2>/dev/null || true)
    if [[ -n "${GIAB_CONTIGS}" ]]; then
        G_CONTIG="${GIAB_REGION%%:*}"
        if ! echo "${GIAB_CONTIGS}" | grep -qx "${G_CONTIG}"; then
            if echo "${GIAB_CONTIGS}" | grep -qx "chr${G_CONTIG}"; then
                GIAB_REGION="chr${GIAB_REGION}"
            elif [[ "${G_CONTIG}" == chr* ]] && echo "${GIAB_CONTIGS}" | grep -qx "${G_CONTIG#chr}"; then
                GIAB_REGION="${GIAB_REGION#chr}"
            fi
        fi
    fi

    # Фильтруем BED под нужную хромосому (учитываем оба варианта: chr20 и 20)
    EVAL_BED="${OUTDIR}/09_giab_eval/giab_target.bed"
    TARGET_CHR="${GIAB_REGION%%:*}"
    awk -v chr="${TARGET_CHR#chr}" '$1 == chr || $1 == "chr"chr' "${GIAB_BED}" > "${EVAL_BED}"
fi

# Фильтрация и нормализация эталонного VCF через временный файл (без пайпов, которые ломает conda run)
GIAB_FILTERED_BCF="${OUTDIR}/09_giab_eval/giab_truth.filtered.bcf"
GIAB_NORM_VCF="${OUTDIR}/09_giab_eval/giab_truth.norm.vcf.gz"

run_in_env "${ENV_BCF}" bcftools view -R "${EVAL_BED}" -Ob -o "${GIAB_FILTERED_BCF}" "${GIAB_VCF}"
run_in_env "${ENV_BCF}" bcftools norm -m -both -f "${REF}" -Oz -o "${GIAB_NORM_VCF}" "${GIAB_FILTERED_BCF}"
rm -f "${GIAB_FILTERED_BCF}"
run_in_env "${ENV_TABIX}" tabix -p vcf "${GIAB_NORM_VCF}"

# Пересечение эталонного VCF и вашего PASS VCF строго в высокодостоверных регионах EVAL_BED
run_in_env "${ENV_BCF}" bcftools isec \
    -R "${EVAL_BED}" \
    -p "${ISEC_DIR}" \
    "${GIAB_NORM_VCF}" \
    "${PASS_VCF}" > "${LOGDIR}/09_bcftools_isec.log" 2>&1

# Подсчёт TP, FP, FN и расчёт Precision, Recall, F1-score
FN_COUNT=$(grep -vc '^#' "${ISEC_DIR}/0000.vcf" || true)
FP_COUNT=$(grep -vc '^#' "${ISEC_DIR}/0001.vcf" || true)
TP_COUNT=$(grep -vc '^#' "${ISEC_DIR}/0002.vcf" || true)

awk -v tp="${TP_COUNT}" -v fp="${FP_COUNT}" -v fn="${FN_COUNT}" 'BEGIN {
    prec = (tp + fp > 0) ? tp / (tp + fp) : 0;
    rec  = (tp + fn > 0) ? tp / (tp + fn) : 0;
    f1   = (prec + rec > 0) ? 2 * prec * rec / (prec + rec) : 0;
    printf "=== РЕЗУЛЬТАТЫ СРАВНЕНИЯ VCF С ЭТАЛОНОМ GIAB (bcftools isec) ===\n";
    printf "True Positives  (TP — совпало с GIAB):      %d\n", tp;
    printf "False Positives (FP — ложные варианты):     %d\n", fp;
    printf "False Negatives (FN — пропущено из GIAB):   %d\n", fn;
    printf "---------------------------------------------------------------\n";
    printf "Precision (Точность):                       %.4f (%.2f%%)\n", prec, prec * 100;
    printf "Recall    (Полнота):                        %.4f (%.2f%%)\n", rec, rec * 100;
    printf "F1-score  (Итоговая гармоническая метрика): %.4f\n", f1;
}' | tee "${METRICS_FILE}" | tee -a "${MAIN_LOG}"


# --- 10. СВОДНЫЙ ОТЧЁТ (MULTIQC В MYCOBACTERIUM_ENV) ---
log "Этап 11: Генерация обобщённого отчёта MultiQC (окружение ${ENV_MULTIQC})..."

run_in_env "${ENV_MULTIQC}" multiqc \
    "${OUTDIR}/01_fastqc_raw" \
    "${OUTDIR}/03_fastqc_trim" \
    "${LOGDIR}/02_cutadapt.log" \
    "${OUTDIR}/05_gatk/${SAMPLE}.markdup_metrics.txt" \
    "${OUTDIR}/05_gatk/${SAMPLE}.recal_data.table" \
    "${OUTDIR}/06_qualimap_my" \
    "${OUTDIR}/08_variants/${SAMPLE}.vcf_stats.txt" \
    -o "${OUTDIR}/10_multiqc" \
    --force > "${LOGDIR}/10_multiqc.log" 2>&1


log "=== Пайплайн успешно завершён! ==="
log "1. Сводный отчёт MultiQC:           ${OUTDIR}/10_multiqc/multiqc_report.html"
log "2. Сравнение BAM (Qualimap multi):  ${OUTDIR}/07_bam_compare/qualimap_multi_report/multisampleBamQcReport.html"
log "3. Сводка различий BAM (samtools):  ${OUTDIR}/07_bam_compare/bam_summary_diff.txt"
log "4. Метрики VCF vs GIAB (bcftools):  ${METRICS_FILE}"