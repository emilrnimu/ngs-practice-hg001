
#!/usr/bin/env bash
set -euo pipefail

NUM_PAIRS=20

mkdir -p ref giab data/chunks

# --- Сборка базовых URL по частям (защита от обрезки при вставке) ---
NCBI_HOST="https://ftp-trace.ncbi.nlm.nih.gov"
NCBI_GIAB="${NCBI_HOST}/ReferenceSamples/giab"

GOOGLE_HOST="https://googleapis.com"
GOOGLE_BROAD="${GOOGLE_HOST}/genomics-public-data/resources/broad/hg38/v0"

echo "=== [1/4] Загрузка эталонов GIAB (VCF и BED) для HG001 ==="
GIAB_REL="${NCBI_GIAB}/release/NA12878_HG001/NISTv4.2.1/GRCh38"
curl -fL "${GIAB_REL}/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz" -o giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
curl -fL "${GIAB_REL}/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi" -o giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
curl -fL "${GIAB_REL}/HG001_GRCh38_1_22_v4.2.1_benchmark.bed" -o giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed


NCBI_TRACE="https://ftp-trace.ncbi.nlm.nih.gov"
NCBI_GIAB="${NCBI_TRACE}/ReferenceSamples/giab"
NCBI_SNP="https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF"

echo "=== [2/4] Загрузка референса GRCh38 и базы dbSNP с сервера NCBI ==="
REF_FILE="GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz"
curl -fL "${NCBI_GIAB}/release/references/GRCh38/${REF_FILE}" -o "ref/${REF_FILE}"

if [[ ! -f "ref/GRCh38.fa" ]]; then
    echo "Распаковка ref/GRCh38.fa..."
    gunzip -c "ref/${REF_FILE}" > ref/GRCh38.fa
fi

# Скачивание dbSNP GRCh38 (сжатый VCF + индекс .tbi)
curl -fL "${NCBI_SNP}/00-common_all.vcf.gz" -o ref/Homo_sapiens_assembly38.dbsnp138.vcf.gz
curl -fL "${NCBI_SNP}/00-common_all.vcf.gz.tbi" -o ref/Homo_sapiens_assembly38.dbsnp138.vcf.gz.tbi

echo "=== [3/4] Загрузка индекса и сырых прочтений HG001 (R1/R2) с проверкой MD5 ==="
IDX_PATH="/data_indexes/NA12878/sequence.index.NA12878_Illumina300X_wgs_09252015_updated"
INDEX_FILE="data/sequence.index.HG001.tsv"

curl -fL "${NCBI_GIAB}${IDX_PATH}" -o "${INDEX_FILE}"

awk -F'\t' -v n="${NUM_PAIRS}" 'NR>1 && NR<=n+1 {print $1, $2, $3, $4}' "${INDEX_FILE}" | \
while read -r R1_FTP R1_MD5 R2_FTP R2_MD5; do
    R1_URL="${R1_FTP/ftp:\/\/ftp-trace.ncbi.nih.gov/${NCBI_TRACE}}"
    R2_URL="${R2_FTP/ftp:\/\/ftp-trace.ncbi.nih.gov/${NCBI_TRACE}}"

    F1="data/chunks/$(basename "${R1_URL}")"
    F2="data/chunks/$(basename "${R2_URL}")"

    echo "Скачивание $(basename "${F1}")..."
    curl -fL "${R1_URL}" -o "${F1}"
    echo "${R1_MD5}  ${F1}" | md5sum -c -

    echo "Скачивание $(basename "${F2}")..."
    curl -fL "${R2_URL}" -o "${F2}"
    echo "${R2_MD5}  ${F2}" | md5sum -c -
done


echo "Объединение чанков в data/HG001_R1.fastq.gz и data/HG001_R2.fastq.gz..."
cat data/chunks/*_R1_*.fastq.gz > data/HG001_R1.fastq.gz
cat data/chunks/*_R2_*.fastq.gz > data/HG001_R2.fastq.gz

echo "=== [4/4] Загрузка эталонного BAM (chr20) для сравнения выравнивания ==="

H1="https://ftp-trace.ncbi.nlm.nih.gov"
H2="/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x"
H3="/NHGRI_Illumina300X_novoalign_bams"
BAM_URL="${H1}${H2}${H3}/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam"

# Скачивание 20-й хромосомы (chr20) под вашу сборку GRCh38
conda run --no-capture-output -n col samtools view -b -s 42.1 "${BAM_URL}" chr20 > HG001_giab_truth.bam
conda run --no-capture-output -n col samtools index HG001_giab_truth.bam

echo "=== Все данные успешно загружены! ==="
ls -lh ref/ giab/ data/HG001_R*.fastq.gz data/HG001_giab_truth.bam
EOF

