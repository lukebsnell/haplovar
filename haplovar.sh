#!/bin/bash

set -o pipefail

# Unified long-read haplotyping workflow for:
#   - SARS-CoV-2
#   - Influenza A H1 HA
#   - Influenza A H3 HA
# This script runs read filtering, mapping, variant detection, haplotype splitting,
# consensus generation, and optional phylogeny/annotation.

usage() {
    cat <<'USAGE'
Usage: haplovar.sh [--target sars-cov-2|flu-h1|flu-h3] [--q INT] [--trees yes|no]

Options:
  --target   Target workflow (sars-cov-2|flu-h1|flu-h3). If omitted, prompts (default: sars-cov-2)
  --q        NanoFilt quality cutoff (1-40). If omitted, prompts (default: 30)
  --trees    Run phylogeny and annotation (yes|no). If omitted, prompts (default: no)
  --help     Show this help
USAGE
}

TARGET=""
Q_FILTER=""
treeresponse=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --target)
            if [[ -z "${2:-}" ]]; then
                echo "[ERROR] --target requires a value"
                exit 1
            fi
            TARGET="$2"
            shift 2
            ;;
        --q)
            if [[ -z "${2:-}" ]]; then
                echo "[ERROR] --q requires a value"
                exit 1
            fi
            Q_FILTER="$2"
            shift 2
            ;;
        --trees)
            if [[ -z "${2:-}" ]]; then
                echo "[ERROR] --trees requires a value"
                exit 1
            fi
            treeresponse="$2"
            shift 2
            ;;
        --help|-h)
            usage
            exit 0
            ;;
        *)
            echo "[ERROR] Unknown argument: $1"
            usage
            exit 1
            ;;
    esac
done

if [[ -z "$TARGET" ]]; then
    echo "choose target (sars-cov-2/flu-h1/flu-h3; default = sars-cov-2)"
    read -t 15 TARGET
    if [[ -z "$TARGET" ]]; then
        TARGET="sars-cov-2"
    fi
fi

if [[ -z "$Q_FILTER" ]]; then
    echo "enter Q value (1-40; default = 30)"
    read -t 15 Q_FILTER
    if [[ -z "$Q_FILTER" ]]; then
        Q_FILTER=30
    fi
fi

if [[ -z "$treeresponse" ]]; then
    echo "do you want phylogenies? (yes/no; default = no)"
    read -t 5 treeresponse
    if [[ -z "$treeresponse" ]]; then
        treeresponse="no"
    fi
fi

TARGET=$(printf '%s' "$TARGET" | tr '[:upper:]' '[:lower:]')
treeresponse=$(printf '%s' "$treeresponse" | tr '[:upper:]' '[:lower:]')
if [[ "$treeresponse" != "yes" && "$treeresponse" != "no" ]]; then
    echo "[ERROR] --trees must be yes or no"
    exit 1
fi

if ! [[ "$Q_FILTER" =~ ^[0-9]+$ ]] || (( Q_FILTER < 1 || Q_FILTER > 40 )); then
    echo "[ERROR] --q must be an integer from 1 to 40"
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REF_DIR="$SCRIPT_DIR/refgenomes"
Q_TAG="q${Q_FILTER}"

configure_target() {
    case "$TARGET" in
        sars-cov-2)
            REF_FASTA="$REF_DIR/sarscov2_wuhan.fasta"
            TARGET_BED="$REF_DIR/sarscov2_spike.bed"
            INTERSECT_LEFT_MAX=21564
            INTERSECT_RIGHT_MIN=25384
            SUBSTR_START=21563
            SUBSTR_LEN=3822
            FLU_CONSENSUS_PATTERN=""
            ;;
        flu-h1)
            REF_FASTA="$REF_DIR/influenzah1_ha.fasta"
            TARGET_BED="$REF_DIR/flu_h1_ha.bed"
            INTERSECT_LEFT_MAX=58
            INTERSECT_RIGHT_MIN=1559
            SUBSTR_START=57
            SUBSTR_LEN=1503
            FLU_CONSENSUS_PATTERN="A_HA_H1"
            ;;
        flu-h3)
            REF_FASTA="$REF_DIR/influenzah3_ha.fasta"
            TARGET_BED="$REF_DIR/flu_h3_ha.bed"
            INTERSECT_LEFT_MAX=58
            INTERSECT_RIGHT_MIN=1559
            SUBSTR_START=57
            SUBSTR_LEN=1503
            FLU_CONSENSUS_PATTERN="A_HA_H3"
            ;;
        *)
            echo "[ERROR] Invalid --target: $TARGET"
            usage
            exit 1
            ;;
    esac
}

configure_target

for required in "$REF_FASTA" "$TARGET_BED"; do
    if [[ ! -f "$required" ]]; then
        echo "[ERROR] Missing required file: $required"
        exit 1
    fi
done

# Run configuration summary for reproducibility/debugging.
echo "[INFO] Target: $TARGET"
echo "[INFO] Q filter: $Q_FILTER"
echo "[INFO] Reference: $REF_FASTA"
echo "[INFO] BED: $TARGET_BED"

function setlogs {
    echo "[INFO] Initializing pipeline logging"
    # Keep logging non-interactive.
    ls >/dev/null

    log_file="haplotype_script_log.txt"
    exec > >(tee -a "$log_file")
    exec 2>&1
}

function run_primary_workflow {
    local fastq="$1"
    local sample="$2"
    local out_dir="$3"

    echo "[INFO] Running primary consensus workflow for sample: $sample"
    if [[ "$TARGET" == "sars-cov-2" ]]; then
        echo "[INFO] Workflow: wf-artic/main.nf"
        /home/lbs/nextflow run wf-artic/main.nf \
            --scheme_name SARS-CoV-2 \
            --scheme_version Midnight-IDT/V1 \
            --fastq "$fastq" \
            --sample "$sample" \
            --artic_threads 16 \
            --max_len 4300 \
            --out_dir "$out_dir" \
            --basecaller_cfg dna_r10.4.1_e8.2_400bps_sup@v3.5.2
    else
        echo "[INFO] Workflow: epi2me-labs/wf-flu"
        /home/lbs/nextflow run epi2me-labs/wf-flu \
            --fastq "$fastq" \
            --override_basecaller_cfg dna_r10.4.1_e8.2_400bps_sup@v3.5.2 \
            --out_dir "$out_dir"
    fi
}

function collect_consensus {
    local output_file="$1"

    echo "[INFO] Collecting consensus sequences -> $output_file"
    shopt -s nullglob
    if [[ "$TARGET" == "sars-cov-2" ]]; then
        local files=( *nextflow/all_consensus.fasta artic_standalone/*.consensus.fasta *nextflow/*consensus.fasta )
        if (( ${#files[@]} == 0 )); then
            echo "[WARN] No SARS consensus files found"
            : > "$output_file"
        else
            cat "${files[@]}" > "$output_file"
        fi
    else
        local files=( *nextflow/*/consensus/draft.consensus.fasta )
        if (( ${#files[@]} == 0 )); then
            echo "[WARN] No flu consensus files found"
            : > "$output_file"
        else
            awk -v pat="$FLU_CONSENSUS_PATTERN" '
                /^>/ {keep = ($0 ~ pat)}
                keep {print}
            ' "${files[@]}" > "$output_file"
        fi
    fi
    shopt -u nullglob
}

function create_spikeonly_alignment {
    local input_fasta="$1"
    local output_fasta="$2"

    echo "[INFO] Creating target-region alignment: $output_fasta"
    if [[ ! -s "$input_fasta" ]]; then
        echo "[WARN] Input FASTA is empty: $input_fasta"
        : > "$output_fasta"
        return
    fi

    minimap2 -t 16 -a "$REF_FASTA" "$input_fasta" -t 16 | \
        /home/lbs/exe/miniforge3/bin/gofasta sam toMultiAlign --reference "$REF_FASTA" - | \
        awk -v s="$SUBSTR_START" -v l="$SUBSTR_LEN" '{print substr($1,1,74)}{print substr($0,s,l)}' | \
        awk '!/^$/' | sed '2~3d' > "$output_fasta"
}

function extractrunname {
    echo "[INFO] Detecting run name from FASTQ files"
    shopt -s nullglob
    local files=( *.fastq )
    shopt -u nullglob

    if (( ${#files[@]} == 0 )); then
        echo "[ERROR] No *.fastq files found in $(pwd)"
        exit 1
    fi

    runname=""
    for file in "${files[@]}"; do
        if [[ "$file" =~ ^(.*)BC[0-9]{2} ]]; then
            runname="${BASH_REMATCH[1]}"
            break
        fi
    done
    echo "[INFO] Detected run prefix: ${runname:-<none>}"
}

function extractqintersect {
    echo "[INFO] Filtering reads at Q${Q_FILTER} and extracting target-spanning reads"
    shopt -s nullglob
    local fastqs=( *.fastq )
    if (( ${#fastqs[@]} == 0 )); then
        echo "[WARN] No FASTQ files for extractqintersect"
        shopt -u nullglob
        return
    fi

    for fastq in "${fastqs[@]}"; do
        local out_fastq="${fastq%.fastq}.${Q_TAG}.intersect.fastq"
        echo "[INFO] Processing FASTQ: $fastq -> $out_fastq"
        cat "$fastq" | NanoFilt -q "$Q_FILTER" | \
            minimap2 -t 16 -ax map-ont "$REF_FASTA" - -t 16 | \
            samtools sort - | \
            bedtools intersect -wo -a "$TARGET_BED" -b - | \
            awk -v left="$INTERSECT_LEFT_MAX" '$5 < left' - | \
            awk -v right="$INTERSECT_RIGHT_MIN" '$6 > right' - | \
            cut -f7 - | seqtk subseq "$fastq" - > "$out_fastq"
    done
    shopt -u nullglob
}

function createbam {
    echo "[INFO] Mapping intersected reads and creating indexed BAM files"
    shopt -s nullglob
    local fastqs=( *."$Q_TAG".intersect.fastq )
    if (( ${#fastqs[@]} == 0 )); then
        echo "[WARN] No .${Q_TAG}.intersect.fastq files for BAM creation"
        shopt -u nullglob
        return
    fi

    for i in "${fastqs[@]}"; do
        local bam="${i%.fastq}.bam"
        echo "[INFO] Creating BAM: $bam"
        minimap2 -t 16 -ax map-ont "$REF_FASTA" "$i" -t 16 | samtools sort - > "$bam"
        samtools index "$bam"
    done
    shopt -u nullglob
}

function logqspanningreads {
    echo "[INFO] Logging count of target-spanning reads per barcode"
    local reads_log="${Q_TAG}_spanning_reads.txt"
    : > "$reads_log"

    shopt -s nullglob
    local fastqs=( *."$Q_TAG".intersect.fastq )
    for i in "${fastqs[@]}"; do
        local n_reads=$(( $(wc -l < "$i") / 4 ))
        echo "$i $n_reads" >> "$reads_log"
    done
    shopt -u nullglob
}

function runfreebayes {
    echo "[INFO] Calling variants with FreeBayes"
    shopt -s nullglob
    local bams=( *."$Q_TAG".intersect.bam )
    if (( ${#bams[@]} == 0 )); then
        echo "[WARN] No .${Q_TAG}.intersect.bam files for freebayes"
        shopt -u nullglob
        return
    fi

    for i in "${bams[@]}"; do
        echo "[INFO] FreeBayes on: $i"
        freebayes -f "$REF_FASTA" -F 0.01 -C 20 --pooled-continuous "$i" > "${i%.bam}.freebayes_0.01.tsv"
    done
    shopt -u nullglob
}

function findpositionsofvariance {
    echo "[INFO] Deriving positions of variance from FreeBayes output"
    shopt -s nullglob
    local tsvs=( *.freebayes_0.01.tsv )
    for i in "${tsvs[@]}"; do
        awk -F'\t' '$10 !~ /1\/1/ && $6 >= 100 {chars_in_d = length($4) - 1; for (i = $2; i <= $2 + chars_in_d; i++) print i}' "$i" > "${i%.tsv}_positionofvariance.txt"
    done
    shopt -u nullglob
}

function housekeeping {
    echo "[INFO] Organizing files into per-barcode directories"
    for i in {01..24}; do
        for prefix in BC barcode; do
            local pattern="*${prefix}${i}*"
            if ! compgen -G "$pattern" > /dev/null; then
                continue
            fi
            local barcode_dir="${runname}${prefix}${i}"
            local moved=0
            mkdir -p "$barcode_dir"
            shopt -s nullglob
            local bc_items=( $pattern )
            for item in "${bc_items[@]}"; do
                [[ "$item" == "$barcode_dir" ]] && continue
                mv "$item" "$barcode_dir/"
                moved=1
            done
            shopt -u nullglob
            if (( moved > 0 )); then
                echo "[INFO] Moved ${prefix}${i} files into ${barcode_dir}/"
            fi
        done
    done
}

function list_barcode_dirs {
    find . -maxdepth 1 -mindepth 1 -type d -printf '%f\n' | \
        awk '/(BC|barcode)[0-9][0-9]$/ {print}' | sort -u
}

function tidy_barcode_workspace {
    local outputfolder="${1:-haplotype_output}"
    echo "[INFO] Tidying intermediate files in $(pwd)"
    mkdir -p "$outputfolder" haplotype_working

    shopt -s nullglob
    local tsv_files=( *.tsv )
    if (( ${#tsv_files[@]} > 0 )); then mv "${tsv_files[@]}" haplotype_working/; fi

    local tsv_files2=( "$outputfolder"/*.tsv )
    if (( ${#tsv_files2[@]} > 0 )); then mv "${tsv_files2[@]}" haplotype_working/; fi

    local hap_fastqs=( *.haplotype.*.fastq )
    if (( ${#hap_fastqs[@]} > 0 )); then mv "${hap_fastqs[@]}" "$outputfolder"/; fi
    shopt -u nullglob
}

function select_barcode_fastq {
    # Prefer duplex-derived FASTQ names when available.
    BARCODE_FASTQ=""
    shopt -s nullglob
    local candidates=( *duplex."$Q_TAG".intersect.fastq )
    if (( ${#candidates[@]} == 0 )); then
        candidates=( *."$Q_TAG".intersect.fastq )
    fi
    shopt -u nullglob

    if (( ${#candidates[@]} == 0 )); then
        return 1
    fi

    BARCODE_FASTQ="${candidates[0]}"
    return 0
}

function haplotyping {
    echo "[INFO] Running haplotype reconstruction for each barcode"
    while IFS= read -r dir; do
        [[ -z "$dir" ]] && continue
        if [[ -d "$dir" ]]; then
            echo "Entering directory $dir"
            cd "$dir" || exit
            local outputfolder="haplotype_output"

            shopt -s nullglob
            local pos_files=( *_positionofvariance.txt )
            shopt -u nullglob
            if (( ${#pos_files[@]} == 0 )); then
                echo "[WARN] No positions-of-variance file in $dir"
                tidy_barcode_workspace "$outputfolder"
                cd ../
                continue
            fi
            local positions_file="${pos_files[0]}"

            if ! select_barcode_fastq; then
                echo "[WARN] No .${Q_TAG}.intersect FASTQ in $dir"
                tidy_barcode_workspace "$outputfolder"
                cd ../
                continue
            fi

            local fastq="$BARCODE_FASTQ"
            local base_prefix="${fastq%.${Q_TAG}.intersect.fastq}"
            local sample_prefix="${base_prefix%.duplex}"
            local intersect_fasta="${base_prefix}.${Q_TAG}.intersect.fasta"
            local spikeonly_fasta="${base_prefix}.${Q_TAG}.intersect.spikeonly.fasta"
            local output_file="$sample_prefix"
            local read_count=$(( $(wc -l < "$fastq") / 4 ))
            echo "[INFO] Sample: $sample_prefix | Reads in ${Q_TAG}.intersect FASTQ: $read_count"

            if [[ ! -s "$positions_file" ]] && (( read_count >= 10 )); then
                echo "[INFO] No variable positions detected; processing as a single haplotype"
                echo "${sample_prefix}: positions file is empty; single haplotype" > "${sample_prefix}.log.txt"
                conda activate nextflow
                run_primary_workflow "$fastq" "$sample_prefix" "${sample_prefix}_nextflow"
                conda deactivate >/dev/null 2>&1 || true
                collect_consensus "${sample_prefix}_haplotype_consensus.fasta"
                create_spikeonly_alignment "${sample_prefix}_haplotype_consensus.fasta" "${sample_prefix}_haplotype_consensus.spikeonly.fasta"
                tidy_barcode_workspace "$outputfolder"
                cd ../
                continue
            elif [[ ! -s "$positions_file" ]] && (( read_count < 10 )); then
                echo "[WARN] Insufficient reads for haplotype calling: $read_count"
                echo "${sample_prefix}: fails; not enough (<10) Q${Q_FILTER} spanning reads" > "${sample_prefix}.log.txt"
                tidy_barcode_workspace "$outputfolder"
                cd ../
                continue
            fi

            echo "[INFO] Variable positions detected; splitting into haplotypes"
            echo "${sample_prefix}: multiple haplotypes found. Start haplotyping" > "${sample_prefix}.log.txt"
            source /home/lbs/.bashrc

            # Rebuild multi-alignment from target-spanning high-quality reads.
            cat "$fastq" | /home/lbs/exe/miniforge3/bin/NanoFilt -q "$Q_FILTER" | \
                minimap2 -t 16 -ax map-ont "$REF_FASTA" - -t 16 | \
                samtools sort - | \
                bedtools intersect -wo -a "$TARGET_BED" -b - | \
                awk -v left="$INTERSECT_LEFT_MAX" '$5 < left' - | \
                awk -v right="$INTERSECT_RIGHT_MIN" '$6 > right' - | \
                cut -f7 - | seqtk subseq "$fastq" - | \
                seqtk seq -a - | \
                minimap2 -t 16 -ax map-ont "$REF_FASTA" - -t 16 | \
                /home/lbs/exe/miniforge3/bin/gofasta sam toMultiAlign --reference "$REF_FASTA" - > "$intersect_fasta"

            create_spikeonly_alignment "$intersect_fasta" "$spikeonly_fasta"

            # Keep only variant positions to define haplotype strings.
            {
                while read -r line; do
                    if [[ $line =~ ^\> ]]; then
                        echo "$line"
                    else
                        sequence="$line"
                        while read -r pos; do
                            character=$(echo "$sequence" | awk -v pos="$pos" '{print substr($0, pos, 1)}')
                            echo -n "$character"
                        done < "$positions_file"
                        echo
                    fi
                done < "$intersect_fasta"
            } > "$output_file"

            local output_tsv="${output_file}_positionsofinterest.tsv"
            : > "$output_tsv"
            local header=""
            local sequence=""

            while IFS= read -r line; do
                if [[ $line =~ ^\> ]]; then
                    if [[ -n $header ]]; then
                        echo -e "$header\t$sequence" >> "$output_tsv"
                    fi
                    header="$line"
                    sequence=""
                else
                    sequence="$sequence$line"
                fi
            done < "$output_file"
            if [[ -n $header ]]; then
                echo -e "$header\t$sequence" >> "$output_tsv"
            fi

            cut -f 2 "$output_tsv" | sort | uniq > "${output_tsv%.tsv}_uniques.tsv"
            if [[ -s "${output_tsv%.tsv}_uniques.tsv" ]]; then
                grep -wf <(cut -f1 "${output_tsv%.tsv}_uniques.tsv") "$output_tsv" | cut -f2 | sort | uniq -c | sort -nrk1,1 | awk -v OFS='\t' '{ print $2, $1 }' > "${output_tsv%.tsv}_counts.tsv"
            else
                : > "${output_tsv%.tsv}_counts.tsv"
            fi

            local rowNumber=0
            while IFS=$'\t' read -r searchString frequency; do
                [[ -z "$searchString" ]] && continue
                ((rowNumber++))
                echo -e "${searchString}\t${frequency}\t${rowNumber}" >> haplotyperank.txt
                grep -F -- "$searchString" *positionsofinterest.tsv | while IFS=$'\t' read -r dataValue dataKey; do
                    if [[ "$searchString" == "$dataKey" ]]; then
                        echo "$dataValue" >> "haplotype_${rowNumber}.txt"
                    fi
                done
            done < "${output_tsv%.tsv}_counts.tsv"

            shopt -s nullglob
            local hap_txt=( haplotype_*.txt )
            if (( ${#hap_txt[@]} > 0 )); then
                echo "[INFO] Building per-haplotype FASTQ files (${#hap_txt[@]} groups)"
                perl -i -pe 's/>//g' "${hap_txt[@]}"
                for haplotypetext in "${hap_txt[@]}"; do
                    local rank="${haplotypetext#haplotype_}"
                    rank="${rank%.txt}"
                    local linecount
                    linecount=$(wc -l < "$haplotypetext" | xargs)
                    seqtk subseq "$fastq" "$haplotypetext" > "${fastq%.fastq}.haplotype.${rank}.${linecount}.fastq"
                done
            fi
            shopt -u nullglob

            tidy_barcode_workspace "$outputfolder"

            cd "$outputfolder" || exit
            echo "[INFO] Generating haplotype-level consensuses in $outputfolder"
            sleep 5

            shopt -s nullglob
            local fastqs=( *.fastq )
            for i in "${fastqs[@]}"; do
                source /home/lbs/exe/miniforge3/etc/profile.d/conda.sh
                read_count=$(( $(wc -l < "$i") / 4 ))
                if (( read_count > 19 )); then
                    echo "running primary workflow for haplotypes >= 20 reads"
                    run_primary_workflow "$i" "${i%.fastq}" "${i%.fastq}_nextflow"
                elif (( read_count > 9 && read_count < 20 )) && [[ "$TARGET" == "sars-cov-2" ]]; then
                    echo "running artic standalone for SARS haplotypes >=10 & <20"
                    conda activate artic
                    mkdir -p artic_standalone
                    cd artic_standalone || exit
                    artic minion --medaka --normalise 200 --threads 16 --scheme-directory /home/lbs/Documents/SARS-CoV-2 --read-file ../"$i" Midnight-IDT/V1 "${i%.fastq}" --medaka-model r1041_e82_400bps_sup_variant_g615
                    conda deactivate >/dev/null 2>&1 || true
                    cd ../ || exit
                else
                    echo "$i: insufficient reads for consensus workflow"
                fi
            done

            mkdir -p haplotype_fastqs
            local moved_fastqs=( *.fastq )
            if (( ${#moved_fastqs[@]} > 0 )); then mv "${moved_fastqs[@]}" haplotype_fastqs/; fi
            shopt -u nullglob

            collect_consensus "${sample_prefix}_haplotype_consensus.fasta"
            create_spikeonly_alignment "${sample_prefix}_haplotype_consensus.fasta" "${sample_prefix}_haplotype_consensus.spikeonly.fasta"
            echo "[INFO] Completed haplotype consensus for $sample_prefix"

            cd ../../
        fi
    done < <(list_barcode_dirs)
}

function phylogeny {
    echo "[INFO] Running phylogeny (IQ-TREE2) on spike/HA target alignments"
    while IFS= read -r dir; do
        [[ -z "$dir" ]] && continue
        if [[ -d "$dir" ]]; then
            echo "Entering directory $dir"
            cd "$dir" || exit
            shopt -s nullglob
            local intersectforphylogeny=( *duplex."$Q_TAG".intersect.spikeonly.fasta *."$Q_TAG".intersect.spikeonly.fasta )
            if (( ${#intersectforphylogeny[@]} > 0 )); then
                echo "[INFO] IQ-TREE input: ${intersectforphylogeny[0]}"
                /home/lbs/exe/miniforge3/bin/iqtree2 -s "${intersectforphylogeny[0]}" -m K3Pu+F+I+G4 -alrt 1000 -T AUTO
            else
                echo "[WARN] No spikeonly alignment found for phylogeny in $dir"
            fi
            shopt -u nullglob
            cd ../
        fi
    done < <(list_barcode_dirs)
}

function annotatephylogeny {
    echo "[INFO] Building per-read phylogeny annotation tables"
    source /home/lbs/.bashrc
    while IFS= read -r dir; do
        [[ -z "$dir" ]] && continue
        if [[ -d "$dir/haplotype_output/haplotype_fastqs" ]]; then
            local samplename
            samplename=$(basename "$dir")
            cd "$dir/haplotype_output/haplotype_fastqs/" || exit
            echo "start phylogeny annotation for $samplename"
            echo -e "taxa\tcluster\tsample\tsample_cluster" > "$samplename.annotation.tsv"

            shopt -s nullglob
            local fastqs=( *.fastq )
            for i in "${fastqs[@]}"; do
                if [[ $(wc -l < "$i" | awk '{print $1/4}') -ge 10 ]]; then
                    awk 'NR%4==1' "$i" | while read -r id; do
                        count=$(awk 'NR%4==1' "$i" | wc -l)
                        echo -e "$id\t$count" >> "$samplename.annotation.tsv_temp.tsv"
                    done

                    if [[ -f "$samplename.annotation.tsv_temp.tsv" ]]; then
                        sed -i 's/@//g' "$samplename.annotation.tsv_temp.tsv"
                        sed -i 's/;/_/g' "$samplename.annotation.tsv_temp.tsv"
                        awk -F'\t' -v OFS='\t' -v token="$samplename" '{print $0, token}' "$samplename.annotation.tsv_temp.tsv" >> "$samplename.annotation.tsv_temp2.tsv"
                        awk -F'\t' 'BEGIN {OFS="\t"} {print $0, $3 "_" $2}' "$samplename.annotation.tsv_temp2.tsv" >> "$samplename.annotation.tsv"
                        rm -f "$samplename.annotation.tsv_temp.tsv" "$samplename.annotation.tsv_temp2.tsv"
                    fi
                fi
            done
            shopt -u nullglob

            mv "$samplename.annotation.tsv" ../../
            echo "[INFO] Wrote annotation table for $samplename"
            cd ../../../
        fi
    done < <(list_barcode_dirs)
}

# Call the functions sequentially
echo "[INFO] Starting haplovar run"
setlogs
echo "[INFO] Stage 1/8: detect run name"
extractrunname
echo "[INFO] Stage 2/8: filter + intersect reads"
extractqintersect
echo "[INFO] Stage 3/8: build BAMs"
createbam
echo "[INFO] Stage 4/8: log spanning-read counts"
logqspanningreads
echo "[INFO] Stage 5/8: call variants"
runfreebayes
echo "[INFO] Stage 6/8: extract variable positions"
findpositionsofvariance
echo "[INFO] Stage 7/8: organize barcode folders"
housekeeping
echo "[INFO] Stage 8/8: haplotype reconstruction"
haplotyping
if [[ "$treeresponse" == "yes" ]]; then
    phylogeny
    annotatephylogeny
fi
echo "[INFO] Completed haplovar run"
