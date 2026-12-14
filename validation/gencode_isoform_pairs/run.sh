#!/usr/bin/env bash
# GENCODE isoform-pair benchmark: how often Splice2Protein reconstructs the annotated protein
# of one GENCODE transcript from another transcript of the same gene and the splicing event
# that separates them. See README.md.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"

GTF="${1:-${S2P_GTF:-}}"
GENOME="${2:-${S2P_GENOME:-}}"
PROTEINS="${3:-${S2P_PROTEINS:-}}"
MAX_PER_TYPE="${S2P_MAX_PER_TYPE:-0}"
JAR="$ROOT/target/splice2protein.jar"

if [[ -z "$GTF" || -z "$GENOME" || -z "$PROTEINS" ]]; then
    echo "Usage: bash validation/gencode_isoform_pairs/run.sh GTF GENOME_FA PROTEIN_FA" >&2
    echo "Alternatively set S2P_GTF, S2P_GENOME and S2P_PROTEINS." >&2
    echo "GTF and PROTEIN_FA may be gzipped; GENOME_FA must be uncompressed with a .fai index." >&2
    exit 2
fi
for f in "$GTF" "$GENOME" "$PROTEINS"; do
    [[ -f "$f" ]] || { echo "ERROR: missing reference file: $f" >&2; exit 1; }
done
if [[ ! -f "${GENOME}.fai" ]]; then
    if command -v samtools >/dev/null 2>&1; then
        echo "Creating missing FASTA index with samtools faidx..."
        samtools faidx "$GENOME"
    else
        echo "ERROR: missing ${GENOME}.fai and samtools is unavailable." >&2
        exit 1
    fi
fi

WORK="$ROOT/build/validation/gencode_isoform_pairs"
PAIRS="$WORK/pairs"
rm -rf "$WORK"
mkdir -p "$PAIRS"
cd "$ROOT"

echo "===== INPUTS ====="
echo "GTF:      $GTF"
echo "Genome:   $GENOME"
echo "Proteins: $PROTEINS"
{ if [[ "$GTF" == *.gz ]]; then gzip -cd "$GTF"; else cat "$GTF"; fi; } 2>/dev/null \
    | awk '/^#/ {print "          " $0; next} {exit}' || true

echo
echo "===== BUILD ====="
if [[ "${S2P_SKIP_BUILD:-0}" == "1" && -f "$JAR" ]]; then
    echo "using existing $JAR (S2P_SKIP_BUILD=1)"
else
    mvn -q clean package
fi
java -jar "$JAR" --version

echo
echo "===== FIND GENCODE ISOFORM PAIRS ====="
python3 "$HERE/build_pairs.py" \
    --gtf "$GTF" \
    --genome "$GENOME" \
    --proteins "$PROTEINS" \
    --out "$PAIRS" \
    --max-per-type "$MAX_PER_TYPE"

run_format() {
    local fmt="$1" input="$2"
    local out="$WORK/run_$fmt"
    echo
    echo "===== SPLICE2PROTEIN: $fmt input ====="
    java -jar "$JAR" \
        --format "$fmt" \
        --input "$input" \
        --gtf "$PAIRS/panel.gtf" \
        --fasta "$GENOME" \
        --transcript-priority all \
        --fdr 0.05 \
        --dpsi 0.10 \
        --out "$out" \
        > "$WORK/stdout_$fmt.txt" \
        2> "$WORK/stderr_$fmt.txt"
    grep -E '^(events processed|failed events)' "$WORK/stderr_$fmt.txt" || true
    python3 "$HERE/score_pairs.py" \
        --format "$fmt" \
        --expected "$PAIRS/expected.tsv" \
        --results "$out" \
        --out "$WORK/score_$fmt" \
        | tee "$WORK/score_$fmt.txt"
}

run_format generic "$PAIRS/generic/events.s2p.tsv"
run_format rmats "$PAIRS/rmats"
run_format suppa2 "$PAIRS/suppa2/GENCODE_PAIRS.dpsi"

# one table across the three input formats
{
    printf 'input_format\t'
    head -1 "$WORK/score_generic/accuracy.tsv"
    for fmt in generic rmats suppa2; do
        tail -n +2 "$WORK/score_$fmt/accuracy.tsv" | sed "s/^/$fmt\t/"
    done
} > "$WORK/accuracy_all_formats.tsv"

echo
echo "===== NEGATIVE CONTROL: rMATS starts read as 1-based ====="
# The same events with every rMATS 0-based start shifted by one base. A benchmark that cannot
# fail proves nothing; this must score far below the real run.
NEG="$WORK/negative_control"
mkdir -p "$NEG/rmats/GENCODE_PAIRS"
for f in "$PAIRS"/rmats/GENCODE_PAIRS/*.MATS.JC.txt; do
    awk -F'\t' 'BEGIN{OFS="\t"} NR==1 {print; next} {$6 = $6 + 1; print}' "$f" \
        > "$NEG/rmats/GENCODE_PAIRS/$(basename "$f")"
done
java -jar "$JAR" --format rmats --input "$NEG/rmats" --gtf "$PAIRS/panel.gtf" --fasta "$GENOME" \
    --transcript-priority all --fdr 0.05 --dpsi 0.10 --out "$NEG/run" > /dev/null 2> "$NEG/stderr.txt"
python3 "$HERE/score_pairs.py" --format rmats --expected "$PAIRS/expected.tsv" \
    --results "$NEG/run" --out "$NEG/score" > "$NEG/score.txt"
sed -n '3,4p' "$NEG/score.txt"
neg_k=$(awk -F'\t' '$1=="all" && $2=="all" {print $5}' "$NEG/score/accuracy.tsv")
neg_n=$(awk -F'\t' '$1=="all" && $2=="all" {print $4}' "$NEG/score/accuracy.tsv")
if (( neg_n > 0 && neg_k * 2 > neg_n )); then
    echo "ERROR: the negative control reconstructed $neg_k of $neg_n pairs; the benchmark is not discriminating" >&2
    exit 1
fi

echo
echo "===== RESULT ====="
for fmt in generic rmats suppa2; do
    awk -F'\t' -v f="$fmt" '$1=="all" && $2=="all" && $3=="both" {
        printf "%-8s reconstructs the annotated protein for %.2f%% of %d GENCODE isoform pairs (95%% CI %.2f-%.2f%%); wrong protein: %d; no result: %d\n",
            f, 100*$8, $4, 100*$9, 100*$10, $6, $7 }' "$WORK/score_$fmt/accuracy.tsv"
done
echo
echo "By event type, strand and input format: $WORK/accuracy_all_formats.tsv"
echo "Every pair:                              $WORK/score_<format>/pair_results.tsv"
echo "Pairs not reconstructed:                 $WORK/score_<format>/mismatches.tsv"
echo "Label and NMD concordance:               $WORK/score_<format>/label_concordance.tsv, nmd_concordance.tsv"
echo "Pair-finding counts and exclusions:      $PAIRS/build_summary.tsv"
