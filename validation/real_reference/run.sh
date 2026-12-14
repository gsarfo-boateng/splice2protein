#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"

GTF="${1:-${S2P_GTF:-}}"
GENOME="${2:-${S2P_GENOME:-}}"
PROTEINS="${3:-${S2P_PROTEINS:-}}"

if [[ -z "$GTF" || -z "$GENOME" || -z "$PROTEINS" ]]; then
    echo "Usage: bash validation/real_reference/run.sh GTF GENOME_FA PROTEIN_FA" >&2
    echo "Alternatively set S2P_GTF, S2P_GENOME, and S2P_PROTEINS." >&2
    exit 2
fi

WORK="$ROOT/build/validation/real_reference"
PANEL="$WORK/panel"
OUT="$WORK/results"

cd "$ROOT"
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

echo "===== REAL REFERENCE INPUTS ====="
echo "GTF:      $GTF"
echo "Genome:   $GENOME"
echo "Proteins: $PROTEINS"

echo
echo "===== FULL MAVEN BUILD ====="
mvn clean package

echo
echo "===== EXISTING REGRESSION SUITE ====="
./smoke_test.sh

echo
echo "===== BUILD 30-TRANSCRIPT GENCODE PANEL ====="
rm -rf "$WORK"
mkdir -p "$PANEL"
python3 "$HERE/build_panel.py" \
  --gtf "$GTF" \
  --genome "$GENOME" \
  --proteins "$PROTEINS" \
  --out "$PANEL" \
  --per-bucket 5 \
  --shortlist 300

echo
echo "===== PANEL MANIFEST ====="
column -t -s $'\t' "$PANEL/panel_manifest.tsv" 2>/dev/null || cat "$PANEL/panel_manifest.tsv"

echo
echo "===== RUN SPLICE2PROTEIN ====="
java -jar "$ROOT/target/splice2protein.jar" \
  --format generic \
  --input "$PANEL/events.s2p.tsv" \
  --gtf "$PANEL/panel.gtf" \
  --fasta "$GENOME" \
  --transcript-priority annotation \
  --fdr 0.05 \
  --dpsi 0.10 \
  --out "$OUT" \
  > "$WORK/stdout.txt" \
  2> "$WORK/stderr.txt"

grep -q '^failed events: 0$' "$WORK/stderr.txt"

echo
echo "===== EXACT REFERENCE-PROTEIN VALIDATION ====="
python3 "$HERE/validate_results.py" \
  --expected "$PANEL/expected.tsv" \
  --results "$OUT"

echo
echo "===== REAL-REFERENCE VALIDATION COMPLETE ====="
echo "Panel manifest:    $PANEL/panel_manifest.tsv"
echo "Consequence table: $OUT/splice_protein_consequences.tsv"
echo "Run stderr:        $WORK/stderr.txt"
