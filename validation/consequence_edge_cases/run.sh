#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
WORK="$ROOT/build/validation/consequence_edge_cases"
OUT="$WORK/results"

cd "$ROOT"

echo "===== FULL MAVEN BUILD ====="
mvn clean package

echo
echo "===== EXISTING REGRESSION SUITE ====="
./smoke_test.sh

echo
echo "===== GENERATE CONSEQUENCE EDGE-CASE TRUTH SET ====="
rm -rf "$WORK"
mkdir -p "$WORK"

python3 "$HERE/generate_truth_set.py" --out "$WORK"

echo
echo "===== RUN SPLICE2PROTEIN ====="
java -jar "$ROOT/target/splice2protein.jar" \
  --format generic \
  --input "$WORK/events.s2p.tsv" \
  --gtf "$WORK/truth.gtf" \
  --fasta "$WORK/truth.fa" \
  --transcript-priority annotation \
  --fdr 0.05 \
  --dpsi 0.10 \
  --out "$OUT" \
  > "$WORK/stdout.txt" \
  2> "$WORK/stderr.txt"

grep -q '^failed events: 0$' "$WORK/stderr.txt"

echo
echo "===== VALIDATE EXACT EXPECTED RESULTS ====="
python3 "$HERE/validate_results.py" \
  --expected "$WORK/expected.tsv" \
  --results "$OUT"

echo
echo "===== EDGE-CASE VALIDATION COMPLETE ====="
echo "Truth-set files: $WORK"
echo "Consequence table: $OUT/splice_protein_consequences.tsv"
