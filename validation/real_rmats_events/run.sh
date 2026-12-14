#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
RMATS="${1:-${S2P_RMATS_DIR:-}}"
GTF="${2:-${S2P_GTF:-}}"
GENOME="${3:-${S2P_GENOME:-}}"
PROTEINS="${4:-${S2P_PROTEINS:-}}"

if [[ -z "$RMATS" || -z "$GTF" || -z "$GENOME" || -z "$PROTEINS" ]]; then
    echo "Usage: bash validation/real_rmats_events/run.sh RMATS_DIR GTF GENOME_FA PROTEIN_FA" >&2
    echo "Alternatively set S2P_RMATS_DIR, S2P_GTF, S2P_GENOME, and S2P_PROTEINS." >&2
    exit 2
fi
WORK="$ROOT/build/validation/real_rmats_events";PANEL="$WORK/panel";OUT="$WORK/results"
cd "$ROOT"
for f in "$RMATS/SE.MATS.JCEC.txt" "$RMATS/A5SS.MATS.JCEC.txt" "$RMATS/A3SS.MATS.JCEC.txt" "$RMATS/MXE.MATS.JCEC.txt" "$RMATS/RI.MATS.JCEC.txt" "$GTF" "$GENOME" "$PROTEINS"; do [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
if [[ ! -f "${GENOME}.fai" ]]; then command -v samtools >/dev/null 2>&1 && samtools faidx "$GENOME" || { echo "ERROR: missing ${GENOME}.fai" >&2; exit 1; }; fi
echo "===== FULL MAVEN BUILD =====";mvn clean package
echo;echo "===== EXISTING REGRESSION SUITE =====";./smoke_test.sh
echo;echo "===== BUILD 30-EVENT REAL rMATS TRUTH PANEL =====";rm -rf "$WORK";mkdir -p "$PANEL"
python3 "$HERE/build_panel.py" --rmats "$RMATS" --gtf "$GTF" --genome "$GENOME" --proteins "$PROTEINS" --out "$PANEL" --fdr 0.05 --dpsi 0.10
echo;echo "===== PANEL MANIFEST =====";column -t -s $'\t' "$PANEL/panel_manifest.tsv" 2>/dev/null || cat "$PANEL/panel_manifest.tsv"
echo;echo "===== RUN SPLICE2PROTEIN ON FILTERED REAL rMATS PANEL ====="
java -jar "$ROOT/target/splice2protein.jar" --format rmats --count-mode jcec --comparison-name MEC1_EV_vs_U1A3C --input "$PANEL/rmats" --gtf "$PANEL/panel.gtf" --fasta "$GENOME" --transcript-priority annotation --fdr 0.05 --dpsi 0.10 --out "$OUT" >"$WORK/stdout.txt" 2>"$WORK/stderr.txt"
grep -q '^failed events: 0$' "$WORK/stderr.txt"
echo;echo "===== EXACT REAL-EVENT VALIDATION =====";python3 "$HERE/validate_results.py" --expected "$PANEL/expected.tsv" --results "$OUT"
echo;echo "===== LAYER-4 VALIDATION COMPLETE =====";echo "Manifest: $PANEL/panel_manifest.tsv";echo "Consequence table: $OUT/splice_protein_consequences.tsv";echo "stderr: $WORK/stderr.txt"
