#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="$ROOT/build/smoke_test"

if [[ ! -f "$ROOT/target/splice2protein.jar" ]]; then
  "$ROOT/build.sh"
fi

rm -rf "$WORK"
mkdir -p "$WORK"

cat > "$WORK/ref.fa" <<'FASTA'
>chr1
ATGATGATGATGATGATGATGATGATGATGATGATGATGATGATGATGATGATGATG
FASTA
printf 'chr1\t57\t6\t57\t58\n' > "$WORK/ref.fa.fai"

cat > "$WORK/annotation.gtf" <<'GTF'
chr1	test	transcript	1	51	.	+	.	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding"; tag "basic";
chr1	test	exon	1	9	.	+	.	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
chr1	test	CDS	1	9	.	+	0	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
chr1	test	start_codon	1	3	.	+	0	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
chr1	test	exon	20	28	.	+	.	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
chr1	test	CDS	20	28	.	+	0	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
chr1	test	exon	40	51	.	+	.	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
chr1	test	CDS	40	51	.	+	0	gene_id "GENE1"; gene_name "GENE1"; transcript_id "TX1"; transcript_type "protein_coding";
GTF

cat > "$WORK/events.s2p.tsv" <<'TSV'
comparison	event_type	event_id	gene_id	gene_symbol	chr	strand	fdr	dpsi	exon_start	exon_end
TEST_A_vs_B	SE	SE1	GENE1	GENE1	chr1	+	0.001	0.25	20	28
TSV

java -jar "$ROOT/target/splice2protein.jar" \
  --format generic \
  --input "$WORK/events.s2p.tsv" \
  --gtf "$WORK/annotation.gtf" \
  --fasta "$WORK/ref.fa" \
  --transcript-priority PRIMARY \
  --structure-prep \
  --structure-min-aa 1 \
  --out "$WORK/out" \
  > "$WORK/stdout.txt" \
  2> "$WORK/stderr.txt"

test -s "$WORK/out/splice_protein_consequences.tsv"
test -s "$WORK/out/transcript_prioritization.tsv"
test -s "$WORK/out/predicted_proteins.fasta"
test -s "$WORK/out/run_metadata.tsv"
test -s "$WORK/out/structure/structure_candidates.tsv"
test -s "$WORK/out/structure/alphafold_sequences.fasta"
test -d "$WORK/out/structure/alphafold3_inputs"
grep -q "If you use Splice2Protein, please cite:" "$WORK/stdout.txt"
java -jar "$ROOT/target/splice2protein.jar" --citation > "$WORK/citation.txt"
grep -q "Boateng-Sarfo G. Splice2Protein:" "$WORK/citation.txt"
grep -q "Version 1.2.1, 2026." "$WORK/citation.txt"
grep -q $'TEST_A_vs_B\tSE\tSE1' "$WORK/out/splice_protein_consequences.tsv"

echo "Smoke test passed."


# SUPPA2 local-event input regression test.
SUPPA="$WORK/suppa2"
mkdir -p "$SUPPA"
cat > "$SUPPA/test.dpsi" <<'TSV'
A_B_dPSI	A_B_p-val
GENE1;SE:chr1:9-20:28-40:+	0.25	0.001
TSV

java -jar "$ROOT/target/splice2protein.jar" \
  --format suppa2 \
  --input "$SUPPA/test.dpsi" \
  --gtf "$WORK/annotation.gtf" \
  --fasta "$WORK/ref.fa" \
  --transcript-priority primary \
  --out "$SUPPA/out" \
  > "$SUPPA/stdout.txt" \
  2> "$SUPPA/stderr.txt"

test -s "$SUPPA/out/splice_protein_consequences.tsv"
test -s "$SUPPA/out/suppa2_projection.tsv"
grep -q $'A_B\tSE\tGENE1;SE:chr1:9-20:28-40:+' "$SUPPA/out/splice_protein_consequences.tsv"
grep -q $'projected\tSE\tok' "$SUPPA/out/suppa2_projection.tsv"
echo "SUPPA2 input regression test passed."

# LeafCutter annotation-projection regression test.
LEAF="$WORK/leafcutter"
mkdir -p "$LEAF"
cat > "$LEAF/test_cluster_significance.txt" <<'TSV'
cluster	status	loglr	df	p	p.adjust
chr1:clu_1	Success	10	2	0.001	0.001
TSV
cat > "$LEAF/test_effect_sizes.txt" <<'TSV'
intron	logef	baseline	perturbed	deltapsi
chr1:9:20:clu_1	0.2	0.30	0.40	0.10
chr1:28:40:clu_1	0.2	0.30	0.40	0.10
chr1:9:40:clu_1	-0.5	0.40	0.15	-0.25
TSV

java -jar "$ROOT/target/splice2protein.jar" \
  --format leafcutter \
  --input "$LEAF" \
  --comparison-name A_B \
  --gtf "$WORK/annotation.gtf" \
  --fasta "$WORK/ref.fa" \
  --transcript-priority primary \
  --out "$LEAF/out" \
  > "$LEAF/stdout.txt" \
  2> "$LEAF/stderr.txt"

test -s "$LEAF/out/splice_protein_consequences.tsv"
test -s "$LEAF/out/leafcutter_projection.tsv"
grep -q $'A_B\tSE\tleafcutter:chr1:clu_1:SE:20-28' "$LEAF/out/splice_protein_consequences.tsv"
grep -q $'projected\tSE\tGENE1\tGENE1' "$LEAF/out/leafcutter_projection.tsv"

# --leafcutter-dpsi replaces --dpsi for LeafCutter input (the projected SE has |dpsi| = 0.25).
for cut in 0.3 0.2; do
  java -jar "$ROOT/target/splice2protein.jar" \
    --format leafcutter --input "$LEAF" --comparison-name A_B \
    --gtf "$WORK/annotation.gtf" --fasta "$WORK/ref.fa" --transcript-priority primary \
    --dpsi 0.5 --leafcutter-dpsi "$cut" \
    --out "$LEAF/out_cut_$cut" > /dev/null 2> "$LEAF/stderr_cut_$cut.txt"
  grep -q $'dpsi_cutoff\t'"$cut" "$LEAF/out_cut_$cut/run_metadata.tsv"
done
if grep -q 'leafcutter:chr1:clu_1:SE:20-28' "$LEAF/out_cut_0.3/splice_protein_consequences.tsv"; then
  echo "FAIL: --leafcutter-dpsi 0.3 should have filtered the |dpsi| = 0.25 event" >&2
  exit 1
fi
grep -q 'leafcutter:chr1:clu_1:SE:20-28' "$LEAF/out_cut_0.2/splice_protein_consequences.tsv"
echo "LeafCutter input regression test passed."

PARTIAL="$WORK/partial_cds"
mkdir -p "$PARTIAL"

python3 - <<PY
from pathlib import Path
p = Path("$PARTIAL/ref.fa")
seq = "A" * 700
p.write_text(">chr1\n" + seq + "\n")
Path(str(p) + ".fai").write_text("chr1\t700\t6\t700\t701\n")
PY

cat > "$PARTIAL/annotation.gtf" <<'GTF'
chr1	test	transcript	1	611	.	+	.	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; tag "cds_start_NF"; tag "cds_end_NF"; tag "mRNA_start_NF"; tag "mRNA_end_NF"; transcript_support_level "5";
chr1	test	exon	1	14	.	+	.	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "1";
chr1	test	CDS	1	14	.	+	1	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "1"; protein_id "PROT_PARTIAL";
chr1	test	exon	101	245	.	+	.	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "2";
chr1	test	CDS	101	245	.	+	2	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "2"; protein_id "PROT_PARTIAL";
chr1	test	exon	301	435	.	+	.	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "3";
chr1	test	CDS	301	435	.	+	1	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "3"; protein_id "PROT_PARTIAL";
chr1	test	exon	501	611	.	+	.	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "4";
chr1	test	CDS	501	611	.	+	1	gene_id "GENE2"; gene_name "GENE2"; transcript_id "TX_PARTIAL"; transcript_type "protein_coding"; exon_number "4"; protein_id "PROT_PARTIAL";
GTF

cat > "$PARTIAL/events.s2p.tsv" <<'TSV'
comparison	event_type	event_id	gene_id	gene_symbol	chr	strand	fdr	dpsi	exon_start	exon_end
PARTIAL_TEST	SE	SE_PARTIAL	GENE2	GENE2	chr1	+	0.0001	-0.58	301	435
TSV

java -jar "$ROOT/target/splice2protein.jar" \
  --format generic \
  --input "$PARTIAL/events.s2p.tsv" \
  --gtf "$PARTIAL/annotation.gtf" \
  --fasta "$PARTIAL/ref.fa" \
  --transcript-priority ANNOTATION \
  --out "$PARTIAL/out" \
  > "$PARTIAL/stdout.txt" \
  2> "$PARTIAL/stderr.txt"

HEADER=$(head -1 "$PARTIAL/out/splice_protein_consequences.tsv")
ROW=$(sed -n '2p' "$PARTIAL/out/splice_protein_consequences.tsv")

python3 - "$HEADER" "$ROW" <<'PY'
import sys
header = sys.argv[1].split("\t")
row = sys.argv[2].split("\t")
x = dict(zip(header, row))
assert x["predicted_consequence"] == "in_frame_deletion", x
assert x["cds_nt_length_difference"] == "-135", x
assert x["frame_preserved_by_length"] == "true", x
assert x["form1_predicted_nmd"] == "", x
assert x["form2_predicted_nmd"] == "", x
assert x["cds_completeness"] == "partial_cds_both", x
assert x["translation_confidence"] == "partial_cds_both", x
assert x["nmd_assessable"] == "false", x
assert x["transcript_support_level"] == "5", x
assert x["protein_id"] == "PROT_PARTIAL", x
assert x["first_cds_phase"] == "1", x
assert x["cds_phase_chain_consistent"] == "true", x
PY

if [[ -s "$PARTIAL/out/predicted_proteins.fasta" ]]; then
  echo "ERROR: partial 5-prime CDS unexpectedly produced a protein FASTA sequence" >&2
  exit 1
fi

echo "Partial-CDS regression test passed."

if command -v Rscript >/dev/null 2>&1; then
  Rscript -e 'parse(file="scripts/plot_splice2protein.R")' >/dev/null
  echo "plot script syntax test passed."
fi

java -jar "$ROOT/target/splice2protein.jar" --version | grep -q '^splice2protein 1.2.1$'

# AlphaFold 3 import regression test.
AF3="$WORK/af3"
mkdir -p "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion" \
         "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping"

cat > "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion_summary_confidences.json" <<'JSON'
{"ptm":0.70,"ranking_score":0.75,"fraction_disordered":0.10,"has_clash":false,"chain_ptm":[0.70]}
JSON
cat > "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion_confidences.json" <<'JSON'
{"atom_plddts":[80.0,90.0,70.0]}
JSON
touch "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion/s2p_test_a_vs_b_se_se1_gene1_tx1_inclusion_model.cif"

cat > "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping_summary_confidences.json" <<'JSON'
{"ptm":0.60,"ranking_score":0.65,"fraction_disordered":0.15,"has_clash":false,"chain_ptm":[0.60]}
JSON
cat > "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping_confidences.json" <<'JSON'
{"atom_plddts":[70.0,75.0,80.0]}
JSON
touch "$AF3/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping/s2p_test_a_vs_b_se_se1_gene1_tx1_skipping_model.cif"

java -jar "$ROOT/target/splice2protein.jar" \
  --format generic \
  --input "$WORK/events.s2p.tsv" \
  --gtf "$WORK/annotation.gtf" \
  --fasta "$WORK/ref.fa" \
  --transcript-priority primary \
  --structure-prep \
  --structure-min-aa 1 \
  --alphafold-results "$AF3" \
  --out "$WORK/out_af3" \
  > "$WORK/af3_stdout.txt" \
  2> "$WORK/af3_stderr.txt"

test -s "$WORK/out_af3/structure/alphafold_summary.tsv"
test -s "$WORK/out_af3/structure/alphafold_form_comparison.tsv"
grep -q $'0.700000\t0.700000\t0.750000' "$WORK/out_af3/structure/alphafold_summary.tsv"
grep -q 'model_confidence_and_geometry_only' "$WORK/out_af3/structure/alphafold_form_comparison.tsv"
echo "alphafold import regression test passed."

# Behaviour tests: biological calls on designed transcripts (both strands, every event type,
# NMD, transcript ranking, dPSI orientation, AlphaFold 3 import).
if command -v python3 >/dev/null 2>&1; then
  python3 "$ROOT/tests/behaviour_tests.py" --jar "$ROOT/target/splice2protein.jar"
else
  echo "python3 not found: behaviour tests skipped"
fi
