# structure prediction preparation

splice2protein does not bundle or execute alphafold. instead, it prepares selected splice-derived proteins for external structure prediction and can import alphafold 3 confidence outputs afterward.

this keeps the java runtime small and prevents a predicted structure from being treated as experimental evidence.

## prepare candidates

```bash
java -jar target/splice2protein.jar \
  --input rmats \
  --gtf annotation.gtf \
  --fasta genome.fa \
  --out results \
  --structure-prep
```

optional controls:

```text
--structure-format fasta|alphafold3|both
--structure-min-aa 30
--structure-include-nmd
```

by default, predicted nmd events are excluded from structure prediction because stable protein production is uncertain.

## outputs

```text
structure/
├── structure_candidates.tsv
├── alphafold_sequences.fasta
└── alphafold3_inputs/
    └── *.json
```

`structure_candidates.tsv` records whether a selected event-transcript pair is structure-ready and why an event was excluded.

partial cds models, unavailable protein sequences, unchanged proteins, utr-only events, noncoding transcripts, and proteins below the length threshold are not structure-ready.

## alphafold 3 inputs

json files use monomer protein jobs and the local alphafold 3 input dialect. sequence prediction is performed externally.

example external run:

```bash
python run_alphafold.py \
  --input_dir results/structure/alphafold3_inputs \
  --output_dir alphafold_results
```

alphafold installation, model weights, databases, hardware requirements, and terms of use remain the responsibility of the alphafold installation.

## import alphafold confidence outputs

rerun splice2protein with the same analysis inputs and:

```bash
--structure-prep \
--alphafold-results /path/to/alphafold_results
```

this writes:

```text
structure/alphafold_summary.tsv
structure/alphafold_form_comparison.tsv
```

imported metrics currently include:

```text
ptm
chain_ptm
ranking_score
fraction_disordered
has_clash
mean_atom_plddt
```

`alphafold_form_comparison.tsv` compares confidence summaries between the two splice forms. it does not calculate structural rmsd and does not claim that a change in confidence is a structural disruption.
