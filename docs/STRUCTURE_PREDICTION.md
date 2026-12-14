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
--structure-seeds 1
--structure-include-nmd
```

by default, predicted nmd events are excluded from structure prediction because stable protein production is uncertain. an event is `predicted_nmd` only when it changes nmd sensitivity; events on transcripts whose annotated form is already nmd-sensitive are classified by their protein effect and are not excluded.

`--structure-seeds n` writes model seeds 1..n into each alphafold 3 job. alphafold 3 samples several structures per seed; more than one seed makes a confidence difference between the two forms less dependent on a single run.

`structure_priority` ranks candidates by how much a model of the two forms can show:

| priority | consequences |
|---|---|
| high | in-frame deletion, insertion, substitution or sequence change (the protein keeps its register, so a model can show which part of a fold is gained, lost or swapped) |
| moderate | in-frame premature stop, frameshift, stop loss / extension, other altered sequence (mostly sequence that will be modelled as disordered) |
| low | others, including predicted nmd when `--structure-include-nmd` is set |

`structure_candidates.tsv` also records `shared_prefix_aa` and `shared_suffix_aa`: the numbers of identical n-terminal and c-terminal residues the two forms share.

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

imported metrics include:

```text
ptm
chain_ptm
ranking_score
fraction_disordered
has_clash            (read whether written as true/false or 0/1)
mean_atom_plddt      (mean over atoms, from *_confidences.json)
mean_residue_plddt   (mean over residues, from *_model.cif)
```

`alphafold_form_comparison.tsv` compares the two forms in form1/form2 order (deltas are form2 - form1). because the two
forms differ in length, whole-protein means mix a confidence change with a length change, so it also reports:

```text
shared_residues          identical n-terminal prefix + c-terminal suffix
form1_shared_plddt       mean residue plddt over the shared residues in each form
form2_shared_plddt
delta_shared_plddt
form1_unique_residues    residues present only in that form
form1_unique_plddt
form2_unique_residues
form2_unique_plddt
shared_region_ca_rmsd    c-alpha rmsd of the shared residues after optimal superposition (angstrom)
```

these describe model confidence and model geometry only (`model_confidence_and_geometry_only`). a confident model is not
evidence that an isoform folds stably or is produced in cells.
