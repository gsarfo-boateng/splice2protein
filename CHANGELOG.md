# Changelog

## 1.2.1: correctness fixes before public release

Correctness fixes (each reproduced first in `tests/behaviour_tests.py`):

- A5SS/A3SS: a transcript is matched to the event only if it carries the long or the short exon exactly.
  Previously a transcript whose exon merely overlapped the event was accepted, both "forms" were identical,
  and the event was reported as `no_predicted_protein_change`.
- NMD: `predicted_nmd` is called only when the event changes NMD sensitivity (exactly one form is sensitive).
  When the annotated transcript is itself NMD-sensitive (both forms), the event is classified by its protein
  effect and `nmd_status` reports `both`. NMD is now evaluated before the UTR label, so a 3'UTR event that
  creates or removes the junction that triggers NMD is no longer reported as `utr_only`.
- New class `in_frame_premature_stop` (high): a frame-preserving event whose reconstructed protein ends earlier
  than a plain insertion or deletion would (for example, a retained intron or exon with an in-frame stop).
  Previously labelled `in_frame_insertion`. A protein that is longer than expected is reported as
  `possible_stop_loss_or_extended_orf`.
- New class `in_frame_substitution` (moderate) for frame-preserving MXE swaps, previously labelled deletion/insertion.
- Transcript ranking: in every priority mode, coding models rank ahead of NMD/non-stop-decay models and of
  transcripts without a CDS, so a better-expressed non-coding transcript no longer displaces the coding one.
  Within a coding class, mean TPM now ranks before replicate count.
- Expression support requires the same group to meet both the mean-TPM and the replicate criterion.
  Expression tiers scale with `--min-tpm` (10x, 1x, 0.1x; unchanged at the default of 1 TPM). A warning is
  printed when `--min-replicates` exceeds every group's size.
- AlphaFold import: form1/form2 now follow the consequence table's order. They were sorted by form name, so for
  RI events form1 was the retained form and the deltas were oriented opposite to the consequence table (SE, A5SS,
  A3SS and MXE were unaffected). `has_clash` is read whether written as true/false or 0/1.
- `build.sh` no longer fails when the JVM prints a "Picked up JAVA_TOOL_OPTIONS" line.
- UTR label: GTF CDS records exclude the stop codon, so an A5SS/A3SS event whose alternative splice site breaks
  a stop codon split across an exon junction was located in the 3'UTR and labelled `utr_only`, although the
  protein is extended. The stop codon now counts as coding for `cds_location`, and `utr_only` is given only when
  the two translations are identical. Found by the GENCODE isoform-pair benchmark (ACADM, CACNA1A).
- In-frame labels near the stop codon: when both forms stop at the same codon, the change is labelled as an
  internal in-frame change; when the event contains the reference stop codon, the label follows the alternative
  protein (premature stop or extension). Previously an MXE just before a stop codon that starts the next exon
  could be called an extension (RPS24), and an MXE exon carrying the stop codon a substitution (POMK). Found by
  the GENCODE isoform-pair benchmark.

Domain and feature impact (new):

- `domain_impact.tsv`: each domain on either protein form is mapped to the other form through their shared
  residues and reported as retained, altered, truncated or lost. It records the residues and fraction
  retained, the mapped coordinates, and whether the other form is predicted NMD-sensitive.
- Domain inputs:
  - `--domains`: domains of annotated proteins, in a long table or an Ensembl BioMart export, matched by
    transcript or protein ID and version;
  - `--hmmer-domtbl`: hmmsearch or hmmscan `--domtblout` of `predicted_proteins.fasta`;
  - `--interpro`: InterProScan TSV of the same FASTA, now also used for impact.

  `--domain-databases` selects member databases (default Pfam).
- `alternative_form_annotated_transcripts`: annotated transcripts whose protein is identical to the
  reconstructed form. With `--domains`, their domains are used for that form, so gains are assessed without
  running a domain search.

New output (columns appended to `splice_protein_consequences.tsv`; existing columns unchanged):

- `reference_form`: the form that is the annotated transcript.
- `alternative_form_annotated_transcripts`, `domain_sources`, `form1_domains`, `form2_domains`,
  `domains_changed`, `domain_changes` (see above).
- `nmd_status` (form1_only, form2_only, both, neither, not_assessable) and `nmd_sensitive_form`.
- `dpsi_form`, `dpsi_direction`, `form1_dpsi_group2_minus_group1`: what the caller's dPSI measures and the change
  in form1 usage on one scale for every caller (rMATS group1 - group2 and, for MXE on the minus strand, the 2nd exon;
  SUPPA2 and LeafCutter condition2 - condition1). Generic TSV input can declare `dpsi_form` and `dpsi_direction`.

Structure prediction:

- Structure priority: in-frame changes high; truncations, frameshifts and extensions moderate; others low.
- `structure_candidates.tsv` gains `shared_prefix_aa` and `shared_suffix_aa`.
- `alphafold_form_comparison.tsv` adds pLDDT for the shared residues and for each form's own residues, and the
  C-alpha RMSD of the shared residues after optimal superposition (read from the model mmCIF).
  `alphafold_summary.tsv` adds `mean_residue_plddt`.
- `--structure-seeds N` writes model seeds 1..N into each AlphaFold 3 job (default 1).

Plots:

- Summary plots count events (top-ranked transcript per event), not event-transcript rows, and state n and the mode.
- One fixed colour per consequence (grouped by severity) and per severity level in every figure; severity ordered
  high > moderate > low. Consequences by event type are shown as one small bar chart per event type.
- The dPSI scatter uses `form1_dpsi_group2_minus_group1`.

Follow-up fixes:

- SE/MXE transcript choice: transcripts that join the event's exon(s) to the caller's flanking exons (the
  caller's skipping junction) are preferred right after coding class, in every mode. Flanks come from rMATS
  directly, from SUPPA2 and LeafCutter event coordinates, or from optional generic columns
  `upstream_exon_end` / `downstream_exon_start`. New column `flanks_match` in both output tables.
- `--count-mode both` reports each rMATS event once: events significant in either the JC or the JCEC table,
  with JCEC statistics when significant in both (previously every such event appeared twice).
- `--leafcutter-dpsi` sets a separate |dPSI| cutoff for LeafCutter input. `run_metadata.tsv` now records
  `fdr_cutoff` and `dpsi_cutoff`.
- New column `nmd_form_dpsi_group2_minus_group1`: the change in usage of the NMD-sensitive form, so events
  where the NMD-sensitive isoform rises can be filtered in one step.
- New columns `form1_nmd_escape_flags` / `form2_nmd_escape_flags`: `start_proximal_ptc` (< 200 coding nt
  from the start codon) and `long_exon_ptc` (exon > 400 nt) for forms the 50-nt rule calls NMD-sensitive,
  following Lindeboom et al. 2016. The NMD call itself is unchanged.
- SUPPA2: the runtime message and docs state that BH correction runs per `.dpsi` file and comparison.
- `build.sh` skips macOS `._*` files when compiling and removes them from the build, so the jar never
  contains them.
- The archived v1.1.0 R analysis is marked as superseded; its chi-square tests are not valid inference.

Tests:

- `tests/behaviour_tests.py` (standard library only), run by `smoke_test.sh`: designed transcripts on both
  strands, every event type, NMD and its escape flags, ranking and flank matching, expression support,
  dPSI orientation, rMATS count modes and AlphaFold 3 import (58 checks).
- `smoke_test.sh` checks that `--leafcutter-dpsi` replaces `--dpsi` for LeafCutter input.

## 1.2.1

- Removed picocli runtime dependency.
- Removed HTSJDK runtime dependency and added a local `.fai`-based FASTA reader.
- Removed SQLite JDBC and SLF4J runtime dependencies from the core program.
- Added `run_metadata.tsv` as a portable run record.
- `--interpro` now normalizes InterProScan output to `domain_hits.tsv` instead of importing it into SQLite.
- Added JDK-only `build.sh` and Windows `build.ps1` build scripts.
- Kept the output JAR name stable as `splice2protein.jar`.
- Kept automatic citation printing after successful runs.
- Added `--citation` to print the standalone software citation and exit, matching the APAURA command-line workflow.

## 1.2.0

- Added caller-independent generic TSV input.
- Added input-adapter architecture for rMATS and generic events.

## 1.2.1 current development update

- preserved gtf cds phase and incomplete-cds annotations during transcript modeling
- prevented confident nmd calls when translation boundaries are unresolved
- added cds completeness and transcript-support-aware prioritization
- changed splice2protein-generated table headers, categories, statuses, severity labels, and console summaries to lowercase while preserving source identifiers and protein sequences
- added optional plotting through the bundled `scripts/plot_splice2protein.R` companion with svg, pdf, png, html, or all output modes
- added `--structure-prep` for structure candidate selection, fasta export, and alphafold 3 json preparation
- added optional alphafold 3 confidence import through `--alphafold-results`
- restored canonical uppercase event labels `SE`, `MXE`, `RI`, `A3SS`, and `A5SS` while retaining lowercase generated consequence/status vocabulary
- added native SUPPA2 local-event `.dpsi` input with per-comparison Benjamini-Hochberg adjustment
- added conservative annotation-aware LeafCutter projection for unambiguous `SE`, `A3SS`, and `A5SS` topologies with an audit table for unresolved clusters
- added built-in `splice2protein`, `okabe_ito`, and `viridis` plot palettes plus user-defined hexadecimal colors
- retained version 1.2.1
