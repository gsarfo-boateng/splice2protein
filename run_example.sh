#!/usr/bin/env bash
set -Eeuo pipefail

# Strict expression-aware primary transcript selection.
splice2protein \
  --format rmats \
  --count-mode JCEC \
  --input /path/to/rmats/results \
  --gtf /path/to/annotation.gtf \
  --fasta /path/to/genome.fa \
  --sample-sheet /path/to/samples.tsv \
  --salmon-dir /path/to/salmon \
  --transcript-priority EXPRESSION \
  --min-tpm 1 \
  --min-replicates 2 \
  --out protein_consequences \
  --fdr 0.05 \
  --dpsi 0.10
