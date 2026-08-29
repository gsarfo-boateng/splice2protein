# Upgrade to Splice2Protein 1.1.0 on an HPC cluster

## 1. Preserve the current source tree if desired

```bash
cd ~
mv splice2protein splice2protein_v1.0.1
```

## 2. Unpack version 1.1.0

```bash
unzip splice2protein-1.1.0-source.zip
mv splice2protein-1.1.0 splice2protein
cd splice2protein
```

If the archive is unpacked directly as `splice2protein`, simply `cd` into it.

## 3. Rebuild with the existing Apptainer setup

```bash
module load apptainer/1.3.5
bash install_splice2protein_hpc_apptainer.sh "$HOME/.local"
```

The Java 17/Maven container from the earlier installation can be reused.

## 4. Verify the installed version

```bash
export PATH="$HOME/.local/bin:$PATH"
splice2protein --version
```

Expected:

```text
1.1.0
```

## 5. Prepare a transcript-expression sample sheet

Use either absolute `quant.sf` paths:

```text
comparison\tgroup\tsample\tquant_sf
comparison_A_vs_B\tgroup1\tA_rep1\t/path/to/A_rep1/quant.sf
comparison_A_vs_B\tgroup2\tB_rep1\t/path/to/B_rep1/quant.sf
```

or omit `quant_sf` and provide `--salmon-dir` when the layout is:

```text
<salmon-dir>/<sample>/quant.sf
```

## 6. Recommended strict expression-aware run

```bash
splice2protein \
  --input /path/to/rmats \
  --gtf /path/to/annotation.gtf \
  --fasta /path/to/genome.fa \
  --count-mode JCEC \
  --sample-sheet samples.tsv \
  --salmon-dir /path/to/salmon \
  --transcript-priority EXPRESSION \
  --min-tpm 1 \
  --min-replicates 2 \
  --fdr 0.05 \
  --dpsi 0.10 \
  --out protein_consequences_prioritized
```

Use a new output directory for easy comparison with the v1.0.1 all-transcript run.
