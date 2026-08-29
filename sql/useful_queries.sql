-- Selected consequence counts
SELECT comparison, event_type, predicted_consequence, COUNT(*) AS n
FROM consequences
GROUP BY comparison, event_type, predicted_consequence
ORDER BY comparison, event_type, n DESC;

-- Expression-supported selected transcripts
SELECT comparison, event_type, event_id, gene_symbol, transcript_id,
       transcript_priority_rank, expression_tier,
       group1_mean_tpm, group2_mean_tpm, max_group_mean_tpm,
       predicted_consequence, severity
FROM consequences
WHERE expression_supported = 1
ORDER BY comparison, event_type, ABS(dpsi) DESC;

-- Events with no expression-supported candidate transcript
SELECT comparison, event_type, event_id, gene_symbol,
       COUNT(*) AS n_candidates,
       MAX(expression_supported) AS any_supported
FROM transcript_prioritization
GROUP BY comparison, event_type, event_id, gene_symbol
HAVING MAX(expression_supported) = 0
ORDER BY comparison, event_type, gene_symbol;

-- Review all transcript candidates for a specific event
SELECT transcript_id, transcript_priority_rank, selected_transcript,
       expression_supported, expression_tier,
       group1_mean_tpm, group2_mean_tpm,
       protein_coding, mane_select, mane_plus_clinical,
       appris_principal, ensembl_canonical, gencode_basic,
       priority_reason
FROM transcript_prioritization
WHERE comparison = 'comparison_A_vs_B'
  AND event_type = 'SE'
  AND event_id = '123'
ORDER BY transcript_priority_rank;

-- High-impact selected consequences
SELECT comparison, event_type, event_id, gene_symbol, transcript_id,
       fdr, dpsi, max_group_mean_tpm,
       predicted_consequence, severity
FROM consequences
WHERE severity = 'HIGH'
ORDER BY ABS(dpsi) DESC, fdr ASC;

-- Predicted NMD
SELECT comparison, event_type, event_id, gene_symbol, transcript_id,
       form1_name, form1_predicted_nmd,
       form2_name, form2_predicted_nmd,
       max_group_mean_tpm
FROM consequences
WHERE form1_predicted_nmd = 1 OR form2_predicted_nmd = 1
ORDER BY gene_symbol;

-- Run configuration
SELECT key, value
FROM run_metadata
ORDER BY key;

-- Domain annotations, after InterProScan import
SELECT c.comparison, c.event_type, c.event_id, c.gene_symbol, c.transcript_id,
       d.isoform_form, d.analysis, d.signature_accession,
       d.signature_description, d.start_aa, d.end_aa
FROM consequences c
JOIN domain_hits d
  ON c.comparison = d.comparison
 AND c.event_type = d.event_type
 AND c.event_id = d.event_id
 AND c.transcript_id = d.transcript_id
ORDER BY c.comparison, c.gene_symbol, c.transcript_id, d.isoform_form;
