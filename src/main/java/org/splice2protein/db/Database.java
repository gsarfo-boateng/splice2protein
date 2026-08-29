package org.splice2protein.db;

import org.splice2protein.model.ConsequenceResult;
import org.splice2protein.model.ExpressionMetrics;
import org.splice2protein.model.TranscriptPriority;

import java.nio.file.Path;
import java.sql.*;

public class Database implements AutoCloseable {
    private final Connection conn;

    public Database(Path db) throws SQLException {
        conn = DriverManager.getConnection("jdbc:sqlite:" + db.toAbsolutePath());
        try (Statement st = conn.createStatement()) {
            st.execute("PRAGMA journal_mode=WAL");
            st.execute("PRAGMA synchronous=NORMAL");
            st.execute("PRAGMA foreign_keys=ON");
        }
        createSchema();
    }

    private void createSchema() throws SQLException {
        try (Statement st = conn.createStatement()) {
            st.execute("""
                CREATE TABLE IF NOT EXISTS consequences (
                  comparison TEXT NOT NULL,
                  event_type TEXT NOT NULL,
                  event_id TEXT,
                  gene_id TEXT,
                  gene_symbol TEXT,
                  transcript_id TEXT NOT NULL,
                  transcript_type TEXT,
                  strand TEXT,
                  fdr REAL,
                  dpsi REAL,
                  cds_location TEXT,
                  form1_name TEXT,
                  form2_name TEXT,
                  form1_nt_length INTEGER,
                  form2_nt_length INTEGER,
                  nt_length_difference INTEGER,
                  form1_translation_status TEXT,
                  form2_translation_status TEXT,
                  form1_protein_length INTEGER,
                  form2_protein_length INTEGER,
                  form1_stop_aa INTEGER,
                  form2_stop_aa INTEGER,
                  form1_predicted_nmd INTEGER,
                  form2_predicted_nmd INTEGER,
                  protein_sequence_changed INTEGER,
                  first_aa_difference INTEGER,
                  protein_length_difference INTEGER,
                  frame_preserved_by_length INTEGER,
                  predicted_consequence TEXT,
                  severity TEXT,
                  transcript_priority_rank INTEGER,
                  selected_transcript INTEGER,
                  priority_mode TEXT,
                  expression_data_available INTEGER,
                  expression_supported INTEGER,
                  expression_tier TEXT,
                  group1_mean_tpm REAL,
                  group2_mean_tpm REAL,
                  max_group_mean_tpm REAL,
                  group1_replicates_at_min_tpm INTEGER,
                  group2_replicates_at_min_tpm INTEGER,
                  min_tpm REAL,
                  min_replicates INTEGER,
                  protein_coding INTEGER,
                  mane_select INTEGER,
                  mane_plus_clinical INTEGER,
                  appris_principal INTEGER,
                  ensembl_canonical INTEGER,
                  gencode_basic INTEGER,
                  priority_reason TEXT,
                  PRIMARY KEY (comparison, event_type, event_id, transcript_id)
                )
            """);

            st.execute("""
                CREATE TABLE IF NOT EXISTS transcript_prioritization (
                  comparison TEXT NOT NULL,
                  event_type TEXT NOT NULL,
                  event_id TEXT,
                  gene_id TEXT,
                  gene_symbol TEXT,
                  transcript_id TEXT NOT NULL,
                  transcript_type TEXT,
                  transcript_priority_rank INTEGER,
                  selected_transcript INTEGER,
                  priority_mode TEXT,
                  expression_data_available INTEGER,
                  expression_supported INTEGER,
                  expression_tier TEXT,
                  group1_mean_tpm REAL,
                  group2_mean_tpm REAL,
                  max_group_mean_tpm REAL,
                  group1_replicates_at_min_tpm INTEGER,
                  group2_replicates_at_min_tpm INTEGER,
                  group1_replicates INTEGER,
                  group2_replicates INTEGER,
                  min_tpm REAL,
                  min_replicates INTEGER,
                  protein_coding INTEGER,
                  mane_select INTEGER,
                  mane_plus_clinical INTEGER,
                  appris_principal INTEGER,
                  ensembl_canonical INTEGER,
                  gencode_basic INTEGER,
                  priority_reason TEXT,
                  PRIMARY KEY (comparison, event_type, event_id, transcript_id)
                )
            """);

            st.execute("""
                CREATE TABLE IF NOT EXISTS domain_hits (
                  comparison TEXT,
                  event_type TEXT,
                  event_id TEXT,
                  gene_symbol TEXT,
                  transcript_id TEXT,
                  isoform_form TEXT,
                  protein_id TEXT,
                  analysis TEXT,
                  signature_accession TEXT,
                  signature_description TEXT,
                  start_aa INTEGER,
                  end_aa INTEGER,
                  interpro_accession TEXT,
                  interpro_description TEXT,
                  go_terms TEXT,
                  pathways TEXT
                )
            """);

            st.execute("""
                CREATE TABLE IF NOT EXISTS run_metadata (
                  key TEXT PRIMARY KEY,
                  value TEXT
                )
            """);

            st.execute("CREATE INDEX IF NOT EXISTS idx_cons_gene ON consequences(gene_symbol)");
            st.execute("CREATE INDEX IF NOT EXISTS idx_cons_severity ON consequences(severity)");
            st.execute("CREATE INDEX IF NOT EXISTS idx_cons_comp_event ON consequences(comparison,event_type)");
            st.execute("CREATE INDEX IF NOT EXISTS idx_priority_selected ON transcript_prioritization(selected_transcript)");
            st.execute("CREATE INDEX IF NOT EXISTS idx_priority_supported ON transcript_prioritization(expression_supported)");
            st.execute("CREATE INDEX IF NOT EXISTS idx_priority_event ON transcript_prioritization(comparison,event_type,event_id)");
            st.execute("CREATE INDEX IF NOT EXISTS idx_domain_key ON domain_hits(comparison,event_type,event_id,transcript_id)");
        }

        // Allow v1.1.0 to reuse a database initially created by v1.0.x.
        ensureConsequenceColumns();
    }

    private void ensureConsequenceColumns() throws SQLException {
        ensureColumn("consequences", "transcript_priority_rank", "INTEGER");
        ensureColumn("consequences", "selected_transcript", "INTEGER");
        ensureColumn("consequences", "priority_mode", "TEXT");
        ensureColumn("consequences", "expression_data_available", "INTEGER");
        ensureColumn("consequences", "expression_supported", "INTEGER");
        ensureColumn("consequences", "expression_tier", "TEXT");
        ensureColumn("consequences", "group1_mean_tpm", "REAL");
        ensureColumn("consequences", "group2_mean_tpm", "REAL");
        ensureColumn("consequences", "max_group_mean_tpm", "REAL");
        ensureColumn("consequences", "group1_replicates_at_min_tpm", "INTEGER");
        ensureColumn("consequences", "group2_replicates_at_min_tpm", "INTEGER");
        ensureColumn("consequences", "min_tpm", "REAL");
        ensureColumn("consequences", "min_replicates", "INTEGER");
        ensureColumn("consequences", "protein_coding", "INTEGER");
        ensureColumn("consequences", "mane_select", "INTEGER");
        ensureColumn("consequences", "mane_plus_clinical", "INTEGER");
        ensureColumn("consequences", "appris_principal", "INTEGER");
        ensureColumn("consequences", "ensembl_canonical", "INTEGER");
        ensureColumn("consequences", "gencode_basic", "INTEGER");
        ensureColumn("consequences", "priority_reason", "TEXT");
    }

    private void ensureColumn(String table, String column, String type) throws SQLException {
        boolean found = false;
        try (Statement st = conn.createStatement();
             ResultSet rs = st.executeQuery("PRAGMA table_info(" + table + ")")) {
            while (rs.next()) {
                if (column.equalsIgnoreCase(rs.getString("name"))) {
                    found = true;
                    break;
                }
            }
        }

        if (!found) {
            try (Statement st = conn.createStatement()) {
                st.execute("ALTER TABLE " + table + " ADD COLUMN " + column + " " + type);
            }
        }
    }

    public void resetForNewRun() throws SQLException {
        try (Statement st = conn.createStatement()) {
            st.executeUpdate("DELETE FROM consequences");
            st.executeUpdate("DELETE FROM transcript_prioritization");
            st.executeUpdate("DELETE FROM domain_hits");
            st.executeUpdate("DELETE FROM run_metadata");
        }
    }

    public void putRunMetadata(String key, String value) throws SQLException {
        try (PreparedStatement ps = conn.prepareStatement(
                "INSERT OR REPLACE INTO run_metadata(key,value) VALUES (?,?)"
        )) {
            ps.setString(1, key);
            ps.setString(2, value);
            ps.executeUpdate();
        }
    }

    public void insert(ConsequenceResult r, TranscriptPriority p) throws SQLException {
        String sql = """
            INSERT OR REPLACE INTO consequences (
              comparison,event_type,event_id,gene_id,gene_symbol,transcript_id,
              transcript_type,strand,fdr,dpsi,cds_location,form1_name,form2_name,
              form1_nt_length,form2_nt_length,nt_length_difference,
              form1_translation_status,form2_translation_status,
              form1_protein_length,form2_protein_length,form1_stop_aa,form2_stop_aa,
              form1_predicted_nmd,form2_predicted_nmd,protein_sequence_changed,
              first_aa_difference,protein_length_difference,frame_preserved_by_length,
              predicted_consequence,severity,
              transcript_priority_rank,selected_transcript,priority_mode,
              expression_data_available,expression_supported,expression_tier,
              group1_mean_tpm,group2_mean_tpm,max_group_mean_tpm,
              group1_replicates_at_min_tpm,group2_replicates_at_min_tpm,
              min_tpm,min_replicates,protein_coding,mane_select,mane_plus_clinical,
              appris_principal,ensembl_canonical,gencode_basic,priority_reason
            ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
        """;

        try (PreparedStatement ps = conn.prepareStatement(sql)) {
            int i = 1;
            ps.setString(i++, r.comparison());
            ps.setString(i++, r.eventType());
            ps.setString(i++, r.eventId());
            ps.setString(i++, r.geneId());
            ps.setString(i++, r.geneSymbol());
            ps.setString(i++, r.transcriptId());
            ps.setString(i++, r.transcriptType());
            ps.setString(i++, Character.toString(r.strand()));
            ps.setDouble(i++, r.fdr());
            ps.setDouble(i++, r.dpsi());
            ps.setString(i++, r.cdsLocation());
            ps.setString(i++, r.form1Name());
            ps.setString(i++, r.form2Name());
            ps.setInt(i++, r.form1NtLength());
            ps.setInt(i++, r.form2NtLength());
            ps.setInt(i++, r.ntLengthDifference());
            ps.setString(i++, r.form1TranslationStatus());
            ps.setString(i++, r.form2TranslationStatus());
            setInt(ps, i++, r.form1ProteinLength());
            setInt(ps, i++, r.form2ProteinLength());
            setInt(ps, i++, r.form1StopAa());
            setInt(ps, i++, r.form2StopAa());
            ps.setInt(i++, r.form1PredictedNmd() ? 1 : 0);
            ps.setInt(i++, r.form2PredictedNmd() ? 1 : 0);
            setBool(ps, i++, r.proteinSequenceChanged());
            setInt(ps, i++, r.firstAaDifference());
            setInt(ps, i++, r.proteinLengthDifference());
            setBool(ps, i++, r.framePreservedByLength());
            ps.setString(i++, r.predictedConsequence());
            ps.setString(i++, r.severity());
            i = setPriorityFields(ps, i, p, false);
            ps.executeUpdate();
        }
    }

    public void insertPriority(TranscriptPriority p) throws SQLException {
        String sql = """
            INSERT OR REPLACE INTO transcript_prioritization (
              comparison,event_type,event_id,gene_id,gene_symbol,transcript_id,transcript_type,
              transcript_priority_rank,selected_transcript,priority_mode,
              expression_data_available,expression_supported,expression_tier,
              group1_mean_tpm,group2_mean_tpm,max_group_mean_tpm,
              group1_replicates_at_min_tpm,group2_replicates_at_min_tpm,
              group1_replicates,group2_replicates,min_tpm,min_replicates,
              protein_coding,mane_select,mane_plus_clinical,appris_principal,
              ensembl_canonical,gencode_basic,priority_reason
            ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
        """;

        try (PreparedStatement ps = conn.prepareStatement(sql)) {
            int i = 1;
            ps.setString(i++, p.comparison());
            ps.setString(i++, p.eventType());
            ps.setString(i++, p.eventId());
            ps.setString(i++, p.geneId());
            ps.setString(i++, p.geneSymbol());
            ps.setString(i++, p.transcriptId());
            ps.setString(i++, p.transcriptType());
            i = setPriorityFields(ps, i, p, true);
            ps.executeUpdate();
        }
    }

    private int setPriorityFields(
            PreparedStatement ps,
            int i,
            TranscriptPriority p,
            boolean includeGroupTotals
    ) throws SQLException {
        ExpressionMetrics e = p.expression();

        ps.setInt(i++, p.rank());
        ps.setInt(i++, p.selected() ? 1 : 0);
        ps.setString(i++, p.priorityMode());
        ps.setInt(i++, e.available() ? 1 : 0);
        ps.setInt(i++, e.supported() ? 1 : 0);
        ps.setString(i++, e.tier());
        ps.setDouble(i++, e.group1MeanTpm());
        ps.setDouble(i++, e.group2MeanTpm());
        ps.setDouble(i++, e.maxGroupMeanTpm());
        ps.setInt(i++, e.group1ReplicatesAtThreshold());
        ps.setInt(i++, e.group2ReplicatesAtThreshold());

        if (includeGroupTotals) {
            ps.setInt(i++, e.group1Replicates());
            ps.setInt(i++, e.group2Replicates());
        }

        ps.setDouble(i++, e.minimumTpm());
        ps.setInt(i++, e.minimumReplicates());
        ps.setInt(i++, p.proteinCoding() ? 1 : 0);
        ps.setInt(i++, p.maneSelect() ? 1 : 0);
        ps.setInt(i++, p.manePlusClinical() ? 1 : 0);
        ps.setInt(i++, p.apprisPrincipal() ? 1 : 0);
        ps.setInt(i++, p.ensemblCanonical() ? 1 : 0);
        ps.setInt(i++, p.gencodeBasic() ? 1 : 0);
        ps.setString(i++, p.priorityReason());

        return i;
    }

    public void importInterPro(Path tsv) throws Exception {
        String sql = """
            INSERT INTO domain_hits (
              comparison,event_type,event_id,gene_symbol,transcript_id,isoform_form,
              protein_id,analysis,signature_accession,signature_description,start_aa,end_aa,
              interpro_accession,interpro_description,go_terms,pathways
            ) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
        """;

        try (var br = java.nio.file.Files.newBufferedReader(tsv);
             PreparedStatement ps = conn.prepareStatement(sql)) {

            conn.setAutoCommit(false);
            String line;

            while ((line = br.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t", -1);
                if (f.length < 12) continue;

                ParsedProteinId id = ParsedProteinId.parse(f[0]);

                int i = 1;
                ps.setString(i++, id.comparison);
                ps.setString(i++, id.eventType);
                ps.setString(i++, id.eventId);
                ps.setString(i++, id.geneSymbol);
                ps.setString(i++, id.transcriptId);
                ps.setString(i++, id.isoformForm);
                ps.setString(i++, f[0]);
                ps.setString(i++, get(f, 3));
                ps.setString(i++, get(f, 4));
                ps.setString(i++, get(f, 5));
                setInt(ps, i++, parseInt(get(f, 6)));
                setInt(ps, i++, parseInt(get(f, 7)));
                ps.setString(i++, get(f, 11));
                ps.setString(i++, get(f, 12));
                ps.setString(i++, get(f, 13));
                ps.setString(i, get(f, 14));
                ps.addBatch();
            }

            ps.executeBatch();
            conn.commit();
            conn.setAutoCommit(true);
        }
    }

    private static String get(String[] f, int i) {
        return i < f.length ? f[i] : null;
    }

    private static Integer parseInt(String s) {
        try { return Integer.parseInt(s); } catch (Exception e) { return null; }
    }

    private static void setInt(PreparedStatement ps, int idx, Integer x) throws SQLException {
        if (x == null) ps.setNull(idx, Types.INTEGER); else ps.setInt(idx, x);
    }

    private static void setBool(PreparedStatement ps, int idx, Boolean x) throws SQLException {
        if (x == null) ps.setNull(idx, Types.INTEGER); else ps.setInt(idx, x ? 1 : 0);
    }

    @Override
    public void close() throws SQLException {
        conn.close();
    }

    private static class ParsedProteinId {
        String comparison, eventType, eventId, geneSymbol, transcriptId, isoformForm;

        static ParsedProteinId parse(String proteinId) {
            String[] p = proteinId.split("\\|", -1);
            ParsedProteinId x = new ParsedProteinId();
            x.comparison = p.length > 0 ? p[0] : null;
            x.eventType = p.length > 1 ? p[1] : null;
            x.eventId = p.length > 2 ? p[2] : null;
            x.geneSymbol = p.length > 3 ? p[3] : null;
            x.transcriptId = p.length > 4 ? p[4] : null;
            x.isoformForm = p.length > 5 ? p[5] : null;
            return x;
        }
    }
}
