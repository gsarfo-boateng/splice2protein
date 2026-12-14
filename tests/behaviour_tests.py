#!/usr/bin/env python3
"""Behaviour tests for Splice2Protein.

Builds a small synthetic genome, GTF, event tables (generic and rMATS) and
Salmon quantifications with hand-designed transcripts, runs the jar, and checks
the biological calls against what the designed sequences imply.

Standard library only.

    python3 tests/behaviour_tests.py [--jar target/splice2protein.jar] [--work DIR] [--keep]

Exit status is non-zero if any check fails.
"""
import argparse
import csv
import json
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

COMP = str.maketrans("ACGTN", "TGCAN")
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AAS[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
SENSE = [c for c in CODON if CODON[c] != "*"]

GENERIC_COLS = [
    "comparison", "event_type", "event_id", "gene_id", "gene_symbol", "chr", "strand",
    "fdr", "dpsi", "dpsi_form", "dpsi_direction",
    "exon_start", "exon_end", "long_exon_start", "long_exon_end",
    "short_exon_start", "short_exon_end", "exon1_start", "exon1_end", "exon2_start",
    "exon2_end", "upstream_exon_start", "upstream_exon_end", "downstream_exon_start",
    "downstream_exon_end", "retained_region_start", "retained_region_end",
]


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s):
    out = []
    for i in range(0, len(s) - 2, 3):
        aa = CODON.get(s[i:i + 3], "X")
        if aa == "*":
            return "".join(out)
        out.append(aa)
    return "".join(out)


class Fixture:
    def __init__(self):
        self.chroms = {}
        self.gtf = []
        self.generic = []
        self.rmats = {}  # file name -> list of row dicts

    def chrom(self, name, length, fill="G"):
        self.chroms[name] = [fill] * length

    def put(self, chrom, start, s):
        seq = self.chroms[chrom]
        for i, ch in enumerate(s):
            seq[start - 1 + i] = ch

    def tx(self, chrom, strand, gene, tx, exons, cds=None, start_codon=None, stop_codon=None,
           ttype="protein_coding", tags=("basic",)):
        tagtxt = "".join(f' tag "{t}";' for t in tags)
        attr = (f'gene_id "{gene}"; gene_name "{gene}"; transcript_id "{tx}"; '
                f'transcript_type "{ttype}";{tagtxt}')
        lo = min(s for s, _ in exons)
        hi = max(e for _, e in exons)
        self.gtf.append([chrom, "t", "transcript", lo, hi, ".", strand, ".", attr])
        for s, e in exons:
            self.gtf.append([chrom, "t", "exon", s, e, ".", strand, ".", attr])
        for s, e in (cds or []):
            self.gtf.append([chrom, "t", "CDS", s, e, ".", strand, "0", attr])
        if start_codon:
            self.gtf.append([chrom, "t", "start_codon", *start_codon, ".", strand, "0", attr])
        if stop_codon:
            self.gtf.append([chrom, "t", "stop_codon", *stop_codon, ".", strand, "0", attr])

    def event(self, **kw):
        row = {c: "" for c in GENERIC_COLS}
        row.update({"comparison": "T", "fdr": "0.001", "dpsi": "0.3"})
        row.update({k: str(v) for k, v in kw.items()})
        self.generic.append(row)

    def write(self, work):
        fa = work / "ref.fa"
        fai = []
        with fa.open("w") as fh:
            off = 0
            for name, seq in self.chroms.items():
                seq = "".join(seq)
                hdr = f">{name}\n"
                fh.write(hdr)
                off += len(hdr)
                fai.append(f"{name}\t{len(seq)}\t{off}\t60\t61")
                for i in range(0, len(seq), 60):
                    line = seq[i:i + 60] + "\n"
                    fh.write(line)
                    off += len(line)
        (work / "ref.fa.fai").write_text("\n".join(fai) + "\n")
        with (work / "ann.gtf").open("w") as fh:
            for r in self.gtf:
                fh.write("\t".join(map(str, r)) + "\n")
        with (work / "events.s2p.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, GENERIC_COLS, delimiter="\t")
            w.writeheader()
            w.writerows(self.generic)
        rdir = work / "rmats" / "R"
        rdir.mkdir(parents=True, exist_ok=True)
        for name, rows in self.rmats.items():
            cols = list(rows[0].keys())
            with (rdir / name).open("w", newline="") as fh:
                w = csv.DictWriter(fh, cols, delimiter="\t")
                w.writeheader()
                w.writerows(rows)


def build(work):
    f = Fixture()

    # A: retained last intron (30 nt, in frame) carrying TAA -> truncated protein
    f.chrom("chrA", 200)
    f.put("chrA", 1, "ATG" + "GCT" * 9)
    f.put("chrA", 31, "GCTGCTTAA" + "GCT" * 7)
    f.put("chrA", 61, "GCT" * 9 + "TAA" + "G" * 30)
    f.tx("chrA", "+", "GA", "TXA", [(1, 30), (61, 120)], cds=[(1, 30), (61, 87)],
         start_codon=(1, 3), stop_codon=(88, 90), tags=("basic", "MANE_Select"))
    f.event(event_type="RI", event_id="A_RI_inframe_stop", gene_id="GA", gene_symbol="GA",
            chr="chrA", strand="+", upstream_exon_start=1, upstream_exon_end=30,
            downstream_exon_start=61, downstream_exon_end=120,
            retained_region_start=1, retained_region_end=120)

    # B: A3SS whose long/short exons only overlap the transcript's exon
    f.chrom("chrB", 200)
    f.put("chrB", 1, "ATG" + "GCT" * 9)
    f.put("chrB", 61, "GCT" * 9 + "TAA" + "G" * 30)
    f.tx("chrB", "+", "GB", "TXB", [(1, 30), (61, 120)], cds=[(1, 30), (61, 87)],
         start_codon=(1, 3), stop_codon=(88, 90), tags=("basic", "MANE_Select"))
    f.event(event_type="A3SS", event_id="B_A3SS_overlap_only", gene_id="GB", gene_symbol="GB",
            chr="chrB", strand="+", long_exon_start=52, long_exon_end=120,
            short_exon_start=58, short_exon_end=120)

    # C: in-frame skip of a coding exon; reference already NMD-sensitive (two 3'UTR introns)
    f.chrom("chrC", 560)
    f.put("chrC", 1, "ATG" + "GCT" * 40)
    f.put("chrC", 151, "GAC" * 10)
    f.put("chrC", 211, "GCT" * 6 + "TAA" + "GGG" * 3)
    f.tx("chrC", "+", "GC", "TXC", [(1, 123), (151, 180), (211, 240), (271, 390), (421, 490)],
         cds=[(1, 123), (151, 180), (211, 228)], start_codon=(1, 3), stop_codon=(229, 231),
         tags=("basic", "MANE_Select"))
    f.event(event_type="SE", event_id="C_SE_inframe_ref_NMD", gene_id="GC", gene_symbol="GC",
            chr="chrC", strand="+", exon_start=151, exon_end=180)

    # D: skipping a 3'UTR exon removes the last junction downstream of the stop
    f.chrom("chrD", 450)
    f.put("chrD", 1, "ATG" + "GCT" * 9)
    f.put("chrD", 61, "GCT" * 6 + "TAA" + "G" * 39)
    f.tx("chrD", "+", "GD", "TXD", [(1, 30), (61, 120), (151, 250), (281, 400)],
         cds=[(1, 30), (61, 78)], start_codon=(1, 3), stop_codon=(79, 81),
         tags=("basic", "MANE_Select"))
    f.event(event_type="SE", event_id="D_SE_3utr_exon", gene_id="GD", gene_symbol="GD",
            chr="chrD", strand="+", exon_start=151, exon_end=250,
            dpsi="0.3", dpsi_form="inclusion", dpsi_direction="group2_minus_group1")

    # E/F: random ORFs; chrF is the reverse complement of chrE
    rng = random.Random(7)

    def orf(n):
        return "ATG" + "".join(rng.choice(SENSE) for _ in range(n - 1))

    L = 1200
    f.chroms["chrE"] = [rng.choice("ACGT") for _ in range(L)]
    c1 = orf(67)
    f.put("chrE", 101, c1[0:60])
    f.put("chrE", 201, c1[60:140])
    f.put("chrE", 301, c1[140:171])
    # "TAAATAAATAA" puts a stop in all three frames just after the annotated stop
    f.put("chrE", 451, c1[171:201] + "TGA" + "TAAATAAATAA" + "".join(rng.choice("ACGT") for _ in range(106)))
    c2 = orf(65)
    f.put("chrE", 701, c2[0:60])
    f.put("chrE", 801, c2[60:105])
    f.put("chrE", 901, c2[105:195])
    f.put("chrE", 1051, "TAG" + "".join(rng.choice("ACGT") for _ in range(97)))
    f.chroms["chrF"] = list(rc("".join(f.chroms["chrE"])))

    def mirror(s, e):
        return L - e + 1, L - s + 1

    def pair(gene, exons, cds, startc, stopc, ev_exon, eid):
        f.tx("chrE", "+", gene + "p", gene + "p_tx", exons, cds=cds, start_codon=startc,
             stop_codon=stopc, tags=("basic", "MANE_Select"))
        f.tx("chrF", "-", gene + "m", gene + "m_tx", [mirror(*x) for x in exons],
             cds=[mirror(*x) for x in cds], start_codon=mirror(*startc),
             stop_codon=mirror(*stopc), tags=("basic", "MANE_Select"))
        f.event(event_type="SE", event_id=eid + "_plus", gene_id=gene + "p", gene_symbol=gene + "p",
                chr="chrE", strand="+", exon_start=ev_exon[0], exon_end=ev_exon[1])
        ms, me = mirror(*ev_exon)
        f.event(event_type="SE", event_id=eid + "_minus", gene_id=gene + "m", gene_symbol=gene + "m",
                chr="chrF", strand="-", exon_start=ms, exon_end=me)

    # E1: the 31-nt alternative exon is the penultimate exon, so skipping it shifts the
    # frame only inside the last exon (frameshift that escapes the 50-nt rule)
    pair("E1", [(101, 160), (201, 280), (301, 331), (451, 600)],
         [(101, 160), (201, 280), (301, 331), (451, 480)], (101, 103), (481, 483),
         (301, 331), "E1_SE_31nt")
    pair("E2", [(701, 760), (801, 845), (901, 990), (1051, 1150)],
         [(701, 760), (801, 845), (901, 990)], (701, 703), (1051, 1053),
         (801, 845), "E2_SE_45nt")

    # E2p_skip_tx: the skipping form of E2 (plus strand) is itself an annotated transcript
    f.tx("chrE", "+", "E2p", "E2p_skip_tx", [(701, 760), (901, 990), (1051, 1150)],
         cds=[(701, 760), (901, 990)], start_codon=(701, 703), stop_codon=(1051, 1053), tags=("basic",))

    # G: coding MANE transcript at 5 TPM vs retained-intron transcript at 50 TPM
    f.chrom("chrG", 300)
    f.put("chrG", 1, "ATG" + "GCT" * 9)
    f.put("chrG", 61, "GAC" * 10)
    f.put("chrG", 121, "GCT" * 6 + "TAA" + "GGG" * 3)
    f.tx("chrG", "+", "GG", "TXG_PC", [(1, 30), (61, 90), (121, 150)],
         cds=[(1, 30), (61, 90), (121, 138)], start_codon=(1, 3), stop_codon=(139, 141),
         tags=("basic", "MANE_Select", "Ensembl_canonical"))
    f.tx("chrG", "+", "GG", "TXG_RI", [(1, 30), (61, 90), (121, 250)],
         ttype="retained_intron", tags=())
    f.event(event_type="SE", event_id="G_SE_expr", gene_id="GG", gene_symbol="GG",
            chr="chrG", strand="+", exon_start=61, exon_end=90)

    # H: A5SS, transcript carries the long exon (9-nt in-frame extension)
    f.chrom("chrH", 200)
    f.put("chrH", 1, "ATG" + "GCT" * 9 + "GACGACGAC")
    f.put("chrH", 61, "GCT" * 9 + "TAA" + "G" * 30)
    f.tx("chrH", "+", "GH", "TXH", [(1, 39), (61, 120)], cds=[(1, 39), (61, 87)],
         start_codon=(1, 3), stop_codon=(88, 90), tags=("basic", "MANE_Select"))
    f.event(event_type="A5SS", event_id="H_A5SS_exact", gene_id="GH", gene_symbol="GH",
            chr="chrH", strand="+", long_exon_start=1, long_exon_end=39,
            short_exon_start=1, short_exon_end=30)

    # I: MXE swap of two 30-nt exons (D10 vs K10); plus strand, and its mirror on minus
    LI = 300
    f.chrom("chrI", LI)
    f.put("chrI", 1, "ATG" + "GCT" * 9)
    f.put("chrI", 61, "GAC" * 10)
    f.put("chrI", 121, "AAA" * 10)
    f.put("chrI", 181, "GCT" * 6 + "TAA" + "G" * 39)
    exI = [(1, 30), (61, 90), (181, 240)]
    cdsI = [(1, 30), (61, 90), (181, 198)]
    f.tx("chrI", "+", "GI", "TXI", exI, cds=cdsI, start_codon=(1, 3), stop_codon=(199, 201),
         tags=("basic", "MANE_Select"))
    f.event(event_type="MXE", event_id="I_MXE_swap", gene_id="GI", gene_symbol="GI",
            chr="chrI", strand="+", exon1_start=61, exon1_end=90, exon2_start=121, exon2_end=150,
            dpsi="0.3", dpsi_form="form1", dpsi_direction="group2_minus_group1")
    f.chroms["chrIm"] = list(rc("".join(f.chroms["chrI"])))

    def mi(s, e):
        return LI - e + 1, LI - s + 1

    f.tx("chrIm", "-", "GIm", "TXIm", [mi(*x) for x in exI], cds=[mi(*x) for x in cdsI],
         start_codon=mi(1, 3), stop_codon=mi(199, 201), tags=("basic", "MANE_Select"))

    # J: retained in-frame intron with no stop -> genuine in-frame insertion
    f.chrom("chrJ", 200)
    f.put("chrJ", 1, "ATG" + "GCT" * 9)
    f.put("chrJ", 31, "GCT" * 10)
    f.put("chrJ", 61, "GCT" * 9 + "TAA" + "G" * 30)
    f.tx("chrJ", "+", "GJ", "TXJ", [(1, 30), (61, 120)], cds=[(1, 30), (61, 87)],
         start_codon=(1, 3), stop_codon=(88, 90), tags=("basic", "MANE_Select"))
    f.event(event_type="RI", event_id="J_RI_inframe", gene_id="GJ", gene_symbol="GJ",
            chr="chrJ", strand="+", upstream_exon_start=1, upstream_exon_end=30,
            downstream_exon_start=61, downstream_exon_end=120,
            retained_region_start=1, retained_region_end=120)

    # X: expression support must be met within one group
    f.chrom("chrX", 300)
    f.put("chrX", 1, "ATG" + "GCT" * 9)
    f.put("chrX", 61, "GAC" * 10)
    f.put("chrX", 121, "GCT" * 6 + "TAA" + "GGG" * 3)
    f.tx("chrX", "+", "GX", "TXX", [(1, 30), (61, 90), (121, 150)],
         cds=[(1, 30), (61, 90), (121, 138)], start_codon=(1, 3), stop_codon=(139, 141),
         tags=("basic", "MANE_Select"))
    f.event(event_type="SE", event_id="X_SE_split_support", gene_id="GX", gene_symbol="GX",
            chr="chrX", strand="+", exon_start=61, exon_end=90)

    # S: two coding transcripts carry the target exon; only the non-MANE one joins it to the
    # caller's flanking exons (upstream exon ends at 36, not 30)
    f.chrom("chrS", 300)
    f.put("chrS", 1, "ATG" + "GCT" * 11)
    f.put("chrS", 61, "GAC" * 10)
    f.put("chrS", 121, "GCT" * 6 + "TAA" + "GGG" * 3)
    f.tx("chrS", "+", "GS", "TXS_MANE", [(1, 30), (61, 90), (121, 150)],
         cds=[(1, 30), (61, 90), (121, 138)], start_codon=(1, 3), stop_codon=(139, 141),
         tags=("basic", "MANE_Select", "Ensembl_canonical"))
    f.tx("chrS", "+", "GS", "TXS_ALT", [(1, 36), (61, 90), (121, 150)],
         cds=[(1, 36), (61, 90), (121, 138)], start_codon=(1, 3), stop_codon=(139, 141),
         tags=("basic",))
    f.event(event_type="SE", event_id="S_SE_flanks", gene_id="GS", gene_symbol="GS",
            chr="chrS", strand="+", exon_start=61, exon_end=90,
            upstream_exon_end=36, downstream_exon_start=121)

    # K1/K2: skipping a 31-nt exon puts a stop codon 1 codon into the next exon (NMD-sensitive,
    # the reference is not). K1: the stop is 33 coding nt from the start (start-proximal).
    # K2: the stop is 303 coding nt from the start, inside a 600-nt exon (long exon).
    def nmd_escape_gene(chrom, gene, first_codons, exon3_fill_codons):
        e1 = "ATG" + "GCT" * (first_codons - 1)
        alt = "GCT" * 10 + "G"
        # reference reads exon 3 from offset 2 (GTA AGC GCT ...); skipping reads it from
        # offset 0 (CTG TAA ...), hitting TAA
        e3 = "CTGTAAGC" + "GCT" * exon3_fill_codons + "G"
        e4 = "CT" + "GCT" * 5 + "TAA" + "G" * 40
        n1, n3 = len(e1), len(e3)
        x1 = (1, n1)
        xa = (n1 + 31, n1 + 61)
        x3 = (xa[1] + 30, xa[1] + 29 + n3)
        x4 = (x3[1] + 31, x3[1] + 90)
        x5 = (x4[1] + 31, x4[1] + 120)
        f.chrom(chrom, x5[1] + 30)
        f.put(chrom, x1[0], e1)
        f.put(chrom, xa[0], alt)
        f.put(chrom, x3[0], e3)
        f.put(chrom, x4[0], e4)
        cds_end = x4[0] + 16
        f.tx(chrom, "+", gene, gene + "_tx", [x1, xa, x3, x4, x5],
             cds=[x1, xa, x3, (x4[0], cds_end)], start_codon=(1, 3),
             stop_codon=(cds_end + 1, cds_end + 3), tags=("basic", "MANE_Select"))
        f.event(event_type="SE", event_id=gene + "_SE", gene_id=gene, gene_symbol=gene,
                chr=chrom, strand="+", exon_start=xa[0], exon_end=xa[1],
                dpsi="0.3", dpsi_form="form1", dpsi_direction="group2_minus_group1")
        # independent check of the design
        ref = translate(e1 + alt + e3 + e4)
        skp = translate(e1 + e3 + e4)
        assert len(skp) == first_codons + 1, (gene, len(skp))
        assert len(ref) > len(skp) + 50, (gene, len(ref))

    nmd_escape_gene("chrK1", "GK1", 10, 47)
    nmd_escape_gene("chrK2", "GK2", 100, 197)

    # T: the stop codon is split across an exon junction (TA | A). The A3SS event's alternative
    # acceptor lies past the last CDS record, but using it breaks the stop codon (TA | C...),
    # extending the protein: not a UTR-only change.
    f.chrom("chrT", 200)
    f.put("chrT", 1, "ATG" + "GCT" * 9 + "TA")
    f.put("chrT", 52, "CGCTGCTGC" + "A" + "GCTGCTTAA" + "G" * 50)
    f.tx("chrT", "+", "GT", "TXT", [(1, 32), (61, 120)], cds=[(1, 30)], start_codon=(1, 3),
         stop_codon=(31, 32), tags=("basic", "MANE_Select"))
    f.gtf.append(["chrT", "t", "stop_codon", 61, 61, ".", "+", "2", f.gtf[-1][8]])
    f.event(event_type="A3SS", event_id="T_A3SS_split_stop", gene_id="GT", gene_symbol="GT",
            chr="chrT", strand="+", long_exon_start=52, long_exon_end=120,
            short_exon_start=61, short_exon_end=120)
    # U: MXE near the C-terminus; the stop codon starts the next exon, so the GTF's last CDS base
    # is the end of exon 1 and exon 2 lies past it. Exon 2 is 9 nt longer: an in-frame substitution
    # (M A9 K -> M A9 G G G K) that keeps the annotated stop codon.
    f.chrom("chrU", 200)
    f.put("chrU", 1, "ATG" + "GCT" * 9)
    f.put("chrU", 51, "AAA")
    f.put("chrU", 71, "GGTGGTGGTAAA")
    f.put("chrU", 101, "TAA" + "G" * 57)
    f.tx("chrU", "+", "GU", "TXU", [(1, 30), (51, 53), (101, 160)], cds=[(1, 30), (51, 53)],
         start_codon=(1, 3), stop_codon=(101, 103), tags=("basic", "MANE_Select"))
    f.event(event_type="MXE", event_id="U_MXE_stop_in_next_exon", gene_id="GU", gene_symbol="GU",
            chr="chrU", strand="+", exon1_start=51, exon1_end=53, exon2_start=71, exon2_end=82)

    # V: MXE whose exon 1 carries the reference stop codon (M A11 *); exon 2 begins with a stop
    # (M A9 *). The forms stop at different codons, so the C-terminus changes.
    f.chrom("chrV", 200)
    f.put("chrV", 1, "ATG" + "GCT" * 9)
    f.put("chrV", 51, "GCTGCTTAAGGG")
    f.put("chrV", 81, "TGAGGGGGGGG")
    f.put("chrV", 111, "G" * 60)
    f.tx("chrV", "+", "GV", "TXV", [(1, 30), (51, 62), (111, 170)], cds=[(1, 30), (51, 56)],
         start_codon=(1, 3), stop_codon=(57, 59), tags=("basic", "MANE_Select"))
    f.event(event_type="MXE", event_id="V_MXE_stop_in_exon1", gene_id="GV", gene_symbol="GV",
            chr="chrV", strand="+", exon1_start=51, exon1_end=62, exon2_start=81, exon2_end=91)

    tseq = "".join(f.chroms["chrT"])
    assert translate(tseq[0:32] + tseq[60:120]) == "M" + "A" * 9
    assert translate(tseq[0:32] + tseq[51:120]) == "M" + "A" * 9 + "Y" + "A" * 5

    # rMATS tables: RI on gene A (inclusion = retained = form2), MXE on minus strand
    # (inclusion = 2nd exon = form2), MXE on plus strand (inclusion = 1st exon = form1).
    def zb(s):
        return s - 1

    f.rmats["RI.MATS.JC.txt"] = [{
        "ID": "1", "GeneID": "GA", "geneSymbol": "GA", "chr": "chrA", "strand": "+",
        "riExonStart_0base": zb(1), "riExonEnd": 120, "upstreamES": zb(1), "upstreamEE": 30,
        "downstreamES": zb(61), "downstreamEE": 120, "PValue": "0.0001", "FDR": "0.001",
        "IncLevel1": "0.6", "IncLevel2": "0.3", "IncLevelDifference": "0.3"}]
    m1 = mi(121, 150)  # lower genomic coordinates on chrIm -> rMATS 1st exon (K10)
    m2 = mi(61, 90)    # 2nd exon (D10, the annotated one)
    up = mi(181, 240)
    dn = mi(1, 30)
    # the same RI event also in a JCEC table (FDR 0.002) for the --count-mode both check
    jcec = dict(f.rmats["RI.MATS.JC.txt"][0])
    jcec["FDR"] = "0.002"
    f.rmats["RI.MATS.JCEC.txt"] = [jcec]
    # SE on gene S with rMATS's own flank columns (upstream exon 1-36, downstream exon 121-150)
    f.rmats["SE.MATS.JC.txt"] = [{
        "ID": "1", "GeneID": "GS", "geneSymbol": "GS", "chr": "chrS", "strand": "+",
        "exonStart_0base": zb(61), "exonEnd": 90, "upstreamES": zb(1), "upstreamEE": 36,
        "downstreamES": zb(121), "downstreamEE": 150, "PValue": "0.0001", "FDR": "0.001",
        "IncLevel1": "0.6", "IncLevel2": "0.3", "IncLevelDifference": "0.3"}]
    f.rmats["MXE.MATS.JC.txt"] = [
        {"ID": "1", "GeneID": "GIm", "geneSymbol": "GIm", "chr": "chrIm", "strand": "-",
         "1stExonStart_0base": zb(m1[0]), "1stExonEnd": m1[1],
         "2ndExonStart_0base": zb(m2[0]), "2ndExonEnd": m2[1],
         "upstreamES": zb(up[0]), "upstreamEE": up[1], "downstreamES": zb(dn[0]), "downstreamEE": dn[1],
         "PValue": "0.0001", "FDR": "0.001", "IncLevel1": "0.6", "IncLevel2": "0.3",
         "IncLevelDifference": "0.3"},
        {"ID": "2", "GeneID": "GI", "geneSymbol": "GI", "chr": "chrI", "strand": "+",
         "1stExonStart_0base": zb(61), "1stExonEnd": 90,
         "2ndExonStart_0base": zb(121), "2ndExonEnd": 150,
         "upstreamES": zb(1), "upstreamEE": 30, "downstreamES": zb(181), "downstreamEE": 240,
         "PValue": "0.0001", "FDR": "0.001", "IncLevel1": "0.6", "IncLevel2": "0.3",
         "IncLevelDifference": "0.3"},
    ]

    f.write(work)

    # Domains on annotated proteins (long layout). E2: 65 aa, the skipped exon encodes aa 21-35.
    # E1: 67 aa, skipping the 31-nt exon shifts the frame after codon 46.
    dom = ["transcript_id\tdatabase\taccession\tdescription\tstart\tend"]
    for tx in ("E2p_tx", "E2m_tx"):
        dom += [f"{tx}\tPfam\tPF00010\tbefore\t2\t15", f"{tx}\tPfam\tPF00011\tinside_exon\t22\t34",
                f"{tx}\tPfam\tPF00012\tspans_exon\t10\t40", f"{tx}\tPfam\tPF00013\tafter\t40\t60",
                f"{tx}\tSMART\tSM00001\tother_db\t40\t60"]
    for tx in ("E1p_tx", "E1m_tx"):
        dom += [f"{tx}\tPfam\tPF00013\tacross_shift\t40\t60", f"{tx}\tPfam\tPF00014\tafter_shift\t50\t65"]
    dom += ["E2p_skip_tx\tPfam\tPF00015\tskip_isoform\t15\t25"]
    (work / "domains_long.tsv").write_text("\n".join(dom) + "\n")
    bm = ["Transcript stable ID version\tProtein stable ID version\tPfam ID\tPfam start\tPfam end",
          "E2p_tx\tE2p_prot\tPF00011.21\t22\t34", "E2p_tx\tE2p_prot\t\t\t",
          "E1p_tx.3\tE1p_prot.3\tPF00014\t50\t65"]
    (work / "domains_biomart.tsv").write_text("\n".join(bm) + "\n")
    # hmmscan --domtblout for both forms of E2 (plus): PF00013 is retained (25-45 in skipping),
    # PF00099 spans the skipping junction (aa 20|21) and is altered in the inclusion form.
    def domrow(hmm, acc, query, s_, e_):
        return (f"{hmm} {acc} 100 {query} - 65 1e-20 70.0 0.1 1 1 1e-22 1e-20 70.0 0.1 1 100 "
                f"{s_} {e_} {s_} {e_} 0.95 {hmm} family")
    inc = "T|SE|E2_SE_45nt_plus|E2p|E2p_tx|inclusion"
    skp = "T|SE|E2_SE_45nt_plus|E2p|E2p_tx|skipping"
    (work / "domains.domtbl").write_text("\n".join([
        "# target name accession tlen query name ...",
        domrow("FamA", "PF00013.5", inc, 40, 60),
        domrow("FamA", "PF00013.5", skp, 25, 45),
        domrow("FamB", "PF00099.1", skp, 18, 25),
    ]) + "\n")

    # Salmon quantifications: TXG_PC 5 TPM / TXG_RI 50 TPM everywhere;
    # TXX: group1 = [3, 0, 0], group2 = [1, 1, 0] (each criterion met only in a different group)
    txx = {"group1": [3.0, 0.0, 0.0], "group2": [1.0, 1.0, 0.0]}
    samples = []
    for grp in ("group1", "group2"):
        for rep in range(3):
            s = f"{grp}_r{rep + 1}"
            d = work / "salmon" / s
            d.mkdir(parents=True, exist_ok=True)
            (d / "quant.sf").write_text(
                "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                "TXG_PC\t90\t50\t5.0\t20\nTXG_RI\t190\t150\t50.0\t300\n"
                f"TXX\t90\t50\t{txx[grp][rep]}\t10\n")
            samples.append(f"T\t{grp}\t{s}")
    (work / "samples.tsv").write_text("comparison\tgroup\tsample\n" + "\n".join(samples) + "\n")
    return f


def run(jar, work, tag, fmt, inp, extra):
    out = work / f"out_{tag}"
    cmd = ["java", "-jar", str(jar), "--format", fmt, "--input", str(inp),
           "--gtf", str(work / "ann.gtf"), "--fasta", str(work / "ref.fa"), "--out", str(out)] + extra
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write(p.stderr[-4000:])
        raise SystemExit(f"jar failed for run '{tag}'")
    rows = list(csv.DictReader((out / "splice_protein_consequences.tsv").open(), delimiter="\t"))
    prot, name = {}, None
    for line in (out / "predicted_proteins.fasta").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
        else:
            prot[name] = line
    return rows, prot, out


class Checks:
    def __init__(self):
        self.n = 0
        self.failed = []

    def eq(self, label, got, want):
        self.n += 1
        ok = got == want
        print(("PASS " if ok else "FAIL ") + f"{label}: got {got!r}" + ("" if ok else f", want {want!r}"))
        if not ok:
            self.failed.append(label)


def by_event(rows):
    out = {}
    for r in rows:
        out.setdefault(r["event_id"], []).append(r)
    return out


def write_mock_af3(af3_root, cand, seed):
    """Mock AlphaFold 3 outputs for one candidate row: shared residues pLDDT 80, form-specific 40;
    form2's shared residues are a rotated + translated copy of form1's."""
    rng = random.Random(seed)
    l1, l2 = int(cand["form1_protein_length"]), int(cand["form2_protein_length"])
    pre, suf = int(cand["shared_prefix_aa"]), int(cand["shared_suffix_aa"])
    xyz1 = [[rng.gauss(0, 10) for _ in range(3)] for _ in range(l1)]
    th = 0.7
    rot = lambda v: [v[0] * __import__("math").cos(th) - v[1] * __import__("math").sin(th) + 3.0,
                     v[0] * __import__("math").sin(th) + v[1] * __import__("math").cos(th) - 2.0, v[2] + 1.0]
    xyz2 = [[rng.gauss(0, 10) for _ in range(3)] for _ in range(l2)]
    for i in range(pre):
        xyz2[i] = rot(xyz1[i])
    for j in range(1, suf + 1):
        xyz2[l2 - j] = rot(xyz1[l1 - j])
    for form, length, xyz in (("form1", l1, xyz1), ("form2", l2, xyz2)):
        job = cand[f"{form}_job_name"]
        d = af3_root / job
        d.mkdir(parents=True, exist_ok=True)
        shared = set(range(pre)) | set(range(length - suf, length))
        b = [80.0 if i in shared else 40.0 for i in range(length)]
        (d / f"{job}_summary_confidences.json").write_text(json.dumps(
            {"chain_ptm": [0.7], "fraction_disordered": 0.1, "has_clash": 0.0, "iptm": None,
             "ptm": 0.7 if form == "form1" else 0.6, "ranking_score": 0.75}))
        (d / f"{job}_confidences.json").write_text(json.dumps({"atom_plddts": [x for x in b for _ in (0, 1)]}))
        lines = ["data_" + job, "#", "loop_"] + ["_atom_site." + c for c in (
            "group_PDB", "id", "type_symbol", "label_atom_id", "label_comp_id", "label_asym_id",
            "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv")]
        n = 0
        for i in range(length):
            for atom, off in (("N", -1.0), ("CA", 0.0)):
                n += 1
                x, y, z = xyz[i]
                lines.append(f"ATOM {n} {atom[0]} {atom} ALA A {i + 1} {x + off:.4f} {y:.4f} {z:.4f} {b[i]:.2f}")
        lines.append("#")
        (d / f"{job}_model.cif").write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jar", default="target/splice2protein.jar")
    ap.add_argument("--work", default=None)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    jar = Path(a.jar).resolve()
    if not jar.is_file():
        raise SystemExit(f"jar not found: {jar} (build it first, e.g. ./build.sh)")
    work = Path(a.work) if a.work else Path(tempfile.mkdtemp(prefix="s2p_behaviour_"))
    if work.exists() and a.work:
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)

    fx = build(work)
    ck = Checks()
    get = lambda ev, k, col: (ev.get(k) or [{}])[0].get(col)

    # ---- annotation mode, generic input ---------------------------------------------------
    rows, prot, out = run(jar, work, "annotation", "generic", work / "events.s2p.tsv",
                          ["--transcript-priority", "annotation", "--structure-prep"])
    ev = by_event(rows)
    ck.eq("A retained intron with in-frame stop", get(ev, "A_RI_inframe_stop", "predicted_consequence"),
          "in_frame_premature_stop")
    ck.eq("A severity", get(ev, "A_RI_inframe_stop", "severity"), "high")
    ck.eq("B A3SS overlap-only is not matched to the transcript", "B_A3SS_overlap_only" in ev, False)
    ck.eq("C in-frame skip, reference NMD-sensitive", get(ev, "C_SE_inframe_ref_NMD", "predicted_consequence"),
          "in_frame_deletion")
    ck.eq("C nmd_status", get(ev, "C_SE_inframe_ref_NMD", "nmd_status"), "both")
    ck.eq("D 3'UTR exon skip that changes NMD", get(ev, "D_SE_3utr_exon", "predicted_consequence"),
          "predicted_nmd")
    ck.eq("D NMD-sensitive form", get(ev, "D_SE_3utr_exon", "nmd_sensitive_form"), "inclusion")
    ck.eq("D cds_location still reported", get(ev, "D_SE_3utr_exon", "cds_location"), "3utr")
    for eid, want in (("E1_SE_31nt", "frameshift"), ("E2_SE_45nt", "in_frame_deletion")):
        for s in ("plus", "minus"):
            ck.eq(f"{eid} {s}", get(ev, f"{eid}_{s}", "predicted_consequence"), want)
        pp = {k.split("|")[-1]: v for k, v in prot.items() if f"|{eid}_plus|" in k}
        pm = {k.split("|")[-1]: v for k, v in prot.items() if f"|{eid}_minus|" in k}
        ck.eq(f"{eid} proteins identical across strands", pp == pm and len(pp) == 2, True)
    seq = "".join(fx.chroms["chrE"])
    inc = seq[100:160] + seq[200:280] + seq[300:331] + seq[450:600]
    skp = seq[100:160] + seq[200:280] + seq[450:600]
    tool = {k.split("|")[-1]: v for k, v in prot.items() if "|E1_SE_31nt_plus|" in k}
    ck.eq("E1 inclusion protein matches independent translation", tool.get("inclusion"), translate(inc))
    ck.eq("E1 skipping protein matches independent translation", tool.get("skipping"), translate(skp))
    ck.eq("G annotation mode picks coding MANE", get(ev, "G_SE_expr", "transcript_id"), "TXG_PC")
    ck.eq("H A5SS exact long exon", get(ev, "H_A5SS_exact", "predicted_consequence"), "in_frame_deletion")
    ck.eq("H reference form", get(ev, "H_A5SS_exact", "reference_form"), "long")
    ck.eq("I MXE in-frame swap", get(ev, "I_MXE_swap", "predicted_consequence"), "in_frame_substitution")
    ck.eq("I generic declared dPSI orientation", get(ev, "I_MXE_swap", "form1_dpsi_group2_minus_group1"), "0.3")
    ck.eq("J retained in-frame intron without stop", get(ev, "J_RI_inframe", "predicted_consequence"),
          "in_frame_insertion")
    ck.eq("J generic dPSI with no declared convention", get(ev, "J_RI_inframe", "form1_dpsi_group2_minus_group1"), "")

    ck.eq("D NMD form change (group2 - group1)", get(ev, "D_SE_3utr_exon", "nmd_form_dpsi_group2_minus_group1"), "0.3")
    ck.eq("S picks the transcript that uses the caller's flanks", get(ev, "S_SE_flanks", "transcript_id"), "TXS_ALT")
    ck.eq("S flanks_match", get(ev, "S_SE_flanks", "flanks_match"), "true")
    pri = list(csv.DictReader((out / "transcript_prioritization.tsv").open(), delimiter="\t"))
    mane = [r for r in pri if r["event_id"] == "S_SE_flanks" and r["transcript_id"] == "TXS_MANE"]
    ck.eq("S MANE transcript recorded as flanks_match false", mane[0].get("flanks_match") if mane else None, "false")
    ck.eq("J RI has no flank test", get(ev, "J_RI_inframe", "flanks_match"), "")
    ck.eq("K1 skipping is NMD-sensitive", get(ev, "GK1_SE", "nmd_sensitive_form"), "skipping")
    ck.eq("K1 start-proximal PTC flagged", get(ev, "GK1_SE", "form2_nmd_escape_flags"), "start_proximal_ptc")
    ck.eq("K1 no flags on the NMD-insensitive form", get(ev, "GK1_SE", "form1_nmd_escape_flags"), "")
    ck.eq("K1 NMD form change (group2 - group1)", get(ev, "GK1_SE", "nmd_form_dpsi_group2_minus_group1"), "-0.3")
    ck.eq("K2 long-exon PTC flagged", get(ev, "GK2_SE", "form2_nmd_escape_flags"), "long_exon_ptc")
    ck.eq("K2 consequence", get(ev, "GK2_SE", "predicted_consequence"), "predicted_nmd")
    ck.eq("T event through a split stop codon is coding", get(ev, "T_A3SS_split_stop", "cds_location"), "cds")
    ck.eq("T split stop codon broken -> extension", get(ev, "T_A3SS_split_stop", "predicted_consequence"),
          "possible_stop_loss_or_extended_orf")
    ck.eq("U MXE before a stop codon that starts the next exon -> in-frame substitution",
          get(ev, "U_MXE_stop_in_next_exon", "predicted_consequence"), "in_frame_substitution")
    ck.eq("U protein change is +3 residues", get(ev, "U_MXE_stop_in_next_exon", "protein_length_difference"), "3")
    ck.eq("V MXE: exon 1 carries the reference stop, exon 2 starts with one -> premature stop",
          get(ev, "V_MXE_stop_in_exon1", "predicted_consequence"), "in_frame_premature_stop")

    # structure candidates
    sc = {}
    with (out / "structure" / "structure_candidates.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sc[r["event_id"]] = r
    ck.eq("C structure-ready (no longer excluded as NMD)", sc.get("C_SE_inframe_ref_NMD", {}).get("structure_ready"), "true")
    ck.eq("E2 in-frame deletion gets high structure priority", sc.get("E2_SE_45nt_plus", {}).get("structure_priority"), "high")
    ck.eq("E1 frameshift gets moderate structure priority", sc.get("E1_SE_31nt_plus", {}).get("structure_priority"), "moderate")

    # AlphaFold 3 import on mock outputs for E2 (plus strand)
    af3 = work / "af3_out"
    write_mock_af3(af3, sc["E2_SE_45nt_plus"], seed=5)
    run(jar, work, "annotation", "generic", work / "events.s2p.tsv",
        ["--transcript-priority", "annotation", "--structure-prep", "--alphafold-results", str(af3)])
    with (out / "structure" / "alphafold_summary.tsv").open() as fh:
        summ = list(csv.DictReader(fh, delimiter="\t"))
    ck.eq("AF3 has_clash written as 0.0 is read as false", sorted({r["has_clash"] for r in summ}), ["false"])
    with (out / "structure" / "alphafold_form_comparison.tsv").open() as fh:
        cmpr = {r["event_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    e2 = cmpr.get("E2_SE_45nt_plus", {})
    c2 = sc["E2_SE_45nt_plus"]
    ck.eq("AF3 comparison keeps form1/form2 order", (e2.get("form1"), e2.get("form2")), ("inclusion", "skipping"))
    ck.eq("AF3 delta_ptm is form2 - form1", e2.get("delta_ptm"), "-0.100000")
    ck.eq("AF3 shared residues = shared prefix + suffix", e2.get("shared_residues"),
          str(int(c2["shared_prefix_aa"]) + int(c2["shared_suffix_aa"])))
    ck.eq("AF3 shared-region pLDDT unchanged", (e2.get("form1_shared_plddt"), e2.get("delta_shared_plddt")),
          ("80.000000", "0.000000"))
    ck.eq("AF3 form1-specific residues and pLDDT", (e2.get("form1_unique_residues"), e2.get("form1_unique_plddt")),
          (str(int(c2["form1_protein_length"]) - int(e2.get("shared_residues") or 0)), "40.000000"))
    ck.eq("AF3 shared region superimposes exactly", float(e2.get("shared_region_ca_rmsd") or "nan") < 1e-3, True)

    # ---- domain impact -----------------------------------------------------------------------
    rows, _, out_d = run(jar, work, "domains", "generic", work / "events.s2p.tsv",
                         ["--transcript-priority", "annotation", "--domains", str(work / "domains_long.tsv")])
    ev = by_event(rows)
    di = list(csv.DictReader((out_d / "domain_impact.tsv").open(), delimiter="\t"))
    st = {(r["event_id"], r["domain_form"], r["accession"]): r for r in di}
    for strand in ("plus", "minus"):
        e = f"E2_SE_45nt_{strand}"
        ck.eq(f"domain before the skipped exon retained ({strand})",
              st.get((e, "inclusion", "PF00010"), {}).get("status_in_other_form"), "retained")
        ck.eq(f"domain inside the skipped exon lost ({strand})",
              st.get((e, "inclusion", "PF00011"), {}).get("status_in_other_form"), "lost")
        sp = st.get((e, "inclusion", "PF00012"), {})
        ck.eq(f"domain spanning the skipped exon altered, 16 of 31 residues kept ({strand})",
              (sp.get("status_in_other_form"), sp.get("residues_retained")), ("altered", "16"))
        af = st.get((e, "inclusion", "PF00013"), {})
        ck.eq(f"domain after the skipped exon retained and shifted 15 residues ({strand})",
              (af.get("status_in_other_form"), af.get("mapped_start_aa"), af.get("mapped_end_aa")),
              ("retained", "25", "45"))
        ck.eq(f"default filter keeps Pfam only ({strand})", (e, "inclusion", "SM00001") in st, False)
        e1 = f"E1_SE_31nt_{strand}"
        ck.eq(f"frameshift truncates the domain across the shift ({strand})",
              st.get((e1, "inclusion", "PF00013"), {}).get("status_in_other_form"), "truncated")
        ck.eq(f"frameshift loses the domain after the shift ({strand})",
              st.get((e1, "inclusion", "PF00014"), {}).get("status_in_other_form"), "lost")
    ck.eq("skipping form of E2 (plus) is an annotated transcript",
          get(ev, "E2_SE_45nt_plus", "alternative_form_annotated_transcripts"), "E2p_skip_tx")
    ck.eq("no annotated transcript for the skipping form of E2 (minus)",
          get(ev, "E2_SE_45nt_minus", "alternative_form_annotated_transcripts"), "")
    ck.eq("domain sources: reference annotation, alternative via its annotated isoform",
          get(ev, "E2_SE_45nt_plus", "domain_sources"), "inclusion=annotation;skipping=annotated_isoform:E2p_skip_tx")
    ck.eq("annotated isoform's domain assessed against the reference form",
          st.get(("E2_SE_45nt_plus", "skipping", "PF00015"), {}).get("status_in_other_form"), "altered")
    ck.eq("summary counts changed domains (E2 minus: lost, altered)",
          (get(ev, "E2_SE_45nt_minus", "domains_changed"), get(ev, "E2_SE_45nt_minus", "domain_changes")),
          ("2", "PF00012:altered_in_skipping;PF00011:lost_in_skipping"))
    ck.eq("unannotated alternative form leaves gains unassessed",
          get(ev, "E2_SE_45nt_minus", "form2_domains"), "")

    rows, _, out_h = run(jar, work, "domains_hmmer", "generic", work / "events.s2p.tsv",
                         ["--transcript-priority", "annotation", "--hmmer-domtbl", str(work / "domains.domtbl")])
    dh = [r for r in csv.DictReader((out_h / "domain_impact.tsv").open(), delimiter="\t")
          if r["event_id"] == "E2_SE_45nt_plus"]
    ck.eq("hmmer: a domain retained in both forms is reported once",
          sorted((r["domain_form"], r["accession"], r["status_in_other_form"], r["detected_in_other_form"]) for r in dh),
          [("inclusion", "PF00013", "retained", "true"), ("skipping", "PF00099", "altered", "false")])

    rows, _, out_b = run(jar, work, "domains_biomart", "generic", work / "events.s2p.tsv",
                         ["--transcript-priority", "annotation", "--domains", str(work / "domains_biomart.tsv"),
                          "--domain-databases", "all"])
    db_ = [r for r in csv.DictReader((out_b / "domain_impact.tsv").open(), delimiter="\t")
           if r["event_id"] == "E2_SE_45nt_plus"]
    ck.eq("BioMart layout read, version stripped",
          [(r["database"], r["accession"], r["status_in_other_form"]) for r in db_], [("Pfam", "PF00011", "lost")])
    db1 = [r for r in csv.DictReader((out_b / "domain_impact.tsv").open(), delimiter="\t")
           if r["event_id"] == "E1_SE_31nt_plus"]
    ck.eq("versioned table entry used for an unversioned GTF transcript",
          [(r["accession"], r["status_in_other_form"]) for r in db1], [("PF00014", "lost")])

    # ---- expression and primary modes ------------------------------------------------------
    sal = ["--sample-sheet", str(work / "samples.tsv"), "--salmon-dir", str(work / "salmon")]
    rows, _, _ = run(jar, work, "expression", "generic", work / "events.s2p.tsv",
                     ["--transcript-priority", "expression"] + sal)
    ev = by_event(rows)
    ck.eq("G expression mode keeps the coding transcript", get(ev, "G_SE_expr", "transcript_id"), "TXG_PC")
    ck.eq("G expression mode consequence", get(ev, "G_SE_expr", "predicted_consequence"), "in_frame_deletion")
    ck.eq("X support split across groups is not 'supported'", "X_SE_split_support" in ev, False)
    rows, _, _ = run(jar, work, "primary", "generic", work / "events.s2p.tsv",
                     ["--transcript-priority", "primary"] + sal)
    ev = by_event(rows)
    ck.eq("G primary mode keeps the coding transcript", get(ev, "G_SE_expr", "transcript_id"), "TXG_PC")

    # ---- rMATS input: dPSI orientation -----------------------------------------------------
    rows, _, _ = run(jar, work, "rmats", "rmats", work / "rmats",
                     ["--transcript-priority", "annotation", "--count-mode", "jc"])
    rr = {(r["event_type"], r["gene_id"]): r for r in rows}
    ri = rr.get(("RI", "GA"), {})
    ck.eq("rMATS RI: dPSI measures the retained form", ri.get("dpsi_form"), "retained")
    ck.eq("rMATS RI: oriented form1 dPSI", ri.get("form1_dpsi_group2_minus_group1"), "0.3")
    mm = rr.get(("MXE", "GIm"), {})
    ck.eq("rMATS MXE minus strand: dPSI measures 2nd exon form", mm.get("dpsi_form"), "exon2")
    ck.eq("rMATS MXE minus strand: oriented form1 dPSI", mm.get("form1_dpsi_group2_minus_group1"), "0.3")
    ck.eq("rMATS MXE minus strand: reference form", mm.get("reference_form"), "exon2")
    mp = rr.get(("MXE", "GI"), {})
    ck.eq("rMATS MXE plus strand: dPSI measures 1st exon form", mp.get("dpsi_form"), "exon1")
    ck.eq("rMATS MXE plus strand: oriented form1 dPSI", mp.get("form1_dpsi_group2_minus_group1"), "-0.3")

    se = rr.get(("SE", "GS"), {})
    ck.eq("rMATS SE: flank columns pick the matching transcript", se.get("transcript_id"), "TXS_ALT")
    rows, _, _ = run(jar, work, "rmats_both", "rmats", work / "rmats",
                     ["--transcript-priority", "annotation", "--count-mode", "both"])
    ri_rows = [r for r in rows if r["event_type"] == "RI" and r["gene_id"] == "GA"]
    ck.eq("count-mode both: an event in JC and JCEC is reported once", len(ri_rows), 1)
    ck.eq("count-mode both: JCEC statistics kept", ri_rows[0]["fdr"] if ri_rows else None, "0.002")

    print(f"\n{ck.n - len(ck.failed)}/{ck.n} checks passed")
    if not a.keep and not a.work:
        shutil.rmtree(work, ignore_errors=True)
    if ck.failed:
        print("failed: " + "; ".join(ck.failed))
        sys.exit(1)


if __name__ == "__main__":
    main()
