#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

CHR = "chrEdge"
GENOME_LENGTH = 18000

E_FIRST = "ATGGCTGCTGCT"          # MAAA
E_MIDDLE_9 = "GAAGAAGAA"           # EEE
E_PPP_9 = "CCACCACCA"              # PPP
E_LAST = "GGTGGTGGTTAA"            # GGG*
E_LAST_NOSTOP = "GGTGGTGGT"        # GGG
UTR9 = "CCCCCCCCC"

EVENT_HEADER = [
    "comparison", "event_type", "event_id", "gene_id", "gene_symbol",
    "chr", "strand", "fdr", "dpsi",
    "exon_start", "exon_end",
    "long_exon_start", "long_exon_end",
    "short_exon_start", "short_exon_end",
    "exon1_start", "exon1_end", "exon2_start", "exon2_end",
    "upstream_exon_start", "upstream_exon_end",
    "downstream_exon_start", "downstream_exon_end",
    "retained_region_start", "retained_region_end",
]

EXPECTED_HEADER = [
    "event_id", "event_type", "strand", "cds_location",
    "form1_name", "form2_name",
    "form1_nt_length", "form2_nt_length", "nt_length_difference",
    "cds_nt_length_difference", "frame_preserved_by_length",
    "predicted_consequence", "severity",
    "form1_translation_status", "form2_translation_status",
    "form1_protein_length", "form2_protein_length",
    "form1_predicted_nmd", "form2_predicted_nmd",
    "protein_sequence_changed",
    "cds_start_complete", "cds_end_complete",
    "cds_completeness", "translation_confidence", "nmd_assessable",
    "form1_protein", "form2_protein",
]


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def iv(start: int, length: int) -> tuple[int, int]:
    return start, start + length - 1


def width(x: tuple[int, int]) -> int:
    return x[1] - x[0] + 1


class TruthSet:
    def __init__(self) -> None:
        self.genome = ["N"] * GENOME_LENGTH
        self.gtf: list[str] = []
        self.events: list[dict[str, str]] = []
        self.expected: list[dict[str, str]] = []

    def place(self, interval: tuple[int, int], transcript_seq: str, strand: str) -> None:
        if width(interval) != len(transcript_seq):
            raise ValueError((interval, len(transcript_seq)))
        seq = transcript_seq if strand == "+" else rc(transcript_seq)
        self.genome[interval[0] - 1:interval[1]] = list(seq)

    @staticmethod
    def attrs(
        gene: str,
        tx: str,
        protein: str | None = None,
        tags: tuple[str, ...] = (),
    ) -> str:
        parts = [
            f'gene_id "{gene}"',
            f'gene_name "{gene}"',
            f'transcript_id "{tx}"',
            'transcript_type "protein_coding"',
            'tag "basic"',
        ]
        for tag in tags:
            parts.append(f'tag "{tag}"')
        if protein:
            parts.append(f'protein_id "{protein}"')
        return "; ".join(parts) + ";"

    def add_transcript(
        self,
        *,
        gene: str,
        tx: str,
        strand: str,
        exons_tx: list[tuple[int, int]],
        cds_tx: list[tuple[int, int]],
        cds_start_nf: bool = False,
        cds_end_nf: bool = False,
        add_start_codon: bool = True,
        add_stop_codon: bool = True,
    ) -> None:
        tags: list[str] = []
        if cds_start_nf:
            tags.extend(["cds_start_NF", "mRNA_start_NF"])
        if cds_end_nf:
            tags.extend(["cds_end_NF", "mRNA_end_NF"])

        transcript_attrs = self.attrs(gene, tx, tags=tuple(tags))
        lo = min(x[0] for x in exons_tx)
        hi = max(x[1] for x in exons_tx)

        self.gtf.append(
            f"{CHR}\tedge\ttranscript\t{lo}\t{hi}\t.\t{strand}\t.\t{transcript_attrs}"
        )

        for exon_no, exon in enumerate(exons_tx, 1):
            attrs = transcript_attrs[:-1] + f' exon_number "{exon_no}";'
            self.gtf.append(
                f"{CHR}\tedge\texon\t{exon[0]}\t{exon[1]}\t.\t{strand}\t.\t{attrs}"
            )

        phase = 0
        protein = f"PROT_{gene}"
        for cds_no, cds in enumerate(cds_tx, 1):
            attrs = self.attrs(gene, tx, protein=protein, tags=tuple(tags))
            attrs = attrs[:-1] + f' exon_number "{cds_no}";'
            self.gtf.append(
                f"{CHR}\tedge\tCDS\t{cds[0]}\t{cds[1]}\t.\t{strand}\t{phase}\t{attrs}"
            )
            coding_bases = width(cds) - phase
            phase = (3 - (coding_bases % 3)) % 3

        if add_start_codon and not cds_start_nf and cds_tx:
            first = cds_tx[0]
            if strand == "+":
                codon = (first[0], first[0] + 2)
            else:
                codon = (first[1] - 2, first[1])
            self.gtf.append(
                f"{CHR}\tedge\tstart_codon\t{codon[0]}\t{codon[1]}"
                f"\t.\t{strand}\t0\t{transcript_attrs}"
            )

        if add_stop_codon and not cds_end_nf and cds_tx:
            last = cds_tx[-1]
            if strand == "+":
                codon = (last[1] - 2, last[1])
            else:
                codon = (last[0], last[0] + 2)
            self.gtf.append(
                f"{CHR}\tedge\tstop_codon\t{codon[0]}\t{codon[1]}"
                f"\t.\t{strand}\t0\t{transcript_attrs}"
            )

    @staticmethod
    def blank_event(event_type: str, event_id: str, strand: str, gene: str) -> dict[str, str]:
        row = {k: "" for k in EVENT_HEADER}
        row.update(
            comparison="EDGE_CASES",
            event_type=event_type,
            event_id=event_id,
            gene_id=gene,
            gene_symbol=gene,
            chr=CHR,
            strand=strand,
            fdr="0.001",
            dpsi="0.25",
        )
        return row

    def expect(self, **kwargs: object) -> None:
        row = {k: "" for k in EXPECTED_HEADER}
        for key, value in kwargs.items():
            if key not in row:
                raise KeyError(key)
            row[key] = "" if value is None else str(value).lower() if isinstance(value, bool) else str(value)
        self.expected.append(row)

    def add_frameshift(self, base: int) -> None:
        gene, tx, event_id = "G_FRAMESHIFT", "TX_FRAMESHIFT", "FRAMESHIFT"
        e1, target, e3 = iv(base, 12), iv(base + 50, 4), iv(base + 100, 18)
        target_seq = "GAAA"
        e3_seq = "CGTAGTGGAGACAAGTAA"

        self.place(e1, E_FIRST, "+")
        self.place(target, target_seq, "+")
        self.place(e3, e3_seq, "+")
        self.add_transcript(gene=gene, tx=tx, strand="+",
                            exons_tx=[e1, target, e3], cds_tx=[e1, target, e3])

        row = self.blank_event("SE", event_id, "+", gene)
        row["exon_start"], row["exon_end"] = map(str, target)
        self.events.append(row)

        self.expect(
            event_id=event_id, event_type="SE", strand="+", cds_location="cds",
            form1_name="inclusion", form2_name="skipping",
            form1_nt_length=34, form2_nt_length=30, nt_length_difference=-4,
            cds_nt_length_difference=-4, frame_preserved_by_length=False,
            predicted_consequence="frameshift", severity="high",
            form1_translation_status="stop_found", form2_translation_status="stop_found",
            form1_protein_length=6, form2_protein_length=9,
            form1_predicted_nmd=False, form2_predicted_nmd=False,
            protein_sequence_changed=True,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAAET", form2_protein="MAAARSGDK",
        )

    def add_nmd(self, base: int) -> None:
        gene, tx, event_id = "G_NMD", "TX_NMD", "PREDICTED_NMD"
        e1 = iv(base, 12)
        target = iv(base + 50, 4)
        e3 = iv(base + 100, 93)
        e4 = iv(base + 250, 5)

        target_seq = "GAAA"
        e3_seq = "TAA" + "GCT" * 30
        e4_seq = "GGTAA"

        for interval, seq in [(e1, E_FIRST), (target, target_seq), (e3, e3_seq), (e4, e4_seq)]:
            self.place(interval, seq, "+")

        self.add_transcript(
            gene=gene, tx=tx, strand="+",
            exons_tx=[e1, target, e3, e4],
            cds_tx=[e1, target, e3, e4],
        )

        row = self.blank_event("SE", event_id, "+", gene)
        row["exon_start"], row["exon_end"] = map(str, target)
        self.events.append(row)

        self.expect(
            event_id=event_id, event_type="SE", strand="+", cds_location="cds",
            form1_name="inclusion", form2_name="skipping",
            form1_nt_length=114, form2_nt_length=110, nt_length_difference=-4,
            cds_nt_length_difference=-4, frame_preserved_by_length=False,
            predicted_consequence="predicted_nmd", severity="high",
            form1_translation_status="stop_found", form2_translation_status="stop_found",
            form1_protein_length=37, form2_protein_length=4,
            form1_predicted_nmd=False, form2_predicted_nmd=True,
            protein_sequence_changed=True,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAAEIS" + "C" * 29 + "W",
            form2_protein="MAAA",
        )

    def add_start_disruption(self, base: int) -> None:
        gene, tx, event_id = "G_START", "TX_START", "START_CODON_DISRUPTION"
        first, last = iv(base, 12), iv(base + 100, 12)

        self.place(first, E_FIRST, "+")
        self.place(last, E_LAST, "+")
        self.add_transcript(
            gene=gene, tx=tx, strand="+",
            exons_tx=[first, last], cds_tx=[first, last],
        )

        row = self.blank_event("SE", event_id, "+", gene)
        row["exon_start"], row["exon_end"] = map(str, first)
        self.events.append(row)

        self.expect(
            event_id=event_id, event_type="SE", strand="+", cds_location="cds",
            form1_name="inclusion", form2_name="skipping",
            form1_nt_length=24, form2_nt_length=12, nt_length_difference=-12,
            cds_nt_length_difference=-12, frame_preserved_by_length=True,
            predicted_consequence="start_codon_disruption", severity="high",
            form1_translation_status="stop_found", form2_translation_status="start_codon_lost",
            form1_protein_length=7, form2_protein_length=None,
            form1_predicted_nmd=False, form2_predicted_nmd=None,
            protein_sequence_changed=None,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAAGGG", form2_protein=None,
        )

    def add_stop_loss(self, base: int) -> None:
        gene, tx, event_id = "G_STOP", "TX_STOP", "STOP_LOSS"
        long_exon = iv(base, 24)
        short_exon = (long_exon[0], long_exon[1] - 3)
        seq = E_FIRST + E_LAST

        self.place(long_exon, seq, "+")
        self.add_transcript(
            gene=gene, tx=tx, strand="+",
            exons_tx=[long_exon], cds_tx=[long_exon],
        )

        row = self.blank_event("A5SS", event_id, "+", gene)
        row["long_exon_start"], row["long_exon_end"] = map(str, long_exon)
        row["short_exon_start"], row["short_exon_end"] = map(str, short_exon)
        self.events.append(row)

        self.expect(
            event_id=event_id, event_type="A5SS", strand="+", cds_location="cds",
            form1_name="long", form2_name="short",
            form1_nt_length=24, form2_nt_length=21, nt_length_difference=-3,
            cds_nt_length_difference=-3, frame_preserved_by_length=True,
            predicted_consequence="possible_stop_loss_or_extended_orf", severity="high",
            form1_translation_status="stop_found", form2_translation_status="no_stop_found",
            form1_protein_length=7, form2_protein_length=7,
            form1_predicted_nmd=False, form2_predicted_nmd=None,
            protein_sequence_changed=False,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAAGGG", form2_protein="MAAAGGG",
        )

    def add_utr_se(self, base: int, strand: str, utr_side: str) -> None:
        suffix = "PLUS" if strand == "+" else "MINUS"
        event_id = f"{utr_side.upper()}UTR_{suffix}"
        gene, tx = f"G_{event_id}", f"TX_{event_id}"

        low = iv(base, 9 if (strand == "-" and utr_side == "3") or (strand == "+" and utr_side == "5") else 12)
        mid = iv(base + 100, 12)
        high = iv(base + 200, 9 if (strand == "-" and utr_side == "5") or (strand == "+" and utr_side == "3") else 12)

        if strand == "+" and utr_side == "5":
            target, coding1, coding2 = low, mid, high
            exons = [target, coding1, coding2]
        elif strand == "+" and utr_side == "3":
            coding1, coding2, target = low, mid, high
            exons = [coding1, coding2, target]
        elif strand == "-" and utr_side == "5":
            target, coding1, coding2 = high, mid, low
            exons = [target, coding1, coding2]
        else:
            coding1, coding2, target = high, mid, low
            exons = [coding1, coding2, target]

        self.place(target, UTR9, strand)
        self.place(coding1, E_FIRST, strand)
        self.place(coding2, E_LAST, strand)

        self.add_transcript(
            gene=gene, tx=tx, strand=strand,
            exons_tx=exons, cds_tx=[coding1, coding2],
        )

        row = self.blank_event("SE", event_id, strand, gene)
        row["exon_start"], row["exon_end"] = map(str, target)
        self.events.append(row)

        cdsloc = "5utr" if utr_side == "5" else "3utr"
        self.expect(
            event_id=event_id, event_type="SE", strand=strand, cds_location=cdsloc,
            form1_name="inclusion", form2_name="skipping",
            form1_nt_length=33, form2_nt_length=24, nt_length_difference=-9,
            cds_nt_length_difference=0, frame_preserved_by_length=True,
            predicted_consequence="utr_only", severity="low",
            form1_translation_status="stop_found", form2_translation_status="stop_found",
            form1_protein_length=7, form2_protein_length=7,
            form1_predicted_nmd=False, form2_predicted_nmd=False,
            protein_sequence_changed=False,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAAGGG", form2_protein="MAAAGGG",
        )

    def add_no_change(self, base: int) -> None:
        gene, tx, event_id = "G_NOCHANGE", "TX_NOCHANGE", "NO_PROTEIN_CHANGE"
        long_exon = iv(base, 27)
        short_exon = (long_exon[0] + 3, long_exon[1])
        cds = (long_exon[0] + 9, long_exon[1])
        seq = UTR9 + "ATGGCTGCTGGTGGTTAA"

        self.place(long_exon, seq, "+")
        self.add_transcript(
            gene=gene, tx=tx, strand="+",
            exons_tx=[long_exon], cds_tx=[cds],
        )

        row = self.blank_event("A3SS", event_id, "+", gene)
        row["long_exon_start"], row["long_exon_end"] = map(str, long_exon)
        row["short_exon_start"], row["short_exon_end"] = map(str, short_exon)
        self.events.append(row)

        self.expect(
            event_id=event_id, event_type="A3SS", strand="+", cds_location="cds",
            form1_name="long", form2_name="short",
            form1_nt_length=27, form2_nt_length=24, nt_length_difference=-3,
            cds_nt_length_difference=0, frame_preserved_by_length=True,
            predicted_consequence="no_predicted_protein_change", severity="low",
            form1_translation_status="stop_found", form2_translation_status="stop_found",
            form1_protein_length=5, form2_protein_length=5,
            form1_predicted_nmd=False, form2_predicted_nmd=False,
            protein_sequence_changed=False,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAGG", form2_protein="MAAGG",
        )

    def add_partial(self, base: int, mode: str) -> None:
        mode_upper = mode.upper()
        event_id = f"PARTIAL_{mode_upper}"
        gene, tx = f"G_{event_id}", f"TX_{event_id}"

        first = iv(base, 12)
        middle = iv(base + 100, 9)

        if mode == "3p":
            last = iv(base + 200, 9)
            last_seq = E_LAST_NOSTOP
        else:
            last = iv(base + 200, 12)
            last_seq = E_LAST

        self.place(first, E_FIRST, "+")
        self.place(middle, E_MIDDLE_9, "+")
        self.place(last, last_seq, "+")

        start_nf = mode in {"5p", "both"}
        end_nf = mode in {"3p", "both"}

        self.add_transcript(
            gene=gene, tx=tx, strand="+",
            exons_tx=[first, middle, last],
            cds_tx=[first, middle, last],
            cds_start_nf=start_nf,
            cds_end_nf=end_nf,
            add_start_codon=not start_nf,
            add_stop_codon=not end_nf,
        )

        row = self.blank_event("SE", event_id, "+", gene)
        row["exon_start"], row["exon_end"] = map(str, middle)
        self.events.append(row)

        if mode == "3p":
            tr1 = tr2 = "no_stop_found"
            p1, p2 = "MAAAEEEGGG", "MAAAGGG"
            l1, l2 = 10, 7
            changed = True
        else:
            tr1 = tr2 = "translation_start_unresolved_partial_cds"
            p1 = p2 = None
            l1 = l2 = None
            changed = None

        self.expect(
            event_id=event_id, event_type="SE", strand="+", cds_location="cds",
            form1_name="inclusion", form2_name="skipping",
            form1_nt_length=33 if mode != "3p" else 30,
            form2_nt_length=24 if mode != "3p" else 21,
            nt_length_difference=-9,
            cds_nt_length_difference=-9,
            frame_preserved_by_length=True,
            predicted_consequence="in_frame_deletion", severity="moderate",
            form1_translation_status=tr1, form2_translation_status=tr2,
            form1_protein_length=l1, form2_protein_length=l2,
            form1_predicted_nmd=None, form2_predicted_nmd=None,
            protein_sequence_changed=changed,
            cds_start_complete=not start_nf,
            cds_end_complete=not end_nf,
            cds_completeness=f"partial_cds_{mode}",
            translation_confidence=f"partial_cds_{mode}",
            nmd_assessable=False,
            form1_protein=p1, form2_protein=p2,
        )

    def add_inframe_sequence_change(self, base: int) -> None:
        gene, tx, event_id = "G_INFRAME_SEQ", "TX_INFRAME_SEQ", "INFRAME_SEQUENCE_CHANGE"
        first = iv(base, 12)
        exon1 = iv(base + 100, 9)
        exon2 = iv(base + 150, 9)
        last = iv(base + 220, 12)

        for interval, seq in [
            (first, E_FIRST),
            (exon1, E_MIDDLE_9),
            (exon2, E_PPP_9),
            (last, E_LAST),
        ]:
            self.place(interval, seq, "+")

        self.add_transcript(
            gene=gene, tx=tx, strand="+",
            exons_tx=[first, exon1, last],
            cds_tx=[first, exon1, last],
        )

        row = self.blank_event("MXE", event_id, "+", gene)
        row["exon1_start"], row["exon1_end"] = map(str, exon1)
        row["exon2_start"], row["exon2_end"] = map(str, exon2)
        self.events.append(row)

        self.expect(
            event_id=event_id, event_type="MXE", strand="+", cds_location="cds",
            form1_name="exon1", form2_name="exon2",
            form1_nt_length=33, form2_nt_length=33, nt_length_difference=0,
            cds_nt_length_difference=0, frame_preserved_by_length=True,
            predicted_consequence="in_frame_sequence_change", severity="moderate",
            form1_translation_status="stop_found", form2_translation_status="stop_found",
            form1_protein_length=10, form2_protein_length=10,
            form1_predicted_nmd=False, form2_predicted_nmd=False,
            protein_sequence_changed=True,
            cds_start_complete=True, cds_end_complete=True,
            cds_completeness="complete_cds", translation_confidence="complete_cds",
            nmd_assessable=True,
            form1_protein="MAAAEEEGGG", form2_protein="MAAAPPPGGG",
        )

    def write(self, out: Path) -> None:
        out.mkdir(parents=True, exist_ok=True)

        seq = "".join(self.genome)
        fasta = out / "truth.fa"
        fasta.write_text(f">{CHR}\n{seq}\n")
        offset = len(f">{CHR}\n".encode("ascii"))
        (out / "truth.fa.fai").write_text(
            f"{CHR}\t{len(seq)}\t{offset}\t{len(seq)}\t{len(seq) + 1}\n"
        )

        (out / "truth.gtf").write_text("\n".join(self.gtf) + "\n")

        with (out / "events.s2p.tsv").open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=EVENT_HEADER, delimiter="\t")
            writer.writeheader()
            writer.writerows(self.events)

        with (out / "expected.tsv").open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=EXPECTED_HEADER, delimiter="\t")
            writer.writeheader()
            writer.writerows(self.expected)


def build() -> TruthSet:
    t = TruthSet()
    t.add_frameshift(100)
    t.add_nmd(1300)
    t.add_start_disruption(2600)
    t.add_stop_loss(3800)
    t.add_utr_se(5000, "+", "5")
    t.add_utr_se(6200, "+", "3")
    t.add_utr_se(7400, "-", "5")
    t.add_utr_se(8600, "-", "3")
    t.add_no_change(9800)
    t.add_partial(11000, "5p")
    t.add_partial(12200, "3p")
    t.add_partial(13400, "both")
    t.add_inframe_sequence_change(14600)
    return t


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    truth = build()
    truth.write(args.out)
    print(f"Wrote {len(truth.events)} consequence edge-case events to {args.out}")


if __name__ == "__main__":
    main()
