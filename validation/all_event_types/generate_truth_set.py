#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

CHR = "chrSynthetic"
GENOME_LENGTH = 10000

E_FIRST = "ATGGCTGCTGCT"   # MAAA
E_MIDDLE_9 = "GAAGAAGAA"    # EEE
E_LONG_12 = "CCACCACCACCA"  # PPPP
E_LAST = "GGTGGTGGTTAA"     # GGG*
RI_INTRON = "CCACCA"         # PP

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
    "form1_protein", "form2_protein",
]


def rc(seq: str) -> str:
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(table)[::-1]


def interval(start: int, length: int) -> tuple[int, int]:
    return start, start + length - 1


class TruthSet:
    def __init__(self) -> None:
        self.genome = ["N"] * GENOME_LENGTH
        self.gtf: list[str] = []
        self.events: list[dict[str, str]] = []
        self.expected: list[dict[str, str]] = []

    def place(self, iv: tuple[int, int], transcript_seq: str, strand: str) -> None:
        start, end = iv
        if end - start + 1 != len(transcript_seq):
            raise ValueError((iv, transcript_seq))
        genomic_seq = transcript_seq if strand == "+" else rc(transcript_seq)
        self.genome[start - 1:end] = list(genomic_seq)

    def place_genomic(self, iv: tuple[int, int], genomic_seq: str) -> None:
        start, end = iv
        if end - start + 1 != len(genomic_seq):
            raise ValueError((iv, genomic_seq))
        self.genome[start - 1:end] = list(genomic_seq)

    def attrs(self, gene: str, tx: str, protein: str | None = None) -> str:
        pieces = [
            f'gene_id "{gene}"',
            f'gene_name "{gene}"',
            f'transcript_id "{tx}"',
            'transcript_type "protein_coding"',
            'tag "basic"',
        ]
        if protein:
            pieces.append(f'protein_id "{protein}"')
        return "; ".join(pieces) + ";"

    def add_gtf(
        self,
        gene: str,
        tx: str,
        strand: str,
        transcript_exons: list[tuple[int, int]],
    ) -> None:
        protein = f"PROT_{gene}"
        lo = min(x[0] for x in transcript_exons)
        hi = max(x[1] for x in transcript_exons)
        attrs = self.attrs(gene, tx)

        self.gtf.append(
            f"{CHR}\ttruth\ttranscript\t{lo}\t{hi}\t.\t{strand}\t.\t{attrs}"
        )

        for exon_number, (start, end) in enumerate(transcript_exons, 1):
            exon_attrs = attrs[:-1] + f' exon_number "{exon_number}";'
            self.gtf.append(
                f"{CHR}\ttruth\texon\t{start}\t{end}\t.\t{strand}\t.\t{exon_attrs}"
            )
            cds_attrs = self.attrs(gene, tx, protein)[:-1] + f' exon_number "{exon_number}";'
            self.gtf.append(
                f"{CHR}\ttruth\tCDS\t{start}\t{end}\t.\t{strand}\t0\t{cds_attrs}"
            )

        first = transcript_exons[0]
        last = transcript_exons[-1]
        if strand == "+":
            start_codon = (first[0], first[0] + 2)
            stop_codon = (last[1] - 2, last[1])
        else:
            start_codon = (first[1] - 2, first[1])
            stop_codon = (last[0], last[0] + 2)

        self.gtf.append(
            f"{CHR}\ttruth\tstart_codon\t{start_codon[0]}\t{start_codon[1]}"
            f"\t.\t{strand}\t0\t{attrs}"
        )
        self.gtf.append(
            f"{CHR}\ttruth\tstop_codon\t{stop_codon[0]}\t{stop_codon[1]}"
            f"\t.\t{strand}\t0\t{attrs}"
        )

    def empty_event(self, event_type: str, event_id: str, strand: str, gene: str) -> dict[str, str]:
        row = {k: "" for k in EVENT_HEADER}
        row.update(
            comparison="TRUTH_ALL_EVENTS",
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

    def add_expected(
        self,
        event_id: str,
        event_type: str,
        strand: str,
        *,
        form1_name: str,
        form2_name: str,
        form1_nt: int,
        form2_nt: int,
        cds_delta: int,
        consequence: str,
        form1_protein: str,
        form2_protein: str,
    ) -> None:
        self.expected.append({
            "event_id": event_id,
            "event_type": event_type,
            "strand": strand,
            "cds_location": "cds",
            "form1_name": form1_name,
            "form2_name": form2_name,
            "form1_nt_length": str(form1_nt),
            "form2_nt_length": str(form2_nt),
            "nt_length_difference": str(form2_nt - form1_nt),
            "cds_nt_length_difference": str(cds_delta),
            "frame_preserved_by_length": "true",
            "predicted_consequence": consequence,
            "severity": "moderate",
            "form1_translation_status": "stop_found",
            "form2_translation_status": "stop_found",
            "form1_protein_length": str(len(form1_protein)),
            "form2_protein_length": str(len(form2_protein)),
            "form1_protein": form1_protein,
            "form2_protein": form2_protein,
        })

    def add_se(self, base: int, strand: str) -> None:
        suffix = "PLUS" if strand == "+" else "MINUS"
        event_id = f"SE_{suffix}"
        gene = f"G_SE_{suffix}"
        tx = f"TX_SE_{suffix}"

        low = interval(base, 12)
        mid = interval(base + 50, 9)
        high = interval(base + 100, 12)

        if strand == "+":
            exons = [low, mid, high]
        else:
            exons = [high, mid, low]

        for iv, seq in zip(exons, [E_FIRST, E_MIDDLE_9, E_LAST]):
            self.place(iv, seq, strand)

        self.add_gtf(gene, tx, strand, exons)

        row = self.empty_event("SE", event_id, strand, gene)
        row["exon_start"], row["exon_end"] = map(str, mid)
        self.events.append(row)

        self.add_expected(
            event_id, "SE", strand,
            form1_name="inclusion", form2_name="skipping",
            form1_nt=33, form2_nt=24, cds_delta=-9,
            consequence="in_frame_deletion",
            form1_protein="MAAAEEEGGG",
            form2_protein="MAAAGGG",
        )

    def add_alt_ss(self, base: int, strand: str, event_type: str) -> None:
        suffix = "PLUS" if strand == "+" else "MINUS"
        event_id = f"{event_type}_{suffix}"
        gene = f"G_{event_type}_{suffix}"
        tx = f"TX_{event_type}_{suffix}"

        low_flank = interval(base, 12)
        long_iv = interval(base + 50, 12)
        high_flank = interval(base + 100, 12)

        if strand == "+":
            exons = [low_flank, long_iv, high_flank]
        else:
            exons = [high_flank, long_iv, low_flank]

        for iv, seq in zip(exons, [E_FIRST, E_LONG_12, E_LAST]):
            self.place(iv, seq, strand)

        if event_type == "A5SS":
            if strand == "+":
                short_iv = (long_iv[0], long_iv[1] - 3)
            else:
                short_iv = (long_iv[0] + 3, long_iv[1])
        else:  # A3SS
            if strand == "+":
                short_iv = (long_iv[0] + 3, long_iv[1])
            else:
                short_iv = (long_iv[0], long_iv[1] - 3)

        self.add_gtf(gene, tx, strand, exons)

        row = self.empty_event(event_type, event_id, strand, gene)
        row["long_exon_start"], row["long_exon_end"] = map(str, long_iv)
        row["short_exon_start"], row["short_exon_end"] = map(str, short_iv)
        self.events.append(row)

        self.add_expected(
            event_id, event_type, strand,
            form1_name="long", form2_name="short",
            form1_nt=36, form2_nt=33, cds_delta=-3,
            consequence="in_frame_deletion",
            form1_protein="MAAAPPPPGGG",
            form2_protein="MAAAPPPGGG",
        )

    def add_mxe(self, base: int, strand: str) -> None:
        suffix = "PLUS" if strand == "+" else "MINUS"
        event_id = f"MXE_{suffix}"
        gene = f"G_MXE_{suffix}"
        tx = f"TX_MXE_{suffix}"

        low_flank = interval(base, 12)
        low_alt = interval(base + 50, 12)
        high_alt = interval(base + 80, 9)
        high_flank = interval(base + 120, 12)

        if strand == "+":
            exon1 = high_alt
            exon2 = low_alt
            exons = [low_flank, exon1, high_flank]
            self.place(low_flank, E_FIRST, strand)
            self.place(exon1, E_MIDDLE_9, strand)
            self.place(exon2, E_LONG_12, strand)
            self.place(high_flank, E_LAST, strand)
        else:
            exon1 = high_alt
            exon2 = low_alt
            exons = [high_flank, exon1, low_flank]
            self.place(high_flank, E_FIRST, strand)
            self.place(exon1, E_MIDDLE_9, strand)
            self.place(exon2, E_LONG_12, strand)
            self.place(low_flank, E_LAST, strand)

        self.add_gtf(gene, tx, strand, exons)

        row = self.empty_event("MXE", event_id, strand, gene)
        row["exon1_start"], row["exon1_end"] = map(str, exon1)
        row["exon2_start"], row["exon2_end"] = map(str, exon2)
        self.events.append(row)

        self.add_expected(
            event_id, "MXE", strand,
            form1_name="exon1", form2_name="exon2",
            form1_nt=33, form2_nt=36, cds_delta=3,
            # MXE swaps one exon for the other: labelled as a substitution whatever the lengths
            consequence="in_frame_substitution",
            form1_protein="MAAAEEEGGG",
            form2_protein="MAAAPPPPGGG",
        )

    def add_ri(self, base: int, strand: str) -> None:
        suffix = "PLUS" if strand == "+" else "MINUS"
        event_id = f"RI_{suffix}"
        gene = f"G_RI_{suffix}"
        tx = f"TX_RI_{suffix}"

        low = interval(base, 12)
        intron = interval(base + 12, 6)
        high = interval(base + 18, 12)
        retained = (low[0], high[1])

        if strand == "+":
            exons = [low, high]
            self.place(low, E_FIRST, strand)
            self.place(high, E_LAST, strand)
            self.place_genomic(intron, RI_INTRON)
        else:
            exons = [high, low]
            self.place(high, E_FIRST, strand)
            self.place(low, E_LAST, strand)
            self.place_genomic(intron, rc(RI_INTRON))

        self.add_gtf(gene, tx, strand, exons)

        row = self.empty_event("RI", event_id, strand, gene)
        row["upstream_exon_start"], row["upstream_exon_end"] = map(str, low)
        row["downstream_exon_start"], row["downstream_exon_end"] = map(str, high)
        row["retained_region_start"], row["retained_region_end"] = map(str, retained)
        self.events.append(row)

        self.add_expected(
            event_id, "RI", strand,
            form1_name="spliced", form2_name="retained",
            form1_nt=24, form2_nt=30, cds_delta=6,
            consequence="in_frame_insertion",
            form1_protein="MAAAGGG",
            form2_protein="MAAAPPGGG",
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


def build_truth_set() -> TruthSet:
    truth = TruthSet()
    base = 100
    step = 800

    cases = [
        ("SE", "+"),
        ("SE", "-"),
        ("A5SS", "+"),
        ("A5SS", "-"),
        ("A3SS", "+"),
        ("A3SS", "-"),
        ("MXE", "+"),
        ("MXE", "-"),
        ("RI", "+"),
        ("RI", "-"),
    ]

    for i, (event_type, strand) in enumerate(cases):
        b = base + i * step
        if event_type == "SE":
            truth.add_se(b, strand)
        elif event_type in {"A5SS", "A3SS"}:
            truth.add_alt_ss(b, strand, event_type)
        elif event_type == "MXE":
            truth.add_mxe(b, strand)
        elif event_type == "RI":
            truth.add_ri(b, strand)
        else:
            raise AssertionError(event_type)

    return truth


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    truth = build_truth_set()
    truth.write(args.out)

    print(f"Wrote {len(truth.events)} truth-set events to {args.out}")


if __name__ == "__main__":
    main()
