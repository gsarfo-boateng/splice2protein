#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path: Path) -> dict[tuple[str, str], str]:
    proteins: dict[tuple[str, str], str] = {}
    header: str | None = None
    seq: list[str] = []

    def flush() -> None:
        nonlocal header, seq
        if header is None:
            return
        parts = header.split("|")
        if len(parts) < 6:
            raise AssertionError(f"Unexpected FASTA header: {header}")
        proteins[(parts[2], parts[5])] = "".join(seq)

    with path.open() as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:]
                seq = []
            else:
                seq.append(line)
    flush()
    return proteins


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected", required=True, type=Path)
    ap.add_argument("--results", required=True, type=Path)
    args = ap.parse_args()

    expected_rows = read_tsv(args.expected)
    observed_rows = read_tsv(args.results / "splice_protein_consequences.tsv")
    priority_rows = read_tsv(args.results / "transcript_prioritization.tsv")
    proteins = read_fasta(args.results / "predicted_proteins.fasta")

    expected = {x["event_id"]: x for x in expected_rows}
    observed = {x["event_id"]: x for x in observed_rows}

    failures: list[str] = []

    if len(expected_rows) != 13:
        failures.append(f"Expected 13 truth rows, found {len(expected_rows)}")
    if len(observed_rows) != 13:
        failures.append(f"Expected 13 consequence rows, found {len(observed_rows)}")

    if set(expected) != set(observed):
        failures.append(
            f"Event mismatch: missing={sorted(set(expected)-set(observed))} "
            f"extra={sorted(set(observed)-set(expected))}"
        )

    compare_fields = [
        "event_type", "strand", "cds_location",
        "form1_name", "form2_name",
        "form1_nt_length", "form2_nt_length", "nt_length_difference",
        "cds_nt_length_difference", "frame_preserved_by_length",
        "predicted_consequence", "severity",
        "form1_translation_status", "form2_translation_status",
        "form1_protein_length", "form2_protein_length",
        "form1_predicted_nmd", "form2_predicted_nmd",
        "protein_sequence_changed",
    ]

    for event_id, exp in expected.items():
        obs = observed.get(event_id)
        if obs is None:
            continue

        for field in compare_fields:
            if obs.get(field, "") != exp[field]:
                failures.append(
                    f"{event_id}: {field}: expected={exp[field]!r} "
                    f"observed={obs.get(field, '')!r}"
                )

        for form_field, protein_field in [
            ("form1_name", "form1_protein"),
            ("form2_name", "form2_protein"),
        ]:
            form = exp[form_field]
            expected_protein = exp[protein_field]
            observed_protein = proteins.get((event_id, form), "")
            if observed_protein != expected_protein:
                failures.append(
                    f"{event_id}: {form} protein expected={expected_protein!r} "
                    f"observed={observed_protein!r}"
                )

    pri = {x["event_id"]: x for x in priority_rows}
    if len(priority_rows) != 13:
        failures.append(f"Expected 13 priority rows, found {len(priority_rows)}")

    for event_id, exp in expected.items():
        row = pri.get(event_id)
        if row is None:
            failures.append(f"{event_id}: missing transcript-prioritization row")
            continue

        for field in [
            "cds_start_complete",
            "cds_end_complete",
            "cds_completeness",
            "translation_confidence",
            "nmd_assessable",
        ]:
            if row.get(field, "") != exp[field]:
                failures.append(
                    f"{event_id}: priority {field}: expected={exp[field]!r} "
                    f"observed={row.get(field, '')!r}"
                )

        if row.get("selected_transcript") != "true":
            failures.append(f"{event_id}: transcript was not selected")
        if row.get("transcript_priority_rank") != "1":
            failures.append(
                f"{event_id}: priority rank expected 1, "
                f"observed={row.get('transcript_priority_rank')!r}"
            )

    required_classes = {
        "frameshift",
        "predicted_nmd",
        "start_codon_disruption",
        "possible_stop_loss_or_extended_orf",
        "utr_only",
        "no_predicted_protein_change",
        "in_frame_deletion",
        "in_frame_sequence_change",
    }
    observed_classes = {x["predicted_consequence"] for x in observed_rows}
    missing_classes = required_classes - observed_classes
    if missing_classes:
        failures.append(f"Missing consequence classes: {sorted(missing_classes)}")

    utr_matrix = {
        (x["event_id"], x["strand"], x["cds_location"])
        for x in observed_rows
        if x["event_id"].startswith(("5UTR_", "3UTR_"))
    }
    expected_utr_matrix = {
        ("5UTR_PLUS", "+", "5utr"),
        ("3UTR_PLUS", "+", "3utr"),
        ("5UTR_MINUS", "-", "5utr"),
        ("3UTR_MINUS", "-", "3utr"),
    }
    if utr_matrix != expected_utr_matrix:
        failures.append(
            f"UTR strand matrix mismatch: observed={sorted(utr_matrix)}"
        )

    if failures:
        print()
        print("CONSEQUENCE EDGE-CASE VALIDATION FAILED")
        print()
        for failure in failures:
            print(" -", failure)
        raise SystemExit(1)

    print()
    print("Consequence edge-case truth-set validation passed.")
    print()
    print("event_id\tconsequence\tcds_location\tframe\tnmd(form1/form2)")
    for event_id in sorted(observed):
        x = observed[event_id]
        nmd = f"{x['form1_predicted_nmd'] or '-'}"
        nmd += f"/{x['form2_predicted_nmd'] or '-'}"
        print(
            f"{event_id}\t{x['predicted_consequence']}\t{x['cds_location']}\t"
            f"{x['frame_preserved_by_length']}\t{nmd}"
        )


if __name__ == "__main__":
    main()
