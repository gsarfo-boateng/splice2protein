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
    header = None
    seq: list[str] = []

    def flush() -> None:
        nonlocal header, seq
        if header is None:
            return
        parts = header.split("|")
        if len(parts) < 6:
            raise AssertionError(f"Unexpected FASTA header: {header}")
        event_id = parts[2]
        form = parts[5]
        proteins[(event_id, form)] = "".join(seq)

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

    if len(expected_rows) != 10:
        raise AssertionError(f"Truth set should contain 10 events, found {len(expected_rows)}")
    if len(observed_rows) != 10:
        raise AssertionError(
            f"Expected exactly 10 consequence rows, found {len(observed_rows)}"
        )
    if set(expected) != set(observed):
        raise AssertionError(
            f"Event mismatch. missing={sorted(set(expected)-set(observed))} "
            f"extra={sorted(set(observed)-set(expected))}"
        )

    fields = [
        "event_type",
        "strand",
        "cds_location",
        "form1_name",
        "form2_name",
        "form1_nt_length",
        "form2_nt_length",
        "nt_length_difference",
        "cds_nt_length_difference",
        "frame_preserved_by_length",
        "predicted_consequence",
        "severity",
        "form1_translation_status",
        "form2_translation_status",
        "form1_protein_length",
        "form2_protein_length",
    ]

    failures: list[str] = []

    for event_id in sorted(expected):
        exp = expected[event_id]
        obs = observed[event_id]

        for field in fields:
            if obs.get(field, "") != exp[field]:
                failures.append(
                    f"{event_id}: {field}: expected={exp[field]!r} observed={obs.get(field, '')!r}"
                )

        if obs.get("protein_sequence_changed") != "true":
            failures.append(
                f"{event_id}: protein_sequence_changed expected 'true' "
                f"observed {obs.get('protein_sequence_changed')!r}"
            )

        if obs.get("form1_predicted_nmd") != "false":
            failures.append(
                f"{event_id}: form1_predicted_nmd expected 'false' "
                f"observed {obs.get('form1_predicted_nmd')!r}"
            )
        if obs.get("form2_predicted_nmd") != "false":
            failures.append(
                f"{event_id}: form2_predicted_nmd expected 'false' "
                f"observed {obs.get('form2_predicted_nmd')!r}"
            )

        p1 = proteins.get((event_id, exp["form1_name"]))
        p2 = proteins.get((event_id, exp["form2_name"]))
        if p1 != exp["form1_protein"]:
            failures.append(
                f"{event_id}: {exp['form1_name']} protein: "
                f"expected={exp['form1_protein']!r} observed={p1!r}"
            )
        if p2 != exp["form2_protein"]:
            failures.append(
                f"{event_id}: {exp['form2_name']} protein: "
                f"expected={exp['form2_protein']!r} observed={p2!r}"
            )

    selected = [x for x in priority_rows if x.get("selected_transcript") == "true"]
    if len(priority_rows) != 10:
        failures.append(
            f"transcript_prioritization.tsv: expected 10 rows, found {len(priority_rows)}"
        )
    if len(selected) != 10:
        failures.append(
            f"transcript_prioritization.tsv: expected 10 selected rows, found {len(selected)}"
        )
    for row in priority_rows:
        if row.get("transcript_priority_rank") != "1":
            failures.append(
                f"{row.get('event_id')}: expected transcript priority rank 1, "
                f"observed {row.get('transcript_priority_rank')!r}"
            )
        if row.get("cds_completeness") != "complete_cds":
            failures.append(
                f"{row.get('event_id')}: expected complete_cds, "
                f"observed {row.get('cds_completeness')!r}"
            )
        if row.get("cds_phase_chain_consistent") != "true":
            failures.append(
                f"{row.get('event_id')}: expected cds_phase_chain_consistent=true, "
                f"observed {row.get('cds_phase_chain_consistent')!r}"
            )

    matrix = {(x["event_type"], x["strand"]) for x in observed_rows}
    wanted = {
        (event_type, strand)
        for event_type in ("SE", "A5SS", "A3SS", "MXE", "RI")
        for strand in ("+", "-")
    }
    if matrix != wanted:
        failures.append(f"event/strand matrix mismatch: {sorted(matrix)}")

    if failures:
        print("\nTRUTH-SET VALIDATION FAILED\n")
        for failure in failures:
            print(" -", failure)
        raise SystemExit(1)

    print()
    print("All-event-type truth-set validation passed.")
    print()
    print("event_id\tconsequence\tcds_delta\tprotein_lengths")
    for event_id in sorted(expected):
        obs = observed[event_id]
        print(
            f"{event_id}\t{obs['predicted_consequence']}\t"
            f"{obs['cds_nt_length_difference']}\t"
            f"{obs['form1_protein_length']}->{obs['form2_protein_length']}"
        )


if __name__ == "__main__":
    main()
