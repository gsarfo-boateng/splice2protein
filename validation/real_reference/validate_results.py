#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path


def read_tsv(path: Path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path: Path):
    proteins = {}
    header = None
    seq = []
    def flush():
        nonlocal header, seq
        if header is None:
            return
        p = header.split("|")
        if len(p) >= 6:
            proteins[(p[2], p[5])] = "".join(seq)
    with path.open() as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush(); header, seq = line[1:], []
            else:
                seq.append(line)
    flush()
    return proteins


def sha(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected", type=Path, required=True)
    ap.add_argument("--results", type=Path, required=True)
    args = ap.parse_args()

    exp_rows = read_tsv(args.expected)
    res_rows = read_tsv(args.results / "splice_protein_consequences.tsv")
    pri_rows = read_tsv(args.results / "transcript_prioritization.tsv")
    proteins = read_fasta(args.results / "predicted_proteins.fasta")

    exp = {x["event_id"]: x for x in exp_rows}
    res = {x["event_id"]: x for x in res_rows}
    pri = {x["event_id"]: x for x in pri_rows}
    failures = []

    if len(exp_rows) != 30: failures.append(f"expected 30 cases, found {len(exp_rows)}")
    if len(res_rows) != 30: failures.append(f"expected 30 consequence rows, found {len(res_rows)}")
    if len(pri_rows) != 30: failures.append(f"expected 30 priority rows, found {len(pri_rows)}")
    if set(exp) != set(res): failures.append("consequence event IDs differ from expected panel")
    if set(exp) != set(pri): failures.append("priority event IDs differ from expected panel")

    for event_id, e in exp.items():
        r, p = res.get(event_id), pri.get(event_id)
        if r is None or p is None:
            continue
        if e["official_protein"] != e["independent_protein"]:
            failures.append(f"{event_id}: independent reconstruction != official protein")
        if e["official_protein_sha256"] != e["independent_protein_sha256"]:
            failures.append(f"{event_id}: independent/official SHA256 mismatch")

        expected_fields = {
            "event_type":"SE", "strand":e["strand"], "transcript_id":e["transcript_id"],
            "protein_id":e["protein_id"], "form1_name":"inclusion", "cds_location":"cds",
        }
        for field, want in expected_fields.items():
            if r.get(field, "") != want:
                failures.append(f"{event_id}: {field} expected={want!r} observed={r.get(field,'')!r}")
        if p.get("transcript_id") != e["transcript_id"]:
            failures.append(f"{event_id}: wrong selected transcript {p.get('transcript_id')}")
        if p.get("selected_transcript") != "true" or p.get("transcript_priority_rank") != "1":
            failures.append(f"{event_id}: transcript selection/rank incorrect")

        s2p = proteins.get((event_id, "inclusion"), "")
        if not s2p:
            failures.append(f"{event_id}: missing inclusion protein FASTA")
        else:
            if s2p != e["official_protein"]:
                failures.append(f"{event_id}: Splice2Protein != official protein ({len(s2p)} vs {len(e['official_protein'])} aa)")
            if s2p != e["independent_protein"]:
                failures.append(f"{event_id}: Splice2Protein != independent reconstruction")
            if sha(s2p) != e["official_protein_sha256"]:
                failures.append(f"{event_id}: Splice2Protein SHA256 mismatch")
        if r.get("form1_protein_length", "") != e["official_protein_length"]:
            failures.append(f"{event_id}: inclusion protein length mismatch")

    counts = Counter((x["category"], x["strand"]) for x in exp_rows)
    for cat in ("simple","moderate","complex"):
        for strand in ("+","-"):
            if counts[(cat,strand)] != 5:
                failures.append(f"panel balance {cat}/{strand} = {counts[(cat,strand)]}, expected 5")

    if failures:
        print("\nREAL-REFERENCE VALIDATION FAILED\n")
        for f in failures:
            print(" -", f)
        raise SystemExit(1)

    print("\nReal-reference GENCODE validation passed.\n")
    print("30/30 native Splice2Protein proteins exactly matched:")
    print("  1) independent genome + GTF reconstruction")
    print("  2) official GENCODE protein translation\n")
    print("category\tstrand\tn\tmean_protein_aa")
    for cat in ("simple","moderate","complex"):
        for strand in ("+","-"):
            rows = [x for x in exp_rows if x["category"] == cat and x["strand"] == strand]
            mean_len = sum(int(x["official_protein_length"]) for x in rows) / len(rows)
            print(f"{cat}\t{strand}\t{len(rows)}\t{mean_len:.1f}")


if __name__ == "__main__":
    main()
