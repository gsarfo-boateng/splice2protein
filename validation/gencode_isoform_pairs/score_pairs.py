#!/usr/bin/env python3
"""Score Splice2Protein against the GENCODE isoform-pair benchmark.

For each pair built by build_pairs.py (reference transcript A, target transcript B), takes the
Splice2Protein row for transcript A and checks:

  reference protein   the form Splice2Protein reports as A's own structure translates to A's
                      official GENCODE protein
  target protein      the reconstructed form translates to B's official GENCODE protein
                      (the headline accuracy)
  target NMD          Splice2Protein's NMD call for the reconstructed form, against B's GENCODE
                      biotype (nonsense_mediated_decay or protein_coding)

Writes, in --out:
  pair_results.tsv     one row per pair
  accuracy.tsv         target-protein accuracy by event type and strand, with Wilson 95% CIs
  nmd_concordance.tsv  2x2 table of NMD calls against the GENCODE biotype
  label_concordance.tsv  Splice2Protein's consequence label against the annotated kind of change:
                       identical proteins; a change that keeps the annotated stop codon (same
                       C-terminus); or one that moves it (different C-terminus). Pairs labelled
                       predicted_nmd are left out
  mismatches.tsv       every pair whose target protein differs, with the reason
and prints a summary. Exit status 1 if --min-accuracy is given and not reached.

Standard library only.
"""
import argparse
import csv
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(sys.maxsize)
TYPES = ("SE", "A5SS", "A3SS", "MXE", "RI")


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    out, key, seq = {}, None, []
    with open(path) as fh:
        for raw in fh:
            x = raw.strip()
            if x.startswith(">"):
                if key:
                    out[key] = "".join(seq).rstrip("*")
                key, seq = x[1:], []
            elif x:
                seq.append(x)
    if key:
        out[key] = "".join(seq).rstrip("*")
    return out


def first_difference(a, b):
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return i + 1
    return min(len(a), len(b)) + 1 if len(a) != len(b) else 0


SAME_C_TERMINUS = {"in_frame_deletion", "in_frame_insertion", "in_frame_substitution",
                   "in_frame_protein_change", "in_frame_sequence_change"}
DIFFERENT_C_TERMINUS = {"frameshift", "frameshift_candidate", "in_frame_premature_stop",
                        "possible_stop_loss_or_extended_orf"}
NO_CHANGE = {"utr_only", "no_predicted_protein_change", "protein_sequence_unchanged"}


def official_change(p1, p2, same_stop=None):
    """Kind of change between two annotated isoforms: identical proteins; the same C-terminus
    (both use the same annotated stop codon, so the change is internal and in frame); or a
    different C-terminus (the stop codon moves). Without stop-codon information, falls back to
    the proteins reconverging on at least 3 C-terminal residues, which misses changes within the
    last residues."""
    if p1 == p2:
        return "identical"
    if same_stop is not None:
        return "same_c_terminus" if same_stop else "different_c_terminus"
    n = min(len(p1), len(p2))
    pre = 0
    while pre < n and p1[pre] == p2[pre]:
        pre += 1
    suf = 0
    while suf < n - pre and p1[-1 - suf] == p2[-1 - suf]:
        suf += 1
    return "same_c_terminus" if suf >= 3 else "different_c_terminus"


def label_group(label):
    if label in NO_CHANGE:
        return "identical"
    if label in SAME_C_TERMINUS:
        return "same_c_terminus"
    if label in DIFFERENT_C_TERMINUS:
        return "different_c_terminus"
    return "other:" + label


def header_safe(x):
    """the FASTA writer keeps letters, digits and _ . : - in header fields"""
    return re.sub(r"[^A-Za-z0-9_.:-]", "_", x)


def yes(v):
    return str(v).strip().lower() in ("true", "yes", "1")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expected", required=True, type=Path, help="expected.tsv from build_pairs.py")
    ap.add_argument("--results", required=True, type=Path, help="Splice2Protein output directory")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--format", choices=("generic", "rmats", "suppa2"), default="generic",
                    help="input format Splice2Protein was run on (selects the event-ID column)")
    ap.add_argument("--min-accuracy", type=float, default=None,
                    help="fail (exit 1) if overall target-protein accuracy is below this fraction")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    expected = read_tsv(args.expected)
    id_col = {"generic": "event_id", "rmats": "rmats_event_id", "suppa2": "suppa2_event_id"}[args.format]
    rows = {}
    for r in read_tsv(args.results / "splice_protein_consequences.tsv"):
        rows[(r["event_type"], r["event_id"], r["transcript_id"])] = r
    proteins = read_fasta(args.results / "predicted_proteins.fasta")
    by_header = {}
    for h, s in proteins.items():
        f = h.split("|")
        if len(f) >= 6:
            by_header[(f[1], f[2], f[4], f[5])] = s

    results = []
    for e in expected:
        et, sid, a, b = e["event_type"], e[id_col], e["reference_transcript"], e["target_transcript"]
        r = rows.get((et, sid, a))
        res = dict(event_id=e["event_id"], event_type=e["event_type"], strand=e["strand"], gene_name=e["gene_name"],
                   reference_transcript=a, target_transcript=b, target_type=e["target_type"],
                   reference_form="", target_form="", reference_protein_match="", target_protein_match="",
                   target_predicted_nmd="", predicted_consequence="", official_change="",
                   target_recognised_as_annotated="",
                   proteins_differ=str(e["reference_protein"] != e["target_protein"]).lower(), reason="")
        if r is None:
            res["reason"] = "no_row_for_reference_transcript"
            results.append(res)
            continue
        ref_form = r.get("reference_form", "")
        forms = (r["form1_name"], r["form2_name"])
        if ref_form not in forms:
            res["reason"] = "reference_form_not_identified"
            results.append(res)
            continue
        tgt_form = forms[1] if ref_form == forms[0] else forms[0]
        idx = 1 if tgt_form == forms[0] else 2
        # Splice2Protein labels the change from form1 to form2; orient the official proteins alike
        p_form1, p_form2 = ((e["reference_protein"], e["target_protein"]) if ref_form == forms[0]
                            else (e["target_protein"], e["reference_protein"]))
        matches = r.get("alternative_form_annotated_transcripts")
        if matches is not None:
            res["target_recognised_as_annotated"] = str(b in matches.split(";")).lower()
        res.update(reference_form=ref_form, target_form=tgt_form,
                   target_predicted_nmd=r[f"form{idx}_predicted_nmd"],
                   predicted_consequence=r["predicted_consequence"],
                   official_change=official_change(
                       p_form1, p_form2,
                       None if e.get("same_stop_codon") in (None, "") else e["same_stop_codon"] == "true"))
        hid = header_safe(sid)
        p_ref = by_header.get((et, hid, a, ref_form))
        p_tgt = by_header.get((et, hid, a, tgt_form))
        res["reference_protein_match"] = str(p_ref == e["reference_protein"]).lower()
        if p_tgt is None:
            res["target_protein_match"] = "false"
            res["reason"] = f"no_protein_for_target_form({r[f'form{idx}_translation_status']})"
        elif p_tgt == e["target_protein"]:
            res["target_protein_match"] = "true"
        else:
            res["target_protein_match"] = "false"
            fd = first_difference(p_tgt, e["target_protein"])
            res["reason"] = (f"differs_at_aa_{fd}(predicted_len={len(p_tgt)},official_len="
                             f"{len(e['target_protein'])},status={r[f'form{idx}_translation_status']})")
        results.append(res)

    cols = list(results[0].keys())
    with (args.out / "pair_results.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    with (args.out / "mismatches.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows([x for x in results if x["target_protein_match"] != "true"])

    groups = defaultdict(lambda: [0, 0, 0, 0])   # reconstructed, different protein, no result, pairs
    for x in results:
        ok = x["target_protein_match"] == "true"
        wrong = x["reason"].startswith("differs_at")
        subsets = ("all", "protein_changing") if x["proteins_differ"] == "true" else ("all",)
        for sub in subsets:
            for key in ((sub, x["event_type"], x["strand"]), (sub, x["event_type"], "both"), (sub, "all", "both")):
                g = groups[key]
                g[0] += ok
                g[1] += wrong
                g[2] += not ok and not wrong
                g[3] += 1
    lines = ["pairs_subset\tevent_type\tstrand\tpairs\treconstructed\tdifferent_protein\tno_result"
             "\taccuracy\tci95_low\tci95_high"]
    for sub in ("all", "protein_changing"):
        order = [(sub, t, s_) for t in TYPES for s_ in ("+", "-", "both")] + [(sub, "all", "both")]
        for key in order:
            if key not in groups:
                continue
            k, w, nr, n = groups[key]
            lo, hi = wilson(k, n)
            lines.append(f"{sub}\t{key[1]}\t{key[2]}\t{n}\t{k}\t{w}\t{nr}\t{k / n:.4f}\t{lo:.4f}\t{hi:.4f}")
    (args.out / "accuracy.tsv").write_text("\n".join(lines) + "\n")

    lab = Counter()
    for x in results:
        if not x["predicted_consequence"] or x["predicted_consequence"] == "predicted_nmd":
            continue
        lab[(x["official_change"], label_group(x["predicted_consequence"]))] += 1
    with (args.out / "label_concordance.tsv").open("w") as fh:
        fh.write("official_change\tlabel_group\tpairs\n")
        for (oc, lg), c in sorted(lab.items()):
            fh.write(f"{oc}\t{lg}\t{c}\n")

    # NMD: reconstructed form vs GENCODE biotype of B (pairs whose B protein was reconstructed)
    nmd = Counter()
    for x in results:
        if x["target_protein_match"] != "true" or x["target_type"] not in ("protein_coding", "nonsense_mediated_decay"):
            continue
        nmd[(x["target_type"], "nmd" if yes(x["target_predicted_nmd"]) else "no_nmd")] += 1
    nl = ["gencode_target_biotype\tpredicted_nmd\tpredicted_no_nmd"]
    for bt in ("nonsense_mediated_decay", "protein_coding"):
        nl.append(f"{bt}\t{nmd[(bt, 'nmd')]}\t{nmd[(bt, 'no_nmd')]}")
    (args.out / "nmd_concordance.tsv").write_text("\n".join(nl) + "\n")

    k, w, nr, n = groups[("all", "all", "both")]
    kc, wc, nrc, nc = groups.get(("protein_changing", "all", "both"), [0, 0, 0, 0])
    ref_ok = sum(x["reference_protein_match"] == "true" for x in results)
    print(f"input format: {args.format}")
    print(f"pairs: {n}")
    print(f"target protein reconstructed exactly: {k}/{n} ({100 * k / n:.2f}%); "
          f"different protein: {w}; no result: {nr}")
    if nc:
        print(f"  pairs whose two official proteins differ: {kc}/{nc} ({100 * kc / nc:.2f}%); "
              f"different protein: {wc}; no result: {nrc}")
    print(f"reference protein reproduced exactly: {ref_ok}/{n} ({100 * ref_ok / n:.2f}%)")
    print()
    print("\n".join(l.replace("\t", "  ") for l in lines if l.startswith(("pairs_subset", "all"))))
    print()
    agree = sum(c for (oc, lg), c in lab.items() if oc == lg)
    total = sum(lab.values())
    if total:
        print(f"consequence label agrees with the annotated kind of change: {agree}/{total} "
              f"({100 * agree / total:.2f}%; predicted_nmd rows excluded)")
        for (oc, lg), c in sorted(lab.items()):
            if oc != lg:
                print(f"  official {oc}, labelled {lg}: {c}")
        print()
    rec = [x["target_recognised_as_annotated"] for x in results if x["target_protein_match"] == "true"]
    if rec and all(v != "" for v in rec):
        k_rec = sum(v == "true" for v in rec)
        print(f"reconstructed target named as an annotated transcript of the same protein: {k_rec}/{len(rec)}")
        print()
    tp, fn = nmd[("nonsense_mediated_decay", "nmd")], nmd[("nonsense_mediated_decay", "no_nmd")]
    fp, tn = nmd[("protein_coding", "nmd")], nmd[("protein_coding", "no_nmd")]
    print("NMD call for the reconstructed form vs the GENCODE biotype of the target transcript:")
    print(f"  nonsense_mediated_decay targets: {tp} predicted NMD, {fn} not")
    print(f"  protein_coding targets:          {fp} predicted NMD, {tn} not")
    reasons = Counter(re.sub(r"_\d+$", "", x["reason"].split("(")[0]) for x in results if x["reason"])
    if reasons:
        print("\nmismatch reasons:")
        for r_, c in reasons.most_common():
            print(f"  {r_}: {c}")
    if args.min_accuracy is not None and k / n < args.min_accuracy:
        print(f"\nFAIL: accuracy {k / n:.4f} below --min-accuracy {args.min_accuracy}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
