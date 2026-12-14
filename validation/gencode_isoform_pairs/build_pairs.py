#!/usr/bin/env python3
"""Build the GENCODE isoform-pair benchmark.

Finds pairs of annotated transcripts of the same gene whose exon structures differ by exactly
one canonical splicing event (SE, A5SS, A3SS, MXE or RI) and that share the same annotated
start codon. For each ordered pair (reference A, target B) it writes:

  generic/events.s2p.tsv        one generic Splice2Protein event that turns A into B
  rmats/GENCODE_PAIRS/*.MATS.JC.txt   the same events as rMATS tables (0-based starts)
  suppa2/GENCODE_PAIRS.dpsi      the same events as SUPPA2 local-event IDs
  panel.gtf                      the GTF records of every transcript in a pair
  expected.tsv                   the official GENCODE proteins of A and B, the event's ID in each
                                 input format, and pair metadata

The three input files describe the same events, so running all three checks each caller's
coordinate convention against the annotation as well as the reconstruction itself.

Splice2Protein then rebuilds B's exon structure from A and translates it from A's start codon;
score_pairs.py compares that protein with B's official GENCODE protein.

Transcripts are admitted only when they are complete (annotated start and stop codons, no
*_NF tags), on a primary chromosome, protein_coding or nonsense_mediated_decay, made of the
20 standard amino acids, and when an independent translation of the transcript from the genome
reproduces its official GENCODE protein exactly.

Standard library only.
"""
import argparse
import csv
import gzip
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

PRIMARY = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
BIOTYPES = {"protein_coding", "nonsense_mediated_decay"}
EXCLUDE_TAGS = {"cds_start_NF", "cds_end_NF", "mRNA_start_NF", "mRNA_end_NF", "readthrough_transcript",
                "PAR", "selenocysteine", "non_canonical_genetic_code"}
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
EVENT_TYPES = ("SE", "A5SS", "A3SS", "MXE", "RI")

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AAS[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

GENERIC_COLS = [
    "comparison", "event_type", "event_id", "gene_id", "gene_symbol", "chr", "strand", "fdr", "dpsi",
    "exon_start", "exon_end", "upstream_exon_end", "downstream_exon_start",
    "long_exon_start", "long_exon_end", "short_exon_start", "short_exon_end",
    "exon1_start", "exon1_end", "exon2_start", "exon2_end",
    "upstream_exon_start", "downstream_exon_end", "retained_region_start", "retained_region_end",
]


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


ATTR = re.compile(r'(\S+) "([^"]*)"')


class Tx:
    __slots__ = ("tid", "gid", "gname", "chrom", "strand", "ttype", "tags", "pid",
                 "exons", "cds", "starts", "stops")

    def __init__(self, tid):
        self.tid, self.gid, self.gname, self.chrom, self.strand = tid, "", "", "", ""
        self.ttype, self.tags, self.pid = "", set(), ""
        self.exons, self.cds, self.starts, self.stops = [], [], [], []

    def start_codon_pos(self):
        if not self.starts:
            return None
        return min(s for s, _ in self.starts) if self.strand == "+" else max(e for _, e in self.starts)

    def stop_codon_pos(self):
        """genomic position of the stop codon's first base, in transcript direction"""
        if not self.stops:
            return None
        return min(s for s, _ in self.stops) if self.strand == "+" else max(e for _, e in self.stops)


def parse_gtf(path):
    txs = {}
    with opener(path) as fh:
        for raw in fh:
            if raw.startswith("#"):
                continue
            f = raw.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("transcript", "exon", "CDS", "start_codon", "stop_codon"):
                continue
            if f[0] not in PRIMARY:
                continue
            a = {}
            tags = set()
            for k, v in ATTR.findall(f[8]):
                if k == "tag":
                    tags.add(v)
                else:
                    a.setdefault(k, v)
            tid = a.get("transcript_id")
            if not tid:
                continue
            t = txs.get(tid)
            if t is None:
                t = txs[tid] = Tx(tid)
                t.gid, t.gname, t.chrom, t.strand = a.get("gene_id", ""), a.get("gene_name", ""), f[0], f[6]
                t.ttype = a.get("transcript_type", a.get("transcript_biotype", ""))
            t.tags |= tags
            if a.get("protein_id"):
                t.pid = a["protein_id"]
            q = (int(f[3]), int(f[4]))
            if f[2] == "exon":
                t.exons.append(q)
            elif f[2] == "CDS":
                t.cds.append(q)
            elif f[2] == "start_codon":
                t.starts.append(q)
            elif f[2] == "stop_codon":
                t.stops.append(q)
    for t in txs.values():
        t.exons.sort()
    return txs


def load_proteins(path):
    """GENCODE translations FASTA; keyed by transcript ID (any header field starting with ENST)."""
    out, key, seq = {}, None, []

    def flush():
        if key:
            out[key] = "".join(seq).upper().rstrip("*")

    with opener(path) as fh:
        for raw in fh:
            x = raw.strip()
            if not x:
                continue
            if x.startswith(">"):
                flush()
                fields = x[1:].split("|")
                key = next((p for p in fields if p.startswith("ENST")), fields[0].split()[0])
                seq = []
            else:
                seq.append(x)
    flush()
    return out


class Genome:
    def __init__(self, fasta):
        self.fh = open(fasta, "rb")
        self.idx = {}
        for line in open(str(fasta) + ".fai"):
            name, length, offset, lb, lw = line.split("\t")[:5]
            self.idx[name] = (int(length), int(offset), int(lb), int(lw))

    def fetch(self, chrom, start, end):
        length, offset, lb, lw = self.idx[chrom]
        s0, e0 = start - 1, min(end, length)
        b0 = offset + (s0 // lb) * lw + s0 % lb
        b1 = offset + ((e0 - 1) // lb) * lw + (e0 - 1) % lb + 1
        self.fh.seek(b0)
        return self.fh.read(b1 - b0).decode().replace("\n", "").replace("\r", "").upper()


def spliced(genome, t, exons):
    seq = "".join(genome.fetch(t.chrom, s, e) for s, e in exons)
    return seq if t.strand == "+" else seq.translate(COMP)[::-1]


def translate_from(genome, t, exons):
    """Translate the exon chain from t's annotated start codon; None if the start is not in it
    or no stop codon is reached."""
    pos = t.start_codon_pos()
    if pos is None:
        return None
    order = exons if t.strand == "+" else sorted(exons, reverse=True)
    off, cstart = 0, None
    for s, e in order:
        if s <= pos <= e:
            cstart = off + (pos - s if t.strand == "+" else e - pos)
            break
        off += e - s + 1
    if cstart is None:
        return None
    cdna = spliced(genome, t, exons)
    aa = []
    for i in range(cstart, len(cdna) - 2, 3):
        r = CODON.get(cdna[i:i + 3], "X")
        if r == "*":
            return "".join(aa)
        aa.append(r)
    return None


def classify_pair(a, b):
    """Return (event_type, fields) if b's exons differ from a's by exactly one canonical event
    that Splice2Protein can rebuild with a as the annotated transcript; else None."""
    ea, eb = a.exons, b.exons
    na, nb = len(ea), len(eb)
    plus = a.strand == "+"

    if nb == na - 1:
        for i in range(1, na - 1):  # SE: b lacks one internal exon of a
            if ea[:i] + ea[i + 1:] == eb:
                x = ea[i]
                return "SE", dict(exon_start=x[0], exon_end=x[1],
                                  upstream_exon_end=ea[i - 1][1], downstream_exon_start=ea[i + 1][0],
                                  _up=ea[i - 1], _down=ea[i + 1])
        for i in range(na - 1):  # RI: b joins a's exons i and i+1
            joined = (ea[i][0], ea[i + 1][1])
            if ea[:i] + [joined] + ea[i + 2:] == eb:
                return "RI", dict(upstream_exon_start=ea[i][0], upstream_exon_end=ea[i][1],
                                  downstream_exon_start=ea[i + 1][0], downstream_exon_end=ea[i + 1][1],
                                  retained_region_start=joined[0], retained_region_end=joined[1])
        return None

    if nb != na:
        return None
    diff = [i for i in range(na) if ea[i] != eb[i]]
    if len(diff) != 1:
        return None
    i = diff[0]
    x, y = ea[i], eb[i]
    if x[1] < y[0] or y[1] < x[0]:  # no overlap: mutually exclusive exons
        if i == 0 or i == na - 1:
            return None
        lo, hi = (x, y) if x[0] < y[0] else (y, x)
        return "MXE", dict(exon1_start=lo[0], exon1_end=lo[1], exon2_start=hi[0], exon2_end=hi[1],
                           upstream_exon_end=ea[i - 1][1], downstream_exon_start=ea[i + 1][0],
                           _up=ea[i - 1], _down=ea[i + 1])
    if x[0] != y[0] and x[1] != y[1]:
        return None
    start_moves = x[0] != y[0]
    # a moving exon start is a splice site unless the exon is genomically first; an end, unless last
    if start_moves and i == 0:
        return None
    if not start_moves and i == na - 1:
        return None
    # + strand: start = acceptor (3'ss, A3SS), end = donor (5'ss, A5SS); - strand: the reverse
    acceptor = start_moves if plus else not start_moves
    etype = "A3SS" if acceptor else "A5SS"
    longer, shorter = (x, y) if (x[1] - x[0]) > (y[1] - y[0]) else (y, x)
    # the exon across the alternative junction: upstream (genomic) when the start moves
    flank = ea[i - 1] if start_moves else ea[i + 1]
    return etype, dict(long_exon_start=longer[0], long_exon_end=longer[1],
                       short_exon_start=shorter[0], short_exon_end=shorter[1],
                       _flank=flank, _start_moves=start_moves)


RMATS_COLS = {
    "SE": ["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
    "A5SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"],
    "A3SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"],
    "MXE": ["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd",
            "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
    "RI": ["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
}
RMATS_STATS = ["ID", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2", "IncFormLen",
               "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference"]


def rmats_event(et, f):
    """rMATS columns for an event (starts 0-based, ends 1-based) and a key identifying it."""
    if et == "SE":
        c = dict(exonStart_0base=f["exon_start"] - 1, exonEnd=f["exon_end"],
                 upstreamES=f["_up"][0] - 1, upstreamEE=f["_up"][1],
                 downstreamES=f["_down"][0] - 1, downstreamEE=f["_down"][1])
    elif et in ("A5SS", "A3SS"):
        c = dict(longExonStart_0base=f["long_exon_start"] - 1, longExonEnd=f["long_exon_end"],
                 shortES=f["short_exon_start"] - 1, shortEE=f["short_exon_end"],
                 flankingES=f["_flank"][0] - 1, flankingEE=f["_flank"][1])
    elif et == "MXE":
        c = {"1stExonStart_0base": f["exon1_start"] - 1, "1stExonEnd": f["exon1_end"],
             "2ndExonStart_0base": f["exon2_start"] - 1, "2ndExonEnd": f["exon2_end"],
             "upstreamES": f["_up"][0] - 1, "upstreamEE": f["_up"][1],
             "downstreamES": f["_down"][0] - 1, "downstreamEE": f["_down"][1]}
    else:
        c = dict(riExonStart_0base=f["retained_region_start"] - 1, riExonEnd=f["retained_region_end"],
                 upstreamES=f["upstream_exon_start"] - 1, upstreamEE=f["upstream_exon_end"],
                 downstreamES=f["downstream_exon_start"] - 1, downstreamEE=f["downstream_exon_end"])
    return tuple(c[k] for k in RMATS_COLS[et]), c


def suppa2_id(et, t, f):
    """SUPPA2 local-event ID (1-based exon boundaries, as SUPPA2 writes them from the GTF)."""
    head = f"{t.gid};"
    if et == "SE":
        return (f"{head}SE:{t.chrom}:{f['_up'][1]}-{f['exon_start']}:{f['exon_end']}-{f['_down'][0]}"
                f":{t.strand}")
    if et == "MXE":
        up, down = f["_up"][1], f["_down"][0]
        return (f"{head}MX:{t.chrom}:{up}-{f['exon1_start']}:{f['exon1_end']}-{down}"
                f":{up}-{f['exon2_start']}:{f['exon2_end']}-{down}:{t.strand}")
    if et == "RI":
        return (f"{head}RI:{t.chrom}:{f['upstream_exon_start']}:{f['upstream_exon_end']}"
                f"-{f['downstream_exon_start']}:{f['downstream_exon_end']}:{t.strand}")
    code = "A5" if et == "A5SS" else "A3"
    if f["_start_moves"]:   # shared upstream exon; junctions end at the two exon starts
        j_long = f"{f['_flank'][1]}-{f['long_exon_start']}"
        j_short = f"{f['_flank'][1]}-{f['short_exon_start']}"
    else:                   # shared downstream exon; junctions start at the two exon ends
        j_long = f"{f['long_exon_end']}-{f['_flank'][0]}"
        j_short = f"{f['short_exon_end']}-{f['_flank'][0]}"
    return f"{head}{code}:{t.chrom}:{j_long}:{j_short}:{t.strand}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True, type=Path)
    ap.add_argument("--genome", required=True, type=Path, help="genome FASTA with a .fai index")
    ap.add_argument("--proteins", required=True, type=Path, help="GENCODE pc_translations FASTA")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--max-per-type", type=int, default=0,
                    help="keep at most N pairs per event type (random, reproducible with --seed); 0 = all")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    print(f"reading {args.gtf} ...", flush=True)
    txs = parse_gtf(args.gtf)
    print(f"reading {args.proteins} ...", flush=True)
    prots = load_proteins(args.proteins)
    genome = Genome(args.genome)

    counts = defaultdict(int)
    admitted = {}
    for t in txs.values():
        counts["transcripts_on_primary_chromosomes"] += 1
        if t.ttype not in BIOTYPES:
            continue
        counts["coding_or_nmd_biotype"] += 1
        reason = None
        if not t.starts or not t.stops or not t.cds:
            reason = "no_start_or_stop_codon"
        elif t.tags & EXCLUDE_TAGS:
            reason = "excluded_tag"
        elif t.tid not in prots:
            reason = "no_official_protein"
        elif set(prots[t.tid]) - STANDARD_AA:
            reason = "non_standard_amino_acid"
        else:
            native = translate_from(genome, t, t.exons)
            if native != prots[t.tid]:
                reason = "native_translation_differs_from_official"
        if reason:
            counts[f"excluded:{reason}"] += 1
            continue
        admitted[t.tid] = t
    counts["admitted_transcripts"] = len(admitted)
    print(f"admitted transcripts: {len(admitted)}", flush=True)

    by_gene = defaultdict(list)
    for t in admitted.values():
        by_gene[(t.gid, t.chrom, t.strand)].append(t)

    pairs = []
    for key, ts in by_gene.items():
        ts.sort(key=lambda t: t.tid)
        for a in ts:
            for b in ts:
                if a is b:
                    continue
                ev = classify_pair(a, b)
                if ev is None:
                    continue
                if a.start_codon_pos() != b.start_codon_pos():
                    counts[f"skipped_different_start_codon:{ev[0]}"] += 1
                    continue
                pairs.append((ev[0], a, b, ev[1]))

    if args.max_per_type > 0:
        rng = random.Random(args.seed)
        kept = []
        for et in EVENT_TYPES:
            sub = [p for p in pairs if p[0] == et]
            rng.shuffle(sub)
            kept.extend(sorted(sub[:args.max_per_type], key=lambda p: (p[1].tid, p[2].tid)))
        pairs = kept

    refs = set()
    for sub in ("generic", "rmats/GENCODE_PAIRS", "suppa2"):
        (args.out / sub).mkdir(parents=True, exist_ok=True)
    rmats_rows = {et: {} for et in EVENT_TYPES}   # coordinate key -> rMATS row, one per event
    suppa_rows = {}                               # SUPPA2 ID, one per event
    with (args.out / "generic" / "events.s2p.tsv").open("w", newline="") as ev_fh, \
            (args.out / "expected.tsv").open("w", newline="") as ex_fh:
        ew = csv.DictWriter(ev_fh, GENERIC_COLS, delimiter="\t", lineterminator="\n")
        ew.writeheader()
        xw = csv.writer(ex_fh, delimiter="\t", lineterminator="\n")
        xw.writerow(["event_id", "rmats_event_id", "suppa2_event_id", "event_type", "strand", "gene_id",
                     "gene_name", "reference_transcript", "target_transcript", "reference_type", "target_type",
                     "reference_protein_id", "target_protein_id", "proteins_identical",
                     "same_stop_codon", "reference_protein", "target_protein"])
        for et, a, b, fields in pairs:
            eid = f"{et}__{a.tid}__{b.tid}"
            row = {c: "" for c in GENERIC_COLS}
            row.update(comparison="GENCODE_PAIRS", event_type=et, event_id=eid, gene_id=a.gid,
                       gene_symbol=a.gname, chr=a.chrom, strand=a.strand, fdr="0", dpsi="1")
            row.update({k: str(v) for k, v in fields.items() if not k.startswith("_")})
            ew.writerow(row)
            rkey, rcols = rmats_event(et, fields)
            rkey = (a.chrom, a.strand, a.gid) + rkey   # rMATS reports an event once per gene
            table = rmats_rows[et]
            if rkey not in table:
                table[rkey] = (str(len(table)), a, rcols)
            rid = table[rkey][0]
            sid = suppa2_id(et, a, fields)
            suppa_rows.setdefault(sid, None)
            pa, pb = prots[a.tid], prots[b.tid]
            xw.writerow([eid, rid, sid, et, a.strand, a.gid, a.gname, a.tid, b.tid, a.ttype, b.ttype, a.pid,
                         b.pid, str(pa == pb).lower(), str(a.stop_codon_pos() == b.stop_codon_pos()).lower(),
                         pa, pb])
            refs.add(a.tid)
            refs.add(b.tid)
            counts[f"pairs:{et}:{a.strand}"] += 1

    for et, table in rmats_rows.items():
        cols = RMATS_COLS[et]
        with (args.out / "rmats" / "GENCODE_PAIRS" / f"{et}.MATS.JC.txt").open("w") as fh:
            fh.write("\t".join(["ID", "GeneID", "geneSymbol", "chr", "strand"] + cols + RMATS_STATS) + "\n")
            for rid, a, rcols in table.values():
                fh.write("\t".join([rid, f'"{a.gid}"', f'"{a.gname}"', a.chrom, a.strand]
                                   + [str(rcols[c]) for c in cols]
                                   + [rid, "20", "5", "5", "20", "1", "1", "0", "0", "0.8", "0.2", "0.6"]) + "\n")
    with (args.out / "suppa2" / "GENCODE_PAIRS.dpsi").open("w") as fh:
        fh.write("GENCODE_PAIRS_dPSI\tGENCODE_PAIRS_p-val\n")
        for sid in suppa_rows:
            fh.write(f"{sid}\t0.6\t0\n")

    # the panel GTF: every record of each transcript in a pair (SUPPA2's alternative splice
    # sites are resolved against the annotation, which carries both forms in real use)
    with opener(args.gtf) as fh, (args.out / "panel.gtf").open("w") as out:
        for raw in fh:
            if raw.startswith("#"):
                continue
            m = re.search(r'transcript_id "([^"]+)"', raw)
            if m and m.group(1) in refs:
                out.write(raw)

    with (args.out / "build_summary.tsv").open("w") as fh:
        fh.write("item\tcount\n")
        for k in sorted(counts):
            fh.write(f"{k}\t{counts[k]}\n")
    print(f"pairs written: {len(pairs)} (transcripts in the panel: {len(refs)})")
    for et in EVENT_TYPES:
        print(f"  {et:5s} +:{counts[f'pairs:{et}:+']:6d}  -:{counts[f'pairs:{et}:-']:6d}")
    if not pairs:
        sys.exit("no pairs found")


if __name__ == "__main__":
    main()
