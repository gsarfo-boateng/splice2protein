#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
PRIMARY_CHR = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}

EVENT_HEADER = [
    "comparison", "event_type", "event_id", "gene_id", "gene_symbol",
    "chr", "strand", "fdr", "dpsi", "exon_start", "exon_end",
]
EXPECTED_HEADER = [
    "event_id", "category", "strand", "gene_id", "gene_name",
    "transcript_id", "protein_id", "chrom", "exon_count",
    "target_exon_start", "target_exon_end",
    "official_protein_length", "independent_protein_length",
    "official_protein_sha256", "independent_protein_sha256",
    "official_protein", "independent_protein",
]

CODON = {}
_rows = """
TTT F TTC F TTA L TTG L TCT S TCC S TCA S TCG S TAT Y TAC Y TAA * TAG * TGT C TGC C TGA * TGG W
CTT L CTC L CTA L CTG L CCT P CCC P CCA P CCG P CAT H CAC H CAA Q CAG Q CGT R CGC R CGA R CGG R
ATT I ATC I ATA I ATG M ACT T ACC T ACA T ACG T AAT N AAC N AAA K AAG K AGT S AGC S AGA R AGG R
GTT V GTC V GTA V GTG V GCT A GCC A GCA A GCG A GAT D GAC D GAA E GAG E GGT G GGC G GGA G GGG G
""".split()
for i in range(0, len(_rows), 2):
    CODON[_rows[i]] = _rows[i + 1]


def parse_attrs(text: str) -> dict[str, str]:
    out = {}
    for token in text.split(";"):
        token = token.strip()
        if not token or " " not in token:
            continue
        key, value = token.split(" ", 1)
        value = value.strip()
        if value.startswith('"') and value.endswith('"'):
            value = value[1:-1]
        out.setdefault(key, value)
    return out


def strip_version(x: str) -> str:
    return x.split(".", 1)[0]


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


class IndexedFasta:
    def __init__(self, fasta: Path):
        fai = Path(str(fasta) + ".fai")
        if not fai.is_file():
            raise SystemExit(f"Missing FASTA index: {fai}")
        self.idx = {}
        with fai.open() as fh:
            for line in fh:
                if not line.strip():
                    continue
                name, length, offset, bpl, bypl, *_ = line.rstrip().split("\t")
                self.idx[name] = (int(length), int(offset), int(bpl), int(bypl))
        self.fh = fasta.open("rb")

    def close(self):
        self.fh.close()

    def subseq(self, chrom: str, start: int, end: int) -> str:
        length, offset, bpl, bypl = self.idx[chrom]
        if start < 1 or end > length or end < start:
            raise ValueError((chrom, start, end, length))
        zero = start - 1
        remaining = end - start + 1
        out = []
        while remaining:
            line_no = zero // bpl
            within = zero % bpl
            take = min(remaining, bpl - within)
            self.fh.seek(offset + line_no * bypl + within)
            out.append(self.fh.read(take))
            zero += take
            remaining -= take
        return b"".join(out).decode("ascii").upper()

    def spliced(self, chrom: str, exons: list[tuple[int, int]], strand: str) -> str:
        pieces = []
        for start, end in exons:
            seq = self.subseq(chrom, start, end)
            pieces.append(seq if strand == "+" else rc(seq))
        return "".join(pieces)


@dataclass
class Meta:
    tx: str
    gene_id: str = ""
    gene_name: str = ""
    chrom: str = ""
    strand: str = ""
    tx_type: str = ""
    protein_id: str = ""
    exon_count: int = 0
    has_start: bool = False
    has_stop: bool = False
    partial: bool = False
    mane: bool = False
    canonical: bool = False
    appris: bool = False
    basic: bool = False


@dataclass
class FullTx:
    meta: Meta
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)
    starts: list[tuple[int, int]] = field(default_factory=list)
    stops: list[tuple[int, int]] = field(default_factory=list)
    raw: list[str] = field(default_factory=list)

    def sort_tx(self):
        rev = self.meta.strand == "-"
        for xs in (self.exons, self.cds, self.starts, self.stops):
            xs.sort(key=lambda x: x[0], reverse=rev)


def load_proteins(path: Path) -> dict[str, str]:
    proteins = {}
    header = None
    seq = []

    def flush():
        nonlocal header, seq
        if header is None:
            return
        m = re.search(r"ENSP\d+(?:\.\d+)?", header)
        if m:
            base = strip_version(m.group(0))
            protein = "".join(seq).upper()
            old = proteins.get(base)
            if old is None:
                proteins[base] = protein
            elif old != protein:
                proteins[base] = ""  # ambiguous base ID; exclude later

    with path.open() as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header, seq = line[1:], []
            else:
                seq.append(line)
    flush()
    return proteins


def scan_meta(gtf: Path) -> dict[str, Meta]:
    meta = {}
    with gtf.open() as fh:
        for raw in fh:
            if raw.startswith("#"):
                continue
            f = raw.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = parse_attrs(f[8])
            tx = a.get("transcript_id", "")
            if not tx:
                continue
            m = meta.setdefault(tx, Meta(tx=tx))
            m.gene_id = a.get("gene_id", m.gene_id)
            m.gene_name = a.get("gene_name", m.gene_name)
            m.chrom, m.strand = f[0], f[6]
            m.tx_type = a.get("transcript_type", a.get("transcript_biotype", m.tx_type))
            if f[2] == "exon":
                m.exon_count += 1
            elif f[2] == "CDS" and not m.protein_id:
                m.protein_id = a.get("protein_id", "")
            elif f[2] == "start_codon":
                m.has_start = True
            elif f[2] == "stop_codon":
                m.has_stop = True
            text = f[8]
            m.partial |= any(f'tag "{x}"' in text for x in (
                "cds_start_NF", "cds_end_NF", "mRNA_start_NF", "mRNA_end_NF"
            ))
            m.mane |= 'tag "MANE_Select"' in text
            m.canonical |= 'tag "Ensembl_canonical"' in text
            m.appris |= 'tag "appris_principal' in text
            m.basic |= 'tag "basic"' in text
    return meta


def bucket(exon_count: int) -> str | None:
    if 3 <= exon_count <= 5:
        return "simple"
    if 6 <= exon_count <= 10:
        return "moderate"
    if exon_count >= 11:
        return "complex"
    return None


def score(m: Meta):
    return (
        0 if m.mane else 1,
        0 if m.canonical else 1,
        0 if m.appris else 1,
        0 if m.basic else 1,
        m.gene_id,
        m.tx,
    )


def make_shortlist(meta, proteins, limit):
    groups = defaultdict(list)
    for m in meta.values():
        cat = bucket(m.exon_count)
        p = proteins.get(strip_version(m.protein_id), "") if m.protein_id else ""
        if cat is None or m.tx_type.lower() != "protein_coding":
            continue
        if m.chrom not in PRIMARY_CHR or m.strand not in {"+", "-"}:
            continue
        if not m.has_start or not m.has_stop or m.partial or not p:
            continue
        if any(aa not in STANDARD_AA for aa in p) or not (20 <= len(p) <= 5000):
            continue
        groups[(cat, m.strand)].append(m)

    out = {}
    for key, vals in groups.items():
        vals.sort(key=score)
        picked, genes = [], set()
        for m in vals:
            if m.gene_id in genes:
                continue
            picked.append(m.tx)
            genes.add(m.gene_id)
            if len(picked) >= limit:
                break
        out[key] = picked
    return out


def load_full(gtf: Path, ids: set[str], meta):
    full = {tx: FullTx(meta[tx]) for tx in ids}
    with gtf.open() as fh:
        for raw in fh:
            if raw.startswith("#"):
                continue
            f = raw.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            tx = parse_attrs(f[8]).get("transcript_id", "")
            if tx not in full:
                continue
            obj = full[tx]
            obj.raw.append(raw.rstrip("\n"))
            iv = (int(f[3]), int(f[4]))
            if f[2] == "exon": obj.exons.append(iv)
            elif f[2] == "CDS": obj.cds.append(iv)
            elif f[2] == "start_codon": obj.starts.append(iv)
            elif f[2] == "stop_codon": obj.stops.append(iv)
    for obj in full.values():
        obj.sort_tx()
    return full


def genomic_to_cdna(gpos, exons, strand):
    offset = 0
    for start, end in exons:
        if start <= gpos <= end:
            return offset + (gpos - start if strand == "+" else end - gpos)
        offset += end - start + 1
    return None


def translate_native(obj: FullTx, fasta: IndexedFasta) -> str | None:
    if not obj.exons or not obj.starts:
        return None
    cdna = fasta.spliced(obj.meta.chrom, obj.exons, obj.meta.strand)
    start_g = min(x[0] for x in obj.starts) if obj.meta.strand == "+" else max(x[1] for x in obj.starts)
    zero = genomic_to_cdna(start_g, obj.exons, obj.meta.strand)
    if zero is None:
        return None
    aa = []
    for i in range(zero, len(cdna) - 2, 3):
        x = CODON.get(cdna[i:i+3], "X")
        if x == "*":
            return "".join(aa)
        aa.append(x)
    return "".join(aa)


def overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def target_exon(obj: FullTx):
    choices = []
    for exon in obj.exons[1:-1]:
        width = exon[1] - exon[0] + 1
        if width < 6 or width % 3:
            continue
        if sum(overlap(exon, cds) for cds in obj.cds) == width:
            choices.append(exon)
    return sorted(choices, key=lambda x: (x[1] - x[0] + 1, x[0]))[0] if choices else None


def digest(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--genome", type=Path, required=True)
    ap.add_argument("--proteins", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--per-bucket", type=int, default=5)
    ap.add_argument("--shortlist", type=int, default=300)
    args = ap.parse_args()

    for p in (args.gtf, args.genome, args.proteins):
        if not p.is_file():
            raise SystemExit(f"Missing input: {p}")
    args.out.mkdir(parents=True, exist_ok=True)

    print("Loading official protein FASTA...")
    proteins = load_proteins(args.proteins)
    print(f"Protein base IDs loaded: {len(proteins)}")

    print("Scanning GTF metadata...")
    meta = scan_meta(args.gtf)
    print(f"Transcripts scanned: {len(meta)}")

    short = make_shortlist(meta, proteins, args.shortlist)
    wanted = [(c, s) for c in ("simple", "moderate", "complex") for s in ("+", "-")]
    for key in wanted:
        print(f"Shortlist {key[0]:8s} strand={key[1]}: {len(short.get(key, []))}")
        if len(short.get(key, [])) < args.per_bucket:
            raise SystemExit(f"Insufficient candidates in {key}")

    ids = {tx for key in wanted for tx in short[key]}
    print(f"Loading full structures for {len(ids)} shortlisted transcripts...")
    full = load_full(args.gtf, ids, meta)
    fasta = IndexedFasta(args.genome)

    selected = []
    used_genes = set()
    excluded = defaultdict(int)
    try:
        for cat, strand in wanted:
            n = 0
            for tx in short[(cat, strand)]:
                obj = full[tx]
                if obj.meta.gene_id in used_genes:
                    excluded["duplicate_gene"] += 1
                    continue
                target = target_exon(obj)
                if target is None:
                    excluded["no_internal_fully_coding_3n_exon"] += 1
                    continue
                independent = translate_native(obj, fasta)
                official = proteins.get(strip_version(obj.meta.protein_id), "")
                if independent is None:
                    excluded["translation_failed"] += 1
                    continue
                if independent != official:
                    excluded["independent_vs_official_mismatch"] += 1
                    continue
                selected.append((cat, strand, obj, target, official, independent))
                used_genes.add(obj.meta.gene_id)
                n += 1
                if n == args.per_bucket:
                    break
            if n != args.per_bucket:
                raise SystemExit(
                    f"Selected only {n}/{args.per_bucket} for {cat} strand {strand}; "
                    "increase --shortlist."
                )
    finally:
        fasta.close()

    with (args.out / "panel.gtf").open("w") as fh:
        fh.write(f"## source_gtf={args.gtf}\n")
        for _, _, obj, _, _, _ in selected:
            for line in obj.raw:
                fh.write(line + "\n")

    with (args.out / "events.s2p.tsv").open("w", newline="") as efh, \
         (args.out / "expected.tsv").open("w", newline="") as xfh, \
         (args.out / "panel_manifest.tsv").open("w", newline="") as mfh:
        ew = csv.DictWriter(efh, fieldnames=EVENT_HEADER, delimiter="\t")
        xw = csv.DictWriter(xfh, fieldnames=EXPECTED_HEADER, delimiter="\t")
        mw_fields = ["event_id","category","strand","gene_name","gene_id","transcript_id","protein_id","chrom","exon_count","target_exon","protein_length"]
        mw = csv.DictWriter(mfh, fieldnames=mw_fields, delimiter="\t")
        ew.writeheader(); xw.writeheader(); mw.writeheader()

        for i, (cat, strand, obj, target, official, independent) in enumerate(selected, 1):
            event_id = f"REALREF_{i:02d}"
            ew.writerow({
                "comparison":"GENCODE_V49_REFERENCE", "event_type":"SE", "event_id":event_id,
                "gene_id":obj.meta.gene_id, "gene_symbol":obj.meta.gene_name,
                "chr":obj.meta.chrom, "strand":strand, "fdr":"0.001", "dpsi":"0.25",
                "exon_start":target[0], "exon_end":target[1],
            })
            xw.writerow({
                "event_id":event_id, "category":cat, "strand":strand,
                "gene_id":obj.meta.gene_id, "gene_name":obj.meta.gene_name,
                "transcript_id":obj.meta.tx, "protein_id":obj.meta.protein_id,
                "chrom":obj.meta.chrom, "exon_count":obj.meta.exon_count,
                "target_exon_start":target[0], "target_exon_end":target[1],
                "official_protein_length":len(official), "independent_protein_length":len(independent),
                "official_protein_sha256":digest(official), "independent_protein_sha256":digest(independent),
                "official_protein":official, "independent_protein":independent,
            })
            mw.writerow({
                "event_id":event_id,"category":cat,"strand":strand,"gene_name":obj.meta.gene_name,
                "gene_id":obj.meta.gene_id,"transcript_id":obj.meta.tx,"protein_id":obj.meta.protein_id,
                "chrom":obj.meta.chrom,"exon_count":obj.meta.exon_count,
                "target_exon":f"{target[0]}-{target[1]}","protein_length":len(official),
            })

    print(f"\nSelected {len(selected)} transcripts.")
    for cat, strand in wanted:
        n = sum(1 for x in selected if x[0] == cat and x[1] == strand)
        print(f"  {cat:8s} strand={strand}: {n}")
    print("\nExclusion counts:")
    for key in sorted(excluded):
        print(f"  {key}: {excluded[key]}")
    print(f"\nPanel manifest: {args.out / 'panel_manifest.tsv'}")


if __name__ == "__main__":
    main()
