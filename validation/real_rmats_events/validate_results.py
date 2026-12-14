#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,hashlib
from collections import Counter
from pathlib import Path

def tsv(p):
    with p.open(newline='') as fh:return list(csv.DictReader(fh,delimiter='\t'))
def fasta(p):
    out={}; h=None; seq=[]
    def flush():
        nonlocal h,seq
        if h is None:return
        q=h.split('|')
        if len(q)>=6: out[(q[1],q[2],q[4],q[5])]=''.join(seq)
    for raw in p.open():
        x=raw.strip()
        if not x:continue
        if x.startswith('>'):flush();h=x[1:];seq=[]
        else:seq.append(x)
    flush();return out
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--expected',type=Path,required=True);ap.add_argument('--results',type=Path,required=True);a=ap.parse_args()
    E=tsv(a.expected);O=tsv(a.results/'splice_protein_consequences.tsv');P=tsv(a.results/'transcript_prioritization.tsv');F=fasta(a.results/'predicted_proteins.fasta')
    key=lambda x:(x['event_type'],x['event_id']); e={key(x):x for x in E};o={key(x):x for x in O};p={key(x):x for x in P};fail=[]
    if len(E)!=30:fail.append(f'Expected 30 truth rows, found {len(E)}')
    if len(O)!=30:fail.append(f'Expected 30 consequence rows, found {len(O)}')
    if len(P)!=30:fail.append(f'Expected 30 priority rows, found {len(P)}')
    if set(e)!=set(o):fail.append(f'Event mismatch: missing={sorted(set(e)-set(o))} extra={sorted(set(o)-set(e))}')
    want=Counter({'SE':10,'A5SS':5,'A3SS':5,'MXE':5,'RI':5}); got=Counter(x['event_type'] for x in E)
    if got!=want:fail.append(f'Panel balance expected={dict(want)} observed={dict(got)}')
    fields=['strand','transcript_id','protein_id','form1_name','form2_name','form1_protein_length','form2_protein_length','cds_nt_length_difference','frame_preserved_by_length','form1_predicted_nmd','form2_predicted_nmd','protein_sequence_changed','predicted_consequence','severity']
    for k,x in e.items():
        y=o.get(k);q=p.get(k)
        if y is None:continue
        if q is None:fail.append(f'{k}: missing priority row');continue
        for f in fields:
            if y.get(f,'')!=x[f]:fail.append(f'{k}: {f}: expected={x[f]!r} observed={y.get(f,"")!r}')
        if y.get('cds_location')!='cds':fail.append(f'{k}: cds_location={y.get("cds_location")!r}, expected cds')
        if abs(float(y['fdr'])-float(x['fdr']))>1e-12:fail.append(f'{k}: FDR mismatch')
        if abs(float(y['dpsi'])-float(x['dpsi']))>1e-12:fail.append(f'{k}: dPSI mismatch')
        if q.get('transcript_id')!=x['transcript_id']:fail.append(f'{k}: priority transcript mismatch')
        if q.get('selected_transcript')!='true':fail.append(f'{k}: transcript not selected')
        if q.get('transcript_priority_rank')!='1':fail.append(f'{k}: priority rank != 1')
        if q.get('cds_completeness')!='complete_cds':fail.append(f'{k}: CDS not complete')
        tx=x['transcript_id']
        for nf,pf,hf in [('form1_name','form1_protein','form1_protein_sha256'),('form2_name','form2_protein','form2_protein_sha256')]:
            form=x[nf];obs=F.get((k[0],k[1],tx,form),'');exp=x[pf]
            if obs!=exp:fail.append(f'{k} {form}: protein mismatch expected_len={len(exp)} observed_len={len(obs)}')
            elif sha(obs)!=x[hf]:fail.append(f'{k} {form}: SHA256 mismatch')
    if fail:
        print('\nREAL rMATS EVENT VALIDATION FAILED\n');[print(' -',z) for z in fail];raise SystemExit(1)
    print('\nReal observed rMATS event validation passed.\n')
    print('30/30 events matched the independently reconstructed truth set.\n')
    print('event_type\tn\tprotein_pair_exact\tconsequence_exact')
    for typ in ['SE','A5SS','A3SS','MXE','RI']:
        n=got[typ];print(f'{typ}\t{n}\t{n}/{n}\t{n}/{n}')
    c=Counter(x['predicted_consequence'] for x in E);print('\nValidated consequence classes:');[print(f'  {k}: {c[k]}') for k in sorted(c)]
if __name__=='__main__':main()
