#!/usr/bin/env python3
from __future__ import annotations

import argparse, csv, hashlib, re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

STANDARD_AA=set('ACDEFGHIKLMNPQRSTVWY')
QUOTAS={'SE':10,'A5SS':5,'A3SS':5,'MXE':5,'RI':5}
EVENT_TYPES=list(QUOTAS)
PRIMARY_CHR={f'chr{i}' for i in range(1,23)}|{'chrX','chrY'}
CODON={
'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}

def sv(x): return x.split('.',1)[0]
def attrs(s):
    out={}
    for z in s.split(';'):
        z=z.strip()
        if not z or ' ' not in z: continue
        k,v=z.split(' ',1); v=v.strip().strip('"'); out.setdefault(k,v)
    return out
def tag(s,t): return f'tag "{t}"' in s
def tagp(s,t): return f'tag "{t}' in s
def iv(s,e): return (int(s)+1,int(e))
def w(x): return x[1]-x[0]+1

def rc(s):
    return s.translate(str.maketrans('ACGTRYMKSWBDHVNacgtrymkswbdhvn','TGCAYRKMSWVHDBNtgcayrkmswvhdbn'))[::-1]

class Fasta:
    def __init__(self,p):
        self.p=p; self.i={}; fai=Path(str(p)+'.fai')
        if not fai.is_file(): raise SystemExit(f'Missing FASTA index: {fai}')
        for line in fai.open():
            if line.strip():
                a=line.rstrip().split('\t'); self.i[a[0]]=tuple(map(int,a[1:5]))
        self.f=p.open('rb')
    def close(self): self.f.close()
    def sub(self,c,s,e):
        L,off,bpl,bypl=self.i[c]
        if s<1 or e<s or e>L: raise ValueError((c,s,e,L))
        z=s-1; rem=e-s+1; out=[]
        while rem:
            ln=z//bpl; q=z%bpl; take=min(rem,bpl-q)
            self.f.seek(off+ln*bypl+q); out.append(self.f.read(take)); z+=take; rem-=take
        return b''.join(out).decode().upper()
    def splice(self,c,ex,strand):
        out=[]
        for s,e in sorted(ex,reverse=strand=='-'):
            q=self.sub(c,s,e); out.append(q if strand=='+' else rc(q))
        return ''.join(out)

@dataclass
class Event:
    typ:str; row:dict; fdr:float; dpsi:float
    @property
    def id(self): return self.row['ID']
    @property
    def gid(self): return self.row['GeneID']
    @property
    def gb(self): return sv(self.gid)
    @property
    def sym(self): return self.row.get('geneSymbol','')
    @property
    def chrom(self): return self.row['chr']
    @property
    def strand(self): return self.row['strand']

@dataclass
class Tx:
    tid:str; gid:str=''; gname:str=''; chrom:str=''; strand:str=''; biotype:str=''; pid:str=''
    ex:list=field(default_factory=list); cds:list=field(default_factory=list)
    starts:list=field(default_factory=list); stops:list=field(default_factory=list); raw:list=field(default_factory=list)
    partial:bool=False; mane:bool=False; canon:bool=False; appris:bool=False; basic:bool=False
    def complete(self):
        return self.biotype.lower()=='protein_coding' and self.cds and self.starts and self.stops and not self.partial and self.pid
    def start(self):
        if self.starts: return min(x[0] for x in self.starts) if self.strand=='+' else max(x[1] for x in self.starts)
        return None

@dataclass
class Tr:
    protein:str; stopaa:int; startcdna:int

@dataclass
class Cand:
    ev:Event; tx:Tx; native:str; f1n:str; f2n:str; f1:list; f2:list; t1:Tr; t2:Tr
    delta:int; frame:bool; n1:bool; n2:bool; consequence:str; severity:str; official:str

def read_events(root,fdr_cut,dpsi_cut):
    E={}; H={}
    for typ in EVENT_TYPES:
        p=root/f'{typ}.MATS.JCEC.txt'; rows=[]
        if not p.is_file(): raise SystemExit(f'Missing {p}')
        with p.open(newline='') as fh:
            r=csv.DictReader(fh,delimiter='\t'); H[typ]=r.fieldnames
            for x in r:
                try: f=float(x['FDR']); d=float(x['IncLevelDifference'])
                except: continue
                if f<=fdr_cut and abs(d)>=dpsi_cut: rows.append(Event(typ,x,f,d))
        rows.sort(key=lambda e:(e.fdr,-abs(e.dpsi),e.id)); E[typ]=rows
    return E,H

def parse_gtf(gtf,wanted):
    by={}
    for raw in gtf.open():
        if raw.startswith('#'): continue
        f=raw.rstrip('\n').split('\t')
        if len(f)<9: continue
        a=attrs(f[8]); gid=a.get('gene_id',''); tid=a.get('transcript_id','')
        if not gid or not tid or sv(gid) not in wanted: continue
        t=by.setdefault(tid,Tx(tid)); t.gid=gid; t.gname=a.get('gene_name',t.gname); t.chrom=f[0]; t.strand=f[6]
        t.biotype=a.get('transcript_type',a.get('transcript_biotype',t.biotype)); s=f[8]; t.raw.append(raw.rstrip('\n'))
        t.partial=t.partial or any(f'tag "{q}"' in s for q in ('cds_start_NF','cds_end_NF','mRNA_start_NF','mRNA_end_NF'))
        t.mane=t.mane or tag(s,'MANE_Select'); t.canon=t.canon or tag(s,'Ensembl_canonical'); t.appris=t.appris or tagp(s,'appris_principal'); t.basic=t.basic or tag(s,'basic')
        q=(int(f[3]),int(f[4]))
        if f[2]=='exon': t.ex.append(q)
        elif f[2]=='CDS': t.cds.append(q); t.pid=t.pid or a.get('protein_id','')
        elif f[2]=='start_codon': t.starts.append(q)
        elif f[2]=='stop_codon': t.stops.append(q)
    out=defaultdict(list)
    for t in by.values():
        t.ex.sort(); t.cds.sort(); t.starts.sort(); t.stops.sort(); out[sv(t.gid)].append(t)
    for g in out:
        out[g].sort(key=lambda t:(0 if t.mane else 1,0 if t.canon else 1,0 if t.appris else 1,0 if t.basic else 1,t.tid))
    return out

def load_prot(p,wanted):
    out={}; h=None; seq=[]
    def flush():
        nonlocal h,seq
        if h is None:return
        m=re.search(r'ENSP\d+(?:\.\d+)?',h)
        if m and m.group(0) in wanted: out[m.group(0)]=''.join(seq).upper()
    for raw in p.open():
        x=raw.strip()
        if not x: continue
        if x.startswith('>'): flush(); h=x[1:]; seq=[]
        else: seq.append(x)
    flush(); return out

def g2c(g,ex,strand):
    off=0
    for s,e in sorted(ex,reverse=strand=='-'):
        if s<=g<=e: return off+(g-s if strand=='+' else e-g)
        off+=w((s,e))
    return None

def translate(t,ex,fa):
    st=t.start()
    if st is None:return None
    ex_tx=sorted(ex,reverse=t.strand=='-'); sc=g2c(st,ex_tx,t.strand)
    if sc is None:return None
    cdna=fa.splice(t.chrom,ex,t.strand); aa=[]
    for i in range(sc,len(cdna)-2,3):
        r=CODON.get(cdna[i:i+3],'X')
        if r=='*': return Tr(''.join(aa),len(aa)+1,sc)
        if r=='X': return None
        aa.append(r)
    return None

def nmd(ex,strand,tr):
    q=sorted(ex,reverse=strand=='-')
    if len(q)<=1:return False
    j=sum(w(x) for x in q[:-1]); stop=tr.startcdna+(tr.stopaa-1)*3
    return j-stop>50

def coding_len(ex,t):
    lo=min(x[0] for x in t.cds); hi=max(x[1] for x in t.cds); z=0
    for s,e in ex:
        a=max(s,lo); b=min(e,hi)
        if a<=b:z+=b-a+1
    return z

def in_span(xs,t):
    lo=min(x[0] for x in t.cds); hi=max(x[1] for x in t.cds)
    return all(lo<=s<=e<=hi for s,e in xs)

def adj2(ex,a,b):
    g=sorted(ex); a,b=sorted((a,b))
    try:i=g.index(a)
    except:return False
    return i+1<len(g) and g[i+1]==b

def adj3(ex,a,b,c):
    g=sorted(ex); a,b,c=sorted((a,b,c))
    try:i=g.index(a)
    except:return False
    return i+2<len(g) and g[i+1]==b and g[i+2]==c

def forms(ev,t):
    r=ev.row; ex=sorted(t.ex)
    if ev.chrom!=t.chrom or ev.strand!=t.strand:return None
    if ev.typ=='SE':
        x=iv(r['exonStart_0base'],r['exonEnd']); u=iv(r['upstreamES'],r['upstreamEE']); d=iv(r['downstreamES'],r['downstreamEE'])
        if not adj3(ex,u,x,d) or not in_span([x],t):return None
        return 'inclusion','inclusion','skipping',ex,[q for q in ex if q!=x]
    if ev.typ in ('A5SS','A3SS'):
        L=iv(r['longExonStart_0base'],r['longExonEnd']); S=iv(r['shortES'],r['shortEE']); F=iv(r['flankingES'],r['flankingEE'])
        native='long' if L in ex and adj2(ex,L,F) else ('short' if S in ex and adj2(ex,S,F) else None)
        if native is None or not in_span([(min(L[0],S[0]),max(L[1],S[1]))],t):return None
        rep=lambda old,new: sorted([new if q==old else q for q in ex])
        longf=ex if native=='long' else rep(S,L); shortf=ex if native=='short' else rep(L,S)
        return native,'long','short',longf,shortf
    if ev.typ=='MXE':
        a=iv(r['1stExonStart_0base'],r['1stExonEnd']); b=iv(r['2ndExonStart_0base'],r['2ndExonEnd']); u=iv(r['upstreamES'],r['upstreamEE']); d=iv(r['downstreamES'],r['downstreamEE'])
        if not in_span([a,b],t):return None
        if adj3(ex,u,a,d): native='exon1'; f1=ex; f2=sorted([b if q==a else q for q in ex])
        elif adj3(ex,u,b,d): native='exon2'; f2=ex; f1=sorted([a if q==b else q for q in ex])
        else:return None
        return native,'exon1','exon2',f1,f2
    if ev.typ=='RI':
        u=iv(r['upstreamES'],r['upstreamEE']); d=iv(r['downstreamES'],r['downstreamEE']); R=iv(r['riExonStart_0base'],r['riExonEnd'])
        if not adj2(ex,u,d) or not in_span([R],t):return None
        ret=[q for q in ex if q not in {u,d}]+[R]
        return 'spliced','spliced','retained',ex,sorted(ret)
    return None

def classify(t1,t2,delta,n1,n2,typ,native,f1n):
    # Splice2Protein consequence rules for panel events (complete CDS, event inside the CDS span,
    # both forms translated to a stop codon):
    # - predicted_nmd only when the event changes NMD sensitivity (exactly one form is sensitive);
    # - a frame-preserving event whose non-native protein is shorter than delta/3 residues implies
    #   is a premature stop; longer means the native stop was lost or bypassed;
    # - MXE swaps are substitutions whatever the exon lengths.
    if n1!=n2:return 'predicted_nmd','high'
    if t1.protein==t2.protein:return 'no_predicted_protein_change','low'
    if abs(delta)%3:return 'frameshift','high'
    expected=delta//3; actual=len(t2.protein)-len(t1.protein)
    deviation=(expected-actual) if native!=f1n else (actual-expected)
    if deviation<0:return 'in_frame_premature_stop','high'
    if deviation>0:return 'possible_stop_loss_or_extended_orf','high'
    if typ=='MXE':return 'in_frame_substitution','moderate'
    if delta<0:return 'in_frame_deletion','moderate'
    if delta>0:return 'in_frame_insertion','moderate'
    return 'in_frame_sequence_change','moderate'

def evaluate(ev,t,official,fa):
    if not t.complete() or t.chrom not in PRIMARY_CHR or any(a not in STANDARD_AA for a in official):return None
    nt=translate(t,t.ex,fa)
    if nt is None or nt.protein!=official:return None
    F=forms(ev,t)
    if F is None:return None
    native,n1,n2,f1,f2=F; a=translate(t,f1,fa); b=translate(t,f2,fa)
    if a is None or b is None or not a.protein or not b.protein:return None
    if (a.protein if native==n1 else b.protein)!=official:return None
    delta=coding_len(f2,t)-coding_len(f1,t); frame=abs(delta)%3==0; q1=nmd(f1,t.strand,a); q2=nmd(f2,t.strand,b); c,s=classify(a,b,delta,q1,q2,ev.typ,native,n1)
    return Cand(ev,t,native,n1,n2,f1,f2,a,b,delta,frame,q1,q2,c,s,official)

def sha(s):return hashlib.sha256(s.encode()).hexdigest()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--rmats',type=Path,required=True); ap.add_argument('--gtf',type=Path,required=True); ap.add_argument('--genome',type=Path,required=True); ap.add_argument('--proteins',type=Path,required=True); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--fdr',type=float,default=.05); ap.add_argument('--dpsi',type=float,default=.10); args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True); E,H=read_events(args.rmats,args.fdr,args.dpsi)
    print('Significant rMATS events available:'); [print(f'  {t:4s}: {len(E[t])}') for t in EVENT_TYPES]
    genes={e.gb for v in E.values() for e in v}; print(f'\nParsing GENCODE models for {len(genes)} significant-event genes...'); G=parse_gtf(args.gtf,genes)
    wanted={t.pid for ts in G.values() for t in ts if t.pid}; P=load_prot(args.proteins,wanted); print(f'Official proteins loaded for candidate IDs: {len(P)}')
    fa=Fasta(args.genome); selected=[]; used=set(); exc=defaultdict(int)
    try:
        for typ in EVENT_TYPES:
            got=0
            for e in E[typ]:
                if e.gb in used: exc['gene_already_used']+=1; continue
                cand=None
                for t in G.get(e.gb,[]):
                    if t.chrom!=e.chrom or t.strand!=e.strand or not t.complete():continue
                    p=P.get(t.pid)
                    if p is None:continue
                    cand=evaluate(e,t,p,fa)
                    if cand:break
                if cand is None: exc[f'{typ}_no_clean_transcript']+=1; continue
                selected.append(cand); used.add(e.gb); got+=1
                if got==QUOTAS[typ]:break
            if got!=QUOTAS[typ]: raise SystemExit(f'Could select only {got}/{QUOTAS[typ]} clean {typ} events')
    finally: fa.close()
    by=defaultdict(list)
    for c in selected:by[c.ev.typ].append(c)
    rd=args.out/'rmats'; rd.mkdir(exist_ok=True)
    for typ in EVENT_TYPES:
        with (rd/f'{typ}.MATS.JCEC.txt').open('w',newline='') as fh:
            wr=csv.DictWriter(fh,fieldnames=H[typ],delimiter='\t',lineterminator='\n'); wr.writeheader(); [wr.writerow(c.ev.row) for c in by[typ]]
    with (args.out/'panel.gtf').open('w') as fh:
        seen=set(); fh.write(f'## source_gtf={args.gtf}\n')
        for c in selected:
            if c.tx.tid in seen:continue
            seen.add(c.tx.tid); [fh.write(x+'\n') for x in c.tx.raw]
    fields=['event_type','event_id','gene_id','gene_symbol','chrom','strand','fdr','dpsi','transcript_id','protein_id','native_form','form1_name','form2_name','form1_protein_length','form2_protein_length','form1_protein_sha256','form2_protein_sha256','form1_protein','form2_protein','cds_nt_length_difference','frame_preserved_by_length','form1_predicted_nmd','form2_predicted_nmd','protein_sequence_changed','predicted_consequence','severity']
    with (args.out/'expected.tsv').open('w',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=fields,delimiter='\t',lineterminator='\n'); wr.writeheader()
        for c in selected:
            p1,p2=c.t1.protein,c.t2.protein
            wr.writerow(dict(event_type=c.ev.typ,event_id=c.ev.id,gene_id=c.ev.gid,gene_symbol=c.ev.sym,chrom=c.ev.chrom,strand=c.ev.strand,fdr=c.ev.row['FDR'],dpsi=c.ev.row['IncLevelDifference'],transcript_id=c.tx.tid,protein_id=c.tx.pid,native_form=c.native,form1_name=c.f1n,form2_name=c.f2n,form1_protein_length=len(p1),form2_protein_length=len(p2),form1_protein_sha256=sha(p1),form2_protein_sha256=sha(p2),form1_protein=p1,form2_protein=p2,cds_nt_length_difference=c.delta,frame_preserved_by_length=str(c.frame).lower(),form1_predicted_nmd=str(c.n1).lower(),form2_predicted_nmd=str(c.n2).lower(),protein_sequence_changed=str(p1!=p2).lower(),predicted_consequence=c.consequence,severity=c.severity))
    mf=['event_type','event_id','gene_symbol','gene_id','strand','fdr','dpsi','transcript_id','protein_id','native_form','protein1_aa','protein2_aa','cds_delta_nt','consequence']
    with (args.out/'panel_manifest.tsv').open('w',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=mf,delimiter='\t',lineterminator='\n'); wr.writeheader()
        for c in selected: wr.writerow(dict(event_type=c.ev.typ,event_id=c.ev.id,gene_symbol=c.ev.sym,gene_id=c.ev.gid,strand=c.ev.strand,fdr=c.ev.row['FDR'],dpsi=c.ev.row['IncLevelDifference'],transcript_id=c.tx.tid,protein_id=c.tx.pid,native_form=c.native,protein1_aa=len(c.t1.protein),protein2_aa=len(c.t2.protein),cds_delta_nt=c.delta,consequence=c.consequence))
    print('\nSelected real-event panel:'); [print(f'  {t:4s}: {len(by[t])}') for t in EVENT_TYPES]
    cc=defaultdict(int)
    for c in selected:cc[c.consequence]+=1
    print('\nIndependent consequence classes:'); [print(f'  {k}: {cc[k]}') for k in sorted(cc)]
    print('\nSelection exclusions:'); [print(f'  {k}: {exc[k]}') for k in sorted(exc)]
    print(f'\nManifest: {args.out/"panel_manifest.tsv"}')
if __name__=='__main__':main()
