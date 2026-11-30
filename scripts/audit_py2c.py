"""Fail-closed, resumable full-stream differential audit. Usage: audit_py2c.py CONFIG OUTPUT.

CONFIG maps left/right to identically shaped maps of logical artifact IDs to paths.
Required IDs are returned by required(); optional IDs use prefixes vcf:, json:, bytes:.
Compression block layout, header fileDate and JSON formatting/key order alone are ignored.
Nothing else (including declared versions, commands or paths) is silently normalized.
"""
import argparse
from collections import Counter
import csv
import hashlib
import itertools
import json
from pathlib import Path
import pysam

TOOLS=('bcftools','rtgtools','vbt','survivor','jasmine')
STATES=('consistent','violation','not_evaluable','unsupported')


def required() -> set[str]:
    ids={'bytes:index','bytes:vbt_native_summary','vcf:vbt_original','json:sv_exclusions'}
    for t in TOOLS: ids.update((f'indexed:{t}',f'json:{t}.metrics',f'bytes:{t}.metrics',f'strata:{t}'))
    for role in ('mother','father','child'): ids.add(f'vcf:vbt_native_{role}'); ids.add(f'vcf:sv_excluded_{role}')
    for t in ('survivor','jasmine'): ids.add(f'vcf:{t}_merged')
    for t in ('sm','sv'): ids.update((f'bytes:{t}.summary.tsv',f'bytes:{t}.summary.md',f'json:{t}.summary.details'))
    return ids


def sha(p: Path) -> str:
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def header(v: pysam.VariantFile) -> tuple:
    return tuple(line for line in str(v.header).splitlines() if not line.startswith('##fileDate='))


def signature(r: pysam.VariantRecord) -> bytes:
    # VCF-native rendering retains separator-by-separator phasing and symbolic END.
    # Also include typed INFO/FORMAT/QUAL: native %g rendering alone rounds floats.
    typed=(r.qual, tuple((k,r.info[k]) for k in r.info),tuple(tuple((k,s[k]) for k in r.format) for s in r.samples.values()))
    return (str(r).rstrip('\n')+'\x00'+repr(typed)+'\n').encode()


def vcfs(left: Path,right: Path,indexed: bool,original: bool=False) -> dict:
    per={}; states=Counter(); repeated=conflict=0; prev=None; seen={}; number=0
    with pysam.VariantFile(left) as a,pysam.VariantFile(right) as b:
        if header(a)!=header(b): raise ValueError(f'VCF declaration/sample mismatch: {left}, {right}')
        for number,(x,y) in enumerate(itertools.zip_longest(a,b),1):
            if x is None or y is None: raise ValueError(f'VCF multiplicity at record {number}')
            key=(x.contig,x.pos); data=signature(x)
            if data!=signature(y): raise ValueError(f'VCF record {number} {key}:\n{str(x)[:4096]}!=\n{str(y)[:4096]}')
            if x.contig not in per: per[x.contig]=[0,hashlib.sha256()]
            per[x.contig][0]+=1; per[x.contig][1].update(data)
            if indexed: states[x.info['MC_STATUS']]+=1
            if original:
                if key!=prev: seen={}; prev=key
                allele=(x.ref,x.alts); gts=tuple(s.get('GT') for s in x.samples.values())
                if allele in seen: repeated+=1; conflict+=seen[allele]!=gts
                seen[allele]=gts
    if indexed:
        for path in (left,right):
            with pysam.VariantFile(path) as src:
                for chrom in src.header.contigs:
                    n=0; h=hashlib.sha256()
                    for rec in src.fetch(chrom): n+=1; h.update(signature(rec))
                    expected=per.get(chrom,[0,hashlib.sha256()]);
                    if n!=expected[0] or h.digest()!=expected[1].digest(): raise ValueError(f'Index/scan mismatch {path}:{chrom}')
    return dict(records=number,contigs={c:v[0] for c,v in per.items()},states=states,duplicate_exact_keys=repeated,conflicting_gt_repetitions=conflict)


def main() -> None:
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('config',type=Path);p.add_argument('output',type=Path); a=p.parse_args()
    cfg=json.loads(a.config.read_text()); left,right=cfg['left'],cfg['right']; ids=set(left)
    if ids!=set(right) or required()-ids: raise ValueError(f'Incomplete comparison manifest: {required()-ids}, symmetric difference {ids^set(right)}')
    a.output.mkdir(parents=True,exist_ok=True); state=a.output/'completed.json'; done=json.loads(state.read_text()) if state.exists() else {}; labels=[]
    with Path(left['bytes:index']).open() as f:
        for s in f:
            if not s.startswith('L\t'): break
            labels.append(s.rstrip('\r\n')[2:])
    if len(labels)!=189 or len(set(labels))!=189: raise ValueError('Expected 189 labels')
    for key in sorted(ids):
        mode,name=key.split(':',1); x,y=Path(left[key]),Path(right[key]); files=[x,y]
        if mode=='indexed':
            for z in (x,y):
                ix=[q for ext in ('.csi','.tbi') if (q:=Path(str(z)+ext)).is_file()];
                if not ix: raise ValueError(f'Missing index: {z}')
                files.extend(ix)
        identity={str(z.resolve()):sha(z) for z in files}; identity['audit_code']=sha(Path(__file__))
        if key in done and done[key]['identity']==identity: continue
        if mode in ('indexed','vcf'): result=vcfs(x,y,mode=='indexed',name=='vbt_original')
        elif mode=='json':
            if json.loads(x.read_text())!=json.loads(y.read_text()): raise ValueError(f'JSON mismatch {key}')
            result={}
        elif mode in ('bytes','strata'):
            if identity[str(x.resolve())]!=identity[str(y.resolve())]: raise ValueError(f'Byte mismatch {key}')
            if mode=='strata':
                with x.open() as f:
                    if [r['stratum'] for r in csv.DictReader(f,delimiter='\t')]!=labels: raise ValueError(f'Manifest order {key}')
            result={}
        else: raise ValueError(f'Unknown comparison type {mode}')
        done[key]=dict(identity=identity,result=result); tmp=state.with_suffix('.partial'); tmp.write_text(json.dumps(done,indent=2)); tmp.replace(state)
    for t in TOOLS:
        m=json.loads(Path(left[f'json:{t}.metrics']).read_text()); counts=Counter(done[f'indexed:{t}']['result']['states'])
        if t=='vbt':
            totals=Counter()
            for role in ('mother','father','child'):
                native=Counter()
                with pysam.VariantFile(left[f'vcf:vbt_native_{role}']) as src:
                    for r in src:
                        state=r.info.get('XY_STATUS') if all(r.info.get(k) is not None for k in ('XY_STATUS','XY_REASON','XY_REGION')) else 'not_evaluable'; native[state]+=1
                if native!=Counter(m['native_source_counts'][role]): raise ValueError(f'Native role count {role}')
                if role=='child': counts.update(native)
        if counts!=Counter({s:m[s] for s in STATES}) or sum(counts.values())!=m['total']: raise ValueError(f'Metrics reconciliation {t}')
    print(f'PASS: {len(ids)} artifact pairs including five indexed round trips, native role and status reconciliation')


if __name__=='__main__': main()
