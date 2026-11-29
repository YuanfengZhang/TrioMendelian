"""Legacy diploid overlapping-representation regression across three real VBT paths."""
import argparse
import json
import os
import re
from pathlib import Path
import subprocess

from run_native import ROOT


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',required=True)
    parser.add_argument('--baseline',required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--x-par',action='store_true')
    args=parser.parse_args()
    root=args.output.resolve();root.relative_to(ROOT/'.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode: raise ValueError('Scratch not ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip(): raise ValueError('Tracked scratch')
    root.mkdir(parents=True,exist_ok=False)
    chrom='X' if args.x_par else 'chr1'
    reference=root/'ref.fa';reference.write_text('>'+chrom+'\n'+'A'*1100+'\n')
    header=f'##fileformat=VCFv4.2\n##contig=<ID={chrom},length=1100>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    # Mother contributes the altered chromosome, father reference; heterozygous
    # child records represent exactly the same altered sequence plus reference.
    samples={
      'mother':[(201,'AAA','AA','0/1'),(203,'A','C','0/1'),(401,'A','C','0/1'),(401,'AAA','AA','0/1'),(601,'AA','CC,CG','0/2'),(801,'A','C','0/1')],
      'father':[(201,'AAA','AC','0/0'),(401,'AAA','CA','0/0'),(601,'AA','CG','0/0'),(801,'A','C','0/0')],
      'child':[(201,'AAA','AC','0/1'),(401,'AAA','CA','0/1'),(601,'A','C','0/1'),(602,'A','G','0/1'),(801,'A','C','0/1')],
    }
    # Three genuine paternal calls keep original common-contig threshold active.
    for member in samples:
        samples[member] += [(p,'A','C','0/0' if member=='mother' else '0/1') for p in (850,860,870)]
    for member,rows in samples.items():
        (root/f'{member}.vcf').write_text(header+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+member+'\n'+''.join(f'{chrom}\t{pos}\t{member}_{i}\t{ref}\t{alt}\t60\tPASS\t.\tGT\t{gt}\n' for i,(pos,ref,alt,gt) in enumerate(rows)))
    par=root/'par';par.mkdir()
    for chrom in ('X','Y'):
        (par/f'chr{chrom}_PAR.bed').write_text(f'chr{chrom}\t100\t900\n')
        (par/f'chr{chrom}_nonPAR.bed').write_text(f'chr{chrom}\t0\t100\nchr{chrom}\t900\t1100\n')
    outputs=[];results=[]
    for label,binary,extra in [('baseline',args.baseline,[]),('legacy',args.binary,[]),('explicit',args.binary,['--child-sex','female' if args.x_par else 'unknown','--par-dir',str(par)]+(['--ypar-masked'] if args.x_par else []))]:
        out=root/label;out.mkdir()
        command=[binary,'mendelian']+([] if args.x_par else ['--autosome-only'])+['-ref',str(reference),'-outDir',str(out),'-out-prefix','test']
        for member in samples: command += ['-'+member,str(root/f'{member}.vcf')]
        p=subprocess.run(command+extra,capture_output=True,text=True,env=os.environ|{'TMPDIR':str(root)})
        (out/'stdout').write_text(p.stdout);(out/'stderr').write_text(p.stderr);(out/'argv.json').write_text(json.dumps(command+extra))
        path=out/'test_trio.vcf';outputs.append(path.read_bytes() if path.exists() else b'')
        rows=[x.split('\t') for x in outputs[-1].decode().splitlines() if not x.startswith('#')]
        results.append({'path':label,'exit':p.returncode,'legacy_records':len(rows),'ids':[r[2] for r in rows],'decisions':[r[7] for r in rows],'positions':[int(r[1]) for r in rows]})
    for label in ('baseline','legacy'):
        report=(root/label/'test_ChildReportLog.txt').read_text()
        counts=re.findall(r'\|(?:SNP|INDEL)\s*\|\s*(\d+)\s*\|\s*(\d+)',report)
        assert counts and sum(int(a) for a,b in counts)==8 and sum(int(b) for a,b in counts)==0, 'Actual child processing count mismatch'
    required_positions=[201,203,401,401,601,602,801,850,860,870]
    assert all(r['positions']==required_positions and all(d=='MD=1' for d in r['decisions']) for r in results[:2]), 'Baseline event coverage/MD mismatch'
    if not args.x_par:
        assert results[2]['positions']==required_positions, 'Explicit autosome event coverage mismatch'
    if args.x_par:
        source_counts={}
        statuses=[]
        for member,expected in samples.items():
            rows=[x.split('\t') for x in (root/'explicit'/f'test_{member}_xy.vcf').read_text().splitlines() if not x.startswith('#')]
            assert [r[2] for r in rows]==[f'{member}_{i}' for i in range(len(expected))], 'Missing source IDs'
            source_counts[member]=len(rows)
            statuses += [dict(x.split('=',1) for x in r[7].split(';') if '=' in x)['XY_STATUS'] for r in rows]
        valid=all(r['exit']==0 for r in results) and results[0]['legacy_records']>=8 and results[1]['legacy_records']>=8 and outputs[0]==outputs[1] and all(x=='consistent' for x in statuses)
        result={'runs':results,'source_counts':source_counts,'all_source_consistent':all(x=='consistent' for x in statuses),'pass':valid}
    else:
        valid=all(r['exit']==0 and r['legacy_records']>=8 for r in results) and outputs[0]==outputs[1]==outputs[2]
        result={'runs':results,'byte_identical':outputs[0]==outputs[1]==outputs[2],'pass':valid}
    (root/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
    return int(not result['pass'])


if __name__=='__main__': raise SystemExit(main())
