"""Independent RTG final resource/boundary/priority replay from literal fixtures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

from run_native import ROOT


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--boundaries',type=Path,required=True)
    parser.add_argument('--priorities',type=Path,required=True)
    parser.add_argument('--assembly',type=Path,required=True)
    parser.add_argument('--par-dir',type=Path,required=True)
    args=parser.parse_args()
    root=args.output.resolve()
    root.relative_to(ROOT/'.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode:
        raise ValueError('Scratch must be ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True,exist_ok=False)
    prefix=['/usr/bin/java','-Djava.io.tmpdir='+str(root),'-jar',str(args.jar)]
    env=os.environ|{'TMPDIR':str(root)}
    results=[]
    def run(name: str,arguments: list[str]) -> subprocess.CompletedProcess:
        p=subprocess.run(prefix+arguments,capture_output=True,text=True,env=env,cwd=root)
        (root/(name+'.stdout')).write_text(p.stdout)
        (root/(name+'.stderr')).write_text(p.stderr)
        (root/(name+'.argv.json')).write_text(json.dumps(prefix+arguments))
        return p
    # One synthetic SDF suffices for sequence-independent SNP-tool region checks;
    # actual assembly REF alleles and official BEDs come from assembly oracle v2.
    ref=root/'reference.fa'
    ref.write_text('>X\n'+'A'*1100+'\n>Y\n'+'A'*1100+'\n')
    run('format',['format','-o',str(root/'sdf'),str(ref)])
    ped=root/'trio.ped'
    ped.write_text('F mother 0 0 2 0\nF father 0 0 1 0\nF child father mother 1 0\n')
    tests=[]
    for suite,source in (('boundaries',args.boundaries),('priorities',args.priorities)):
        for directory in sorted(source.iterdir()):
            if directory.is_dir():
                tests.append((suite+'_'+directory.name,directory/'trio.vcf',directory/'par',directory/'result.vcf',suite.endswith('boundaries'),'unknown' if directory.name=='unknown_beats_missing' else 'male'))
    assembly=args.assembly
    for vcf in sorted(assembly.glob('*.vcf')):
        name=vcf.stem
        expected=root/(name+'.expected.vcf')
        expected.write_text((assembly/(name+'.stdout')).read_text())
        tests.append((name,vcf,assembly/('CHM13' if name.startswith('CHM13') else 'GRCh38'),expected,True,'male'))
    for name,vcf,bed,expected,masked,sex in tests:
        output=root/(name+'.vcf')
        p=run(name,['mendelian','-i',str(vcf),'-t',str(root/'sdf'),'--pedigree',str(ped),'--child-sex',sex,'--par-dir',str(bed),'--no-gzip','-o',str(output)]+(['--ypar-masked'] if masked else []))
        def tags(path: Path) -> list[dict[str,str]]:
            return [dict(item.split('=',1) for item in line.split('\t')[7].split(';') if item.startswith('XY_') and '=' in item) for line in path.read_text().splitlines() if not line.startswith('#')]
        ok=p.returncode==0 and output.exists() and tags(output)==tags(expected)
        results.append({'case':name,'pass':ok})
    # Multiple same-sex children: required missing dominates another child's
    # heterozygous haploid or true violation, irrespective of PED row order.
    header='##fileformat=VCFv4.2\n##contig=<ID=X,length=1100>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\tbrother\n'
    multi=root/'multi.vcf'
    multi.write_text(header+'X\t201\tmissing_hetero\tA\tC\t.\tPASS\t.\tGT\t0/0\t0\t.\t0/1\nX\t202\tmissing_violation\tA\tC\t.\tPASS\t.\tGT\t0/0\t0\t.\t1\nX\t203\tpass_violation\tA\tC,G\t.\tPASS\t.\tGT\t0/1\t0\t0\t2\n')
    parents='F mother 0 0 2 0\nF father 0 0 1 0\n'
    children=['F child father mother 1 0\n','F brother father mother 1 0\n']
    observed=[]
    for index in (0,1):
        pedigree=root/f'multi{index}.ped'
        pedigree.write_text(parents+''.join(children[::1 if index==0 else -1]))
        output=root/f'multi{index}.vcf'
        p=run(f'multi{index}',['mendelian','-i',str(multi),'-t',str(root/'sdf'),'--pedigree',str(pedigree),'--child-sex','male','--par-dir',str(args.par_dir),'--no-gzip','-o',str(output)])
        data=tags(output) if output.exists() else []
        expected_reasons=['required_gt_missing','required_gt_missing','mendelian_violation']
        count=re.search(r'XY eligible=1 violations=1',p.stdout+p.stderr)
        ok=p.returncode==0 and [row['XY_REASON'] for row in data]==expected_reasons and count is not None
        observed.append(data)
        results.append({'case':f'multi_order_{index}','pass':ok})
    results.append({'case':'multi_order_invariant','pass':observed[0]==observed[1]})
    (root/'results.json').write_text(json.dumps({'jar_sha256':hashlib.sha256(args.jar.read_bytes()).hexdigest(),'checks':results},indent=2)+'\n')
    print(json.dumps([x for x in results if not x['pass']],indent=2))
    return int(any(not x['pass'] for x in results))


if __name__=='__main__':
    raise SystemExit(main())
