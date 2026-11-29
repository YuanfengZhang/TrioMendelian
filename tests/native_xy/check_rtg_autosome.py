"""RTG autosome explicit-unknown versus fixed upstream record-output regression."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from run_native import ROOT


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.relative_to(ROOT / '.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode:
        raise ValueError('Scratch must be ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True,exist_ok=False)
    env=os.environ|{'TMPDIR':str(root)}
    prefix=['/usr/bin/java','-Djava.io.tmpdir='+str(root),'-jar']
    reference=root/'reference.fa'
    reference.write_text('>chr1\n'+'A'*1000+'\n')
    ped=root/'trio.ped'
    ped.write_text('F mother 0 0 2 0\nF father 0 0 1 0\nF child father mother 1 0\n')
    rows=[('consistent','C','0/1','0/0','0/1'),('violation','C','0/0','0/0','1/1'),
          ('missing','C','./.','0/0','0/1'),('multiallelic','C,G','0/1','0/2','1/2'),
          ('haploid_child','C','0/1','0/0','1'),('all_reference','C','0/0','0/0','0/0')]
    vcf=root/'trio.vcf'
    text='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n'
    for index,(name,alt,m,f,c) in enumerate(rows):
        text+=f'chr1\t{100+index}\t{name}\tA\t{alt}\t.\tPASS\t.\tGT\t{m}\t{f}\t{c}\n'
    vcf.write_text(text)
    commands=[prefix+[str(args.jar),'format','-o',str(root/'sdf'),str(reference)]]
    outputs=[]
    for name,jar,extra in [('baseline',args.baseline,[]),('explicit_unknown',args.jar,['--child-sex','unknown'])]:
        commands.append(prefix+[str(jar),'mendelian','-i',str(vcf),'-t',str(root/'sdf'),'--pedigree',str(ped),'--no-gzip','-o',str(root/(name+'.vcf'))]+extra)
    success=True
    for index,command in enumerate(commands):
        p=subprocess.run(command,capture_output=True,text=True,env=env,cwd=root)
        (root/f'{index}.stdout').write_text(p.stdout)
        (root/f'{index}.stderr').write_text(p.stderr)
        success &= p.returncode==0
    for name in ('baseline','explicit_unknown'):
        path=root/(name+'.vcf')
        outputs.append('\n'.join(line for line in path.read_text().splitlines() if not line.startswith('##')) if path.exists() else '')
    result={'pass':success and outputs[0]==outputs[1],'records':len(rows),'commands':commands}
    (root/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
    return int(not result['pass'])


if __name__=='__main__':
    raise SystemExit(main())
