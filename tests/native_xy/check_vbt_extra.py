"""Independent VBT missing barriers, distant-reference gates and resource errors."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from oracle_cases import CASES
from run_native import ROOT, fixture
from check_vbt import records, info


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    root=args.output.resolve()
    root.relative_to(ROOT/'.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode:
        raise ValueError('Scratch must be ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True,exist_ok=False)
    results=[]
    scenarios=[('missing_barrier','0/1','required_gt_missing'),('record_free_reference','0/0','violation'),('distant_reference','0/0','all_required_reference')]
    for name,gt,expected in scenarios:
        directory=root/name
        fixture(directory,CASES[0])
        def write(member: str,rows: list[tuple[int,str]]) -> None:
            path=directory/f'{member}.vcf'
            header='\n'.join(line for line in path.read_text().splitlines() if line.startswith('#'))+'\n'
            path.write_text(header+''.join(f'X\t{pos}\t{member}_{pos}\tA\tC\t.\tPASS\t.\tGT\t{call}\n' for pos,call in rows))
        if name=='missing_barrier':
            write('mother',[(301,'./.'),(401,'0/1')]);write('father',[]);write('child',[(301,'1'),(401,'1')])
        elif name=='record_free_reference':
            write('mother',[]);write('father',[]);write('child',[(301,'1')])
        else:
            write('mother',[(301,'0/1'),(601,'0/0')]);write('father',[]);write('child',[(301,'1'),(601,'0')])
        out=directory/'native';out.mkdir()
        cmd=[args.binary,'mendelian','--child-sex','male','--par-dir',str(directory/'par'),'-mother',str(directory/'mother.vcf'),'-father',str(directory/'father.vcf'),'-child',str(directory/'child.vcf'),'-ref',str(directory/'reference.fa'),'-outDir',str(out),'-out-prefix','test']
        p=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'TMPDIR':str(directory)})
        (directory/'stdout').write_text(p.stdout);(directory/'stderr').write_text(p.stderr);(directory/'argv.json').write_text(json.dumps(cmd))
        data=[info(row) for row in records(out/'test_child_xy.vcf')] if (out/'test_child_xy.vcf').exists() else []
        ok=p.returncode==0
        if name=='missing_barrier': ok &= len(data)==2 and data[0]['XY_REASON']==expected and data[1]['XY_STATUS']=='consistent'
        elif name=='distant_reference': ok &= len(data)==2 and data[0]['XY_STATUS']=='consistent' and data[1]['XY_REASON']==expected
        else: ok &= len(data)==1 and data[0]['XY_STATUS']==expected
        results.append({'case':name,'pass':ok,'observed':data})
        if name=='missing_barrier':
            for label,extra in [('false',['--ypar-masked=false']),('masked_without_bed',['--ypar-masked']),('missing_bed',['--par-dir',str(directory/'absent')])]:
                negative=cmd.copy()
                index=negative.index('--par-dir');del negative[index:index+2]
                if label=='false': negative+=['--par-dir',str(directory/'par')]
                negative+=extra
                p=subprocess.run(negative,capture_output=True,text=True,env=os.environ|{'TMPDIR':str(directory)})
                (directory/(label+'.stderr')).write_text(p.stderr)
                results.append({'case':label,'pass':p.returncode!=0,'exit':p.returncode})
    (root/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps([x for x in results if not x['pass']],indent=2))
    return int(any(not x['pass'] for x in results))


if __name__=='__main__':
    raise SystemExit(main())
