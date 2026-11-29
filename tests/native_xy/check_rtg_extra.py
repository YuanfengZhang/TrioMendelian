"""RTG negative CLI, native summary and fixed baseline regression checks."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess

from oracle_cases import CASES


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--fixtures', type=Path, required=True)
    parser.add_argument('--invalid-fixtures', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=False)
    env = os.environ | {'TMPDIR': str(args.output.resolve())}
    results: list[dict[str, object]] = []
    def run(name: str, command: list[str]) -> subprocess.CompletedProcess:
        p = subprocess.run(command,capture_output=True,text=True,env=env)
        (args.output / (name + '.stdout')).write_text(p.stdout)
        (args.output / (name + '.stderr')).write_text(p.stderr)
        (args.output / (name + '.argv.json')).write_text(json.dumps(command))
        return p
    prefix = ['/usr/bin/java','-Djava.io.tmpdir='+str(args.output.resolve()),'-jar']
    for case in CASES:
        directory = args.fixtures / case.name
        command = prefix + [str(args.jar),'mendelian','-i',str(directory/'trio.vcf'),'-t',str(directory/'sdf'),'--pedigree',str(directory/'trio.ped'),'--child-sex',case.sex,'--par-dir',str(directory/'par'),'--no-gzip','-o',str(args.output/(case.name+'.vcf'))] + (['--ypar-masked'] if case.masked else [])
        p=run(case.name,command)
        match=re.search(r'XY eligible=(\d+) violations=(\d+) violation-rate=(\S+)',p.stdout+p.stderr)
        n,e=int(case.status in ('consistent','violation')),int(case.status=='violation')
        ok=p.returncode==0 and match is not None and tuple(map(int,match.group(1,2)))==(n,e) and (n!=0 or match.group(3)=='NA')
        results.append({'case':case.name,'type':'native_count','pass':ok})
    base=args.fixtures/'male_x_maternal'
    common=['mendelian','-i',str(base/'trio.vcf'),'-t',str(base/'sdf'),'--pedigree',str(base/'trio.ped'),'--no-gzip']
    negatives=[('false',['--child-sex','male','--par-dir',str(base/'par'),'--ypar-masked=false']),('masked_without_bed',['--child-sex','male','--ypar-masked'])]
    negatives += [(name,['--child-sex','male','--par-dir',str(args.invalid_fixtures/name)]) for name in ('missing','incomplete_bed','duplicate_bed','overlap_bed','invalid_bed')]
    negatives += [('sex_conflict',['--child-sex','female','--par-dir',str(base/'par')])]
    for name,extra in negatives:
        p=run(name,prefix+[str(args.jar)]+common+extra+['-o',str(args.output/(name+'.vcf'))])
        results.append({'case':name,'type':'negative_cli','pass':p.returncode!=0,'exit':p.returncode})
    # Compare actual records rather than volatile version/date/command headers.
    for case in CASES[:13]:
        directory=args.fixtures/case.name
        outputs=[]
        for label,jar in [('baseline',args.baseline),('modified',args.jar)]:
            output=args.output/(label+'_'+case.name+'.vcf')
            p=run(label+'_'+case.name,prefix+[str(jar),'mendelian','-i',str(directory/'trio.vcf'),'-t',str(directory/'sdf'),'--pedigree',str(directory/'trio.ped'),'--no-gzip','-o',str(output)])
            records='\n'.join(line for line in output.read_text().splitlines() if not line.startswith('##')) if output.exists() else ''
            outputs.append((p.returncode,records))
        results.append({'case':case.name,'type':'legacy_diff','pass':outputs[0]==outputs[1] and outputs[0][0]==0})
    (args.output/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps([x for x in results if not x['pass']],indent=2))
    return int(any(not x['pass'] for x in results))


if __name__=='__main__':
    raise SystemExit(main())
