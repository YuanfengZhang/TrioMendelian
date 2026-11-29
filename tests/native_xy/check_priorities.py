"""Focused unsupported-variant and exclusion-priority independent oracle."""
from dataclasses import replace
from pathlib import Path
import argparse
import json
import os
import subprocess

from oracle_cases import CASES
from run_native import fixture, ROOT, check_output


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--adapter',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    root=args.output.resolve()
    root.relative_to(ROOT/'.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode:
        raise ValueError('Scratch must be ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True,exist_ok=False)
    adapter=json.loads(args.adapter.read_text())
    base=CASES[0]
    cases=[replace(base,name='symbolic',alt='<DEL>',status='unsupported',reason='unsupported_variant'),
           replace(base,name='breakend',alt='A]X:300]',status='unsupported',reason='unsupported_variant'),
           replace(base,name='unknown_beats_missing',sex='unknown',mother='./.',status='not_evaluable',reason='unknown_child_sex'),
           replace(base,name='missing_beats_hetero',mother='./.',child='0/1',status='not_evaluable',reason='required_gt_missing'),
           replace(base,name='hetero_beats_ploidy',mother='1',child='0/1',status='not_evaluable',reason='haploid_heterozygous'),
           replace(base,name='ploidy_beats_reference',mother='0',child='0',status='not_evaluable',reason='unexpected_ploidy')]
    results=[]
    for case in cases:
        context=fixture(root/case.name,case)
        command=[arg.format_map(context) for arg in adapter['argv'] if arg!='{masked_flag}']
        p=subprocess.run(command,capture_output=True,text=True,env=os.environ|adapter.get('env',{})|{'TMPDIR':context['work']})
        directory=Path(context['work'])
        (directory/'stdout.log').write_text(p.stdout)
        (directory/'stderr.log').write_text(p.stderr)
        (directory/'argv.json').write_text(json.dumps(command))
        try:
            if p.returncode: raise AssertionError(f'Native exit {p.returncode}')
            check_output(Path(adapter['output'].format_map(context)),case)
            results.append({'case':case.name,'pass':True})
        except (OSError,AssertionError,ValueError) as error:
            results.append({'case':case.name,'pass':False,'error':str(error)})
    (root/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps([x for x in results if not x['pass']],indent=2))
    return int(any(not x['pass'] for x in results))


if __name__=='__main__':
    raise SystemExit(main())
