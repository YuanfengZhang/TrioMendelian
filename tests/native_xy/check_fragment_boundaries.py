"""Canonical manifest naming never overrides fragmented BED eligibility."""
import argparse
from dataclasses import replace
import json
import os
from pathlib import Path
import subprocess

from oracle_cases import CASES
from run_native import ROOT, check_output, fixture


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
    cases=[
      ('first_par',11,'A','C','consistent','pass','X_PAR1'),
      ('last_fragment_base',50,'A','C','consistent','pass','X_PAR1'),
      ('gap_first',51,'A','C','not_evaluable','unclassified_region','unclassified'),
      ('gap_last',60,'A','C','not_evaluable','unclassified_region','unclassified'),
      ('second_fragment_first',61,'A','C','consistent','pass','X_PAR1'),
      ('cross_gap',50,'AA','CC','not_evaluable','boundary_crossing','unclassified'),
      ('par2_first',901,'A','C','consistent','pass','X_PAR2'),
      ('par2_last',1000,'A','C','consistent','pass','X_PAR2'),
      ('cross_model',100,'AA','CC','not_evaluable','boundary_crossing','unclassified'),
      ('par_insertion_anchor',100,'A','AC','consistent','pass','X_PAR1'),
    ]
    results=[]
    for name,pos,ref,alt,status,reason,region in cases:
        case=replace(CASES[28],name=name,pos=pos,ref=ref,alt=alt,status=status,reason=reason,region=region,masked=True)
        context=fixture(root/name,case)
        directory=Path(context['work'])
        bed=Path(context['par_dir'])
        (bed/'chrX_PAR.bed').write_text('X\t10\t50\nX\t60\t100\nX\t900\t1000\n')
        (bed/'par_regions.tsv').write_text('chrom\tstart\tend\tregion\nX\t10\t100\tPAR1\nX\t900\t1000\tPAR2\nY\t10\t100\tPAR1\nY\t900\t1000\tPAR2\n')
        command=[]
        for arg in adapter['argv']:
            command.append('--ypar-masked' if arg=='{masked_flag}' else arg.format_map(context))
        p=subprocess.run(command,capture_output=True,text=True,cwd=directory,env=os.environ|adapter.get('env',{})|{'TMPDIR':str(directory)})
        (directory/'stdout.log').write_text(p.stdout)
        (directory/'stderr.log').write_text(p.stderr)
        (directory/'argv.json').write_text(json.dumps(command))
        try:
            if p.returncode: raise AssertionError(f'Native exit {p.returncode}')
            check_output(Path(adapter['output'].format_map(context)),case)
            results.append({'case':name,'pass':True})
        except (AssertionError,OSError,ValueError) as error:
            results.append({'case':name,'pass':False,'error':str(error)})
    (root/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps([x for x in results if not x['pass']],indent=2))
    return int(any(not x['pass'] for x in results))


if __name__=='__main__':
    raise SystemExit(main())
