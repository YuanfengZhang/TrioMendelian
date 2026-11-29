"""Real VBT source-record checks over independent region and CLI fixtures."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from run_native import ROOT
from check_vbt import records, info

def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--boundaries',type=Path,required=True)
    parser.add_argument('--priorities',type=Path,required=True)
    parser.add_argument('--invalid-fixtures',type=Path,required=True)
    args=parser.parse_args()
    root=args.output.resolve();root.relative_to(ROOT/'.local/validation')
    assert subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode==0
    assert not subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip()
    root.mkdir(parents=True,exist_ok=False)
    results=[]
    def invoke(name: str, source: Path, extra: list[str], expected: dict[str,str] | None=None, reject: bool=False) -> None:
        out=root/name;out.mkdir()
        cmd=[args.binary,'mendelian','-ref',str(source/'reference.fa'),'-outDir',str(out),'-out-prefix','test']
        for member in ('mother','father','child'): cmd+=['-'+member,str(source/f'{member}.vcf')]
        cmd+=extra
        p=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'TMPDIR':str(out)})
        (out/'stdout').write_text(p.stdout);(out/'stderr').write_text(p.stderr);(out/'argv.json').write_text(json.dumps(cmd))
        ok=p.returncode!=0 if reject else p.returncode==0
        observed=[]
        if expected is not None and ok:
            path=out/'test_child_xy.vcf'
            observed=[info(r) for r in records(path)] if path.exists() else []
            original=records(source/'child.vcf')
            ok=bool(original) and len(observed)==len(original) and all(all(t.get(k)==v for k,v in expected.items()) for t in observed)
        results.append({'case':name,'pass':ok,'exit':p.returncode,'observed':observed})
    for suite,directory in (('boundaries',args.boundaries),('priorities',args.priorities)):
        for source in sorted(directory.iterdir()):
            if not source.is_dir(): continue
            expected={k:v for k,v in info(records(source/'result.vcf')[0]).items() if k in ('XY_REGION','XY_STATUS','XY_REASON')}
            extra=['--child-sex','unknown' if source.name=='unknown_beats_missing' else 'male','--par-dir',str(source/'par')]
            if suite.endswith('boundaries'): extra+=['--ypar-masked']
            invoke(suite+'_'+source.name,source,extra,expected)
    cli=args.invalid_fixtures
    for name in ('missing','incomplete_bed','duplicate_bed','overlap_bed','invalid_bed'):
        invoke('reject_'+name,cli,['--child-sex','male','--par-dir',str(cli/name)],reject=True)
    invoke('ped_sex_conflict',cli,['--child-sex','female','--par-dir',str(cli/'par'),'-pedigree',str(cli/'male_child.ped')],reject=True)
    source=args.boundaries/'gap_first'
    invoke('unknown_gap_priority',source,['--child-sex','unknown','--par-dir',str(source/'par')],{'XY_STATUS':'not_evaluable','XY_REASON':'unknown_child_sex'})
    (root/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps([r for r in results if not r['pass']],indent=2))
    return int(any(not r['pass'] for r in results))

if __name__=='__main__': raise SystemExit(main())
