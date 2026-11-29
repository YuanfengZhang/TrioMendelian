"""Real VBT per-source CLI verification; replay events are not POS-aligned."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

from event_cases import EVENT_CASES
from oracle_cases import CASES
from run_native import ROOT, fixture


def records(path: Path) -> list[list[str]]:
    return [line.split('\t') for line in path.read_text().splitlines() if not line.startswith('#')]


def info(row: list[str]) -> dict[str,str]:
    return dict(item.split('=',1) for item in row[7].split(';') if '=' in item)


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--events',type=Path,required=True)
    args=parser.parse_args()
    root=args.output.resolve()
    root.relative_to(ROOT/'.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode:
        raise ValueError('Scratch must be ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True,exist_ok=False)
    results=[]
    entries=[(case.name,case,False) for case in CASES]+[(case.name,case,True) for case in EVENT_CASES]
    for name,case,event in entries:
        directory=root/name
        if event:
            directory.mkdir()
            source=args.events/name
            for path in source.iterdir():
                if path.is_file(): (directory/path.name).write_bytes(path.read_bytes())
            (directory/'par').mkdir()
            for path in (source/'par').iterdir():
                (directory/'par'/path.name).write_bytes(path.read_bytes())
            sex=case.sex
            masked=False
        else:
            fixture(directory,case)
            sex=case.sex
            masked=case.masked
        out=directory/'native'
        out.mkdir()
        command=[str(args.binary),'mendelian','--child-sex',sex,'--par-dir',str(directory/'par'),
                 '-mother',str(directory/'mother.vcf'),'-father',str(directory/'father.vcf'),
                 '-child',str(directory/'child.vcf'),'-ref',str(directory/'reference.fa'),
                 '-outDir',str(out),'-out-prefix','test']+(['--ypar-masked'] if masked else [])
        p=subprocess.run(command,cwd=directory,capture_output=True,text=True,env=os.environ|{'TMPDIR':str(directory)})
        (directory/'argv.json').write_text(json.dumps(command,indent=2))
        (directory/'stdout.log').write_text(p.stdout)
        (directory/'stderr.log').write_text(p.stderr)
        try:
            if p.returncode: raise AssertionError(f'Native exit {p.returncode}')
            counts=Counter()
            child_rows=[]
            for member in ('mother','father','child'):
                original=records(directory/f'{member}.vcf')
                output=records(out/f'test_{member}_xy.vcf')
                if len(output)!=len(original): raise AssertionError(f'{member} original record count changed')
                for ordinal,(before,after) in enumerate(zip(original,output),1):
                    tags=info(after)
                    if before[:5]!=after[:5] or before[8:]!=after[8:]: raise AssertionError('Original alleles/GT changed')
                    if tags.get('XY_SOURCE_ID')!=f'{member}:{ordinal}': raise AssertionError('Source ordinal mismatch')
                    counts[(member,tags['XY_REGION'],tags['XY_STATUS'],tags['XY_REASON'])]+=1
                    if member=='child': child_rows.append(tags)
            with (out/'test_xy_summary.tsv').open() as handle:
                summary=Counter({(r['source'],r['region'],r['status'],r['reason']):int(r['records']) for r in csv.DictReader(handle,delimiter='\t')})
            if counts!=summary: raise AssertionError('Per-source summary disagrees with native annotations')
            if event:
                eligible=[tags for index,tags in enumerate(child_rows) if index not in case.excluded_child_ids]
                if case.expected=='consistent' and any(t['XY_STATUS']!='consistent' for t in eligible): raise AssertionError('Equivalent replay domain not consistent')
                if case.expected=='violation' and not any(key[2]=='violation' and value for key,value in counts.items()): raise AssertionError('Invalid joint/phase domain has no violation')
                for index in case.excluded_child_ids:
                    if child_rows[index]['XY_REASON']!='boundary_crossing': raise AssertionError('Cross-boundary event not excluded')
            else:
                tags=child_rows[0]
                if (tags['XY_STATUS'],tags['XY_REASON'],tags['XY_REGION'])!=(case.status,case.reason,case.region): raise AssertionError(f'Child oracle mismatch: {tags}')
            results.append({'case':name,'suite':'event' if event else 'site','pass':True})
        except (OSError,AssertionError,KeyError,IndexError) as error:
            results.append({'case':name,'suite':'event' if event else 'site','pass':False,'error':str(error)})
    result={'binary_sha256':hashlib.sha256(args.binary.read_bytes()).hexdigest(),'results':results}
    (root/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps([x for x in results if not x['pass']],indent=2))
    return int(any(not x['pass'] for x in results))


if __name__=='__main__':
    raise SystemExit(main())
