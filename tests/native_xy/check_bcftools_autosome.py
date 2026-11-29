"""Independent exhaustive autosome regression against fixed bcftools baseline."""
import argparse
import itertools
import json
import os
from pathlib import Path
import subprocess

from run_native import ROOT


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary',required=True)
    parser.add_argument('--baseline-plugins',required=True)
    parser.add_argument('--modified-plugins',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    root=args.output.resolve()
    root.relative_to(ROOT/'.local/validation')
    if subprocess.run(['git','check-ignore','-q',str(root)],cwd=ROOT).returncode:
        raise ValueError('Scratch must be ignored')
    if subprocess.check_output(['git','ls-files','.local'],cwd=ROOT,text=True).strip():
        raise ValueError('.local contains tracked files')
    root.mkdir(parents=True,exist_ok=False)
    header='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmother\tfather\tchild\n'
    gts=('0/0','0/1','1/1','0/2','1/2','./.','0/.','1','0/0/1')
    rows=[]
    for index,gt in enumerate(itertools.product(gts,repeat=3)):
        rows.append(f'chr1\t{index+1}\tc{index}\tA\tC,G\t.\tPASS\t.\tGT\t'+ '\t'.join(gt)+'\n')
    path=root/'trio.vcf'
    path.write_text(header+''.join(rows))
    outputs={}
    metadata_errors=[]
    for label,plugin,extra in [('baseline',args.baseline_plugins,[]),('explicit',args.modified_plugins,['--child-sex','unknown'])]:
        for mode in ('a','c'):
            command=[args.binary,'+mendelian2',str(path),'-p','child,father,mother','--rules','GRCh38','-m',mode]+extra
            # New policy rejects --rules; use the original default autosome model.
            if label=='explicit':
                command=command[:command.index('--rules')]+command[command.index('--rules')+2:]
            p=subprocess.run(command,capture_output=True,text=True,env=os.environ|{'BCFTOOLS_PLUGINS':plugin,'TMPDIR':str(root)})
            (root/f'{label}_{mode}.stdout').write_text(p.stdout)
            (root/f'{label}_{mode}.stderr').write_text(p.stderr)
            (root/f'{label}_{mode}.argv.json').write_text(json.dumps(command))
            lines=[]
            for line in p.stdout.splitlines():
                if line.startswith('##') or line.startswith(('XY_', '# XY')):
                    continue
                if mode=='a' and not line.startswith('#'):
                    fields=line.split('\t')
                    info=[x for x in fields[7].split(';') if not x.startswith(('XY_STATUS=','XY_REASON=','XY_REGION='))]
                    native=dict(x.split('=',1) for x in info if '=' in x)
                    xy=dict(x.split('=',1) for x in fields[7].split(';') if x.startswith('XY_') and '=' in x)
                    if xy.get('XY_STATUS')=='violation' and native.get('MERR','0')=='0':
                        metadata_errors.append(fields[2])
                    fields[7]=';'.join(info) or '.'
                    line='\t'.join(fields)
                lines.append(line)
            outputs[(label,mode)]=(p.returncode,'\n'.join(lines))
    result={'records':len(rows),'annotation_equal':outputs[('baseline','a')]==outputs[('explicit','a')],
            'count_equal':outputs[('baseline','c')]==outputs[('explicit','c')],
            'all_success':all(value[0]==0 for value in outputs.values()),'false_violation_metadata':metadata_errors}
    (root/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
    return int(not result['all_success'] or not result['annotation_equal'] or not result['count_equal'] or bool(metadata_errors))


if __name__=='__main__':
    raise SystemExit(main())
