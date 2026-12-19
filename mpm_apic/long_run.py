"""Stage an isolated APIC run alongside its native restart, optionally on Slurm."""
import argparse
from pathlib import Path
import math
import shutil
import subprocess
import run


def manifests():
    baseline=run.check_inputs()
    cases={}
    for name in ('extensions','developed','transient','lot','stability','repeats','release','full_exit'):
        for line in (run.ROOT/(name+'.txt')).read_text().splitlines():
            case,*a=line.split()
            card=a.pop(0) if name in ('lot','stability','repeats','release','full_exit') else 'proxy'
            if case in cases or card not in ('proxy','T9','free') or len(a) not in (21,24):
                raise ValueError(line)
            x=list(map(float,a[:20]))
            if not all(map(math.isfinite,x)) or x[:3]!=[25,2,1] or x[5:7]!=[.5,0] or x[8]!=10 or x[10]!=30:
                raise ValueError(line)
            parent='W'+case[-4:] if case[-4:] in ('0123','0124','0125') else ('W0125' if case.startswith('H') else 'W0124')
            if x[11:18]!=list(map(float,baseline[parent][11:])) or x[18] not in (1500,2500):
                raise ValueError(line)
            if x[19]:
                baseline.update({k:v[0] for k,v in cases.items()})
                old=a[20][3:]
                if a[20]!='../'+old or old not in baseline or card not in ('proxy','free'):raise ValueError(line)
                if any(float(a[i])!=float(baseline[old][i]) for i in range(18) if i!=9):raise ValueError(line)
            elif a[20]!='-':raise ValueError(line)
            cases[case]=(a,card)
    return cases


def main():
    cases=manifests()
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case',choices=cases)
    ap.add_argument('root',type=Path)
    ap.add_argument('--slurm',action='store_true')
    args=ap.parse_args()
    params,card=cases[args.case]
    dest=args.root.resolve()/args.case
    if int(params[19]):
        src=dest.parent/params[20][3:]
        stem=f'{int(params[19]):04d}'
        for f in ['inputs','estados.sha256','state'+stem+'.bin','s'+stem+'.csv']:
            if not (src/f).is_file():raise FileNotFoundError(src/f)
    dest.mkdir(exist_ok=False,parents=True)
    for name in ('chip.cpp','mat.hpp','contact.hpp','waves.hpp','restart.hpp','extend.sh'):
        shutil.copy2(run.ROOT/name,dest/name)
    (dest/'inputs').write_text(' '.join(params)+'\n')
    (dest/'material').write_text(card+'\n')
    print(dest)
    if args.slurm:subprocess.run(['sbatch','--job-name','mpm-'+args.case,'extend.sh'],cwd=dest,check=True)


if __name__=='__main__':main()
