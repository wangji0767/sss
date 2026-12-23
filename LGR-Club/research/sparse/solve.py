"""Linux CLI: sparse preprocessing and optional exact residual search."""
import argparse
import re
import resource
import subprocess
import tempfile
import time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
FAST=ROOT/'build/sparse/sparse'
SOLVER=ROOT/'build/bin/mkcb'
NO_POWER=ROOT/'build/bin/mkcb-no-power'
FIELDS='n m lb rounds block_drop remaining edges io pre peak_kib before_bfs bfs_drop local_drop scan bfs'.split()

def invoke(args,deadline,mb):
    def cap_memory():
        size=mb*2**20
        _,hard=resource.getrlimit(resource.RLIMIT_AS)
        resource.setrlimit(resource.RLIMIT_AS,(min(hard,size) if hard>=0 else size,hard))
    return subprocess.run(args,timeout=max(.001,deadline-time.monotonic()),text=True,
                          capture_output=True,check=True,preexec_fn=cap_memory)

def preprocess(file,k,mode,deadline,mb,residual=None):
    args=[FAST,file,str(k),str(mode)]
    if residual is not None: args.append(residual)
    line=invoke(args,deadline,mb).stdout.strip().split(',')
    if len(line)!=len(FIELDS): raise RuntimeError('missing sparse statistics')
    return {key:float(val) if key in ('io','pre','scan','bfs') else int(val) for key,val in zip(FIELDS,line)}

def solve(file,k,deadline,mb,mode=4,only=False,*,no_power=False,anchor_depth=None):
    if anchor_depth is not None and (not no_power or anchor_depth<0):
        raise ValueError('anchor depth requires the no-power solver and a nonnegative value')
    with tempfile.TemporaryDirectory(prefix='mkcb-') as folder:
        residual=Path(folder)/'remaining.dimacs'
        stats=preprocess(file,k,mode,deadline,mb,None if only else residual)
        lb=stats['lb']
        if stats['remaining']<=lb:
            return stats,'accept',lb
        if only: return stats,'preprocess',None
        try:
            remaining=max(.001,deadline-time.monotonic())
            args=[NO_POWER if no_power else SOLVER,residual,'-k',str(k),'-time',str(remaining),
                  '-reduction-time','1e12','-mem',str(mb),'-quiet']
            if anchor_depth is not None:
                args.extend(['-anchor-depth',str(anchor_depth)])
            r=invoke(args,deadline,mb)
        except subprocess.TimeoutExpired:
            return stats,'time_out',None
        except subprocess.CalledProcessError as e:
            if 'bad_alloc' in e.stderr: return stats,'mem_out',None
            raise
        status=re.search(r'^OUT:(\w+)$',r.stdout,re.M)
        if not status: raise RuntimeError('missing mkcb exit status')
        if status[1]!='accept': return stats,status[1],None
        answer=re.search(r'^ANS:(\d+)$',r.stdout,re.M)
        if not answer: raise RuntimeError('missing residual optimum')
        return stats,'accept',max(lb,int(answer[1]))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('graph',type=Path)
    p.add_argument('-k',type=int,default=2,choices=(2,3,4))
    p.add_argument('-time',type=float,default=3600)
    p.add_argument('-mem',type=int,default=30720)
    p.add_argument('--mode',type=int,default=4,choices=range(8))
    p.add_argument('--no-power',action='store_true',
                   help='use mkcb-no-power for exact residual search (make sparse-no-power)')
    p.add_argument('--anchor-depth',type=int,help='optional hierarchy depth for --no-power residual search')
    p.add_argument('-preprocess-only',action='store_true')
    a=p.parse_args()
    if not(0<a.time<float('inf') and a.mem>0):p.error('limits must be finite and positive')
    if a.anchor_depth is not None and (not a.no_power or a.anchor_depth<0):
        p.error('--anchor-depth requires --no-power and a nonnegative value')
    started=time.monotonic()
    try:
        s,status,ans=solve(a.graph,a.k,started+a.time,a.mem,a.mode,a.preprocess_only,no_power=a.no_power,anchor_depth=a.anchor_depth)
        print('SPARSE:'+','.join(f'{key}={val}' for key,val in s.items()))
        print('LB:',s['lb'],sep='')
        if ans is not None:print('ANS:',ans,sep='')
    except subprocess.TimeoutExpired:
        status='time_out'
    except subprocess.CalledProcessError as e:
        if 'bad_alloc' in e.stderr: status='mem_out'
        else:p.error(e.stderr or f'process exited with {e.returncode}')
    except (OSError,RuntimeError) as e:p.error(str(e))
    print(f'TIME:{time.monotonic()-started:.6f}\nOUT:{status}')
