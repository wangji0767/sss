"""Short baseline-only screen to locate larger real inputs that enter Search."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os
import re
import subprocess
from bench import BUILD, DATA, HERE


def screen(task):
    file,k = task
    cmd = [BUILD/'main',file,'-k',str(k),'-quiet','-time','5','-mem','2048']
    r = subprocess.run(cmd,env={**os.environ,'CLUB_CAP':'0'},text=True,capture_output=True,timeout=15)
    stats = re.search(r'^CAP (.*)$',r.stderr,re.M)
    status = re.search(r'^OUT:(\w+)',r.stdout,re.M)
    ans = re.search(r'^ANS:(\d+)',r.stdout,re.M)
    return [file.stem,k,status[1] if status else 'error',ans[1] if ans else '',
            stats[1].split()[0] if stats else '',stats[1].split()[-1] if stats else '']


if __name__ == '__main__':
    inputs = [(f,k) for f in sorted(DATA.glob('*.txt')) if f.stem not in
              'adjnoun dolphins football jazz karate lesmis polbooks'.split() for k in (2,3,4)]
    with (HERE / 'screen.csv').open('w') as f, ThreadPoolExecutor(4) as pool:
        w = csv.writer(f)
        w.writerow('graph k status ans nodes search_cpu'.split())
        for result in pool.map(screen, inputs):
            w.writerow(result)
            f.flush()
            if result[4] not in ('','0'):
                print(result,flush=True)
