"""Vary only the trail capacity on the same depth-first deletion traces."""
import csv
from pathlib import Path
from statistics import median
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
binary = ROOT/'build/bin/test_budget'
binary.parent.mkdir(parents=True, exist_ok=True)
subprocess.run(['g++', '-std=c++17', '-O3', '-march=native',
                ROOT/'tests/search_index.cpp', '-o', binary], check=True)
subprocess.run([binary], check=True)
with (HERE/'budget.csv').open('w') as out:
    rows = csv.writer(out)
    rows.writerow(['graph','k','multiple','rep','digest','logged','replays','delete_s','undo_s'])
    for graph,k in [('email',4), ('power',3), ('polblogs',4), ('netscience',3)]:
        path = ROOT.parent/'instance/DIMACS'/(graph+'.txt')
        samples = {b:[] for b in [0,1,4]}
        reference = None
        for rep in range(6):
            order = list(samples)
            if rep >= 3:
                order.reverse()
            i = rep%3
            for b in order[i:]+order[:i]:
                p = subprocess.run([binary,path,str(k),'search',str(b)],
                                   capture_output=True,text=True,check=True)
                digest,_,delete,undo = p.stdout.strip().split(',')
                reference = reference or digest
                assert reference == digest
                logged,replayed = map(int,p.stderr.strip().split(','))
                rows.writerow([graph,k,b,rep+1,digest,logged,replayed,delete,undo])
                samples[b].append((logged,replayed,float(delete),float(undo)))
        for b,values in samples.items():
            print(graph,k,b,*map(median,zip(*values)),
                  median(d+u for _,_,d,u in values),flush=True)
