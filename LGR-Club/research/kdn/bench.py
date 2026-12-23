"""Paired deterministic full peeling. Time and work counters run separately."""
import csv
import os
from pathlib import Path
import random
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BIN = ROOT/'build/kdn'
DATA = ROOT.parent/'instance/DIMACS'
graphs = 'football jazz celegansneural netscience power email polblogs hep-th PGPgiantcompo'.split()
modes = 'directed half batch pull forward cone'.split()
rng = random.Random(5047)


def run(binary, mode, graph, k):
    result = subprocess.run([BIN/binary, DATA/(graph+'.txt'), str(k)], text=True,
                            env=dict(os.environ, LGR_KDN=mode), capture_output=True, timeout=180, check=True)
    return result.stdout.strip().split(',')


with (HERE/'timing.csv').open('w') as f, (HERE/'work.csv').open('w') as w:
    timing = csv.writer(f)
    work = csv.writer(w)
    base = ['graph','k','mode','n','m','digest']
    timing.writerow(base+['init_s','update_s','rep'])
    work.writerow(base+['sources','batches','query_edges','word_queries','bit_queries','child_bit_queries','known_bits'])
    for k in [3,4,5]:
        for graph in graphs:
            ref = None
            for mode in modes:
                record = run('counters',mode,graph,k)
                ref = ref or record[:3]
                assert record[:3] == ref, (graph,k,mode,record,ref)
                work.writerow([graph,k,mode]+ref+record[6:])
            for rep in range(5):
                for mode in rng.sample(modes,len(modes)):
                    record = run('ablate',mode,graph,k)
                    assert record[:3] == ref, (graph,k,mode,record,ref)
                    timing.writerow([graph,k,mode]+record[:5]+[rep+1])
            print(graph,k,flush=True)
            f.flush()
            w.flush()
