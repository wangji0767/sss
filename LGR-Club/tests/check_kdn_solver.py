"""Check the batch KDN against exhaustive optima, including real policy use."""
import os
import pathlib
import random
import re
import subprocess
import tempfile

from check_large_k_solver import ROOT, SOLVER, optimum


def main():
    rng = random.Random(5171)
    count = 0
    model = ROOT / 'models/lgr-club/model.txt'
    options = ([], ['-reduction', 'criticalq', '-critical-model', str(model)],
               ['-disable-stage1', '-disable-stage2'], ['-reduction', 'drm'])
    with tempfile.TemporaryDirectory() as tmp:
        graph = pathlib.Path(tmp) / 'graph.txt'
        for trial in range(60):
            n = 7 + trial % 5
            p = [.10, .25, .35, .45, .65][trial // 5 % 5]
            edges = [(a, b) for a in range(n) for b in range(a) if rng.random() < p]
            graph.write_text(f'{n} {len(edges)}\n' + ''.join(f'{a} {b}\n' for a, b in edges))
            adj = [[] for _ in range(n)]
            for a, b in edges:
                adj[a].append(b)
                adj[b].append(a)
            for k in (2, 3, 4):
                expected = optimum(adj, k)
                for flags in options:
                    cmd = [str(SOLVER), str(graph), '-k', str(k), '-time', '5', '-quiet']
                    run = subprocess.run(cmd + flags, env=dict(os.environ, LGR_KDN=os.environ.get('LGR_KDN', 'batch')),
                                         capture_output=True, text=True, check=True, timeout=10)
                    match = re.search(r'^ANS:(\d+)$', run.stdout, re.M)
                    if 'OUT:accept' not in run.stdout or not match or int(match[1]) != expected:
                        raise AssertionError((trial, k, expected, flags, run.stdout, run.stderr))
                    count += 1
    print(f'{count} solver runs agree with exhaustive optima')


if __name__ == '__main__':
    main()
