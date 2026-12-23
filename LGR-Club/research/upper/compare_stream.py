"""Compare the two no-power entry points and isolate the bound changes."""
import csv
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'research/capacity'))
from samples import generate

inputs = root.parent/'instance'
solver = root/'build/bin/mkcb-no-power'
sparse = root/'research/sparse/solve.py'
subprocess.run(['make', 'sparse-no-power'], cwd=root, check=True, stdout=sys.stderr)
rows = csv.writer(sys.stdout)
rows.writerow('graph k variant rep status answer wall_s cpu_s peak_kib'.split())


def compare(path, k, variants, repeats):
    answer = None
    for rep in range(repeats):
        for i in range(len(variants)):
            name, prefix = variants[(i+rep) % len(variants)]
            cmd = [*prefix, path, '-k', str(k), '-time', '12', '-mem', '2048']
            if name != 'sparse':
                cmd.append('-quiet')
            r = subprocess.run(['/usr/bin/time', '-f', 'MEASURE %e %M', *cmd],
                               capture_output=True, text=True, check=True,
                               env=dict(os.environ, LGR_KDN='batch'), timeout=40)
            fields = dict(re.findall(r'^(ANS|CPU_TIME|OUT):(.+)$', r.stdout, re.M))
            wall, peak = re.search(r'MEASURE (\S+) (\d+)', r.stderr).groups()
            if fields['OUT'] == 'accept':
                assert answer is None or fields['ANS'] == answer, (path, name, fields)
                answer = fields['ANS']
            rows.writerow([path.name, k, name, rep, fields['OUT'], fields.get('ANS'),
                           wall, fields.get('CPU_TIME'), peak])
            sys.stdout.flush()


direct = ('direct', [solver])
for graph, k in [('col/ca-citeseer', 2), ('col/ca-dblp-2012', 2), ('inf/inf-roadNet-CA', 3)]:
    compare(inputs/'139/realworld_graphs/graphs'/graph, k,
            [direct, ('sparse', [sys.executable, sparse, '--no-power'])], 1)
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    variants = []
    for variant in ['single', 'batch']:
        # Only remove feedback and, for single, access to the mask workspace.
        text = (root/'src/main.cpp').read_text()
        assert text.count('ctx.bitkdn.bound_scratch(), reject') == 1
        text = text.replace('ctx.bitkdn.bound_scratch(), reject', 'ctx.bitkdn.bound_scratch()')
        if variant == 'single':
            assert text.count('.bound_scratch()') == 2
            text = text.replace('ctx.bitkdn.bound_scratch()', '{}').replace('kdn.bound_scratch()', '{}')
        (tmp/'main.cpp').write_text(text)
        subprocess.run(['g++', '-O3', '-std=c++17', '-mavx2', '-mbmi', '-mbmi2', '-mpopcnt',
                        '-mlzcnt', '-DLGR_NO_POWER', '-I', root/'src', tmp/'main.cpp',
                        '-o', tmp/variant], check=True)
        variants.append((variant, [tmp/variant]))
    variants.append(direct)
    for path, k in generate(tmp):
        compare(path, k, variants, 3)
    compare(inputs/'DIMACS/football.txt', 3, variants, 3)
    for graph in ['polblogs', 'hep-th']:
        compare(inputs/'DIMACS'/(graph+'.txt'), 4, [direct], 1)
