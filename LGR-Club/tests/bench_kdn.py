"""Compare KDN modes on identical solver inputs, recording timeouts explicitly."""
import csv
import os
import pathlib
import re
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
SOLVER = ROOT / 'build/bin/mkcb'
CASES = [('email', 2), ('polblogs', 2), ('hep-th', 3), ('PGPgiantcompo', 3),
         ('polblogs', 4), ('PGPgiantcompo', 4), ('hep-th', 4),
         ('football', 2), ('football', 3)]


def compare(directory):
    out = csv.writer(sys.stdout)
    out.writerow(['graph', 'k', 'mode', 'status', 'answer', 'cpu_seconds', 'peak_KiB', 'remaining'])
    with tempfile.TemporaryDirectory() as tmp:
        rss = pathlib.Path(tmp) / 'rss'
        for graph, k in CASES:
            answers = set()
            for mode in ('original', 'batch'):
                cmd = ['/usr/bin/time', '-f', '%M', '-o', str(rss), str(SOLVER),
                       str(directory / (graph + '.txt')), '-k', str(k), '-time', '60',
                       '-mem', '2500', '-quiet']
                result = subprocess.run(cmd, env=dict(os.environ, LGR_KDN=mode),
                                        capture_output=True, text=True, check=True, timeout=90)
                fields = dict(re.findall(r'^(OUT|ANS|CPU_TIME|GV):(.+)$', result.stdout, re.M))
                answer = fields.get('ANS', '')
                if fields['OUT'] == 'accept':
                    answers.add(int(answer))
                out.writerow([graph, k, mode, fields['OUT'], answer,
                              fields['CPU_TIME'], rss.read_text().strip(), fields.get('GV', '')])
                sys.stdout.flush()
            if len(answers) > 1:
                raise RuntimeError(f'answer mismatch on {graph}, k={k}')


if __name__ == '__main__':
    compare(pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'instance/DIMACS')
