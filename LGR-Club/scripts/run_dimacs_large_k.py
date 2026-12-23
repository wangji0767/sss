#!/usr/bin/env python3
"""Pinned single-core paired DIMACS runs for the k=5,6 lower-bound heuristic."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import queue
import re
import shutil
import subprocess
import threading
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def field(output, name):
    hits = re.findall(r'^' + re.escape(name) + r':([^\n]*)', output, re.M)
    return hits[-1].strip() if hits else ''


def kv(output, name):
    return dict(x.split('=', 1) for x in field(output, name).split(',') if '=' in x)


def write_csv(path, rows):
    if not rows:
        return
    tmp = path.with_suffix('.tmp')
    with tmp.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def reports(out, records, expected):
    flat = []
    for r in sorted(records, key=lambda r: (r['graph'], r['k'], r['method'])):
        flat.append({**{key: r[key] for key in ['graph', 'k', 'method', 'outcome', 'answer', 'seconds', 'cpu_seconds', 'observed_seconds', 'exit_code', 'core']},
                     **{'lb_' + key: r['lower_bound'].get(key, '') for key in ['before', 'after', 'seeds', 'inserted', 'time', 'budget_exhausted']}})
    write_csv(out / 'results.csv', flat)
    paired = {}
    for r in records:
        paired.setdefault((r['graph'], r['k']), {})[r['method']] = r
    summary = {'completed': len(records), 'expected': expected, 'finished': len(records) == expected, 'by_k': {}, 'answer_mismatches': []}
    for k in (5, 6):
        groups = [p for (_, kk), p in paired.items() if kk == k and len(p) == 2]
        common = [p for p in groups if all(r['outcome'] == 'accept' for r in p.values())]
        summary['by_k'][str(k)] = {'complete_pairs': len(groups), 'common_solved': len(common), 'methods': {}}
        for method in ('baseline', 'enhanced'):
            batch = [r for r in records if r['k'] == k and r['method'] == method]
            summary['by_k'][str(k)]['methods'][method] = {
                'completed': len(batch), 'solved': sum(r['outcome'] == 'accept' for r in batch),
                'timeouts': sum('timeout' in r['outcome'] or r['outcome'] == 'time_out' for r in batch),
                'errors': sum(r['outcome'] not in ('accept', 'time_out', 'external_timeout', 'mem_out') for r in batch),
                'common_solved_total_seconds': sum(float(p[method]['seconds']) for p in common),
                'initial_bound_improvements': sum(int(r['lower_bound'].get('after', 0)) > int(r['lower_bound'].get('before', 0)) for r in batch),
            }
        for p in common:
            if p['baseline']['answer'] != p['enhanced']['answer']:
                summary['answer_mismatches'].append({'graph': p['baseline']['graph'], 'k': k, 'baseline': p['baseline']['answer'], 'enhanced': p['enhanced']['answer']})
    tmp = out / 'summary.tmp'
    tmp.write_text(json.dumps(summary, indent=2) + '\n')
    tmp.replace(out / 'summary.json')
    (out / 'README_zh.md').write_text(
        '# DIMACS k=5,6 新下界对照实验\n\n'
        f'完成 {len(records)}/{expected} 项。22 张图，每图 k=5,6，新下界开启/关闭。\n'
        '20 个绑定 CPU 的单线程进程；每项限时 1000 秒，内存上限 4096 MB。\n'
        '使用冻结的发布版求解器、完整规约，不使用 k=2,3,4 的学习模型。\n'
        'enhanced 的下界预算 1 秒；baseline 为 0；其余参数一致。\n'
        'results.csv 为逐项结果，summary.json 为汇总，logs/ 为完整输出。\n'
        '下界未执行（例如初始界已等于顶点数）时，lb_* 为空。\n'
        '共同成功实例总耗时仅在配对完成后统计；不把尚未完成的运行算作失败。\n')
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--graphs', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out / 'logs').mkdir(exist_ok=True)
    root = Path(__file__).resolve().parents[1]
    binary = out / 'mkcb_snapshot'
    protocol_path = out / 'protocol.json'
    graphs = sorted(args.graphs.glob('*.txt'))
    assert len(graphs) == 22, len(graphs)
    # Pick distinct physical cores where Linux exports topology information.
    cores = []
    physical = set()
    for core in sorted(os.sched_getaffinity(0)):
        topo = Path(f'/sys/devices/system/cpu/cpu{core}/topology')
        key = ((topo / 'physical_package_id').read_text().strip(), (topo / 'core_id').read_text().strip())
        if key not in physical:
            physical.add(key)
            cores.append(core)
        if len(cores) == 20:
            break
    assert len(cores) == 20
    if not protocol_path.exists():
        shutil.copy2(root / 'build/bin/mkcb', binary)
        (out / 'source_snapshot').mkdir(exist_ok=True)
        for path in (root / 'src').iterdir():
            if path.is_file():
                shutil.copy2(path, out / 'source_snapshot' / path.name)
        protocol = {'graphs': [{'name': p.name, 'path': str(p), 'sha256': sha(p)} for p in graphs],
                    'k': [5, 6], 'methods': {'baseline': 0, 'enhanced': 1}, 'workers': 20,
                    'cores': cores, 'time_limit_seconds': 1000, 'memory_mb': 4096,
                    'solver_sha256': sha(binary), 'started_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                    'reduction': 'full', 'jobs': 88}
        protocol_path.write_text(json.dumps(protocol, indent=2) + '\n')
    else:
        protocol = json.loads(protocol_path.read_text())
        assert sha(binary) == protocol['solver_sha256']
        for p in graphs:
            assert sha(p) == next(g['sha256'] for g in protocol['graphs'] if g['name'] == p.name)
    records = []
    done = out / 'completed.jsonl'
    if done.exists():
        records = [json.loads(line) for line in done.read_text().splitlines() if line.strip()]
    keys = {(r['graph'], r['k'], r['method']) for r in records}
    jobs = [(p, k, method, budget) for p in graphs for k in (5, 6)
            for method, budget in [('baseline', 0), ('enhanced', 1)]
            if (p.name, k, method) not in keys]
    core_pool = queue.Queue()
    for core in cores:
        core_pool.put(core)
    def execute(job):
        p, k, method, budget = job
        core = core_pool.get()
        command = ['taskset', '-c', str(core), str(binary), str(p), '-k', str(k), '-time', '1000', '-reduction-time', '1000', '-mem', '4096', '-reduction', 'full', '-large-k-lb-time', str(budget)]
        start = time.monotonic()
        try:
            env = {**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}
            try:
                run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1060, env=env)
                output, code = run.stdout, run.returncode
            except subprocess.TimeoutExpired as exc:
                output = exc.stdout or b''
                if isinstance(output, bytes): output = output.decode(errors='replace')
                code = 124
            log = out / 'logs' / f'{p.stem}_k{k}_{method}.log'
            log.write_text(output)
            return {'graph': p.name, 'k': k, 'method': method, 'core': core, 'exit_code': code,
                    'outcome': field(output, 'OUT') or ('external_timeout' if code == 124 else 'error'),
                    'answer': field(output, 'ANS'), 'seconds': field(output, 'TIME'), 'cpu_seconds': field(output, 'CPU_TIME'),
                    'observed_seconds': round(time.monotonic() - start, 6), 'lower_bound': kv(output, 'LARGEKLB'),
                    'critical': kv(output, 'CRITICAL'), 'command': command, 'log': str(log.relative_to(out))}
        finally:
            core_pool.put(core)
    reports(out, records, 88)
    with concurrent.futures.ThreadPoolExecutor(max_workers=20) as pool:
        futures = [pool.submit(execute, job) for job in jobs]
        for future in concurrent.futures.as_completed(futures):
            record = future.result()
            with done.open('a') as stream:
                stream.write(json.dumps(record) + '\n')
                stream.flush()
                os.fsync(stream.fileno())
            records.append(record)
            reports(out, records, 88)
            print(f"{len(records)}/88 {record['graph']} k={record['k']} {record['method']} {record['outcome']} ans={record['answer']} time={record['seconds']}", flush=True)
    print(json.dumps(reports(out, records, 88), indent=2), flush=True)


if __name__ == '__main__':
    main()
