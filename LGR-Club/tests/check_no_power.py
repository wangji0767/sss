"""Check both reductions and forced search with the streaming bound."""
import os
import subprocess
import sys
from pathlib import Path
import check_kdn_solver
import check_large_k_solver

root = Path(__file__).resolve().parents[1]
binary = root / 'build/bin/mkcb-no-power'
driver = root / 'build/bin/node_policy_no_power'
index = root / 'build/bin/index_no_power'
subprocess.run(['make', 'no-power'], cwd=root, check=True)
for src, target in [('search_index', index), ('node_policy_driver', driver)]:
    subprocess.run(['g++', '-std=c++17', '-O2', '-march=native', '-DLGR_NO_POWER',
                    root / f'tests/{src}.cpp', '-o', target], check=True)
subprocess.run([index], check=True)
check_kdn_solver.SOLVER = check_large_k_solver.SOLVER = binary
check_kdn_solver.main()
check_large_k_solver.main()
subprocess.run([sys.executable, root / 'tests/check_node_policy.py'],
               env=dict(os.environ, NODE_POLICY_SOLVER=str(driver)), check=True)
