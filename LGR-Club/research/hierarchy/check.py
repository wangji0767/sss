"""Run the existing exact and rollback checks with the hierarchy enabled."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'tests'))
import check_kdn_solver
import check_large_k_solver


def wrapper(folder, solver, depth):
    path = folder/(solver.name+str(depth))
    path.write_text(f'#!/bin/sh\nexec {shlex.quote(str(solver))} "$@" -anchor-depth {depth}\n')
    path.chmod(0o700)
    return path


if __name__ == '__main__':
    subprocess.run(['make','no-power'],cwd=root,check=True)
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        driver=folder/'driver'
        subprocess.run(['g++','-std=c++17','-O2','-march=native','-DLGR_NO_POWER',
                        root/'tests/node_policy_driver.cpp','-o',driver],check=True)
        for depth in [1,2]:
            print('depth',depth,flush=True)
            solver=wrapper(folder,root/'build/bin/mkcb-no-power',depth)
            check_kdn_solver.SOLVER=check_large_k_solver.SOLVER=solver
            check_kdn_solver.main()
            check_large_k_solver.main()
            subprocess.run([sys.executable,root/'tests/check_node_policy.py'],
                           env=dict(os.environ,NODE_POLICY_SOLVER=str(wrapper(folder,driver,depth))),
                           check=True)
