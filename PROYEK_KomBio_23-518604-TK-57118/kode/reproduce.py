"""One command for every number and figure:  python kode/reproduce.py

The story:
  1. dynamics.py       When can one neuron rest, and when does it fire?
  2. population.py     Can a control population with a rescaled input predict the Tg group?
  3. sensitivity.py    Which parameters matter most?
  4. xppaut_batch.py   Does another program give the same answer? (needs XPPAUT)
  5. figures.py        Draw all results.

Options: --quick skips step 1 (about 5 minutes); --gui also redraws the XPPAUT windows."""
import subprocess, sys, shutil
from pathlib import Path
B = Path(__file__).resolve().parent
S = [] if '--quick' in sys.argv else [('dynamics.py', 'equilibria, stability, bifurcations')]
S += [('population.py', 'predict the Tg group'), ('sensitivity.py', 'sensitivity analysis')]
if shutil.which('xppaut'):
    if '--gui' in sys.argv: subprocess.run(['bash', str(B/'xppaut'/'run_gui.sh'), '.'], check=True)
    S.append(('xppaut_batch.py', 'cross-check with XPPAUT'))
else: print('XPPAUT not found, so the stored XPPAUT results are used.')
for f, d in S+[('figures.py', 'draw figures'), ('figures_en.py', 'draw figures, English edition')]:
    print(f'== {f}: {d}', flush=True); subprocess.run([sys.executable, str(B/f)], check=True)
