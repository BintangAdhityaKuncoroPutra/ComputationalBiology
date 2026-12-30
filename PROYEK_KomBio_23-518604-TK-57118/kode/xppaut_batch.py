"""Step 4. Does another program give the same answer?
Independent integration check: XPPAUT batch runs (RK4, dt 0.05 ms) against the Python counts."""
import subprocess, tempfile, pathlib, shutil, sys
import numpy as np
from common import save, ROOT
from model import SETS, spike_count, rest

if not shutil.which('xppaut'): sys.exit('xppaut not found; stored CSV kept')
R = [['set', 'J', 'spikes_xppaut', 'spikes_python', 'V500_xppaut', 'max_V_xppaut']]
with tempfile.TemporaryDirectory() as wd:
    for name, f, Js in (('II', 'class2.ode', [60, 80, 88, 89, 95, 110, 120, 150, 200, 230]), ('I', 'class1.ode', [30, 39, 41, 45, 50, 60, 80, 100, 115, 120])):
        src = (ROOT/'xppaut'/f).read_text(); v, w = rest(SETS[name])
        for J in Js:
            t = src.replace('par j=0', f'par j={J}').replace('total=800', 'total=500').split('\n')
            t = [f'init v={v:.8f},w={w:.10f}' if q.startswith('init') else q for q in t]
            (pathlib.Path(wd)/'a.ode').write_text('\n'.join(t))
            subprocess.run(['xppaut', 'a.ode', '-silent', '-outfile', 'o.dat'], cwd=wd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            V = np.loadtxt(pathlib.Path(wd)/'o.dat')[:, 1]; n, armed = 0, True
            for q in V:
                if armed and q > 0: n += 1; armed = False
                elif q < -15: armed = True
            R.append([name, J, n, int(spike_count(float(J), SETS[name])), V[-1], V.max()])
save('xppaut_check', R)
print('mismatches:', sum(r[2] != r[3] for r in R[1:]), 'of', len(R)-1)
for r in R: print(r)
