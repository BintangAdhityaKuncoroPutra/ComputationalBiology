"""Step 3. Which parameters matter most?
Local and global sensitivity of the onset drive; (J, phi) and (J, V3) spike-count maps."""
import numpy as np
from scipy.stats import sobol_indices, uniform
from common import save, Timer
from model import *

NAMES = ['gL', 'gCa', 'gK', 'EL', 'V1', 'V2', 'V3', 'V4', 'phi', 'C']
# +-10 % for conductances, slopes, rate and capacitance; +-2 mV for reversal and half-activation voltages
SPAN = {n: (('abs', 2.) if n in ('EL', 'V1', 'V3') else ('rel', .1)) for n in NAMES}


def bounds(p):
    return [(p[n]-SPAN[n][1], p[n]+SPAN[n][1]) if SPAN[n][0] == 'abs' else (p[n]*(1-SPAN[n][1]), p[n]*(1+SPAN[n][1])) for n in NAMES]


def onset(X, p0):
    """Drive at which the resting branch first loses stability (trace zero or fold). X: (10, N)."""
    V = np.arange(-70, 15, .1)[:, None]; out = []
    for c in np.array_split(np.arange(X.shape[1]), max(1, X.shape[1]//4000)):
        p = dict(p0, **{n: X[i, c][None, :] for i, n in enumerate(NAMES)})
        T, D = trdet(V, p); I = F(V, p)
        def first(y):                                  # first upward zero of y, linear interpolation of J
            s = (y[:-1] < 0) & (y[1:] >= 0); k = s.argmax(0); j = np.arange(y.shape[1])
            f = -y[k, j]/(y[k+1, j]-y[k, j])
            return np.where(s.any(0), I[k, j]+f*(I[k+1, j]-I[k, j]), np.inf), np.where(s.any(0), k+f, np.inf)
        (jt, kt), (jd, kd) = first(T), first(-D)       # whichever comes first along the branch, not in J
        out.append(np.where(kt < kd, jt, jd))
    return np.concatenate(out)


def main():
    S = [['set', 'parameter', 'S1', 'S1_lo', 'S1_hi', 'ST', 'ST_lo', 'ST_hi']]
    L = [['set', 'parameter', 'J_low', 'J_high', 'J_reference']]
    U = [['set', 'n', 'nonfinite', 'p2.5', 'median', 'p97.5']]
    for name, p in SETS.items():
        b = bounds(p); ref = np.array([[p[n]] for n in NAMES])
        for i, n in enumerate(NAMES):
            X = np.repeat(ref, 2, 1).astype(float); X[i] = b[i]
            L.append([name, n, *onset(X, p), onset(ref.astype(float), p)[0]])
        bad = []
        def func(x):
            y = onset(x.reshape(len(NAMES), -1), p); bad.append(int(np.sum(~np.isfinite(y))))
            return np.where(np.isfinite(y), y, np.nanmedian(y[np.isfinite(y)])).reshape(x.shape[1:])
        r = sobol_indices(func=func, n=4096, dists=[uniform(lo, hi-lo) for lo, hi in b], rng=np.random.default_rng(7))
        np.random.seed(7)                               # scipy draws the bootstrap from the global state
        ci = r.bootstrap(confidence_level=.95, n_resamples=500)
        for i, n in enumerate(NAMES):
            S.append([name, n, r.first_order[i], ci.first_order.confidence_interval.low[i], ci.first_order.confidence_interval.high[i],
                      r.total_order[i], ci.total_order.confidence_interval.low[i], ci.total_order.confidence_interval.high[i]])
        X = np.random.default_rng(3).uniform([q[0] for q in b], [q[1] for q in b], (20000, len(b))).T
        y = onset(X, p); U.append([name, 20000, int(np.sum(~np.isfinite(y))), *np.percentile(y[np.isfinite(y)], [2.5, 50, 97.5])])
        print(name, 'nonfinite in Sobol design', sum(bad), U[-1])
    save('sobol', S); save('local_sensitivity', L); save('onset_uncertainty', U)
    for r in S[1:]: print(r[0], r[1], 'S1 %.3f ST %.3f' % (r[2], r[5]))
    for r in L[1:]: print(r)

    # two-parameter maps
    for tag, name, key, ys, Jm in (('phi_II', 'II', 'phi', np.linspace(.01, .12, 111), 260), ('V3', 'I', 'V3', np.linspace(-6, 16, 111), 200)):
        J = np.linspace(0, Jm, 131); p = SETS[name]
        JJ, YY = np.meshgrid(J, ys); q = dict(p, **{key: YY})
        v0 = []
        for y in ys:                                    # resting state for each value of the second parameter
            r = dict(p, **{key: y}); v = min(equilibria(0., r)); v0.append((v, gates(v, r)[1]))
        v0 = np.array(v0)
        N = spike_count(JJ, q, start=(v0[:, :1]*np.ones_like(JJ), v0[:, 1:]*np.ones_like(JJ)))
        np.savez_compressed(OUT/f'map_{tag}.npz', J=J, y=ys, N=N)
        loci = [['kind', 'J', key]]
        for y in ys:
            r = dict(p, **{key: y})
            loci += [['hopf', F(v, r), y] for v in hopf_points(r)]+[['fold', F(v, r), y] for v in fold_points(r)]
        save(f'loci_{tag}', loci)


if __name__ == '__main__':
    from common import OUT
    with Timer('sensitivity'): main()
