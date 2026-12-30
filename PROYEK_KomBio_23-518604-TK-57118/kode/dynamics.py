"""Step 1. When can one neuron rest, and when does it fire?
Equilibria, stability, bifurcations, cycles, verification. Writes CSV files to latex/hasil."""
import numpy as np
from scipy.integrate import solve_ivp
from common import save, Timer
from model import *


def local_cubic(v, p, h=.005):
    """Sign of the first Lyapunov coefficient from a cubic fit in rotation coordinates."""
    a, b, c, d = jacobian(v, p)
    A = np.array([[a, b], [c, d]]); om = np.sqrt(np.linalg.det(A)); J = F(v, p)
    e = np.array([10., 0.]); P = np.column_stack((e, A@e/om))
    xy = np.array([[x, y] for x in range(-2, 3) for y in range(-2, 3)])*h
    M = np.array([[x*x, x*y, y*y, x**3, x*x*y, x*y*y, y**3] for x, y in xy])
    z0 = np.array([v, gates(v, p)[1]])
    q = np.array([np.linalg.solve(P, np.array(rhs(*(z0+P@z), J, p))-A@P@z) for z in xy])
    f, g = np.linalg.lstsq(M, q, rcond=None)[0].T*[2, 1, 2, 6, 2, 2, 6]
    return (f[3]+f[5]+g[4]+g[6]+(f[1]*(f[0]+f[2])-g[1]*(g[0]+g[2])-f[0]*g[0]+f[2]*g[2])/om)/16


def cycle_branch(p, Js, reverse, seed):
    rows = []
    for J in Js:
        r = cycle(J, p, reverse, seed(J))
        if np.isfinite(r[0]):
            rows.append([J, *r])
    return rows


def last_with_cycle(p, lo, hi, seed, tol=.002):
    """Bisection for the drive where the stable cycle disappears (lo: no cycle, hi: cycle, or swapped)."""
    while abs(hi-lo) > tol:
        mid = (lo+hi)/2
        ok = np.isfinite(cycle(mid, p, False, seed(mid), T=9000.)[0])
        lo, hi = (lo, mid) if ok else (mid, hi)
    return hi


def main():
    E = [['set', 'J', 'V', 'w', 'trace', 'det', 'lambda1', 'lambda2', 'type']]
    for name, Js in (('II', [60, 90, 120, 230]), ('I', [30, 45, 100, 125])):
        p = SETS[name]
        for J in Js:
            for v in equilibria(J, p):
                T, D = trdet(v, p); l = eig(v, p)
                E.append([name, J, v, gates(v, p)[1], T, D, *[f'{z.real:.5f}{z.imag:+.5f}i' for z in l], classify(v, p)])
    save('equilibria', E)

    B = [['set', 'point', 'V', 'J', 'J_numeric_jacobian', 'omega_or_slope', 'dRe_dJ', 'l1']]
    for name, p in SETS.items():
        for v in fold_points(p):
            z = brentq(lambda q: np.linalg.det(numeric_jacobian(q, p)), v-.05, v+.05)
            B.append([name, 'fold', v, F(v, p), F(z, p), '', '', ''])
        for v in hopf_points(p):
            z = brentq(lambda q: np.trace(numeric_jacobian(q, p)), v-.05, v+.05)
            slope = (trdet(v+.001, p)[0]-trdet(v-.001, p)[0])/2/(F(v+.001, p)-F(v-.001, p))
            B.append([name, 'Hopf', v, F(v, p), F(z, p), np.sqrt(trdet(v, p)[1]), slope, local_cubic(v, p)])
    save('bifurcations', B)
    for r in B: print(r)

    # periodic orbits
    out = [['set', 'stability', 'J', 'Vmin', 'Vmax', 'period_ms']]
    near = lambda p, up=True: (lambda J: (lambda v: (v+.3, gates(v, p)[1]))(max(equilibria(J, p))))
    far = lambda J: (-20., .0)
    p2, p1 = CLASS2, CLASS1
    h2, h1 = [F(v, p2) for v in hopf_points(p2)], [F(v, p1) for v in hopf_points(p1)]
    lp = [last_with_cycle(p2, 80., 100., far), last_with_cycle(p2, 230., 200., far), last_with_cycle(p1, 130., 105., far)]
    fold1 = F(fold_points(p1)[0], p1)
    save('cycle_folds', [['set', 'event', 'J'], ['II', 'lower fold of cycles', lp[0]], ['II', 'upper fold of cycles', lp[1]],
                         ['I', 'upper fold of cycles', lp[2]], ['I', 'SNIC (equilibrium fold)', fold1]])
    print('cycle folds', lp, 'SNIC', fold1)
    J2 = np.r_[np.linspace(lp[0]+.01, lp[0]+3, 7), np.linspace(lp[0]+5, lp[1]-5, 28), np.linspace(lp[1]-3, lp[1]-.01, 7)]
    J1 = np.r_[fold1+np.geomspace(.01, 3, 9), np.linspace(fold1+5, lp[2]-3, 20), np.linspace(lp[2]-2, lp[2]-.01, 6)]
    U2 = np.r_[np.linspace(lp[0]+.02, h2[0]-.05, 14)], np.r_[np.linspace(h2[1]+.05, lp[1]-.02, 14)]
    U1 = np.linspace(h1[0]+.05, lp[2]-.02, 16)
    for n, s, Js, rev, seed in (('II', 'stable', J2, False, far), ('II', 'unstable', U2[0], True, near(p2)), ('II', 'unstable', U2[1], True, near(p2)),
                                ('I', 'stable', J1, False, far), ('I', 'unstable', U1, True, near(p1))):
        out += [[n, s, *r] for r in cycle_branch(SETS[n], Js, rev, seed)]
    save('cycles', out)

    # solver verification
    R = [['set', 'J', 'method', 'max_step_ms', 'rtol', 'swing_mV', 'period_ms', 'spikes_500ms']]
    for name, J in (('II', 120.), ('I', 60.)):
        p = SETS[name]
        for method, h, tol in (('RK45', .5, 1e-6), ('RK45', .25, 1e-8), ('RK45', .125, 1e-10), ('LSODA', .25, 1e-10), ('Radau', .25, 1e-9)):
            up = lambda t, y, *a: y[0]; up.direction = 1
            s = solve_ivp(lambda t, y: rhs(y[0], y[1], J, p), (0, 1500), rest(p), method=method, rtol=tol, atol=[tol*.1, tol*1e-3],
                          max_step=h, events=up, dense_output=True)
            tt = np.arange(800, 1500, .01); V = s.sol(tt)[0]; ev = s.t_events[0]
            R.append([name, J, method, h, tol, np.ptp(V), np.mean(np.diff(ev[ev > 800])), int(np.sum(ev < 500))])
        for dt in (.2, .1, .05, .025):
            R.append([name, J, 'RK4 fixed', dt, '', '', '', int(spike_count(J, p, dt=dt))])
    save('convergence', R)
    for r in R: print(r)
    # RK4 step dependence of whole count curve
    Js = np.arange(0, 260, .5)
    for name, p in SETS.items():
        c = [spike_count(Js, p, dt=d) for d in (.05, .025)]
        print(name, 'count curve: drives whose count changes when dt is halved', int(np.sum(c[0] != c[1])), 'of', len(Js))


if __name__ == '__main__':
    with Timer('dynamics'): main()
