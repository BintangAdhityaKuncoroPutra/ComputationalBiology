"""Morris-Lecar model, equilibria, stability and 500 ms spike counts.

Units: V in mV, t in ms, J in uA/cm^2, conductances in mS/cm^2, C in uF/cm^2.
Every function accepts NumPy arrays.
"""
import numpy as np
from scipy.optimize import brentq

BASE = dict(C=20., gL=2., gK=8., EL=-60., ECa=120., EK=-84., V1=-1.2, V2=18.)
CLASS2 = dict(BASE, gCa=4.4, V3=2., V4=30., phi=0.04)        # Hopf set
CLASS1 = dict(BASE, gCa=4.0, V3=12., V4=17.4, phi=1/15)      # saddle-node set
SETS = {'II': CLASS2, 'I': CLASS1}


def gates(V, p):
    """Steady-state openings of the Ca (m) and K (n) channels, and the K gate rate (L)."""
    m = .5*(1+np.tanh((V-p['V1'])/p['V2']))
    n = .5*(1+np.tanh((V-p['V3'])/p['V4']))
    L = p['phi']*np.cosh((V-p['V3'])/(2*p['V4']))
    return m, n, L


def rhs(V, w, J, p):
    """Right-hand sides dV/dt and dw/dt."""
    m, n, L = gates(V, p)
    dV = (J-p['gL']*(V-p['EL'])-p['gCa']*m*(V-p['ECa'])-p['gK']*w*(V-p['EK']))/p['C']
    return dV, L*(n-w)


def F(V, p):
    """Drive J that makes V an equilibrium (steady-state I-V curve)."""
    m, n, _ = gates(V, p)
    return p['gL']*(V-p['EL'])+p['gCa']*m*(V-p['ECa'])+p['gK']*n*(V-p['EK'])


def jacobian(V, p):
    """Analytic Jacobian entries (a, b, c, d) at the equilibrium with voltage V."""
    m, n, L = gates(V, p)
    dm = 2*m*(1-m)/p['V2']
    dn = 2*n*(1-n)/p['V4']
    a = -(p['gL']+p['gCa']*(m+dm*(V-p['ECa']))+p['gK']*n)/p['C']
    b = -p['gK']*(V-p['EK'])/p['C']
    return a, b, L*dn, -L


def trdet(V, p):
    """Trace and determinant of the Jacobian."""
    a, b, c, d = jacobian(V, p)
    return a+d, a*d-b*c


def eig(V, p):
    """Both eigenvalues from trace and determinant."""
    T, D = trdet(V, p)
    s = np.sqrt((T*T-4*D).astype(complex) if np.ndim(T) else complex(T*T-4*D))
    return (T+s)/2, (T-s)/2


def numeric_jacobian(V, p, h=(1e-4, 1e-6)):
    """Finite-difference Jacobian, used to check the analytic one."""
    w = gates(V, p)[1]
    J = F(V, p)
    c1 = (np.array(rhs(V+h[0], w, J, p))-np.array(rhs(V-h[0], w, J, p)))/(2*h[0])
    c2 = (np.array(rhs(V, w+h[1], J, p))-np.array(rhs(V, w-h[1], J, p)))/(2*h[1])
    return np.column_stack([c1, c2])


GRID = np.linspace(-83.9, 60, 28781)     # 0.005 mV


def roots(f, grid=GRID):
    """All roots of f: find sign changes on a grid, then refine with the Brent method."""
    y = f(grid)
    k = np.where(np.sign(y[:-1])*np.sign(y[1:]) < 0)[0]
    return [brentq(f, grid[i], grid[i+1], xtol=1e-12) for i in k]


def equilibria(J, p):
    """All equilibria for drive J."""
    return roots(lambda V: F(V, p)-J)


def hopf_points(p):
    """Hopf points: zero trace with positive determinant."""
    return [v for v in roots(lambda V: trdet(V, p)[0]) if trdet(v, p)[1] > 0]


def fold_points(p):
    """Saddle-node points: zero determinant."""
    return roots(lambda V: trdet(V, p)[1])


def classify(V, p):
    """Name of the equilibrium type."""
    T, D = trdet(V, p)
    if D < 0:
        return 'saddle'
    return ('stable ' if T < 0 else 'unstable ')+('focus' if T*T < 4*D else 'node')


def rk4(V, w, J, p, dt):
    """One fourth-order Runge-Kutta step."""
    a, b = rhs(V, w, J, p)
    c, d = rhs(V+dt/2*a, w+dt/2*b, J, p)
    e, f = rhs(V+dt/2*c, w+dt/2*d, J, p)
    g, h = rhs(V+dt*e, w+dt*f, J, p)
    return V+dt/6*(a+2*c+2*e+g), w+dt/6*(b+2*d+2*f+h)


def rest(p):
    """Resting state: the lowest equilibrium at J = 0."""
    v = min(equilibria(0., p))
    return v, gates(v, p)[1]


def spike_count(J, p, T=500., dt=.05, up=0., down=-15., start=None):
    """Number of upward crossings of 0 mV (re-armed below -15 mV) during a current step."""
    J = np.asarray(J, float)
    v0, w0 = start if start is not None else rest(p)
    shape = np.broadcast(J, *[np.asarray(x) for x in p.values()]).shape
    V, w = np.broadcast_to(v0, shape).astype(float), np.broadcast_to(w0, shape).astype(float)
    n, armed = np.zeros(shape, int), np.ones(shape, bool)
    for _ in range(int(round(T/dt))):
        V, w = rk4(V, w, J, p, dt)
        hit = armed & (V > up)
        n += hit
        armed = np.where(hit, False, armed | (V < down))
    return n


def cycle(J, p, reverse=False, start=None, T=6000., dt=.05, keep=1500.):
    """Extremes and period of the attracting cycle (reverse=True: cycle attracting in reverse time)."""
    s = -1. if reverse else 1.
    V, w = start
    V, w = float(V), float(w)
    n, k = int(T/dt), int((T-keep)/dt)
    out = np.empty(n-k)
    for i in range(n):
        V, w = rk4(V, w, J, p, s*dt)
        if not np.isfinite(V) or abs(V) > 200:
            return np.nan, np.nan, np.nan
        if i >= k:
            out[i-k] = V
    if np.ptp(out) < .5:
        return np.nan, np.nan, np.nan
    mid = (out.max()+out.min())/2
    c = np.where((out[:-1] < mid) & (out[1:] >= mid))[0]
    t = c+(mid-out[c])/(out[c+1]-out[c])
    return out.min(), out.max(), (np.mean(np.diff(t))*dt if len(t) > 1 else np.nan)
