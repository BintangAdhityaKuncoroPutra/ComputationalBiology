"""Step 2. Can a control population with a rescaled input predict the Tg group?
Heterogeneous populations: fit controls, predict transgenic groups under fixed input-gain hypotheses."""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm
from scipy.special import ndtr
from common import save, load, ROOT, Timer
from model import SETS, spike_count

Q = norm.ppf((np.arange(400)+.5)/400)          # quantiles of the standard normal
JT = np.arange(0, 1500.01, .25)


def tables():
    """Spike count per 500 ms step against the dimensionless drive x, for unit-gain neurons."""
    t = {k: spike_count(JT, p).astype(float) for k, p in SETS.items()}
    tau, T = 10., 500.                          # leaky integrator with the Morris-Lecar C/gL = 10 ms
    x = JT/100.
    with np.errstate(divide='ignore', invalid='ignore'):
        t['LIF'] = np.where(x > 1, np.floor(T/(tau*np.log(x/(x-1)))), 0.)
    return t


class Pop:
    """Mean count E[N(I g exp(s Z))]. theta = (ln g, s)."""
    def __init__(self, table, scale=1.): self.t, self.scale = table, scale
    def __call__(self, I, th, ratio=1.):
        x = np.asarray(I, float)[:, None]*np.exp(th[0]+abs(th[1])*Q)*ratio
        return np.interp(x, JT, self.t).mean(1)
    grid = [(a, s) for a in np.arange(-3, 3.01, .25) for s in (.1, .25, .4, .6, .8, 1.)]


class Ramp:
    """Threshold-linear reference curve. theta = (I0, slope); no dynamics."""
    def __call__(self, I, th, ratio=1.): return np.maximum(0, th[1]*(np.asarray(I, float)*ratio-th[0]))
    grid = [(a, s) for a in (20, 35, 50, 65) for s in (.01, .03, .05, .07)]


def fit(m, I, y):
    f = lambda th: np.sum((m(I, th)-y)**2)
    g = sorted(m.grid, key=f)[:3]
    r = min((minimize(f, q, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-8, maxiter=600)) for q in g), key=lambda r: r.fun)
    return r.x


def free_ratio(m, th, I, y):
    c = np.exp(np.linspace(np.log(.6), np.log(2.5), 381))
    e = [np.sum((m(I, th, r)-y)**2) for r in c]
    return c[int(np.argmin(e))]


rmse = lambda a, b: float(np.sqrt(np.mean((np.asarray(a)-np.asarray(b))**2)))


def ratios(c, t):
    """Input-gain ratio Tg/control predicted from Table 1. c, t = (rest, threshold, Rin, rheobase)."""
    P = lambda g: (g[1]-g[0])/g[2]
    return dict(none=1., resistance=t[2]/c[2], passive=P(c)/P(t), rheobase=c[3]/t[3])


def read():
    fi = load(ROOT/'data'/'fi_curves.csv'); t1 = load(ROOT/'data'/'table1.csv')
    D = {}
    for s, key in (('Wayman 2016', 'W'), ('Khodr 2016', 'K')):
        g = lambda grp, use: np.array([[float(r['current_pA']), float(r['spikes_per_500ms']),
              float(r['sem']) if r['sem'] != 'NA' else np.nan, float(r['digit_unc'])]
              for r in fi if r['study'] == s and r['group'] == grp and r['use'] == use]).reshape(-1, 4)
        tb = {r['group']: r for r in t1 if r['study'] == key}
        cols = ('rest', 'threshold', 'Rin', 'rheo'); unit = dict(rest='mV', threshold='mV', Rin='MOhm', rheo='pA')
        val = {k: [float(tb[k][f'{c}_{unit[c]}']) for c in cols] for k in tb}
        err = {k: [float(tb[k][f'{c}_err']) for c in cols] for k in tb}
        D[key] = dict(fit=g('control', 'fit'), test=g('Tg', 'test'), xc=g('control', 'extrapolate'), xt=g('Tg', 'extrapolate'), val=val, err=err)
    return D


def main(nboot=1000):
    T = tables(); D = read()
    M = {'ML class II': Pop(T['II']), 'ML class I': Pop(T['I']), 'LIF': Pop(T['LIF']), 'Threshold-linear': Ramp()}
    save('count_tables', [['J', 'II', 'I']]+[[j, a, b] for j, a, b in zip(JT, T['II'], T['I']) if j <= 300])
    R = [['study', 'model', 'theta1', 'theta2', 'rmse_control', 'hypothesis', 'ratio', 'rmse_Tg', 'bias_Tg', 'skill_vs_none']]
    C = [['study', 'model', 'hypothesis', 'current_pA', 'prediction']]
    X = [['study', 'model', 'group', 'hypothesis', 'current_pA', 'observed', 'predicted']]
    TH = {}
    for k, d in D.items():
        rt = ratios(d['val']['control'], d['val']['Tg'])
        for name, m in M.items():
            th = fit(m, d['fit'][:, 0], d['fit'][:, 1]); TH[k, name] = th
            rc = rmse(m(d['fit'][:, 0], th), d['fit'][:, 1])
            I, y = d['test'][:, 0], d['test'][:, 1]
            h = dict(rt, refit=free_ratio(m, th, I, y)); base = rmse(m(I, th), y)
            for hn, r in h.items():
                e = rmse(m(I, th, r), y)
                R.append([k, name, th[0], th[1], rc, hn, r, e, float(np.mean(m(I, th, r)-y)), 1-e/base])
                fine = np.linspace(0, 300 if k == 'K' else 110, 111)
                C += [[k, name, hn, a, b] for a, b in zip(fine, m(fine, th, r))]
            for grp, arr, hn in (('control', d['xc'], 'none'), ('Tg', d['xt'], 'passive'), ('Tg', d['xt'], 'refit')):
                if len(arr):
                    X += [[k, name, grp, hn, a, b, c] for a, b, c in zip(arr[:, 0], arr[:, 1], m(arr[:, 0], th, h[hn]))]
    save('hypotheses', R); save('prediction_curves', C); save('extrapolation', X)
    for r in R: print([round(q, 3) if isinstance(q, float) else q for q in r])

    # cross-study transfer: control of one study predicts control of the other
    S = [['from', 'to', 'model', 'ratio_passive', 'rmse_none', 'rmse_passive']]
    for a, b in (('W', 'K'), ('K', 'W')):
        P = lambda q: (q[1]-q[0])/q[2]
        r = P(D[a]['val']['control'])/P(D[b]['val']['control'])
        for name, m in M.items():
            I, y = D[b]['fit'][:, 0], D[b]['fit'][:, 1]
            S.append([a, b, name, r, rmse(m(I, TH[a, name]), y), rmse(m(I, TH[a, name], r), y)])
    save('cross_study', S)
    for r in S: print(r)

    # parametric bootstrap. Wayman: published SEM. Khodr: SEM hidden by symbols, so digitisation error only.
    rng = np.random.default_rng(20261229)
    B = [['study', 'model', 'draw', 'ratio_refit', 'ratio_resistance', 'ratio_passive', 'rmse_none', 'rmse_resistance', 'rmse_passive']]
    for k, d in D.items():
        sd = lambda a: np.where(np.isfinite(a[:, 2]), np.hypot(a[:, 2], a[:, 3]), a[:, 3]) if k == 'W' else a[:, 3]
        for i in range(nboot):
            yc = np.maximum(0, d['fit'][:, 1]+rng.normal(size=len(d['fit']))*sd(d['fit']))
            yt = np.maximum(0, d['test'][:, 1]+rng.normal(size=len(d['test']))*sd(d['test']))
            v = {g: np.array(d['val'][g])+rng.normal(size=4)*np.array(d['err'][g]) for g in ('control', 'Tg')}
            rt = ratios(v['control'], v['Tg'])
            for name in ('ML class II', 'ML class I'):
                m = M[name]; th = quick(m, TH[k, name], d['fit'][:, 0], yc); I = d['test'][:, 0]
                B.append([k, name, i, free_ratio(m, th, I, yt), rt['resistance'], rt['passive'],
                          rmse(m(I, th), yt), rmse(m(I, th, rt['resistance']), yt), rmse(m(I, th, rt['passive']), yt)])
    save('bootstrap', B)
    A = np.array([r[3:] for r in B[1:]], float); key = np.array([r[0]+r[1] for r in B[1:]])
    G = [['study', 'model', 'quantity', 'median', 'lo95', 'hi95']]
    for k in D:
        for name in ('ML class II', 'ML class I'):
            q = A[key == k+name]
            for lab, z in (('refit ratio', q[:, 0]), ('resistance ratio', q[:, 1]), ('passive ratio', q[:, 2]),
                           ('passive/refit', q[:, 2]/q[:, 0]), ('resistance/refit', q[:, 1]/q[:, 0]),
                           ('rmse none-passive', q[:, 3]-q[:, 5]), ('rmse none-resistance', q[:, 3]-q[:, 4]), ('P(passive beats none)', q[:, 5] < q[:, 3])):
                lo, md, hi = np.percentile(z, [2.5, 50, 97.5]) if z.dtype != bool else (np.nan, z.mean(), np.nan)
                G.append([k, name, lab, md, lo, hi]); print(G[-1])
    save('bootstrap_summary', G)
    # error surface around the control fit
    H = [['study', 'model', 'gain', 'sigma', 'rmse_control']]
    for k in D:
        for name in ('ML class II', 'ML class I'):
            th = TH[k, name]
            for a in th[0]+np.linspace(-.6, .6, 41):
                for s in np.linspace(.02, 1.2, 41):
                    H.append([k, name, np.exp(a), s, rmse(M[name](D[k]['fit'][:, 0], (a, s)), D[k]['fit'][:, 1])])
    save('error_surface', H)


def quick(m, th0, I, y):
    f = lambda th: np.sum((m(I, th)-y)**2)
    st = [(th0[0]+a, max(.05, abs(th0[1])*b)) for a in (-.25, 0, .25) for b in (.6, 1, 1.5)]
    g = min(st, key=f)
    return minimize(f, g, method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6, maxiter=200)).x


if __name__ == '__main__':
    with Timer('population'): main()
