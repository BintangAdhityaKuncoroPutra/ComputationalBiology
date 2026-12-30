"""Step 5. Draw every figure (vector PDF) from latex/hasil/*.csv, data/*.csv and xppaut/*.
Axis labels are in Indonesian because the paper is written in Indonesian."""
import numpy as np
import matplotlib as mpl
import locale
locale._override_localeconv = {'decimal_point': ','}      # decimal comma on the axes
mpl.use('Agg')
import matplotlib.pyplot as plt
from common import FIG, OUT, ROOT, load, Timer
from model import *

BLUE, RED, GOLD, GREY, GREEN, PURPLE = '#1f5f8b', '#c1441e', '#b07d12', '#8c979f', '#2c7a57', '#6d4c9f'
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.titlesize': 7.8, 'axes.labelsize': 7.5, 'legend.fontsize': 6.5,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': .7, 'lines.linewidth': 1.3, 'legend.frameon': False, 'axes.formatter.use_locale': True, 'axes.formatter.use_mathtext': True, 'savefig.bbox': 'tight', 'savefig.pad_inches': .02})
num = lambda rows, k: np.array([float(r[k]) if r[k] not in ('', 'NA', 'nan') else np.nan for r in rows])
sel = lambda rows, **q: [r for r in rows if all(r[a] == b for a, b in q.items())]
JL = r'Arus masukan $J$ ($\mu$A/cm$^2$)'
STUDY = {'W': 'Wayman 2016', 'K': 'Khodr 2016'}


def out(name):
    plt.savefig(FIG/(name+'.pdf')); plt.close()


def tag(ax, s, x=-.06, y=1.03):
    ax.text(x, y, s, transform=ax.transAxes, fontweight='bold', fontsize=9, ha='right', va='bottom')


def overview():
    import fig1; fig1.draw()                               # Fig. 1 has its own file


def data_fig():
    fi = load(ROOT/'data'/'fi_curves.csv'); t1 = load(ROOT/'data'/'table1.csv')
    f, ax = plt.subplots(1, 4, figsize=(7.1, 1.95), gridspec_kw=dict(width_ratios=[1.1, 1.1, 1, 1], wspace=.55))
    for a, s, l in zip(ax, ('Wayman 2016', 'Khodr 2016'), 'ab'):
        for g, c, m in (('control', BLUE, 'o'), ('Tg', RED, 's')):
            r = [q for q in fi if q['study'] == s and q['group'] == g and q['spikes_per_500ms'] != 'NA']
            e = np.nan_to_num(num(r, 'sem')); a.errorbar(num(r, 'current_pA'), num(r, 'spikes_per_500ms'), e, color=c, marker=m, ms=3.5, capsize=2, lw=1, label='Tg' if g == 'Tg' else 'Kontrol')
        a.set(xlabel='Arus (pA)', ylabel='Spike per 500 ms', title=s); a.legend(loc='upper left'); tag(a, l)
    ax[1].axvspan(212, 312, color=GREY, alpha=.15, lw=0); ax[1].text(262, .35, 'ekstrapolasi', fontsize=5, ha='center', color='#555555')
    a = ax[2]; tag(a, 'c'); lab = ['W ktrl', 'W Tg', 'K ktrl', 'K Tg']; o = [2, 3, 0, 1]
    for i, k in enumerate(o):
        r = t1[k]; c = RED if r['group'] == 'Tg' else BLUE; lo, hi = float(r['rest_mV']), float(r['threshold_mV'])
        a.plot([i, i], [lo, hi], color=c, lw=5, alpha=.35, solid_capstyle='butt'); a.errorbar([i, i], [lo, hi], [float(r['rest_err']), float(r['threshold_err'])], fmt='_', color=c, ms=9, capsize=0)
        a.text(i, hi+2.2, f'{hi-lo:.1f}'.replace('.', ','), ha='center', fontsize=6.3)
    a.set_xticks(range(4), lab, rotation=35, ha='right'); a.set(ylabel='Istirahat ke ambang (mV)', xlim=(-.75, 3.5), ylim=(-74, -34), title='Jarak tegangan')
    a = ax[3]; tag(a, 'd')
    for i, k in enumerate(o):
        r = t1[k]; a.bar(i, float(r['Rin_MOhm']), .62, yerr=float(r['Rin_err']), color=RED if r['group'] == 'Tg' else BLUE, alpha=.8, error_kw=dict(lw=.8, capsize=2))
    a.set_xticks(range(4), lab, rotation=35, ha='right'); a.set(ylabel=r'Resistansi masukan (M$\Omega$)', title='Resistansi')
    out('fig_data')


def orbit(J, p, y, T, dt=.05):
    n = int(T/dt); o = np.empty((2, n+1)); o[:, 0] = y
    for i in range(n): o[:, i+1] = rk4(o[0, i], o[1, i], J, p, dt)
    return o


def phase():
    f, axs = plt.subplots(2, 3, figsize=(7.1, 4.5), gridspec_kw=dict(hspace=.42, wspace=.22))
    T = {('II', 60): 'satu fokus stabil', ('II', 90): 'bistabil: fokus dan siklus', ('II', 120): 'siklus, simpul tak stabil',
         ('I', 30): 'simpul stabil, sadel, fokus tak stabil', ('I', 45): 'siklus, lambat di bekas SN', ('I', 125): 'fokus stabil terdepolarisasi'}
    for ax, ((n, J), t), l in zip(axs.flat, T.items(), 'abcdef'):
        p = SETS[n]; top = .74 if n == 'II' else .6
        X, Y = np.meshgrid(np.linspace(-72, 48, 20), np.linspace(0, top-.02, 14)); U, W = rhs(X, Y, J, p); U, W = U/120, W/top; s = np.hypot(U, W)
        ax.quiver(X, Y, U/s, W/s, color='#c3cad0', scale=30, width=.0035, zorder=0)
        v = np.linspace(-74, 50, 800); m, w, _ = gates(v, p)
        ax.plot(v, (J-p['gL']*(v+60)-p['gCa']*m*(v-120))/(p['gK']*(v+84)), color=BLUE, label='$dV/dt=0$'); ax.plot(v, w, '--', color=RED, label='$dw/dt=0$')
        st = {('II', 90): [(-60, .015), (-33, .13), (20, .3)], ('I', 30): [(-20, .02), (-40, .3), (10, .2), (-26, .005)]}.get((n, J), [(-60, .015), (-22, .23), (10, .43)])
        for q, c in zip(st, (GREEN, PURPLE, GOLD, '#3f8fb5')):
            o = orbit(J, p, q, 400); ax.plot(*o, color=c, lw=.85); ax.plot(*q, 'o', color=c, ms=3)
        if (n, J) == ('II', 90):
            e = equilibria(J, p)[0]; o = np.array([[e+.3], [gates(e, p)[1]]]); V, w = float(o[0, 0]), float(o[1, 0]); tr = []
            for i in range(80000):
                V, w = rk4(V, w, J, p, -.05)
                if i > 76500: tr.append((V, w))
            ax.plot(*np.array(tr).T, ':', color='k', lw=1.1, label='siklus tak stabil')
        for e in equilibria(J, p):
            k = classify(e, p); ax.plot(e, gates(e, p)[1], 'o' if k.startswith('stable') else ('D' if k == 'saddle' else 'X'), color='k', mfc='k' if k.startswith('stable') else 'w', ms=5, zorder=9)
        ax.set(xlim=(-74, 50), ylim=(-.02, top), title=f'Kelas {n}, $J$ = {J}\n{t}'); ax.title.set_fontsize(6.9); tag(ax, l)
        if l in 'def': ax.set_xlabel('$V$ (mV)')
        if l in 'ad': ax.set_ylabel('$w$')
    h = axs[0, 1].get_legend_handles_labels(); f.legend(*h, loc='lower center', ncol=3, bbox_to_anchor=(.5, -.02), fontsize=7)
    out('fig_phase')


def traces():
    f, axs = plt.subplots(2, 4, figsize=(7.1, 2.3), sharex=True, sharey=True, gridspec_kw=dict(hspace=.35, wspace=.08))
    for r, (n, Js) in zip(axs, (('II', (80, 88, 89, 120)), ('I', (39, 41, 45, 80)))):
        p = SETS[n]
        for ax, J in zip(r, Js):
            a = np.repeat(np.array(rest(p))[:, None], 1200, 1); o = orbit(J, p, rest(p), 500); z = orbit(0, p, o[:, -1], 100)
            t = np.r_[np.arange(-60, 0, .05), np.arange(o.shape[1])*.05, 500+np.arange(z.shape[1])*.05]
            ax.plot(t, np.r_[a[0], o[0], z[0]], color=PURPLE if n == 'II' else GREEN, lw=.9); ax.plot([0, 500], [-78, -78], color='k', lw=2)
            ax.set_title(f'Kelas {n}, $J$ = {J}: {int(spike_count(float(J), p))} spike', fontsize=7); ax.set_ylim(-84, 52)
    for a in axs[1]: a.set_xlabel('Waktu (ms)')
    for a in axs[:, 0]: a.set_ylabel('$V$ (mV)')
    tag(axs[0, 0], 'a'); tag(axs[1, 0], 'b'); out('fig_traces')


def bifurcation():
    f, axs = plt.subplots(2, 2, figsize=(7.1, 3.9), gridspec_kw=dict(height_ratios=[1.7, 1], hspace=.32, wspace=.2))
    cy = load(OUT/'cycles.csv'); cf = load(OUT/'cycle_folds.csv')
    for i, (n, file, xl) in enumerate((('II', 'auto_class2.dat', (0, 260)), ('I', 'auto_class1.dat', (-15, 140)))):
        p = SETS[n]; ax = axs[0, i]; v = np.linspace(-75, 25, 8001); J = F(v, p); Tr, D = trdet(v, p); st = (Tr < 0) & (D > 0)
        ax.plot(np.where(st, J, np.nan), v, color='k', lw=1.6, label='Titik tetap stabil'); ax.plot(np.where(st, np.nan, J), v, '--', color='k', lw=1, label='Titik tetap tak stabil')
        for s, c, ls in (('stable', GREEN, '-'), ('unstable', RED, '--')):
            r = sel(cy, set=n, stability=s); j = num(r, 'J'); parts = [np.ones(len(j), bool)] if s == 'stable' or n == 'I' else [j < 150, j > 150]
            for q in parts:
                for y in ('Vmin', 'Vmax'): ax.plot(j[q], num(r, y)[q], ls, color=c, label={'stable': 'Siklus stabil', 'unstable': 'Siklus tak stabil'}[s] if y == 'Vmin' and q is parts[0] else None)
        A = np.loadtxt(ROOT/'xppaut'/file)
        q = np.isin(A[:, 3], (3, 4)); A = A[q][::7]
        ax.plot(np.r_[A[:, 0], A[:, 0]], np.r_[A[:, 1], A[:, 2]], 'o', ms=2.6, mfc='none', mec=GOLD, mew=.7, label='XPPAUT/AUTO')
        for k, h in enumerate(hopf_points(p)): ax.plot(F(h, p), h, 'o', color=PURPLE, ms=4.5, zorder=8); ax.annotate(f'H{k+1 if n == "II" else 3}', (F(h, p), h), xytext=(6, -9) if n == 'II' and k == 0 else (-13, 5), textcoords='offset points')
        for k, h in enumerate(fold_points(p)): ax.plot(F(h, p), h, 's', color=PURPLE, ms=4, zorder=8); ax.annotate(f'SN{k+1}', (F(h, p), h), xytext=(5, -3) if k == 0 else (-3, 6), textcoords='offset points')
        ax.set(xlim=xl, ylim=(-75, 60), ylabel='$V$ (mV)', title=f'Set kelas {n}'); tag(ax, 'ab'[i])
        ax = axs[1, i]; r = sel(cy, set=n, stability='stable'); ax.plot(num(r, 'J'), 1000/num(r, 'period_ms'), color=GREEN, label='Laju tunak')
        c = load(OUT/'count_tables.csv'); ax.step(num(c, 'J'), 2*num(c, n), color=BLUE, lw=.9, where='mid', label='Laju selama 500 ms dari istirahat')
        ax.set(xlim=xl, ylim=(0, 34 if n == 'I' else 26), xlabel=JL, ylabel='Laju (Hz)'); tag(ax, 'cd'[i])
    h = axs[0, 0].get_legend_handles_labels(); f.legend(*h, loc='lower center', ncol=5, bbox_to_anchor=(.5, -.05), fontsize=6.6); axs[1, 0].legend(*axs[1, 1].get_legend_handles_labels(), loc='upper left', fontsize=6); out('fig_bifurcation')


def eigen():
    f, ax = plt.subplots(1, 3, figsize=(7.1, 2.05), gridspec_kw=dict(wspace=.42))
    for a, n, l in zip(ax, ('II', 'I'), 'ab'):
        p = SETS[n]; v = np.linspace(-62, 20, 6000); J = F(v, p); e = np.array(eig(v, p))
        lim = (0, 260) if n == 'II' else (-15, 140)
        if n == 'I':
            k = [0, *np.searchsorted(v, fold_points(p)), len(v)]; br = [('Istirahat', slice(k[0], k[1]), BLUE), ('Sadel', slice(k[1], k[2]), RED), ('Atas', slice(k[2], k[3]), GREEN)]
        else: br = [('Cabang tunggal', slice(0, len(v)), BLUE)]
        for t, s, c in br: a.plot(J[s], e[0].real[s], color=c, label=t); a.plot(J[s], e[1].real[s], color=c, ls=':')
        a.axhline(0, color='k', lw=.6); a.set(xlim=lim, ylim=(-.35, .4) if n == 'II' else (-.35, .55), xlabel=JL, ylabel=r'Re $\mu$ (ms$^{-1}$)', title=f'Kelas {n}'); (a.legend(loc='upper right', fontsize=6) if n == 'I' else None)
        for h in hopf_points(p): a.plot(F(h, p), 0, 'o', color=PURPLE, ms=4)
        for h in fold_points(p): a.plot(F(h, p), 0, 's', color=PURPLE, ms=3.8)
        tag(a, l)
    a = ax[2]; tag(a, 'c'); T = np.linspace(-.4, .4, 300); a.fill_between(T, T*T/4, 1, color=GREY, alpha=.13, lw=0); a.plot(T, T*T/4, color=GREY, lw=.8); a.axhline(0, color='k', lw=.6); a.axvline(0, color='k', lw=.6)
    for n, c in (('II', PURPLE), ('I', GREEN)):
        v = np.linspace(-62, 14, 3000); Tr, D = trdet(v, SETS[n]); a.plot(Tr, D, color=c, label=f'Kelas {n}'); a.plot(Tr[0], D[0], '>', color=c, ms=4)
    a.set(xlim=(-.32, .32), ylim=(-.035, .09), xlabel=r'Trace (ms$^{-1}$)', ylabel=r'Determinan (ms$^{-2}$)', title='Lintasan trace–determinan'); a.legend(loc='lower left', fontsize=6)
    a.text(.16, .055, 'fokus\ntak stabil', fontsize=6, ha='center'); a.text(-.22, .045, 'fokus\nstabil', fontsize=6, ha='center'); a.text(.17, -.029, 'sadel', fontsize=6, ha='center'); out('fig_eigen')


def xpp():
    """XPPAUT windows cropped to the plot frame; readable axes are drawn around the untouched picture."""
    f, axs = plt.subplots(2, 2, figsize=(7.1, 4.7), gridspec_kw=dict(hspace=.36, wspace=.2))
    W = (('phase_class2_J90', (-75, 50, -.05, .75), '$w$'), ('phase_class1_J30', (-75, 50, -.05, .65), '$w$'), ('auto_class2', (0, 260, -75, 50), '$V$ (mV)'), ('auto_class1', (-20, 140, -75, 50), '$V$ (mV)'))
    T = ('Bidang fase, kelas II, $J$ = 90', 'Bidang fase, kelas I, $J$ = 30', 'Kontinuasi AUTO, kelas II', 'Kontinuasi AUTO, kelas I')
    for a, (q, e, y), t, l in zip(axs.flat, W, T, 'abcd'):
        i = plt.imread(ROOT/'xppaut'/(q+'.png'))[..., :3]; i = i[34:479, 74:770] if 'phase' in q else i[28:651, 62:883]
        a.imshow(np.kron(i, np.ones((2, 2, 1))), interpolation='none', extent=e, aspect='auto')
        a.set(title=t, xlabel='$V$ (mV)' if 'phase' in q else JL, ylabel=y); tag(a, l)
        for s in a.spines.values(): s.set_visible(True)
    plt.savefig(FIG/'fig_xppaut.pdf', dpi=600); plt.close()


def maps():
    f, axs = plt.subplots(1, 2, figsize=(7.1, 2.35), gridspec_kw=dict(wspace=.28))
    for a, (t, k, yl, ref, l, ti) in zip(axs, (('phi_II', 'phi', r'Laju pemulihan $\phi$ (ms$^{-1}$)', .04, 'a', 'Set kelas II'), ('V3', 'V3', r'Titik tengah $V_3$ (mV)', 12, 'b', 'Set kelas I'))):
        z = np.load(OUT/f'map_{t}.npz'); m = a.pcolormesh(z['J'], z['y'], z['N'], cmap='cividis', shading='auto', rasterized=True); plt.colorbar(m, ax=a, label='Spike dalam 500 ms', pad=.02)
        L = load(OUT/f'loci_{t}.csv')
        for kind, c, mk in (('hopf', 'w', '.'), ('fold', '#ff8f6b', '.')):
            r = sel(L, kind=kind)
            if r: a.plot(num(r, 'J'), num(r, k), mk, color=c, ms=1.8, label='Lokus Hopf' if kind == 'hopf' else 'Lokus sadel-simpul')
        a.axhline(ref, color='w', lw=.7, ls=':'); a.set(xlabel=JL, ylabel=yl, xlim=(0, z['J'][-1]), ylim=(z['y'][0], z['y'][-1]), title=ti); tag(a, l)
        a.legend(loc='upper left' if l == 'a' else 'upper right', fontsize=6, labelcolor='w', markerscale=4, frameon=True, facecolor='#00224e', edgecolor='none', framealpha=.85)
    plt.savefig(FIG/'fig_maps.pdf', dpi=400); plt.close()


HC = {'none': GREY, 'resistance': BLUE, 'passive': GOLD, 'rheobase': PURPLE, 'refit': 'k'}
HL = {'none': 'Tanpa perubahan', 'resistance': 'Rasio resistansi', 'passive': 'Rasio pasif', 'rheobase': 'Rasio rheobase', 'refit': 'Rasio terbaik'}


def predict():
    from population import read
    D = read(); C = load(OUT/'prediction_curves.csv'); H = load(OUT/'hypotheses.csv')
    f, axs = plt.subplots(2, 3, figsize=(7.1, 4.1), gridspec_kw=dict(width_ratios=[1, 1, .95], hspace=.45, wspace=.38)); l = iter('abcdef')
    for r, k in zip(axs, 'WK'):
        d = D[k]
        for a, n in zip(r, ('ML class II', 'ML class I')):
            q = lambda h: sel(C, study=k, model=n, hypothesis=h)
            a.plot(d['fit'][:, 0], d['fit'][:, 1], 'o', color=BLUE, mfc='w', ms=4.2, zorder=6, label='Data kontrol (dicocokkan)'); a.plot(d['test'][:, 0], d['test'][:, 1], 's', color=RED, ms=4, zorder=7, label='Data Tg (disimpan)')
            if len(d['xt']): a.plot(d['xt'][:, 0], d['xt'][:, 1], 's', color=RED, mfc='w', ms=3.6); a.plot(d['xc'][:, 0], d['xc'][:, 1], 'o', color=BLUE, mfc='w', ms=3, alpha=.6); a.axvspan(212, 311, color=GREY, alpha=.15, lw=0)
            for h in ('none', 'resistance', 'passive', 'refit'):
                a.plot(num(q(h), 'current_pA'), num(q(h), 'prediction'), color=HC[h], ls=':' if h == 'refit' else '-', lw=1.2, label=HL[h])
            a.set(title=f'{STUDY[k]}, {n.replace("ML class", "kelas")}', xlabel='Arus (pA)', ylabel='Spike per 500 ms', xlim=(15, 108) if k == 'W' else (25, 311), ylim=(-.2, 5.5) if k == 'W' else (-.3, 14.3)); tag(a, next(l))
        a = r[2]; M = ('ML class II', 'ML class I', 'LIF', 'Threshold-linear')
        for i, h in enumerate(('none', 'resistance', 'passive', 'refit')):
            a.bar(np.arange(4)+(i-1.5)*.2, [float(sel(H, study=k, model=m, hypothesis=h)[0]['rmse_Tg']) for m in M], .19, color=HC[h])
        a.set_xticks(range(4), ['ML II', 'ML I', 'LIF', 'Linear']); a.set(ylabel='RMSE pada Tg (spike)', title=f'{STUDY[k][:-5]}: galat data Tg'); tag(a, next(l))
    f.legend(*axs[0, 0].get_legend_handles_labels(), loc='lower center', ncol=6, bbox_to_anchor=(.5, -.045), fontsize=6.3, handlelength=1.6, columnspacing=1.3); out('fig_prediction')


def boot():
    B = load(OUT/'bootstrap.csv'); H = load(OUT/'hypotheses.csv'); f, axs = plt.subplots(1, 3, figsize=(7.1, 1.95), gridspec_kw=dict(wspace=.3, width_ratios=[1, 1, 1.05]))
    for a, k, l in zip(axs, 'WK', 'ab'):
        r = sel(B, study=k, model='ML class I')
        for key, h in (('ratio_resistance', 'resistance'), ('ratio_passive', 'passive'), ('ratio_refit', 'refit')):
            x = num(r, key); a.hist(x, np.linspace(.8, 2.4, 60), density=True, histtype='step', color=HC[h], lw=1.2, label=HL[h]); a.axvline(np.median(x), color=HC[h], lw=.7, ls=':')
        a.set(xlabel=r'Rasio arus $\rho$', ylabel='Kerapatan', title=STUDY[k]); a.axvline(1, color='#bbbbbb', lw=.8); tag(a, l)
    a = axs[2]; tag(a, 'c'); i = 0
    for k in 'WK':
        for n in ('ML class II', 'ML class I'):
            r = sel(H, study=k, model=n)
            for h in ('resistance', 'passive', 'rheobase', 'refit'):
                q = [z for z in r if z['hypothesis'] == h][0]; a.barh(i+{'resistance': -.3, 'passive': -.1, 'rheobase': .1, 'refit': .3}[h], 100*float(q['skill_vs_none']), .19, color=HC[h], label=HL[h] if i == 0 else None)
            i += 1
    a.set_yticks(range(4), ['W, II', 'W, I', 'K, II', 'K, I']); a.invert_yaxis(); a.axvline(0, color='k', lw=.6); a.set(xlabel='Penurunan galat (%)', title='Perbaikan prediksi Tg'); a.legend(fontsize=5.6, loc='upper center', bbox_to_anchor=(-1.1, -.24), ncol=4); out('fig_bootstrap')


def sens():
    S = load(OUT/'sobol.csv'); f, axs = plt.subplots(1, 4, figsize=(7.1, 2.2), gridspec_kw=dict(wspace=.6, width_ratios=[1, 1, 1, 1.12]))
    lab = {'gL': '$g_L$', 'gCa': '$g_{Ca}$', 'gK': '$g_K$', 'EL': '$E_L$', 'V1': '$V_1$', 'V2': '$V_2$', 'V3': '$V_3$', 'V4': '$V_4$', 'phi': r'$\phi$', 'C': '$C$'}
    a = axs[0]; tag(a, 'a')
    for d, n, c in ((-.2, 'II', PURPLE), (.2, 'I', GREEN)):
        r = sel(S, set=n); y = np.arange(10); a.barh(y+d, num(r, 'ST'), .38, xerr=[num(r, 'ST')-num(r, 'ST_lo'), num(r, 'ST_hi')-num(r, 'ST')], color=c, error_kw=dict(lw=.7), label=f'Kelas {n}')
    a.set_yticks(range(10), [lab[q['parameter']] for q in r]); a.invert_yaxis(); a.set(xlabel='Indeks Sobol total', title='Global (Sobol)'); a.legend(fontsize=6, loc='lower right')
    L = load(OUT/'local_sensitivity.csv'); a = axs[1]; tag(a, 'b')
    for d, n, c in ((-.2, 'II', PURPLE), (.2, 'I', GREEN)):
        r = sel(L, set=n); z = num(r, 'J_reference')
        a.barh(np.arange(10)+d, 100*(num(r, 'J_high')-z)/z, .38, color=c); a.barh(np.arange(10)+d, 100*(num(r, 'J_low')-z)/z, .38, color=c, alpha=.4)
    a.set_yticks(range(10), [lab[q['parameter']] for q in r]); a.invert_yaxis(); a.axvline(0, color='k', lw=.6); a.set(xlabel='Perubahan ambang (%)', title='Satu per satu')
    E = load(OUT/'error_surface.csv'); H = load(OUT/'hypotheses.csv')
    for a, k, l in zip(axs[2:], 'WK', 'cd'):
        r = sel(E, study=k, model='ML class I'); g, s, z = (num(r, q).reshape(41, 41) for q in ('gain', 'sigma', 'rmse_control'))
        m = a.contourf(g, s, z, np.linspace(0, 2, 11), cmap='cividis_r', extend='max'); q = sel(H, study=k, model='ML class I')[0]; a.plot(np.exp(float(q['theta1'])), abs(float(q['theta2'])), '*', color=RED, ms=8)
        a.contour(g, s, z, [.2 if k == 'W' else .4], colors='w', linewidths=.8); a.set(xlabel='Penguatan $g$', title=f'Kontrol {STUDY[k][:-5]}'); a.set_ylabel(r'Sebaran $\sigma$', labelpad=1); tag(a, l)
    c = plt.colorbar(m, ax=axs[3], pad=.03); c.set_label('RMSE (spike)'); out('fig_sensitivity')


def rheobase():
    D = load(ROOT/'data'/'table1.csv'); v = np.array([[float(r[c]) for c in ('rest_mV', 'threshold_mV', 'Rin_MOhm', 'rheo_pA')] for r in D]); raw = 1000*(v[:, 1]-v[:, 0])/v[:, 2]; sc = raw*v[0, 3]/raw[0]
    f, a = plt.subplots(figsize=(3.45, 2.0)); x = np.arange(4)
    for d, y, c, t in ((-.25, v[:, 3], BLUE, 'Publikasi'), (0, raw, '#a9b4bb', 'Pasif $P$'), (.25, sc, GOLD, '$P$ terskala')): a.bar(x+d, y, .24, color=c, label=t, yerr=[float(r['rheo_err']) for r in D] if t == 'Publikasi' else None, error_kw=dict(lw=.8, capsize=2))
    a.set_xticks(x, ['K kontrol*', 'K Tg', 'W kontrol', 'W Tg']); a.set(ylabel='Rheobase (pA)', ylim=(0, 205)); a.legend(ncol=3, loc='upper center'); out('fig_rheobase')
    from common import save
    save('rheobase', [['group', 'observed', 'passive', 'scaled', 'abs_err_passive', 'abs_err_scaled']]+[[f"{r['study']}-{r['group']}", o, p, s, abs(p-o), abs(s-o)] for r, o, p, s in zip(D, v[:, 3], raw, sc)])
    print('MAE passive %.2f scaled %.2f' % (np.mean(abs(raw-v[:, 3])[1:]), np.mean(abs(sc-v[:, 3])[1:])))


def digit():
    fi = [r for r in load(ROOT/'data'/'fi_curves.csv') if r['study'] == 'Wayman 2016']; f, a = plt.subplots(1, 2, figsize=(7.1, 2.1), gridspec_kw=dict(wspace=.28))
    y = np.array([float(r['read_A'])*float(r['n_neurons']) for r in fi]); x = np.arange(8); a[0].bar(x, y, .6, color=[BLUE]*4+[RED]*4)
    for i, q in enumerate(y): a[0].text(i, q+1, f'{q:.2f}'.replace('.', ','), ha='center', fontsize=6.3)
    a[0].set_xticks(x, [f"{'Tg' if r['group'] == 'Tg' else 'K'} {r['current_pA']}" for r in fi], rotation=30); a[0].set(ylabel='Rerata digitasi × neuron', title='Wayman 2016: hasil kali hampir bulat', ylim=(0, 60)); tag(a[0], 'a')
    r = [q for q in load(ROOT/'data'/'fi_curves.csv') if q['read_A'] != 'NA']; A, B = num(r, 'read_A'), num(r, 'read_B')
    for s, c in (('Wayman 2016', PURPLE), ('Khodr 2016', GOLD)): k = np.array([q['study'] == s for q in r]); a[1].plot((A+B)[k]/2, (A-B)[k], 'o', color=c, ms=4, label=s)
    a[1].axhline(0, color='k', lw=.6); a[1].set(xlabel='Rerata dua pembacaan (spike)', ylabel='Pembacaan A − B (spike)', title='Kesesuaian dua cara baca', ylim=(-.25, .25)); a[1].legend(); tag(a[1], 'b'); out('figS_digitization')


def converge():
    from scipy.integrate import solve_ivp
    f, a = plt.subplots(1, 2, figsize=(7.1, 2.1), gridspec_kw=dict(wspace=.28))
    for n, J, c in (('II', 120., PURPLE), ('I', 60., GREEN)):
        p = SETS[n]; g = lambda t, y: rhs(y[0], y[1], J, p); ref = solve_ivp(g, (0, 200), rest(p), method='DOP853', rtol=1e-13, atol=1e-14).y[:, -1]
        h = np.array([.8, .4, .2, .1, .05]); e = []
        for d in h:
            y = np.array(rest(p))
            for _ in range(int(round(200/d))): y = np.array(rk4(*y, J, p, d))
            e.append(abs(y[0]-ref[0]))
        a[0].loglog(h, e, 'o-', color=c, ms=3.5, label=f'Kelas {n}'); tol = 10.**-np.arange(3, 12); e = [abs(solve_ivp(g, (0, 200), rest(p), rtol=q, atol=[q*.1, q*1e-3]).y[0, -1]-ref[0]) for q in tol]; a[1].loglog(tol, e, 's-', color=c, ms=3.5, label=f'Kelas {n}')
    a[0].loglog(h, 2e-2*(h/.8)**4, ':', color='k', label='kemiringan 4'); a[0].set(xlabel='Langkah RK4 (ms)', ylabel='|galat $V$| pada 200 ms (mV)', title='RK4 langkah tetap'); a[1].set(xlabel='Toleransi relatif', title='RK45 adaptif'); a[0].legend(); a[1].legend(); a[0].set_xticks(h, [str(q).replace('.', ',') for q in h]); a[0].minorticks_off(); tag(a[0], 'a'); tag(a[1], 'b'); out('figS_convergence')


def extrap():
    X = load(OUT/'extrapolation.csv'); f, axs = plt.subplots(1, 2, figsize=(7.1, 2.1), sharey=True, gridspec_kw=dict(wspace=.1))
    for a, h, l in zip(axs, ('passive', 'refit'), 'ab'):
        for m, c in (('ML class II', PURPLE), ('ML class I', GREEN), ('LIF', GOLD), ('Threshold-linear', GREY)): r = sel(X, group='Tg', hypothesis=h, model=m); a.plot(num(r, 'current_pA'), num(r, 'predicted'), 'o-', color=c, ms=3, label=m.replace('ML class', 'ML kelas').replace('Threshold-linear', 'Linear berambang'))
        a.plot(num(r, 'current_pA'), num(r, 'observed'), 's', color=RED, ms=4.5, label='Khodr Tg'); a.set(xlabel='Arus (pA)', title=HL[h]); tag(a, l)
    axs[0].set_ylabel('Spike per 500 ms'); axs[1].legend(fontsize=6, ncol=2); out('figS_extrapolation')


if __name__ == '__main__':
    with Timer('figures'):
        for g in (overview, data_fig, phase, traces, bifurcation, eigen, xpp, maps, predict, boot, sens, rheobase, digit, converge, extrap): g()
