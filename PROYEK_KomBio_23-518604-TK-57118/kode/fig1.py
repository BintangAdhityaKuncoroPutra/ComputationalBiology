"""Fig. 1: interaction diagram and design of the prediction test. The voltage trace is computed from the model.

  python fig1.py       Indonesian labels -> latex/fig/fig_overview.pdf
  python fig1.py en    English labels    -> versi_inggris/latex/fig/fig_overview.pdf"""
import sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle
from common import FIG, ROOT
from model import *

BLUE, RED = '#1f5f8b', '#c1441e'
STYLE = {'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'DejaVu Sans'], 'mathtext.fontset': 'cm', 'pdf.fonttype': 42, 'font.size': 7.5}
SERIF = dict(family=['Liberation Serif', 'DejaVu Serif'], fontsize=9)
W, H = 7.16, 2.72


def arrow(a, p, q, rad=0., head='-|>', ls='-', s=7):
    a.add_patch(FancyArrowPatch(p, q, arrowstyle=head, connectionstyle=f'arc3,rad={rad}', color='k', lw=.8, ls=ls, mutation_scale=s, shrinkA=0, shrinkB=0, zorder=5))


def line(a, *p): a.plot(*np.array(p).T, color='k', lw=.8, solid_capstyle='butt', solid_joinstyle='miter', zorder=4)


def box(a, x, y, w, h, lw=.8): a.add_patch(Rectangle((x, y), w, h, fc='white', ec='k', lw=lw, zorder=3))


def cells(a, x, y, c, seed):
    """A dish of pyramidal neurons of different size."""
    a.add_patch(Circle((x, y), .43, fc='white', ec='k', lw=.8, zorder=3)); rng = np.random.default_rng(seed)
    for dx, dy, s in ((-.24, .1, .85), (-.02, .2, 1.1), (.21, .13, .75), (-.17, -.18, 1.05), (.07, -.09, .8), (.26, -.13, 1.), (.06, -.31, .7)):
        q, t = np.array([x+dx, y+dy]), rng.normal(0, .22); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]); P = lambda *v: (q+s*np.array(v)@R.T)
        for v in (((0, .04), (0, .12), (-.035, .16)), ((0, .12), (.035, .16)), ((-.03, -.03), (-.075, -.055)), ((.03, -.03), (.075, -.055)), ((0, -.03), (0, -.085))): a.plot(*P(*v).T, color=c, lw=.65, zorder=4)
        a.add_patch(Polygon(P((0, .06), (-.042, -.035), (.042, -.035)), closed=True, fc=c, ec='k', lw=.35, zorder=5))


def draw(en=False):
    T = (lambda i, e: e) if en else (lambda i, e: i)
    with mpl.rc_context(STYLE):
        f = plt.figure(figsize=(W, H)); a = f.add_axes([0, 0, 1, 1]); a.set(xlim=(0, W), ylim=(0, H)); a.axis('off')
        t = lambda x, y, s, **k: a.text(x, y, s, **{**dict(ha='center', va='center', zorder=6), **k})
        t(.02, H-.12, '(a)', ha='left', **SERIF); t(2.02, H-.12, '(b)', ha='left', **SERIF)

        # (a) interactions between the variables
        x, v, w = 1.02, 1.72, .72
        t(.22, v, '$J$', fontsize=12); t(x, v, '$V$', fontsize=12); t(x, w, '$w$', fontsize=12)
        arrow(a, (.36, v), (x-.16, v)); arrow(a, (x+.07, v-.15), (x+.07, w+.12)); arrow(a, (x-.07, w+.12), (x-.07, v-.15), head='|-|,widthA=0,widthB=.4')
        th = np.radians(np.linspace(-52, 215, 60)); lx, ly = x+.17*np.cos(th), v+.32+.17*np.sin(th); a.plot(lx[4:], ly[4:], color='k', lw=.8); arrow(a, (lx[5], ly[5]), (lx[0]-.012, ly[0]-.012))
        t(x+.24, v+.42, r'$g_{Ca}\,m_\infty(V)$', ha='left', fontsize=8.5); t(x+.14, (v+w)/2, r'$w_\infty(V)$', ha='left', fontsize=8.5); t(x-.14, (v+w)/2, '$g_K$', ha='right', fontsize=8.5)
        arrow(a, (.12, .22), (.36, .22)); t(.42, .22, T('aktivasi', 'activation'), ha='left', fontsize=7); arrow(a, (1.02, .22), (1.26, .22), head='|-|,widthA=0,widthB=.4'); t(1.33, .22, T('represi', 'repression'), ha='left', fontsize=7)

        # (b) prediction test
        x, yc, yt = 2.6, 1.98, .62
        cells(a, x, yc, BLUE, 1); cells(a, x, yt, RED, 2)
        t(x, yc+.53, T('Neuron kontrol', 'Control neurons'), fontweight='bold'); t(x, yt-.53, T('Neuron Tg', 'Tg neurons'), fontweight='bold')
        rl = '$R_{Tg}$', T('$R_K$', '$R_C$'); line(a, (x, yc-.43), (x, 1.37), (3.02, 1.37)); arrow(a, (3.0, 1.37), (3.2, 1.37)); line(a, (x, yt+.43), (x, 1.21), (3.02, 1.21)); arrow(a, (3.0, 1.21), (3.2, 1.21))
        t(x-.06, 1.44, rl[1], ha='right', fontsize=8.5); t(x-.06, 1.14, rl[0], ha='right', fontsize=8.5)
        box(a, 3.2, 1.11, .74, .36); t(3.57, 1.29, r'$\rho=R_{Tg}/$'+rl[1], fontsize=8)
        x0, x1 = 4.4, 7.1; box(a, x0, 1.0, x1-x0, 1.42); t((x0+x1)/2, 2.53, T('Populasi Morris–Lecar', 'Morris–Lecar population'), fontweight='bold')
        arrow(a, (3.03, yc), (x0, yc)); t(3.71, yc+.1, T('jumlah spike', 'spike counts')); t(3.71, yc-.11, T('(pencocokan ', '(fit of ')+r'$g$, $\sigma$)', fontsize=7)
        arrow(a, (3.94, 1.29), (x0, 1.29)); t(4.16, 1.39, r'$\rho$', fontsize=9)
        t(x0+.07, 2.31, T('Satu neuron', 'Single neuron'), ha='left', fontsize=7); box(a, x0+.07, 1.56, x1-x0-.14, .67)
        t(x0+.13, 2.09, r'$C\,\dot V=J-g_L(V-E_L)$', ha='left', fontsize=7.5); t(x0+.32, 1.9, r'$-\,g_{Ca}m_\infty(V-E_{Ca})-g_Kw(V-E_K)$', ha='left', fontsize=7.5); t(x0+.13, 1.69, r'$\dot w=\lambda(V)\,[w_\infty(V)-w]$', ha='left', fontsize=7.5)
        t(x0+.07, 1.46, T('Rerata kelompok', 'Group mean'), ha='left', fontsize=7); box(a, x0+.07, 1.05, x1-x0-.14, .33)
        t((x0+x1)/2, 1.215, r'$\bar N(I)=\int N(\rho\,g\,e^{\sigma z}I)\,\varphi(z)\,dz$', fontsize=8)
        # held-out comparison
        xs = (x0+x1)/2; a.add_patch(Circle((xs, yt), .09, fc='white', ec='k', lw=.8, zorder=5)); d = .09/2**.5; line(a, (xs-d, yt-d), (xs+d, yt+d)); line(a, (xs-d, yt+d), (xs+d, yt-d))
        for q in a.lines[-2:]: q.set_zorder(6)
        arrow(a, (xs, 1.0), (xs, yt+.09)); t(xs+.07, .85, T('prediksi', 'prediction'), ha='left'); arrow(a, (3.03, yt), (xs-.09, yt)); t(4.3, yt+.1, T('jumlah spike', 'spike counts')); t(4.3, yt-.11, T('(tidak dipakai untuk pencocokan)', '(not used for fitting)'), fontsize=7)
        arrow(a, (xs+.09, yt), (xs+.5, yt)); t(xs+.56, yt, 'RMSE', ha='left', fontweight='bold')
        # computed voltage trace
        p = SETS['I']; o = [rest(p)]
        for k in range(6000): o.append(rk4(*o[-1], 60. if 600 < k < 5200 else 0., p, .05))
        V = np.array([float(q[0]) for q in o]); z = f.add_axes([(x1-.72)/W, 1.96/H, .56/W, .22/H]); z.plot(V, color=BLUE, lw=.7); z.axis('off')
        t(x1-.44, 1.86, '$V(t)$', fontsize=7.5); t(x0+1.62, 1.68, T(r'$N(J)$: jumlah spike $V(t)$', r'$N(J)$: spike count of $V(t)$'), ha='left', fontsize=6.6)
        P = FIG if not en else ROOT.parent/'versi_inggris'/'latex'/'fig'; P.mkdir(parents=True, exist_ok=True); f.savefig(P/'fig_overview.pdf'); plt.close(f)


if __name__ == '__main__': draw('en' in sys.argv[1:])
