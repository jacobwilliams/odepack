"""Plot the lsoda_* timings: this library against SciPy's LSODA.

    python bench/plot_lsoda.py [--out FILE]

Reads the result files of pixi run bench-scipy (and, if present, those of
scipy_lsoda.py --interface solve_ivp and of the -DUSE_LAPACK build with
Accelerate) from build/bench:

* lsoda-fortran.csv: this library (odepack_bench --csv ... lsoda_)
* lsoda-scipy.csv: SciPy, odeint
* lsoda-scipy-ivp.csv: SciPy, solve_ivp (optional)
* lsoda-accel-128.csv: this library, -DUSE_LAPACK -DLAPACK_MIN_N=128,
  Accelerate (optional; the dense cases)

Left: the median time of one integration (log scale). Right: the speedup
of this library over SciPy's odeint (and with Accelerate, for dense).
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.patches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from compare import read  # noqa: E402

D = 'build/bench'
# the reference categorical palette, in its fixed order
SLOT = ['#257de0', '#f47230', '#00b894', '#f2a600']
TEXT, TEXT2, GRID = '#191919', '#666666', '#e5e5e5'


def times(name):
    path = os.path.join(D, name)
    if not os.path.exists(path):
        return None
    return {c: float(r['median_s']) for c, r in read(path)[1].items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=os.path.join(D, 'lsoda_vs_scipy.png'))
    args = ap.parse_args()

    ours, odeint = times('lsoda-fortran.csv'), times('lsoda-scipy.csv')
    if ours is None or odeint is None:
        sys.exit('run pixi run bench-scipy first')
    ivp, accel = times('lsoda-scipy-ivp.csv'), times('lsoda-accel-128.csv')

    cases = [c for c in ours if c in odeint]
    labels = [c.removeprefix('lsoda_').replace('(', ' (n = ') for c in cases]
    series = [('this library', ours, SLOT[0])]
    if accel:
        series.append(('this library, LAPACK (Accelerate)', accel, SLOT[3]))
    series.append(('SciPy odeint', odeint, SLOT[1]))
    if ivp:
        series.append(('SciPy solve_ivp', ivp, SLOT[2]))

    plt.rcParams.update({'font.size': 10, 'text.color': TEXT, 'axes.labelcolor': TEXT,
                         'xtick.color': TEXT2, 'ytick.color': TEXT, 'axes.edgecolor': TEXT2})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 0.62*len(cases) + 1.8), sharey=True,
                                   gridspec_kw={'width_ratios': [3, 2], 'wspace': 0.06})
    y = np.arange(len(cases))

    # left: time per integration (in each row, only the series that have it)
    for i, c in enumerate(cases):
        present = [(t, color) for _, t, color in series if c in t]
        h = 0.8/len(present)
        for k, (t, color) in enumerate(present):
            ax1.barh(y[i] - 0.4 + (k + 0.5)*h, t[c], height=h*0.85, color=color, zorder=2)
    ax1.set_xscale('log')
    ax1.set_xlabel('median time of one integration (s, log scale)')
    ax1.set_yticks(y, labels)
    ax1.invert_yaxis()
    handles = [matplotlib.patches.Patch(color=color, label=name) for name, _, color in series]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.01, 0.955),
               ncols=len(series), frameon=False)

    # right: speedup over SciPy odeint
    sp = [odeint[c]/ours[c] for c in cases]
    ax2.barh(y - (0.18 if accel else 0), sp, height=0.34 if accel else 0.6, color=SLOT[0], zorder=2,
             label='this library')
    for yi, s in zip(y, sp):
        ax2.text(s*1.05, yi - (0.18 if accel else 0), f'{s:.1f}x', va='center', fontsize=9, color=TEXT)
    if accel:
        idx = [i for i, c in enumerate(cases) if c in accel]
        sa = [odeint[cases[i]]/accel[cases[i]] for i in idx]
        ax2.barh(y[idx] + 0.18, sa, height=0.34, color=SLOT[3], zorder=2, label='LAPACK (Accelerate)')
        for i, s in zip(idx, sa):
            ax2.text(s*1.05, y[i] + 0.18, f'{s:.1f}x', va='center', fontsize=9, color=TEXT)
    ax2.axvline(1.0, color=TEXT2, lw=1, zorder=3)
    ax2.set_xscale('log')
    ax2.set_xlim(0.5, max(sp)*2.2)
    ax2.set_xlabel('speedup over SciPy odeint (log scale; 1 = the same)')
    ax2.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}x'))

    for ax in (ax1, ax2):
        ax.grid(axis='x', which='major', color=GRID, lw=0.8, zorder=0)
        ax.tick_params(axis='y', length=0)
        for side in ('top', 'right', 'left'):
            ax.spines[side].set_visible(False)
    fig.suptitle('LSODA: this library vs SciPy (the same steps and evaluations)', x=0.01, y=1.0,
                 ha='left', fontsize=12, fontweight='bold')
    fig.subplots_adjust(top=0.86)
    fig.savefig(args.out, dpi=150, bbox_inches='tight', facecolor='white')
    print(args.out)


if __name__ == '__main__':
    main()
