"""The lsoda_* benchmark cases of odepack_bench, run with SciPy's LSODA.

    python bench/scipy_lsoda.py [--quick] [--min-time SECONDS] [--csv FILE]
                                [--interface odeint|solve_ivp] [FILTER]

The problems, Jacobians (user or internal, full or banded), tolerances,
initial values and end times are those of bench/odepack_bench.f90; the
right-hand sides and Jacobians are vectorized NumPy. The results have the
format of odepack_bench --csv (the same case names), so that

    python bench/compare.py SCIPY.csv FORTRAN.csv

gives the speedup of this library over SciPy (pixi run bench-scipy does all
of it). Each case is timed as odepack_bench does: repeated until it has run
for at least the minimum time (and at least 3 times); the best and median
times, and the statistics and checksum of the last run.

* `--interface odeint` (default): scipy.integrate.odeint, one call that
  integrates from t0 to tf (ITASK = 1, as odepack_bench).
* `--interface solve_ivp`: solve_ivp(method='LSODA'), which takes the steps
  one at a time from Python (ITASK = 5): more overhead per step.

Every evaluation of f or the Jacobian is a call into Python, so the times
include that overhead, as they would for any SciPy user.
"""
import argparse
import platform
import statistics
import sys
import time

import numpy as np
import scipy
from scipy.integrate import odeint, solve_ivp


# ---------------------------------------------------------------------------
# the problems: each returns a dict with n, f(t, y), jac(t, y) or None,
# ml/mu (None: full), rtol, atol, y0, tf

def robertson():
    def f(t, y):
        d1 = -0.04*y[0] + 1.0e4*y[1]*y[2]
        d3 = 3.0e7*y[1]*y[1]
        return np.array([d1, -d1 - d3, d3])

    def jac(t, y):
        p12, p13, p32 = 1.0e4*y[2], 1.0e4*y[1], 6.0e7*y[1]
        return np.array([[-0.04, p12, p13],
                         [0.04, -p12 - p32, -p13],
                         [0.0, p32, 0.0]])
    return dict(n=3, f=f, jac=jac, rtol=1.0e-4, atol=np.array([1.0e-6, 1.0e-10, 1.0e-6]),
                y0=np.array([1.0, 0.0, 0.0]), tf=4.0e10)


def hires():
    def f(t, y):
        d = np.empty(8)
        d[0] = -1.71*y[0] + 0.43*y[1] + 8.32*y[2] + 0.0007
        d[1] = 1.71*y[0] - 8.75*y[1]
        d[2] = -10.03*y[2] + 0.43*y[3] + 0.035*y[4]
        d[3] = 8.32*y[1] + 1.71*y[2] - 1.12*y[3]
        d[4] = -1.745*y[4] + 0.43*y[5] + 0.43*y[6]
        d[5] = -280.0*y[5]*y[7] + 0.69*y[3] + 1.71*y[4] - 0.43*y[5] + 0.69*y[6]
        d[6] = 280.0*y[5]*y[7] - 1.81*y[6]
        d[7] = -d[6]
        return d
    return dict(n=8, f=f, jac=None, rtol=1.0e-6, atol=1.0e-8,
                y0=np.array([1.0, 0, 0, 0, 0, 0, 0, 0.0057]), tf=321.8122)


def vdp1000():
    mu = 1000.0

    def f(t, y):
        return np.array([y[1], mu*(1.0 - y[0]**2)*y[1] - y[0]])
    return dict(n=2, f=f, jac=None, rtol=1.0e-6, atol=1.0e-6, y0=np.array([2.0, 0.0]), tf=3000.0)


def dense(n):
    i = np.arange(1, n + 1)
    lam = 10.0**(4.0*(i - 1)/(n - 1))
    cmat = np.sin(i[:, None] + 2*i[None, :])/n

    def f(t, y):
        return -lam*(y - 1.0) + cmat @ (y**2/(1.0 + y**2))

    def jac(t, y):
        pd = cmat*(2.0*y/(1.0 + y**2)**2)[None, :]
        pd[np.diag_indices(n)] -= lam
        return pd
    return dict(n=n, f=f, jac=jac, rtol=1.0e-6, atol=1.0e-6, y0=np.zeros(n), tf=10.0)


def bruss1d_band(nb):
    cb = (1.0/50.0)*(nb + 1)**2
    x = np.arange(1, nb + 1)/(nb + 1)
    y0 = np.empty(2*nb)
    y0[0::2] = 1.0 + np.sin(2.0*np.pi*x)
    y0[1::2] = 3.0

    def f(t, y):
        u, v = y[0::2], y[1::2]
        up = np.concatenate(([1.0], u, [1.0]))
        vp = np.concatenate(([3.0], v, [3.0]))
        d = np.empty(2*nb)
        d[0::2] = 1.0 + u*u*v - 4.0*u + cb*(up[:-2] - 2.0*u + up[2:])
        d[1::2] = 3.0*u - u*u*v + cb*(vp[:-2] - 2.0*v + vp[2:])
        return d

    def jac(t, y):
        # banded, ml = mu = 2: pd[r - c + mu, c] = df_r/dy_c
        u, v = y[0::2], y[1::2]
        pd = np.zeros((5, 2*nb))
        pd[2, 0::2] = 2.0*u*v - 4.0 - 2.0*cb      # (iu, iu)
        pd[1, 1::2] = u*u                         # (iu, iv)
        pd[3, 0::2] = 3.0 - 2.0*u*v               # (iv, iu)
        pd[2, 1::2] = -u*u - 2.0*cb               # (iv, iv)
        pd[0, 2:] = cb                            # (k-2, k): the neighbour to the right
        pd[4, :-2] = cb                           # (k+2, k): the one to the left
        return pd
    return dict(n=2*nb, f=f, jac=jac, ml=2, mu=2, rtol=1.0e-6, atol=1.0e-6, y0=y0, tf=10.0)


def diff2d_band(m):
    h = 1.0/(m + 1)
    cd = 0.02/h**2
    g = np.arange(1, m + 1)*h - 0.5
    # unknown k = i + (j-1) m is grid point (i, j): column-major
    y0 = np.exp(-50.0*(g[:, None]**2 + g[None, :]**2)).ravel(order='F')

    def f(t, y):
        u = y.reshape((m, m), order='F')
        p = np.zeros((m + 2, m + 2))
        p[1:-1, 1:-1] = u
        lap = p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:] - 4.0*u
        return (cd*lap + u*(1.0 - u)).ravel(order='F')
    return dict(n=m*m, f=f, jac=None, ml=m, mu=m, rtol=1.0e-6, atol=1.0e-8, y0=y0, tf=10.0)


# ---------------------------------------------------------------------------

def run_odeint(p):
    y, info = odeint(p['f'], p['y0'], [0.0, p['tf']], Dfun=p['jac'], ml=p.get('ml'), mu=p.get('mu'),
                     rtol=p['rtol'], atol=p['atol'], mxstep=1000000, full_output=True, tfirst=True)
    if info['message'] != 'Integration successful.':
        sys.exit(f'odeint: {info["message"]}')
    return y[-1], info['nst'][-1], info['nfe'][-1], info['nje'][-1]


def run_solve_ivp(p):
    kw = {}
    if p['jac'] is not None:
        kw['jac'] = p['jac']
    if p.get('ml') is not None:
        kw.update(lband=p['ml'], uband=p['mu'])
    r = solve_ivp(p['f'], (0.0, p['tf']), p['y0'], method='LSODA', rtol=p['rtol'], atol=p['atol'], **kw)
    if not r.success:
        sys.exit(f'solve_ivp: {r.message}')
    nst = r.t.size - 1
    return r.y[:, -1], nst, r.nfev, r.njev


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--quick', action='store_true', help='the smallest size of each problem only')
    ap.add_argument('--min-time', type=float, default=None, help='minimum time per case (s)')
    ap.add_argument('--csv', help='also write the results to this file')
    ap.add_argument('--interface', choices=('odeint', 'solve_ivp'), default='odeint')
    ap.add_argument('filter', nargs='?', default='', help='only the cases whose names contain it')
    args = ap.parse_args()
    min_time = args.min_time if args.min_time is not None else (0.05 if args.quick else 0.5)
    run = run_odeint if args.interface == 'odeint' else run_solve_ivp

    first = slice(0, 1) if args.quick else slice(None)
    cases = [('lsoda_robertson', robertson), ('lsoda_hires', hires), ('lsoda_vdp1000', vdp1000)]
    cases += [('lsoda_dense', lambda n=n: dense(n)) for n in [50, 100, 250][first]]
    cases += [('lsoda_bruss1d_band', lambda: bruss1d_band(500))]
    cases += [('lsoda_diff2d_band', lambda m=m: diff2d_band(m)) for m in [20, 50][first]]

    header = [f'SciPy {scipy.__version__} LSODA ({args.interface}), NumPy {np.__version__}, '
              f'Python {platform.python_version()}', f'machine: {platform.machine()} {platform.system()}']
    for h in header:
        print('#', h)
    print(f'# minimum time per case: {min_time:.2e} s\n')
    print(f'{"case":>24s}{"n":>8s}{"runs":>8s}{"best (s)":>12s}{"median (s)":>12s}'
          f'{"steps":>9s}{"f":>9s}{"jac":>9s}{"checksum":>16s}')
    out = None
    if args.csv:
        out = open(args.csv, 'w')
        for h in header:
            out.write(f'# {h}\n')
        out.write('case,n,runs,best_s,median_s,steps,f_evaluations,jacobian_evaluations,checksum\n')
    for name, make in cases:
        p = make()
        label = f'{name}({p["n"]})'
        if args.filter not in label:
            continue
        times = []
        while sum(times) < min_time or len(times) < 3:
            t0 = time.perf_counter()
            y, nst, nfe, nje = run(p)
            times.append(time.perf_counter() - t0)
        best, median = min(times), statistics.median(times)
        checksum = float(np.sqrt(np.mean(y**2)))
        print(f'{label:>24s}{p["n"]:8d}{len(times):8d}{best:12.4e}{median:12.4e}'
              f'{nst:9d}{nfe:9d}{nje:9d}{checksum:16.8e}', flush=True)
        if out:
            out.write(f'{label},{p["n"]},{len(times)},{best:.5e},{median:.5e},{nst},{nfe},{nje},{checksum:.10e}\n')
    if out:
        out.close()


if __name__ == '__main__':
    main()
