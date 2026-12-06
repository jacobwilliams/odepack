"""Compare two result files of the benchmarks (odepack_bench --csv FILE).

    python bench/compare.py BASE.csv NEW.csv [--rtol RTOL]

For each case in both files: the median times and the speedup (base/new:
above 1 means NEW is faster), and a note if the work done (steps, f and
Jacobian evaluations) or the result (the checksum, to RTOL relative,
default 1e-6) changed. The cases in only one of the files are listed.
"""
import argparse
import csv


def read(path):
    """the comment lines (#) and the rows, by case"""
    comments, rows = [], {}
    with open(path) as fh:
        lines = []
        for line in fh:
            if line.startswith('#'):
                comments.append(line[1:].strip())
            else:
                lines.append(line)
    for row in csv.DictReader(lines):
        rows[row['case']] = row
    return comments, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('base')
    ap.add_argument('new')
    ap.add_argument('--rtol', type=float, default=1e-6, help='checksum tolerance (relative)')
    args = ap.parse_args()
    cbase, base = read(args.base)
    cnew, new = read(args.new)
    for label, comments in (('base', cbase), ('new', cnew)):
        for c in comments:
            print(f'{label:5s} {c}')
    print()
    print(f'{"case":24s} {"base (s)":>11s} {"new (s)":>11s} {"speedup":>8s}  notes')
    for case, b in base.items():
        if case not in new:
            continue
        n = new[case]
        tb, tn = float(b['median_s']), float(n['median_s'])
        notes = []
        for key, short in (('steps', 'steps'), ('f_evaluations', 'f'), ('jacobian_evaluations', 'jac')):
            if b[key] != n[key]:
                notes.append(f'{short} {b[key]}->{n[key]}')
        cb, cn = float(b['checksum']), float(n['checksum'])
        rel = abs(cn - cb)/max(abs(cb), 1e-300)
        if rel > args.rtol:
            notes.append(f'checksum differs by {rel:.1e}')
        print(f'{case:24s} {tb:11.4e} {tn:11.4e} {tb/tn:8.2f}  {", ".join(notes)}')
    only = [(c, 'base') for c in base if c not in new] + [(c, 'new') for c in new if c not in base]
    for case, where in only:
        print(f'{case:24s} (only in {where})')


if __name__ == '__main__':
    main()
