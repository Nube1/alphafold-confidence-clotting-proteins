"""Check that the analysis reproduces the result tables kept in this repository.

Copies analysis/ to a temporary folder, deletes every result table in the copy, reruns the
scripts there and compares each regenerated table with the committed one, cell by cell.
Numbers must agree to within 1e-6 (absolute) or 1e-5 (relative); text must be identical.
The folder analysis/ itself is not changed. Exits with status 1 if any table differs.

    python verify.py
"""
import csv, math, pathlib, shutil, sys, tempfile
import run_all

HERE = pathlib.Path(__file__).resolve().parent
INPUT_TABLES = {'pdb_observed.csv'}          # made by fetch_coverage.py, which needs network access


def same(a, b):
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    return math.isclose(x, y, rel_tol=1e-5, abs_tol=1e-6)


def main():
    kept = HERE / 'analysis'
    with tempfile.TemporaryDirectory() as tmp:
        work = pathlib.Path(tmp) / 'analysis'
        shutil.copytree(kept, work, ignore=shutil.ignore_patterns('__pycache__', '*.png'))
        tables = sorted(p.name for p in kept.glob('*.csv') if p.name not in INPUT_TABLES)
        for name in tables:
            (work / name).unlink()
        run_all.run(work, figures=False, quiet=True)
        failed = 0
        for name in tables:
            if not (work / name).exists():
                print('NOT REGENERATED', name); failed += 1; continue
            old = list(csv.reader(open(kept / name, newline='')))
            new = list(csv.reader(open(work / name, newline='')))
            bad = len(old) != len(new) or any(
                len(r) != len(s) or not all(same(a, b) for a, b in zip(r, s)) for r, s in zip(old, new))
            cells = sum(len(r) for r in old)
            print(f'{"DIFFERS" if bad else "ok":8s}{name:28s}{cells:7d} cells')
            failed += bad
    print(f'{len(tables) - failed} of {len(tables)} tables reproduced')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
