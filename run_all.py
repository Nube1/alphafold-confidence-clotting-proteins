"""Run the whole analysis in order. Works offline; takes about three minutes.

    python run_all.py            rerun in analysis/ and overwrite the tables and figures there
    python run_all.py --no-figures

Each script reads and writes files in the analysis folder, so it is run from there.
"""
import pathlib, subprocess, sys, time

STEPS = ['analyse.py', 'study.py', 'extended.py', 'model_selection.py', 'review_extras.py', 'burial.py', 'phenotype.py', 'matched.py', 'figures.py']


def run(folder, figures=True, quiet=False):
    for step in STEPS:
        if step == 'figures.py' and not figures:
            continue
        start = time.time()
        subprocess.run([sys.executable, step], cwd=folder, check=True,
                       stdout=subprocess.DEVNULL if quiet else None)
        print(f'{step:22s} {time.time() - start:5.0f} s', flush=True)


if __name__ == '__main__':
    run(pathlib.Path(__file__).resolve().parent / 'analysis', figures='--no-figures' not in sys.argv)
