from pathlib import Path
import csv, time
ROOT = Path(__file__).resolve().parent
OUT = ROOT.parent/'latex'/'hasil'
FIG = ROOT.parent/'latex'/'fig'
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)


def save(name, rows):
    with open(OUT/(name+'.csv'), 'w', newline='') as f:
        csv.writer(f).writerows(rows)


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


class Timer:
    def __init__(self, n): self.n = n
    def __enter__(self): self.t = time.time()
    def __exit__(self, *a): print(f'[{self.n}] {time.time()-self.t:.1f} s')
