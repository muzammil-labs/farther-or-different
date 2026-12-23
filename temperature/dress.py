"""Dress rehearsal: the whole real run on made-up temperature, in a copy of the repository. It starts from the files that totals.py leaves behind
and ends with the three verdicts. Two things are tested:
1. Every script runs in its order. Until the opening the sealed files are taken away, so a script that reached for them would stop.
2. The fast way of rehearse.py gives the same numbers as the real scripts, for this world.
python temperature/dress.py FOLDER [number of the world, 900]      about ten minutes. FOLDER must not exist yet."""
import hashlib
import os
import subprocess
import sys
import time
import numpy as np
import pandas as pd
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
from common import networks
from geometry import WAVES
from opened import made_up
from rehearse import full_years, that_count, wave, world
from totals import group_of
from verdicts import verdict
DRAW = 0


def files(study, number):
    """What totals.py would leave: complete months, means of old stations in the open, means of new ones under seal, checksums."""
    Y = {net: made_up(net, number) for net in networks()}; names = []
    for d in ("data/totals", "data/sealed", "results"):
        os.makedirs(f"{study}/{d}")
    for T in WAVES:
        O, S = [], []
        for net, (_, g, _) in networks().items():
            full, group = full_years(net, T, DRAW), group_of(g["first"].values, T + 4); there = (g["last"].values >= T + 4) & (group != "other"); O.append(pd.DataFrame(dict(id=g.id, group=group, months=np.where(full, 12, 7), mean=np.where(full & (group == "old"), Y[net], np.nan)))[there]); S.append(pd.DataFrame(dict(id=g.id, mean=Y[net]))[full & (group == "new")])
        for d, q in (("sealed", S), ("totals", O)):
            pd.concat(q).to_csv(f"{study}/data/{d}/{T + 4}.csv", index=False, float_format="%.17g"); names.append(f"data/{d}/{T + 4}.csv")
    open(f"{study}/results/checksums.txt", "w").writelines(f"{hashlib.sha256(open(f'{study}/{f}', 'rb').read()).hexdigest()}  {f}\n" for f in names)


def fast(number):
    """The same world by the fast way, with the map's variogram chosen as in the real run."""
    W = that_count([w for net, (_, g, _) in networks().items() if len(g) >= 52 for T in WAVES for w in [wave(net, T, full_years(net, T, DRAW), (("A", number),), real_map=True)] if w]); one = {w["country"]: 1.0 for w in W}; return world(W, 0, one, one)[0]


def main():
    folder, number = os.path.abspath(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 900; assert not os.path.exists(folder); t0 = time.time(); repo, study = f"{folder}/repo", f"{folder}/repo/temperature"; git = lambda *a: subprocess.run(["git", "-C", repo, "-c", "user.name=rehearsal", "-c", "user.email=none", *a], check=True, capture_output=True, text=True).stdout
    subprocess.run(["git", "clone", "-q", "--no-hardlinks", f"{ROOT}/..", repo], check=True)
    for f in ("ghcnd-inventory.txt", "ghcnd-stations.txt"):
        os.symlink(os.path.abspath(f"{ROOT}/../data_meta/{f}"), f"{repo}/data_meta/{f}")
    files(study, number); sealed, away = f"{study}/data/sealed", f"{folder}/away"; os.rename(sealed, away)

    def run(*words):
        p = subprocess.run([sys.executable, "-W", "ignore", f"{study}/{words[0]}", *words[1:]], cwd="/", capture_output=True, text=True); open(f"{folder}/log.txt", "a").write(f"\n===== {' '.join(words)}\n{p.stdout}{p.stderr}")
        if p.returncode:
            print(p.stdout[-1500:], p.stderr[-2500:]); raise SystemExit(f"STOPPED at {' '.join(words)}")
        print(f"{time.time() - t0:5.0f} s  {' '.join(words)}", flush=True); return p.stdout
    for words in (("src/prepare.py",), ("src/placebo.py",), ("src/promise.py",), ("explore/targets.py",), ("foretold.py",)):
        run(*words)
    os.rename(away, sealed); git("add", "-A"); git("commit", "-qm", "promises and foretold gaps"); print(run("src/main.py", "--open"))
    for words in (("explore/targets.py", "--opened"), ("foretold.py", "--check"), ("explore/three_uses.py",), ("explore/variograms.py",), ("explore/other_rules.py",)):
        run(*words)
    print(run("verdicts.py")); assert "run-c-frozen" in git("tag"); V = pd.read_csv(f"{study}/results/c_verdicts.csv").set_index("prediction"); worst = 0
    for name, c in fast(number).items():
        assert V.verdict[name] == verdict(name, c) and V.stations[name] == c["stations"], (name, V.verdict[name]); d = max(abs(V.loc[name, k] - v) for k, v in c.items()); worst = max(worst, d); assert d < 1e-4, (name, d)
    print(f"the fast way gives the same three verdicts and the same numbers (largest difference {worst:.1e}); {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
