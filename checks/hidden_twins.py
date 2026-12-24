"""Does a station that was hidden with a twin ever help to predict it? For every wave of the main study and every hidden twin, from the list of old stations in the station
files: the 16 stations that the prediction uses must be those that follow the hidden ones in distance. Uses places and day counts, no rain.
python checks/hidden_twins.py      (after src/prepare.py; a minute)"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from common import has_total, networks, saved, waves_of
from geometry import split_wave

n = wrong = 0
for net, T in waves_of("new"):
    r = saved("new", net, T); h = r["hidden"]
    if h:
        _, g, X = networks()[net]; old = split_wave(g, X, T, valid=has_total(g, T))[0]
        for st, m, nbr in zip(h["st"], h["m"], h["nbr"]):
            d = np.linalg.norm(X[old] - X[st], axis=1); o = np.argsort(d, kind="stable"); hidden = old[o[:m]]; n += 1
            wrong += bool(set(hidden) & set(nbr)) or st not in hidden or not np.allclose(np.sort(np.linalg.norm(X[nbr] - X[st], axis=1)), d[o[m:m + 16]])
print(f"{n:,} hidden twins, {wrong} predicted with a station that should be hidden"); sys.exit(wrong > 0)
