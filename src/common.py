"""What stages 2 to 5 share: networks, day counts and the rain of old stations. Nothing here can reach a sealed amount."""
import functools
import os
import pickle
from multiprocessing import Pool
import numpy as np
import pandas as pd
from gap import CELLS, LEAST, errors
from geometry import load_networks, xyz
from totals import days_in

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SEED, FULL = 20261223, 350                                      # random seed; days a yearly total needs
KINDS = ("new", "swap", "placebo")


@functools.lru_cache(None)
def networks():
    """All networks with their number (alphabetical order) and their stations' places on the globe."""
    return {k: (i, g, xyz(g.lat, g.lon)) for i, (k, g) in enumerate(sorted(load_networks(f"{ROOT}/data_meta").items()))}


@functools.lru_cache(4)
def open_file(T):
    return pd.read_csv(f"{ROOT}/data/totals/{T + 4}.csv", index_col="id")


def has_total(g, T, rule="main", full=FULL):
    """Stations with a valid total for T + 4: enough days covered and some rain."""
    o = open_file(T).reindex(g.id)
    return ((o[f"days_{rule}"] >= full) & (o[f"wet_{rule}"] == 1)).values


def rain_of_old(g, T, rule="main"):
    """ln(mm in a full year + 10) for stations opened by T; missing for every other station."""
    o = open_file(T).reindex(g.id)
    return np.log(o[f"rain_{rule}"].astype(float).values / 10 * days_in(T + 4) / np.maximum(o[f"days_{rule}"].values, 1) + 10)


def saved(kind, net, T):
    path = f"{ROOT}/data/waves/{kind}/{net}_{T}.pkl"
    return pickle.load(open(path, "rb")) if os.path.exists(path) else None


def waves_of(kind):
    """(network, T) of every saved wave, in order."""
    return sorted((n, int(t)) for n, t in (f[:-4].split("_") for f in os.listdir(f"{ROOT}/data/waves/{kind}") if f.endswith(".pkl")))


def least():
    """New stations a country needs: 20, or 10 if fewer than 10 countries would qualify. Decided from counts alone."""
    C = pd.read_csv(f"{ROOT}/results/countries_new.csv"); return LEAST if ((C.new >= LEAST) & (C.cells >= CELLS)).sum() >= 10 else 10


def wave_errors(job):
    """Errors in one wave, with what the comparisons need to know about its stations. Errors at sealed stations come out as missing."""
    kind, net, T = job; _, g, X = networks()[net]; r = saved(kind, net, T); e = errors(r, rain_of_old(g, T), X)
    assert all(np.isfinite(v).all() for v in (e["remote"], e["hidden"], *e["tests"].values())) and (np.isnan(e["new"]) if kind != "placebo" else np.isfinite(e["new"])).all()
    slim = lambda q: q and {k: q[k] for k in ("cell", "ix", "w") if k in q}
    return net, T, dict(matched=r["matched"], far=r["far"], tests={k: slim(q) for k, q in r["tests"].items()}, **{k: slim(r[k]) for k in ("new", "remote", "hidden")}), e


def by_country(kind):
    """country -> [(stations, errors) of each wave]"""
    out = {}
    with Pool(2) as pool:
        for net, T, r, e in pool.imap(wave_errors, [(kind, n, T) for n, T in waves_of(kind)]):
            out.setdefault(net[:2], []).append((r, e))
    return out
