"""The two main results of the paper, worked out again on your own computer from the data in benchmark/. Takes three to ten minutes.

    pip install numpy pandas scipy
    python checks/by_yourself.py

1. What five ways of testing a map promise, against the error really found where rain stations opened later (paper, Table 13).
2. Whether one ratio, known before any error at the new stations is, corrects the everyday test (paper, Section 4.2). For this it uses the small tool in tool/.
Nothing here reads a saved result: every map, every promise and every error is made again. The random samples differ from those of the study, and the
tool chooses its variograms a little differently, so the numbers may differ from the paper by a point or two, and by up to four for target weighting at the most remote places, where a few errors carry
much of the weight."""
import os
import sys
import time
import numpy as np
from scipy.spatial import cKDTree
ROOT = os.path.abspath(f"{os.path.dirname(os.path.abspath(__file__))}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/benchmark", f"{ROOT}/tool"]
from geometry import NK, xyz
from map_error import expected_error
from maptests import block_of, match_distances, nearest_outside, rake
from score import _krige, score

PAPER = {"leave one out": (-4, -29), "leave three out": (9, -21), "200 km blocks": (30, -4), "distance matching": (-1, -7), "target weighting": (-1, -5), "leave one out, divided by its ratio": (-1, -3)}
SAMPLE, CLOSE = 1000, 4                                                                    # hidden stations a map; points that chance may add


def five(way):
    """One of the five ways of testing as a function for score(): it sees the old stations, and only the places of the new ones."""
    def method(old, new, predict):
        A, B = xyz(old.lat, old.lon), xyz(new.lat, new.lon); y, v = old.rain.values, (old.attrs["range_km"], old.attrs["nugget_share"]); tree = cKDTree(A); s = np.random.default_rng(1).permutation(len(A))[:SAMPLE]; k = min(len(A), 300 + NK + 1); D, near = (q[:, 1:] for q in tree.query(A[s], k=k)); to = tree.query(B)[0]
        if way == "200 km blocks":
            b = block_of(old.lat, old.lon); near = nearest_outside(tree, A[s], b[s], b); s, near = s[near[:, 0] >= 0], near[near[:, 0] >= 0]
        elif way == "leave three out":
            near = near[:, 2:2 + NK]
        elif way == "distance matching":
            near = np.take_along_axis(near, match_distances(D, to, min(D.shape[1] - NK, len(A) // 2))[:, None] + np.arange(NK), 1)
        e = np.abs(_krige(A, y, A[s], near[:, :NK], v) - y[s]); return rake([D[:, 0], old.height.values[s]], [to, new.height.values]) @ e if way == "target weighting" else e.mean()
    return method


def corrected(old, new, predict):
    """The promise of leave one out, divided by its ratio: mean stated uncertainty at the hidden stations over that at the new places."""
    T = expected_error(old.lon, old.lat, old.rain, new.lon, new.lat, most=SAMPLE)[0].iloc[0]; return T["promised error"] / T["uncertainty there / at the targets"]


if __name__ == "__main__":
    np.seterr(invalid="ignore")                                                            # a map where no old station is like the new ones gives no number and is left out
    t = time.time(); good = True; print("278 maps, 35,478 places where a rain station opened later. Gap between promised and real error, in percent.\nBelow zero: the test promised too little error.\n"); print(f"{'':38s}{'all new places':>22s}{'the most remote ones':>26s}\n{'':38s}{'here':>11s}{'paper':>11s}{'here':>15s}{'paper':>11s}")
    for way, paper in PAPER.items():
        here = [score(corrected if way.endswith("ratio") else five(way), places=p).gap for p in ("all", "remote")]; good &= all(abs(a - b) <= CLOSE for a, b in zip(here, paper)); print(f"{way:38s}{here[0]:11.1f}{paper[0]:11d}{here[1]:15.1f}{paper[1]:11d}", flush=True)
    print(f"\n{'All twelve numbers agree with the paper to within ' + str(CLOSE) + ' points.' if good else 'At least one number is more than ' + str(CLOSE) + ' points away from the paper. Please tell the author.'} ({(time.time() - t) / 60:.0f} minutes)")
