"""What is known about every place without any rain gauge: height and terrain, distance to the sea, the climate of a weather model, greenness seen
from satellites, and the weather of each year in an older reanalysis that takes in no rain gauge. Used as predictors in environment/forest.py.
python environment/predictors.py download     about 7 GB pass through, 1 GB stays in environment/data/raw
python environment/predictors.py build        environment/data/static.pkl and yearly.pkl, one row for each station
Sources (all open):
  height     Terrain Tiles on AWS (Mapzen/Tilezen; SRTM, GMTED, ETOPO1 and national data), Terrarium tiles, zoom 7 and 5
  climate    ERA5 means 1990 to 2019, 0.25 degrees (Hersbach et al. 2020; WeatherBench 2 copy, Rasp et al. 2024), three days in each month
  greenness  NOAA climate data record of AVHRR NDVI, version 5, every tenth day of 2003
  each year  NCEP/NCAR reanalysis 1 (Kalnay et al. 1996), monthly means since 1948, about 1.9 degrees"""
import concurrent.futures as cf
import io
import os
import pickle
import re
import sys
import time
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = f"{HERE}/.."; sys.path.insert(0, f"{ROOT}/src")
from geometry import load_networks, xyz
RAW, OUT = f"{HERE}/data/raw", f"{HERE}/data"
TILES, ERA5 = "https://elevation-tiles-prod.s3.amazonaws.com/terrarium", "https://storage.googleapis.com/weatherbench2/datasets/era5-hourly-climatology/1990-2019_6h_1440x721.zarr"
GREEN, NCEP = "https://noaa-cdr-ndvi-pds.s3.amazonaws.com", "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/surface_gauss"
CLIMATE = dict(rain="total_precipitation_6hr", warm="2m_temperature", east="10m_u_component_of_wind", north="10m_v_component_of_wind", vapour="total_column_water_vapour", cloud="total_cloud_cover"); YEARLY = dict(rain="prate.sfc", warm="air.2m", humid="shum.2m", east="uwnd.10m", north="vwnd.10m")
Z, PX = 7, 256


def fetch(url, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:
            if getattr(e, "code", 0) in (403, 404) or k == tries - 1:
                raise
            time.sleep(2 ** k)


def stations(countries=None):
    """All stations of the rain networks, by default of the 13 countries that count in the study."""
    keep = countries or list(pd.read_csv(f"{ROOT}/results/countries_new.csv").query("tests").country); g = pd.concat([q for k, q in load_networks(f"{ROOT}/data_meta").items() if k[:2] in keep]); return g.drop_duplicates("id").reset_index(drop=True)


def pixel(lat, lon, zoom):
    """Column and row in the world picture of web Mercator tiles."""
    n = PX * 2 ** zoom; s = np.sin(np.radians(np.clip(lat, -85, 85))); return (np.asarray(lon) + 180) / 360 * n, (0.5 - np.log((1 + s) / (1 - s)) / (4 * np.pi)) * n


def heights(tiles, zoom, path):
    """Tiles as one picture of heights in metres, kept on disk. Tiles that are not asked for stay at 0."""
    from PIL import Image
    n = PX * 2 ** zoom; M = np.lib.format.open_memmap(path, mode="w+", dtype=np.int16, shape=(n, n))

    def one(t):
        x, y = t; a = np.asarray(Image.open(io.BytesIO(fetch(f"{TILES}/{zoom}/{x}/{y}.png"))).convert("RGB"), np.float32); M[y * PX:(y + 1) * PX, x * PX:(x + 1) * PX] = np.round(a[..., 0] * 256 + a[..., 1] + a[..., 2] / 256 - 32768)
    with cf.ThreadPoolExecutor(24) as pool:
        list(pool.map(one, sorted(tiles)))
    M.flush(); print(f"{len(tiles)} height tiles at zoom {zoom}", flush=True)


def climate():
    """ERA5 climate of three days in the middle of every month, as 12 monthly maps for each quantity."""
    from numcodecs import get_codec
    codec = get_codec(dict(id="blosc", clevel=5, shuffle=1, cname="lz4", blocksize=0)); part = lambda name, h, d: np.frombuffer(codec.decode(fetch(f"{ERA5}/{name}/{h}.{d}.0.0")), "<f4").reshape(3, 3, 721, 1440)[:3 if h == 0 else 1]
    lat = np.frombuffer(codec.decode(fetch(f"{ERA5}/latitude/0")), "<f4"); out = dict(lat=lat.copy())

    def month(job):
        name, m = job; a = np.concatenate([part(name, h, 5 + 10 * m) for h in (0, 1)]); return a.mean((0, 1)).astype(np.float32)
    with cf.ThreadPoolExecutor(4) as pool:
        for k, name in CLIMATE.items():
            out[k] = np.stack(list(pool.map(month, [(name, m) for m in range(12)]))); print("climate:", name, float(np.nanmean(out[k])), flush=True)
    np.savez(f"{RAW}/climate.npz", **out)


def greenness(year=2003):
    """Highest NDVI of each season from every tenth day: clouds only ever lower it."""
    import h5py
    keys, token = [], ""
    while True:
        s = fetch(f"{GREEN}/?list-type=2&prefix=data/{year}/{token}").decode(); keys += re.findall(r"<Key>([^<]+\.nc)</Key>", s); t = re.search(r"<NextContinuationToken>([^<]+)<", s)
        if not t:
            break
        token = "&continuation-token=" + urllib.parse.quote(t.group(1))
    keys = sorted(keys)[::10]; best = np.full((4, 3600, 7200), -9999, np.int16)

    def one(k):
        with h5py.File(io.BytesIO(fetch(f"{GREEN}/{k}")), "r") as f:
            return int(re.search(rf"_{year}(\d\d)\d\d_", k).group(1)), f["NDVI"][0], float(f["latitude"][0])
    with cf.ThreadPoolExecutor(3) as pool:
        for m, a, top in pool.map(one, keys):
            q = best[(m % 12) // 3]; np.maximum(q, np.where(a > 10000, -9999, a), out=q); assert top > 0, "the first row should be the north"
    np.save(f"{RAW}/green.npy", best); print(f"greenness: {len(keys)} days of {year}", flush=True)


def download():
    os.makedirs(RAW, exist_ok=True); s = stations(); print(len(s), "stations", flush=True)
    for f in YEARLY.values():
        if not os.path.exists(f"{RAW}/{f}.nc"):
            open(f"{RAW}/{f}.nc", "wb").write(fetch(f"{NCEP}/{f}.mon.mean.nc"))
    if not os.path.exists(f"{RAW}/z5.npy"):
        heights([(x, y) for x in range(32) for y in range(32)], 5, f"{RAW}/z5.npy")
    if not os.path.exists(f"{RAW}/z7.npy"):
        x, y = (v.astype(int) // PX for v in pixel(s.lat.values, s.lon.values, Z)); n = 2 ** Z; heights({((a + i) % n, min(max(b + j, 0), n - 1)) for a, b in set(zip(x, y)) for i in (-1, 0, 1) for j in (-1, 0, 1)}, Z, f"{RAW}/z7.npy")
    if not os.path.exists(f"{RAW}/climate.npz"):
        climate()
    if not os.path.exists(f"{RAW}/green.npy"):
        greenness()


def terrain(lat, lon):
    """Height above the sea, mean height and roughness within 10 and 50 km, and the slope from west to east and south to north over 40 km."""
    M = np.load(f"{RAW}/z7.npy", mmap_mode="r"); n = M.shape[0]; X, Y = pixel(lat, lon, Z); out = np.full((len(lat), 7), np.nan); tx, ty = X.astype(int) // PX, Y.astype(int) // PX
    for (a, b), who in pd.Series(np.arange(len(lat))).groupby([tx, ty]).indices.items():
        A = np.maximum(M[np.ix_(np.clip(np.arange((b - 1) * PX, (b + 2) * PX), 0, n - 1), np.arange((a - 1) * PX, (a + 2) * PX) % n)], 0).astype(float); C1, C2 = (np.pad(np.cumsum(np.cumsum(q, 0), 1), ((1, 0), (1, 0))) for q in (A, A * A)); px, py = X[who] - (a - 1) * PX, Y[who] - (b - 1) * PX; km = 40075.017 * np.cos(np.radians(lat[who])) / n

        def box(cx, cy, r):
            lo = lambda c: np.clip(np.floor(c - r / km), 0, 3 * PX - 1).astype(int); hi = lambda c: np.clip(np.floor(c + r / km) + 1, 1, 3 * PX).astype(int); x0, x1, y0, y1 = lo(cx), hi(cx), lo(cy), hi(cy); k = (x1 - x0) * (y1 - y0); f = lambda C: (C[y1, x1] - C[y0, x1] - C[y1, x0] + C[y0, x0]) / k; m = f(C1); return m, np.sqrt(np.maximum(f(C2) - m ** 2, 0))
        (m10, s10), (m50, s50) = box(px, py, 10), box(px, py, 50); step = 20 / km; e, w, no, so = (box(px + i * step, py + j * step, 10)[0] for i, j in ((1, 0), (-1, 0), (0, -1), (0, 1))); out[who] = np.c_[A[py.astype(int), px.astype(int)], m10, s10, m50, s50, (e - w) / 40, (no - so) / 40]
    return out


def to_the_sea(lat, lon):
    """Distance to the open sea in km."""
    sea, k = ndimage.label(np.load(f"{RAW}/z5.npy") <= 0); size = np.bincount(sea.ravel()); size[0] = 0; ocean = sea == size.argmax(); edge = ocean & ndimage.binary_dilation(~ocean); y, x = np.nonzero(edge); n = ocean.shape[0]; lo = x / n * 360 - 180; la = np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * y / n)))); return cKDTree(xyz(la, lo)).query(xyz(lat, lon))[0]


def between(F, lats, lat, lon):
    """Values of maps F (map, latitude, longitude from 0) at places, linear between grid points."""
    if lats[0] > lats[-1]:
        lats, F = lats[::-1], F[:, ::-1]
    n = F.shape[2]; u = np.interp(lat, lats, np.arange(len(lats))); i = np.minimum(u.astype(int), len(lats) - 2); a = u - i; v = (np.asarray(lon) % 360) / 360 * n; j = v.astype(int) % n; b = v - np.floor(v); k = (j + 1) % n
    return ((1 - a) * ((1 - b) * F[:, i, j] + b * F[:, i, k]) + a * ((1 - b) * F[:, i + 1, j] + b * F[:, i + 1, k])).T


def build():
    import h5py
    s = stations(); lat, lon = s.lat.values, s.lon.values; t = terrain(lat, lon); z = np.where(np.isnan(s.elev), t[:, 0], s.elev); S = pd.DataFrame(dict(height=z, above_10km=z - t[:, 1], rough_10km=t[:, 2], above_50km=z - t[:, 3], rough_50km=t[:, 4], slope_east=t[:, 5], slope_north=t[:, 6], sea=np.log(to_the_sea(lat, lon) + 1)), index=s.id)
    C = np.load(f"{RAW}/climate.npz"); m = {k: between(C[k], C["lat"], lat, lon) for k in CLIMATE}; season = np.array([0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 0])
    for q, name in enumerate(("winter", "spring", "summer", "autumn")):
        S[f"era5_rain_{name}"] = np.log(np.maximum(m["rain"][:, season == q].mean(1), 0) * 4000 + 0.1)       # mm a day
    S["era5_warm"], S["era5_warm_range"] = m["warm"].mean(1), np.ptp(m["warm"], axis=1)
    for k in ("east", "north", "vapour", "cloud"):
        S[f"era5_{k}"] = m[k].mean(1)
    G = np.load(f"{RAW}/green.npy"); r, c = np.floor((90 - lat) / 0.05).astype(int), np.floor((lon + 180) / 0.05).astype(int); W = np.stack([G[:, np.clip(r + i, 0, 3599), (c + j) % 7200] for i in range(-2, 3) for j in range(-2, 3)]).astype(float); W[W < -2000] = np.nan
    with np.errstate(all="ignore"):
        import warnings
        warnings.simplefilter("ignore"); g = np.nanmean(W, axis=0) / 10000; S["green"], S["green_range"] = np.nanmean(g, axis=0), np.nanmax(g, axis=0) - np.nanmin(g, axis=0)
    print("missing:", S.isna().sum()[S.isna().sum() > 0].to_dict()); S = S.fillna(S.median()); Y = {}
    for k, f in YEARLY.items():
        with h5py.File(f"{RAW}/{f}.nc", "r") as h:
            name = f.split(".")[0]; v = h[name]; a = v[:].astype(np.float32); a = np.where(a == v.attrs.get("missing_value", np.nan), np.nan, a) * v.attrs.get("scale_factor", 1) + v.attrs.get("add_offset", 0); lats = h["lat"][:]; hours = h["time"][:]
        month = pd.Timestamp("1800-01-01") + pd.to_timedelta(hours, unit="h"); assert month[0] == pd.Timestamp("1948-01-01"), month[0]
        for y in range(1948, 2026):
            q = np.asarray(month.year == y)
            if q.sum() == 12:
                Y.setdefault(y, {})[k] = between(a[q].mean(0, keepdims=True), lats, lat, lon)[:, 0]
    Y = {y: pd.DataFrame(dict(year_rain=np.log(np.maximum(d["rain"], 0) * 86400 * 365.25 + 10), year_warm=d["warm"], year_humid=d["humid"], year_east=d["east"], year_north=d["north"]), index=s.id).astype(np.float32) for y, d in Y.items()}
    pickle.dump(S.astype(np.float32), open(f"{OUT}/static.pkl", "wb")); pickle.dump(Y, open(f"{OUT}/yearly.pkl", "wb")); print(S.describe().T.round(2).to_string()); print(len(Y), "years,", len(S), "stations,", S.shape[1] + 5, "predictors")


if __name__ == "__main__":
    {"download": download, "build": build}[sys.argv[1]]()
