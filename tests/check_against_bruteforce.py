"""Compare src/coast.py against a brute-force numpy search over every segment.

Run: uv run --with numpy --with pyproj python tests/check_against_bruteforce.py
"""
import json, math, random, sys, time
from pathlib import Path
import numpy as np
from pyproj import Geod

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
t = time.time()
import coast
print(f"import/decode: {time.time()-t:.2f}s")

S = coast.SCALE
xs = np.array(coast.XS) / S; ys = np.array(coast.YS) / S
starts = np.array(coast.LINE_STARTS)
seg = np.ones(len(xs) - 1, bool); seg[starts[1:-1] - 1] = False
ai = np.nonzero(seg)[0]
def unit(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)
A = unit(xs[ai], ys[ai]); B = unit(xs[ai+1], ys[ai+1])
N = np.cross(A, B); NN = np.linalg.norm(N, axis=1); OK = NN > 1e-15; N /= NN[:, None].clip(1e-300)
def ang(p, q): return np.arctan2(np.linalg.norm(np.cross(p, q), axis=-1), (p*q).sum(-1))
def brute(lat, lon):
    p = unit(lon, lat)
    c = p - (N @ p)[:, None] * N; c /= np.linalg.norm(c, axis=1, keepdims=True).clip(1e-300)
    inside = OK & ((np.cross(A, c)*N).sum(1) >= 0) & ((np.cross(c, B)*N).sum(1) >= 0)
    d = np.minimum(ang(p, A), ang(p, B)); d = np.where(inside, np.minimum(d, ang(p, c)), d)
    return d.min()

geod = Geod(ellps="WGS84")
random.seed(1)
pts = [(51.5, -0.12), (0, 0), (-48.876, -123.393), (89.9, 10), (-89.9, 0), (35, 179.99), (35, -179.99), (78, 15), (-60, 170)]
pts += [(math.degrees(math.asin(random.uniform(-1, 1))) if False else random.uniform(-90, 90), random.uniform(-180, 180)) for _ in range(300)]
worst = 0; tq = 0
for lat, lon in pts:
    t = time.time(); nl, nlo = coast.nearest_coast(lat, lon); tq += time.time() - t
    mine = coast._angle(coast._unit(lon, lat), coast._unit(nlo, nl))
    ref = brute(lat, lon)
    err_km = (mine - ref) * coast.EARTH_RADIUS_KM
    worst = max(worst, err_km)
    if err_km > 1e-3: print("BAD", lat, lon, mine*6371, ref*6371, nl, nlo)
    d1 = coast.geodesic_distance_km(lat, lon, nl, nlo); d2 = geod.inv(lon, lat, nlo, nl)[2] / 1000
    assert abs(d1 - d2) < 1e-3, (lat, lon, d1, d2)
print(f"{len(pts)} points, worst excess vs brute force: {worst*1000:.3f} m, avg query {tq/len(pts)*1000:.1f} ms")
assert worst < 1e-3
print("Point Nemo:", coast.geodesic_distance_km(-48.876, -123.393, *coast.nearest_coast(-48.876, -123.393)), "km")
