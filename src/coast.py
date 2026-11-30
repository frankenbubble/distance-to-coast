"""Nearest-coastline lookup using only the Python standard library.

Coastline data is embedded in coastline_data.py (see scripts/build_coastline.py).
Candidate segments are found with a 1x1 degree grid, the nearest point on each
segment is computed exactly on the sphere (segments treated as great-circle
arcs), and the reported distance is the WGS84 ellipsoidal distance (Vincenty),
matching pyproj's Geod(ellps="WGS84").inv.
"""
import base64
import heapq
import math
import struct
import sys
import zlib
from array import array
from itertools import accumulate

import coastline_data as _cd

SCALE = _cd.SCALE
NCOLS = _cd.NCOLS
NROWS = _cd.NROWS
EARTH_RADIUS_KM = 6371.0088


def _load():
    raw = zlib.decompress(base64.b64decode(_cd.DATA))
    counts = struct.unpack_from("<5I", raw, 0)
    pos = 20
    sections = []
    for n in counts:
        a = array("i")
        a.frombytes(raw[pos : pos + 4 * n])
        if sys.byteorder == "big":
            a.byteswap()
        pos += 4 * n
        sections.append(a)
    xs_d, ys_d, starts_d, offsets_d, cell_ids = sections
    xs = array("i", accumulate(xs_d))
    ys = array("i", accumulate(ys_d))
    line_starts = array("i", accumulate(starts_d))
    cell_offsets = array("i", accumulate(offsets_d))
    return xs, ys, line_starts, cell_offsets, cell_ids


XS, YS, LINE_STARTS, CELL_OFFSETS, CELL_IDS = _load()


def _unit_vectors():
    # Precompute each vertex as a 3D unit vector once, at import time (Python
    # Workers snapshot module state at deploy, so this isn't paid per request).
    k = math.pi / 180 / SCALE
    ux, uy, uz = array("d"), array("d"), array("d")
    cos, sin = math.cos, math.sin
    for x, y in zip(XS, YS):
        lo, la = x * k, y * k
        c = cos(la)
        ux.append(c * cos(lo))
        uy.append(c * sin(lo))
        uz.append(sin(la))
    return ux, uy, uz


UX, UY, UZ = _unit_vectors()


def _unit(lon, lat):
    lo, la = math.radians(lon), math.radians(lat)
    c = math.cos(la)
    return (c * math.cos(lo), c * math.sin(lo), math.sin(la))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _angle(a, b):
    # Numerically stable angle between unit vectors.
    return math.atan2(math.sqrt(sum(c * c for c in _cross(a, b))), _dot(a, b))


def _cell_lower_bound(lat, lon, row, col):
    """Lower bound (radians) on the angle from (lat, lon) to any point in a cell."""
    lat0, lat1 = row - 90, row - 89
    lon0 = col - 180
    # Longitude difference to the cell's lon interval, accounting for wrap.
    dlon = (lon - lon0) % 360  # 0..360, position of lon relative to cell west edge
    dlon = 0.0 if dlon <= 1 else min(dlon - 1, 360 - dlon)
    dlat = 0.0 if lat0 <= lat <= lat1 else min(abs(lat - lat0), abs(lat - lat1))
    if dlon == 0.0:
        return math.radians(dlat)
    # Points in the cell are at least |dlon| away in longitude. The great-circle
    # distance from p to a meridian at angular offset dlon is
    # asin(cos(lat) * sin(dlon)) (for dlon <= 90), which is a valid lower bound.
    dl = math.radians(min(dlon, 90.0))
    cross = math.asin(min(1.0, math.cos(math.radians(lat)) * math.sin(dl)))
    return max(math.radians(dlat), cross)


def nearest_coast(lat, lon):
    """Return (lat, lon) of the nearest coastline point to (lat, lon)."""
    px, py, pz = _unit(lon, lat)
    best_chord2 = math.inf
    row0 = min(NROWS - 1, max(0, math.floor(lat + 90)))
    col0 = min(NCOLS - 1, max(0, math.floor(lon + 180)))

    best_ang, best_pt = math.inf, None  # best_ang: radians, derived from best_chord2
    seen = {(row0, col0)}
    heap = [(0.0, row0, col0)]
    while heap:
        bound, row, col = heapq.heappop(heap)
        if bound > best_ang:
            break
        cell = row * NCOLS + col
        s = 0
        for i in range(CELL_OFFSETS[cell], CELL_OFFSETS[cell + 1]):
            s += CELL_IDS[i]
            ax, ay, az = UX[s], UY[s], UZ[s]
            bx, by, bz = UX[s + 1], UY[s + 1], UZ[s + 1]
            # Compare squared chord lengths (monotonic in angle, no trig needed).
            da = (px - ax) ** 2 + (py - ay) ** 2 + (pz - az) ** 2
            db = (px - bx) ** 2 + (py - by) ** 2 + (pz - bz) ** 2
            if da < best_chord2:
                best_chord2, best_pt = da, (ax, ay, az)
            if db < best_chord2:
                best_chord2, best_pt = db, (bx, by, bz)
            # Interior of the arc: foot of p on the great-circle plane.
            nx, ny, nz = ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx
            nn = nx * nx + ny * ny + nz * nz
            if nn < 1e-30:
                continue
            d = (px * nx + py * ny + pz * nz) / nn
            cx, cy, cz = px - d * nx, py - d * ny, pz - d * nz
            # c lies strictly between a and b on the arc iff (a x c).n >= 0 and (c x b).n >= 0
            if ((ay * cz - az * cy) * nx + (az * cx - ax * cz) * ny + (ax * cy - ay * cx) * nz) < 0:
                continue
            if ((cy * bz - cz * by) * nx + (cz * bx - cx * bz) * ny + (cx * by - cy * bx) * nz) < 0:
                continue
            cl = math.sqrt(cx * cx + cy * cy + cz * cz)
            if cl < 1e-15:
                continue
            cx, cy, cz = cx / cl, cy / cl, cz / cl
            dc = (px - cx) ** 2 + (py - cy) ** 2 + (pz - cz) ** 2
            if dc < best_chord2:
                best_chord2, best_pt = dc, (cx, cy, cz)
        best_ang = 2 * math.asin(min(1.0, math.sqrt(best_chord2) / 2)) if best_pt else math.inf
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                r, c = row + dr, (col + dc) % NCOLS
                if 0 <= r < NROWS and (r, c) not in seen:
                    seen.add((r, c))
                    heapq.heappush(heap, (_cell_lower_bound(lat, lon, r, c), r, c))

    x, y, z = best_pt
    return math.degrees(math.atan2(z, math.hypot(x, y))), math.degrees(math.atan2(y, x))


def geodesic_distance_km(lat1, lon1, lat2, lon2):
    """WGS84 ellipsoidal distance via Vincenty's inverse formula."""
    a, f = 6378137.0, 1 / 298.257223563
    b = a * (1 - f)
    L = math.radians(lon2 - lon1)
    U1 = math.atan((1 - f) * math.tan(math.radians(lat1)))
    U2 = math.atan((1 - f) * math.tan(math.radians(lat2)))
    sinU1, cosU1, sinU2, cosU2 = math.sin(U1), math.cos(U1), math.sin(U2), math.cos(U2)
    lam = L
    for _ in range(200):
        sinLam, cosLam = math.sin(lam), math.cos(lam)
        sinSig = math.hypot(cosU2 * sinLam, cosU1 * sinU2 - sinU1 * cosU2 * cosLam)
        if sinSig == 0:
            return 0.0
        cosSig = sinU1 * sinU2 + cosU1 * cosU2 * cosLam
        sig = math.atan2(sinSig, cosSig)
        sinAlpha = cosU1 * cosU2 * sinLam / sinSig
        cos2Alpha = 1 - sinAlpha * sinAlpha
        cos2SigM = cosSig - 2 * sinU1 * sinU2 / cos2Alpha if cos2Alpha else 0.0
        C = f / 16 * cos2Alpha * (4 + f * (4 - 3 * cos2Alpha))
        lam_prev = lam
        lam = L + (1 - C) * f * sinAlpha * (
            sig + C * sinSig * (cos2SigM + C * cosSig * (-1 + 2 * cos2SigM**2))
        )
        if abs(lam - lam_prev) < 1e-12:
            break
    else:
        # Near-antipodal non-convergence: fall back to the spherical distance.
        return EARTH_RADIUS_KM * _angle(_unit(lon1, lat1), _unit(lon2, lat2))
    u2 = cos2Alpha * (a * a - b * b) / (b * b)
    A = 1 + u2 / 16384 * (4096 + u2 * (-768 + u2 * (320 - 175 * u2)))
    B = u2 / 1024 * (256 + u2 * (-128 + u2 * (74 - 47 * u2)))
    dSig = B * sinSig * (
        cos2SigM
        + B / 4 * (cosSig * (-1 + 2 * cos2SigM**2) - B / 6 * cos2SigM * (-3 + 4 * sinSig**2) * (-3 + 4 * cos2SigM**2))
    )
    return b * A * (sig - dSig) / 1000.0
