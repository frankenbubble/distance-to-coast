# distance-to-coast
Python Cloudflare Worker that calculates the distance to the nearest coastline
(Natural Earth 10m coastline, WGS84 distance in km).

The worker uses only the Python standard library: the coastline is pre-processed
into a compressed, grid-indexed module (`src/coastline_data.py`), and the
nearest point is found exactly on the sphere, then measured on the WGS84
ellipsoid (Vincenty, matches `pyproj.Geod(ellps="WGS84")`).

## Usage
```
curl https://<worker>/ -H 'content-type: application/json' \
  -d '{"coordinates":[{"latitude":51.5,"longitude":-0.12}]}'
```

## Develop / deploy (needs uv >= 0.13.4)
```
uv run pywrangler dev
uv run pywrangler deploy
```

## Rebuilding the coastline data
```
python3 scripts/build_coastline.py   # data/ne_10m_coastline.geojson -> src/coastline_data.py
uv run --no-project --with numpy --with pyproj python tests/check_against_bruteforce.py
```
