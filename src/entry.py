import json
from urllib.parse import quote

from workers import Response, WorkerEntrypoint

from coast import geodesic_distance_km, nearest_coast


def get_nearest_distance_location(coordinate):
    lat = float(coordinate["latitude"])
    lon = float(coordinate["longitude"])
    if not (-90 <= lat <= 90 and -180 <= lon <= 180):
        raise ValueError(f"coordinate out of range: {coordinate}")
    near_lat, near_lon = nearest_coast(lat, lon)
    distance = geodesic_distance_km(lat, lon, near_lat, near_lon)
    return distance, {"latitude": lat, "longitude": lon}, {"latitude": near_lat, "longitude": near_lon}


def generate_bing_maps_link(latitude, longitude, nearest_latitude, nearest_longitude):
    location_marker = f"{latitude}_{longitude}_Start"
    polyline_vertices = f"{latitude}_{longitude}_{nearest_latitude}_{nearest_longitude}"
    nearest_coast_marker = f"{nearest_latitude}_{nearest_longitude}_End"
    return (
        "https://bing.com/maps/default.aspx?sp="
        f"point.{location_marker}~polyline.{polyline_vertices}~point.{nearest_coast_marker}"
    )


def generate_geojson(latitude, longitude, nearest_latitude, nearest_longitude, distance_km):
    start = [longitude, latitude]  # GeoJSON is [lon, lat]
    end = [nearest_longitude, nearest_latitude]
    return {
        "type": "FeatureCollection",
        "features": [
            {"type": "Feature", "properties": {"name": "Start", "marker-color": "#1f77b4"},
             "geometry": {"type": "Point", "coordinates": start}},
            {"type": "Feature", "properties": {"name": "Nearest coast", "marker-color": "#d62728"},
             "geometry": {"type": "Point", "coordinates": end}},
            {"type": "Feature",
             "properties": {"name": "Distance", "distance_km": round(distance_km, 3),
                            "stroke": "#d62728", "stroke-width": 3},
             "geometry": {"type": "LineString", "coordinates": [start, end]}},
        ],
    }


def generate_geojson_link(geojson):
    data = json.dumps(geojson, separators=(",", ":"))
    return "https://geojson.io/#data=data:application/json," + quote(data, safe="")


def json_response(obj, status=200):
    return Response(json.dumps(obj), status=status, headers={"Content-Type": "application/json"})


def handle(body):
    if not isinstance(body, dict) or "coordinates" not in body:
        return json_response({"error": "Invalid request"}, status=400)

    results = []
    for coord in body["coordinates"]:
        distance, location, nearest = get_nearest_distance_location(coord)
        coords = (location["latitude"], location["longitude"], nearest["latitude"], nearest["longitude"])
        geojson = generate_geojson(*coords, distance)
        results.append({
            "location": location,
            "distance": distance,
            "nearest_coast": nearest,
            "bing_maps_link": generate_bing_maps_link(*coords),
            "geojson": geojson,
            "geojson_link": generate_geojson_link(geojson),
        })
    return json_response({"results": results})


class Default(WorkerEntrypoint):
    async def fetch(self, request):
        try:
            body = json.loads(await request.text())
        except Exception:
            return json_response({"error": "Body must be JSON"}, status=400)
        try:
            return handle(body)
        except (KeyError, TypeError, ValueError) as e:
            return json_response({"error": str(e)}, status=400)
        except Exception as e:
            return json_response({"error": str(e)}, status=500)
