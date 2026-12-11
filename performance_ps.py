# performance_ps.py
import numpy as np
import pandas as pd
from pycontrails import Flight
from pycontrails.models.ps_model import PSFlight

# https://py.contrails.org/api/pycontrails.Flight.html#pycontrails.Flight.attrs

def great_circle_waypoints(lat1, lon1, lat2, lon2, n=1000):
    """Return n points along the great-circle route."""
    lat1, lon1, lat2, lon2 = np.deg2rad([lat1, lon1, lat2, lon2])

    p1 = np.array([
        np.cos(lat1) * np.cos(lon1),
        np.cos(lat1) * np.sin(lon1),
        np.sin(lat1),
    ])
    p2 = np.array([
        np.cos(lat2) * np.cos(lon2),
        np.cos(lat2) * np.sin(lon2),
        np.sin(lat2),
    ])

    angle = np.arccos(np.clip(np.dot(p1, p2), -1.0, 1.0))
    fraction = np.linspace(0.0, 1.0, n)

    if angle < 1e-12:
        points = np.tile(p1, (n, 1))
    else:
        points = (
            np.sin((1 - fraction) * angle)[:, None] / np.sin(angle) * p1
            + np.sin(fraction * angle)[:, None] / np.sin(angle) * p2
        )

    points /= np.linalg.norm(points, axis=1)[:, None]
    lat = np.rad2deg(np.arctan2(points[:, 2], np.hypot(points[:, 0], points[:, 1])))
    lon = np.rad2deg(np.arctan2(points[:, 1], points[:, 0]))
    return lat, lon


def cruise_fuel_ps(lat1, lon1, lat2, lon2, h_ft, M, T_alt, duration_s):
    """Estimate one-way cruise fuel using the built-in !!G550!! PS parameters."""
    n = 1000
    lat, lon = great_circle_waypoints(lat1, lon1, lat2, lon2, n)

    # True airspeed from the specified Mach number and cruise temperature
    tas = M * np.sqrt(1.4 * 287.05 * T_alt)

    times = (
        np.datetime64("2026-01-01T00:00:00")
        + np.rint(np.linspace(0, duration_s, n) * 1e9).astype("timedelta64[ns]")
    )

    flight_data = pd.DataFrame({
        "longitude": lon,
        "latitude": lat,
        "altitude_ft": np.full(n, h_ft),
        "time": times,
        "true_airspeed": np.full(n, tas),
        "air_temperature": np.full(n, T_alt),
    })

    # Assumption: 19 seats, 60% load factor, 100 kg per passenger including baggage
    payload_kg = 19 * 0.60 * 100

    flight = Flight(
        data=flight_data,
        attrs={
            "flight_id": "LAX-JMK",
            "aircraft_type": "GLF5",
            "payload": payload_kg,
        },
    )
    output = PSFlight().eval(flight)
    fuel = np.asarray(output["fuel_burn"], dtype=float)
    fuel_per_point = np.asarray(output["fuel_burn"], dtype=float)

    return (
        float(np.nansum(fuel_per_point)),
        np.asarray(output["latitude"], dtype=float),
        np.asarray(output["longitude"], dtype=float),
        fuel_per_point,
    )
