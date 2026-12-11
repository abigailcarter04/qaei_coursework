import numpy as np
from pathlib import Path
import xarray as xr

def calc_area(lat, lon, R=6371000):
    """Calculate the area of each grid cell in m^2."""
    lat = np.asarray(lat)
    lon = np.asarray(lon)
    dlat = np.radians(abs(lat[1] - lat[0]))
    dlon = np.radians(abs(lon[1] - lon[0]))
    lat_r = np.radians(lat)
    band = R**2 * dlon * (np.sin(lat_r + dlat / 2) - np.sin(lat_r - dlat / 2))
    return np.repeat(band[:, None], len(lon), axis=1)

def calc_total_nox(data_dir):
    emissions_file = Path(data_dir) / "Emissions" / "LONG.nc"
    with xr.open_dataset(emissions_file) as ds:
        # NOx emissions are in kg/m2/s on 72 levels
        nox_2d = np.sum(ds['nox'].values, axis=0) 
        area = calc_area(ds['lat'].values, ds['lon'].values)
    total_nox = np.sum(nox_2d * area)  * 3600 * 24 * 365  
    return total_nox

def precalc_data_emissions(data_dir, em):
    """uses precalculated data to compute emissions for NOx"""
    total_nox = calc_total_nox(data_dir)
    their_NOx = total_nox * 0.000001  # in Gg
    my_NOx = em["nox_kg_year"] * 0.000001   # in Gg
    my_NOx_SAF = em["nox_kg_year_SAF"] * 0.000001   # in Gg
    # print(f"my_NOx: {my_NOx:.6e} Gg, their_NOx: {their_NOx:.6e} Gg")
    scale = my_NOx / their_NOx   
    scale_SAF = my_NOx_SAF / their_NOx
    return scale, scale_SAF


def precalc_data_gc_output(data_dir, scale, scale_SAF):
    gc = Path(data_dir) / "GC_Output"
    case = np.load(gc / "long_data_v2.npz")
    base = np.load(gc / "base_data_v2.npz")
    # total change in global ozone
    d_O3_kg = scale * np.sum(case["mean_global_O3"] - base["mean_global_O3"])
    d_O3_kg_SAF = scale_SAF * np.sum(case["mean_global_O3"] - base["mean_global_O3"])
    total_ozone = d_O3_kg * 1e-9  # in Tg
    total_ozone_SAF = d_O3_kg_SAF * 1e-9  # in Tg

    # change in surface ozone
    d_sfc_O3 = scale * (case["mean_sfc_O3"] - base["mean_sfc_O3"]) *1e12
    d_sfc_O3_SAF = scale_SAF * (case["mean_sfc_O3"] - base["mean_sfc_O3"]) *1e12

    # change in surface pm2.5
    d_sfc_pm = scale * (case["mean_sfc_PM"] - base["mean_sfc_PM"]) *1e3
    d_sfc_pm_SAF = scale_SAF * (case["mean_sfc_PM"] - base["mean_sfc_PM"]) *1e3
    
    return {
        "total_ozone_Tg": total_ozone,
        "total_ozone_Tg_SAF": total_ozone_SAF,
        "d_sfc_o3_pptv": d_sfc_O3,
        "d_sfc_o3_pptv_SAF": d_sfc_O3_SAF,
        "d_sfc_pm_ngm3": d_sfc_pm,
        "d_sfc_pm_ngm3_SAF": d_sfc_pm_SAF,
    }

def fuel_grid_from_nox(data_dir, fuel_kg_year):
    """Fuel burned per 1x1 deg cell (kg/km2), using the NOx file as the route shape."""
    with xr.open_dataset(Path(data_dir) / "Emissions" / "LONG.nc") as ds:
        nox_2d = ds["nox"].values[0].sum(axis=0)          # sum over levels -> (lat, lon)
        lat, lon = ds["lat"].values, ds["lon"].values
    area_m2 = calc_area(lat, lon)
    share = nox_2d * area_m2
    share = share / share.sum()                            # fraction of the route in each cell
    grid = share * fuel_kg_year / (area_m2 / 1e6)          # kg per km2

    lon = ((lon + 180) % 360) - 180
    order = np.argsort(lon)
    return grid[:, order], lat, lon[order]

def fuel_grid_from_profile(data_dir, fuel_lat, fuel_lon,
                           fuel_kg_per_point, flights_per_year):
    """Grid annual route fuel as kg/km²/year."""
    with xr.open_dataset(Path(data_dir) / "Emissions" / "LONG.nc") as ds:
        lat = np.asarray(ds["lat"].values)
        lon = np.asarray(ds["lon"].values)

    area_m2 = calc_area(lat, lon)
    mass_kg = np.zeros((len(lat), len(lon)), dtype=float)

    fuel_lat = np.asarray(fuel_lat, dtype=float)
    fuel_lon = np.asarray(fuel_lon, dtype=float)
    fuel_kg_per_point = np.asarray(fuel_kg_per_point, dtype=float)

    valid = (
        np.isfinite(fuel_lat)
        & np.isfinite(fuel_lon)
        & np.isfinite(fuel_kg_per_point)
    )
    fuel_lat = fuel_lat[valid]
    fuel_lon = fuel_lon[valid]
    annual_fuel = fuel_kg_per_point[valid] * flights_per_year

    # Nearest latitude grid cell.
    lat_idx = np.abs(lat[:, None] - fuel_lat[None, :]).argmin(axis=0)

    # Nearest longitude grid cell, accounting for 0–360 and ±180 formats.
    lon_difference = (
        (lon[None, :] - fuel_lon[:, None] + 180) % 360
    ) - 180
    lon_idx = np.abs(lon_difference).argmin(axis=1)

    np.add.at(mass_kg, (lat_idx, lon_idx), annual_fuel)
    grid = mass_kg / (area_m2 / 1e6)  # kg/km²/year

    # Return longitudes sorted in -180 to 180 format for plotting.
    lon = ((lon + 180) % 360) - 180
    order = np.argsort(lon)

    return grid[:, order], lat, lon[order]