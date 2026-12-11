# main.py
from matplotlib import scale
import numpy as np
from pathlib import Path
import sys
import emissions
import precalc_data_func as pcdf
import precalc_data_func
import climate
import plotting
import valuation


## ===== Basic Method =====
"Exports results to a directory called 'Results_Basic' in the current working directory."


## ==== Advanced Method =====
"Exports results to a directory called 'Results_Advanced' in the current working directory."

fuel_cost_USD = 1142.02/1e3         # USD/tonne (from IATA fuel price calculator)
seats = 19
load_factor = 0.60
flights_per_day = 2
days = 365.25

def route_distance_km(data_dir, airline="LONG"):
    """One-way route distance from the contrail files. """
    f = Path(data_dir) / "QAEI_Contrails" / f"{airline}_01.npz"
    return float(np.load(f)["distance_in_km"])

def seat_km_per_year(dist_km, seats=seats):
    seats = seats * load_factor
    return seats * dist_km * flights_per_day * days

def write_numerical(path, em, gc, clim, con, imp, dist_km):
    """Write numerical results to a text file."""
    fuel_cost = em["fuel_kg_year"] * fuel_cost_USD
    fuel_cost_SAF = fuel_cost * 2
    env = imp["o3_pm25_cost"] + imp["clim_cost"]
    env_SAF = imp["o3_pm25_cost_SAF"] + imp["clim_cost_SAF"]
    sk = seat_km_per_year(dist_km)
    pk = seat_km_per_year(dist_km, seats * load_factor)    
    
    lines = [
        # emissions for cruise and one year of ops
        ("Annual fuel burn (kg)", em["fuel_kg_year"]),
        ("Annual fuel cost, conventional fuel (USD)", em["fuel_kg_year"]*fuel_cost_USD),
        ("Annual fuel cost, SAF (USD)", em["fuel_kg_year"]*fuel_cost_USD*2),
        ("Annual CO2 emissions (kg)", em["co2_kg_year"]),
        ("Annual NOx emissions, conventional fuel (kg)", em["nox_kg_year"]),
        ("Annual NOx emissions, SAF", em["nox_kg_year_SAF"]),
        ("Annual nvPM number emissions", em["nvpm_number_year"]),
        ("Annual nvPM number emissions, SAF", em["nvpm_number_year_SAF"]),
        ("Annual Change in Global Ozone (Tg)", gc["total_ozone_Tg"]),
        ("Annual Change in Global Ozone, SAF (Tg)", gc["total_ozone_Tg_SAF"]),
        ("Annual Climate impact of CO2 (tCO2e)", clim["co2_tco2e"]),
        ("Annual Climate impact of NOx for Conventional Fuel (tCO2e)", clim["nox_tco2e"]),
        ("Annual Climate impact of NOx for SAF (tCO2e)", clim["nox_tco2e_SAF"]),
        ("Annual Climate impact of CO2 + NOx for Conventional Fuel (tCO2e)", clim["co2_nox_tco2e"]),
        ("Annual Climate impact of CO2 + NOx for SAF (tCO2e)", clim["co2_nox_tco2e_SAF"]),
        ("Annual Contrail energy forcing, Conventional Fuel (tCO2e)", con["contrail_ef_tCO2e"]),
        ("Annual Contrail energy forcing, SAF (tCO2e)", con["contrail_ef_tCO2e_SAF"]),
        ("Annual Percentage of flights causing warming", con["pct_warming"]),
        ("Annual Percentage of flights causing cooling", con["pct_cooling"]),
        ("Annual percentage of flights with no impact", con["pct_zero"]),
        ("Annual Percentage of flights causing warming, SAF", con["pct_warming_SAF"]),
        ("Annual Percentage of flights causing cooling, SAF", con["pct_cooling_SAF"]),
        ("Annual percentage of flights with no impact, SAF", con["pct_zero_SAF"]),
        ("Annual number of PM2.5 mortalities worldwide for conventional fuel", imp["pm25_mort"]),
        ("Annual number of PM2.5 mortalities worldwide for SAF", imp["pm25_mort_SAF"]),
        ("Annual number of O3 mortalities worldwide", imp["o3_mort"]),
        ("Annual number of O3 mortalities worldwide, SAF", imp["o3_mort_SAF"]),
        ("Annual air quality cost for Conventional Fuel (USD 2024)", imp["o3_pm25_cost"]),
        ("Annual climate impact cost for Conventional Fuel (USD 2024)", imp["clim_cost"]),
        ("Total environmental impact cost (USD 2024)",  imp["o3_pm25_cost"] + imp["clim_cost"]),
        ("Annual air quality cost for SAF (USD 2024)", imp["o3_pm25_cost_SAF"]),
        ("Annual climate impact cost for SAF (USD 2024)", imp["clim_cost_SAF"]),
        ("Total environmental impact cost for SAF (USD 2024)",  imp["o3_pm25_cost_SAF"] + imp["clim_cost_SAF"]),
        ("Environmental cost per seat-km, conventional (USD 2024)", env / sk),
        ("Environmental cost per seat-km, SAF (USD 2024)", env_SAF / sk),    
    ]
    with open(path, "w") as f:
        for label, value in lines:
            f.write(f"{label}: {value:.6e}\n")

def run(data_dir, method, out_dir, fuel_vmin=None, fuel_vmax=None):
    out_dir.mkdir(exist_ok=True)
    em = emissions.run(method)
    total_nox = precalc_data_func.calc_total_nox(data_dir)
    scale, scale_SAF = precalc_data_func.precalc_data_emissions(data_dir, em)
    # print(f"scale factor for NOx emissions: {scale:.6e}")
    gc = precalc_data_func.precalc_data_gc_output(data_dir, scale, scale_SAF)  
    clim = climate.co2_nox_climate(em)
    con = climate.contrail_climate(data_dir, flights_per_day=2)
    imp = valuation.valrun(data_dir, gc, clim, con)
    # fuel_grid, glat, glon = precalc_data_func.fuel_grid_from_nox(data_dir, em["fuel_kg_year"])
    
    # plotting.fuelburn_map(fuel_grid, glat, glon, out_dir / "Fuelburn.png")
    fuel_grid, glat, glon = precalc_data_func.fuel_grid_from_profile(
        data_dir,
        em["fuel_lat"],
        em["fuel_lon"],
        em["fuel_kg_per_point"],
        em["flights_per_year"],
    )
    # plotting.fuelburn_map(
    #     fuel_grid, glat, glon, out_dir / "Fuelburn.png"
    # )
    plotting.fuelburn_map(
        fuel_grid,
        glat,
        glon,
        out_dir / "Fuelburn.png",
        vmin=fuel_vmin,
        vmax=fuel_vmax,
    )
    plotting.surface_map(data_dir, gc["d_sfc_o3_pptv"], "Change in surface ozone (pptv)", out_dir / "Ozone.png")
    plotting.surface_map(data_dir, gc["d_sfc_pm_ngm3"], "Change in surface PM2.5 for conventional fuel (ng m$^{-3}$)", out_dir / "PM_cf.png")
    plotting.surface_map(data_dir, gc["d_sfc_pm_ngm3_SAF"], "Change in surface PM2.5 for SAF (ng m$^{-3}$)", out_dir / "PM_SAF.png")
    plotting.surface_map(data_dir, gc["d_sfc_pm_ngm3_SAF"] - gc["d_sfc_pm_ngm3"],
                        "PM2.5 change from SAF vs conventional (ng m$^{-3}$)", out_dir / "PM_SAF_diff.png")
    plotting.surface_map(data_dir, gc["d_sfc_o3_pptv_SAF"] - gc["d_sfc_o3_pptv"],
                        "Surface ozone change from SAF vs conventional (pptv)", out_dir / "Ozone_SAF_diff.png")
    dist_km = route_distance_km(data_dir, airline="LONG")
    write_numerical(out_dir / "numerical.dat", em, gc, clim, con, imp, dist_km)
    print(f"{method}: wrote results to {out_dir / 'numerical.dat'}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 main.py path/to/data")
    data_dir = Path(sys.argv[1])
    run(data_dir, "basic", Path("Results_Basic"))
    run(data_dir, "advanced", Path("Results_Advanced"))




