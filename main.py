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

def write_numerical(path, em, gc, clim, con, imp):
    """Write numerical results to a text file."""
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
        ("Annual Climate impact of CO2 (tCO2e)", clim["co2_tco2e"]),
        ("Annual Climate impact of NOx for Conventional Fuel (tCO2e)", clim["nox_tco2e"]),
        ("Annual Climate impact of NOx for SAF (tCO2e)", clim["nox_tco2e_SAF"]),
        ("Annual Climate impact of CO2 + NOx for Conventional Fuel (tCO2e)", clim["co2_nox_tco2e"]),
        ("Annual Climate impact of CO2 + NOx for SAF (tCO2e)", clim["co2_nox_tco2e_SAF"]),
        ("Annual Contrail energy forcing (tCO2e)", con["contrail_ef_tCO2e"]),
        ("Annual Percentage of flights causing warming", con["pct_warming"]),
        ("Annual Percentage of flights causing cooling", con["pct_cooling"]),
        ("Annual percentage of flights with no impact", con["pct_zero"]),
        ("Annual number of PM2.5 mortalities worldwide for conventional fuel", imp["pm25_mort"]),
        ("Annual number of PM2.5 mortalities worldwide for SAF", imp["pm25_mort_SAF"]),
        ("Annual number of O3 mortalities worldwide", imp["o3_mort"]),
        ("Annual air quality cost", imp["o3_pm25_cost"]),
        ("Annual climate impact cost", imp["clim_cost"]),
    ]
    with open(path, "w") as f:
        for label, value in lines:
            f.write(f"{label}: {value:.6e}\n")

def run(data_dir, method, out_dir):
    out_dir.mkdir(exist_ok=True)
    em = emissions.run(method)
    total_nox = precalc_data_func.calc_total_nox(data_dir)
    scale, scale_SAF = precalc_data_func.precalc_data_emissions(data_dir, em)
    # print(f"scale factor for NOx emissions: {scale:.6e}")
    gc = precalc_data_func.precalc_data_gc_output(data_dir, scale, scale_SAF)  
    clim = climate.co2_nox_climate(em)
    con = climate.contrail_climate(data_dir, flights_per_day=2)
    imp = valuation.valrun(data_dir, gc, clim, con)
    fuel_grid, glat, glon = precalc_data_func.fuel_grid_from_nox(data_dir, em["fuel_kg_year"])
    plotting.fuelburn_map(fuel_grid, glat, glon, out_dir / "Fuelburn.png")
    plotting.surface_map(data_dir, gc["d_sfc_o3_pptv"], "Change in surface ozone (pptv)", out_dir / "Ozone.png")
    plotting.surface_map(data_dir, gc["d_sfc_pm_ngm3"], "Change in surface PM2.5 for conventional fuel (ng m$^{-3}$)", out_dir / "PM_cf.png")
    plotting.surface_map(data_dir, gc["d_sfc_pm_ngm3_SAF"], "Change in surface PM2.5 for SAF (ng m$^{-3}$)", out_dir / "PM_SAF.png")

    write_numerical(out_dir / "numerical.dat", em, gc, clim, con, imp)
    print(f"{method}: wrote results to {out_dir / 'numerical.dat'}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 main.py path/to/data")
    data_dir = Path(sys.argv[1])
    run(data_dir, "basic", Path("Results_Basic"))
    run(data_dir, "advanced", Path("Results_Advanced"))
