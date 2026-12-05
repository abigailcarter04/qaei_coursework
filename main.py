from matplotlib import scale
import numpy as np
from pathlib import Path
import sys
import emissions
import precalc_data_func as pcdf
import precalc_data_func
import climate


## ===== Basic Method =====
"Exports results to a directory called 'Results_Basic' in the current working directory."


## ==== Advanced Method =====
"Exports results to a directory called 'Results_Advanced' in the current working directory."


def write_numerical(path, em, gc, clim, con):
    """Write numerical results to a text file."""
    lines = [
        # emissions for cruise and one year of ops
        ("Total fuel burn (kg)", em["fuel_kg_year"]),
        ("Total CO2 emissions (kg)", em["co2_kg_year"]),
        ("Total NOx emissions (kg)", em["nox_kg_year"]),
        ("Total nvPM number emissions", em["nvpm_number_year"]),
        ("Total Change in Global Ozone (Tg)", gc["total_ozone_Tg"]),
        # ("Total number of ozone mortalities worldwide", gc["total_ozone_mortalities"]),
        # ("Total number of PM2.5 mortalities worldwide", gc["total_pm_mortalities"]),
        ("Climate impact of CO2 (tCO2e)", clim["co2_tco2e"]),
        ("Climate impact of NOx (tCO2e)", clim["nox_tco2e"]),
        ("Climate impact of CO2 + NOx (tCO2e)", clim["co2_nox_tco2e"]),
        ("Contrail energy forcing (tCO2e)", con["contrail_ef_tCO2e"]),
        ("Percentage of flights causing warming", con["pct_warming"]),
        ("Percentage of flights causing cooling", con["pct_cooling"]),
    ]
    with open(path, "w") as f:
        for label, value in lines:
            f.write(f"{label}: {value:.6e}\n")

def run(data_dir, method, out_dir):
    out_dir.mkdir(exist_ok=True)
    em = emissions.run(method)
    total_nox = precalc_data_func.calc_total_nox(data_dir)
    scale = precalc_data_func.precalc_data_emissions(data_dir, em)
    print(f"scale factor for NOx emissions: {scale:.6e}")
    gc = precalc_data_func.precalc_data_gc_output(data_dir, scale)  
    clim = climate.co2_nox_climate(em)
    con = climate.contrail_climate(data_dir, flights_per_day=2)
    write_numerical(out_dir / "numerical.dat", em, gc, clim, con)
    print(f"{method}: wrote results to {out_dir / 'numerical.dat'}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 main.py path/to/data")
    data_dir = Path(sys.argv[1])
    run(data_dir, "basic", Path("Results_Basic"))
    run(data_dir, "advanced", Path("Results_Advanced"))
