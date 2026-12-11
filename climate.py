# climate.py
import numpy as np
from pathlib import Path

GWP100_NOx = 34.7           # from tutorial 2

def load_ef(data_dir, airline="LONG"):
    """Daily contrail energy forcing for one flight, J (spec Appendix B). 365 values."""
    folder = Path(data_dir) / "QAEI_Contrails"
    ef = []
    for m in range(1, 13):
        with np.load(folder / f"{airline}_{m:02d}.npz", allow_pickle=True) as d:
            ef.append(d["ef"])
    return np.concatenate(ef)

def co2_nox_climate(em):
    """Calculate climate impact of CO2 and NOx emissions."""
    co2_kg = em["co2_kg_year"] / 1e3  # convert to metric tons
    nox_kg = em["nox_kg_year"] / 1e3 * GWP100_NOx  # convert to metric tons and apply GWP
    nox_kg_SAF = em["nox_kg_year_SAF"] / 1e3 * GWP100_NOx  # convert to metric tons and apply GWP
    co2_t = co2_kg
    nox_t = nox_kg
    nox_t_SAF = nox_kg_SAF
    return {"co2_tco2e": co2_t, "nox_tco2e": nox_t, "nox_tco2e_SAF": nox_t_SAF, "co2_nox_tco2e": co2_t + nox_t, "co2_nox_tco2e_SAF": co2_t + nox_t_SAF}


ERF_over_RF = 0.42  # from tutorial 2
AGWP100_CO2 = 8.8e-14
Aearth = 5.1e14
m_CO2 = 1                       # kg, reference mass
sec_per_year = 365.25 * 24 * 3600
J_per_tonne_co2 = AGWP100_CO2 * m_CO2 * Aearth * sec_per_year * 1000
# GWP100 = EF_cont * ERF_over_RF / (AGWP100_CO2 * m_CO2 * Aearth *365.25 * 3600 * 24)  # from tutorial 3

def contrail_climate(data_dir, flights_per_day=2):
    ef = load_ef(data_dir)
    ef_SAF = load_ef(data_dir) * (1-0.26)          # decreases ef by 26% https://doi.org/10.5194/acp-24-3813-2024
    annual_ef_J = ef.mean() * flights_per_day * 365.25
    annual_ef_J_SAF = ef_SAF.mean() * flights_per_day * 365.25
    return {
        "contrail_ef_J": annual_ef_J,
        "contrail_ef_J_SAF": annual_ef_J_SAF,
        "contrail_ef_tCO2e": annual_ef_J * ERF_over_RF / J_per_tonne_co2, 
        "contrail_ef_tCO2e_SAF": annual_ef_J_SAF * ERF_over_RF / J_per_tonne_co2,
        "pct_warming": 100 * np.mean(ef > 0),  # percentage of flights that cause warming
        "pct_cooling": 100 * np.mean(ef < 0),  # percentage of flights that cause cooling    
        "pct_zero": 100 * np.mean(ef == 0),
        "pct_warming_SAF": 100 * np.mean(ef > 0),  # percentage of flights that cause warming
        "pct_cooling_SAF": 100 * np.mean(ef < 0),  # percentage of flights that cause cooling    
        "pct_zero_SAF": 100 * np.mean(ef == 0),
        }
