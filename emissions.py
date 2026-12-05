# emissions.py
import math
import numpy as np
from cruise_mission_func import cruise_mission
from cruise_mission_func import cruise_fuel
import cruise_emissions_functions
from LTO_fuel_emissions import calc_LTO


def dms_to_deg(deg, minutes, seconds, hemisphere):
    """Convert DMS to signed decimal degrees. S and W are negative."""
    dd = deg + minutes / 60 + seconds / 3600
    return -dd if hemisphere.upper() in ("S", "W") else dd


def run(method="basic", flights_per_day=2, h_ft=51000, M=0.88, L_D=17, n_engines=2):
    # ISA pressure and temperature relationship (tables 1 and 2 from MEEM)
    if h_ft >= 36089:
        T_alt = 288 * 0.751865
        P_alt = 101325 * 0.223361 * math.exp(-(h_ft - 36089) / 20806)
    else:
        T_alt = 288.15 * (1 - h_ft / 145442)
        P_alt = 101325 * (1 - (h_ft / 145442)) ** 5.255876

    NOx_ei_vec = np.array([16.92, 13.32, 7.81, 3.38])        # NOx emission index vector for RR BR725 [g/kg fuel]
    fuel_flow_vec = np.array([0.789, 0.650, 0.221, 0.085])   # kg/s
    LTO_time_vec = np.array([0.7 * 60, 2.2 * 60, 4 * 60, 26 * 60])   # [s] given in slides

    fuel_burn_vec, LTO_NOx_vec = calc_LTO(NOx_ei_vec, fuel_flow_vec, LTO_time_vec)

    # LAX: 33°56'33"N, 118°24'29"W
    lax_lat = dms_to_deg(33, 56, 33, "N")
    lax_lon = dms_to_deg(118, 24, 29, "W")

    # JMK: 37°26'06"N, 25°20'53"E
    jmk_lat = dms_to_deg(37, 26, 6, "N")
    jmk_lon = dms_to_deg(25, 20, 53, "E")

    d_km, t = cruise_mission(lax_lat, lax_lon, jmk_lat, jmk_lon, M, T_alt)

    m_initial = 0
    m_fuel = cruise_fuel(L_D, d_km, m_initial)

    W_f = m_fuel / t / n_engines

    ff_vec = np.array([0.789, 0.650, 0.221, 0.085])          # fuel flow vector for RR BR725 [kg/s]
    NOx_vec = np.array([16.92, 13.32, 7.81, 3.38])

    m_nox = cruise_emissions_functions.cruise_emissions_NOx(M, T_alt, P_alt, W_f, m_fuel, ff_vec, NOx_vec)
    m_nvPM, N_nvPM = cruise_emissions_functions.nvPM_ei(M, T_alt, P_alt, m_fuel)

    # Per-flight values (one way, cruise only) and annual totals
    n_flights = flights_per_day * 365.25
    return {
        "m_fuel_flight": m_fuel,
        "m_nox_flight": m_nox,
        "m_nvpm_flight": m_nvPM,
        "N_nvpm_flight": N_nvPM,
        "distance_km": d_km,
        "cruise_time_s": t,
        "fuel_kg_year": m_fuel * n_flights,
        "co2_kg_year": m_fuel * n_flights * 3.16,
        "nox_kg_year": m_nox * n_flights,
        "nvpm_number_year": N_nvPM * n_flights,
        "route": (lax_lat, lax_lon, jmk_lat, jmk_lon),   # for gridding fuel burn later
    }


if __name__ == "__main__":
    # lets you test this file alone with: python emissions.py
    results = run()
    for k, v in results.items():
        print(f"{k}: {v}")