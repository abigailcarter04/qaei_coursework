# emissions.py
import math
import numpy as np
from cruise_mission_func import cruise_mission
from cruise_mission_func import cruise_fuel
import cruise_emissions_functions
from LTO_fuel_emissions import calc_LTO
from performance_ps import cruise_fuel_ps
import p3t3_nox

OEW_KG, PAYLOAD_KG = 24494, 0.60*19*100

def dms_to_deg(deg, minutes, seconds, hemisphere):
    """Convert DMS to signed decimal degrees. S and W are negative."""
    dd = deg + minutes / 60 + seconds / 3600
    return -dd if hemisphere.upper() in ("S", "W") else dd


def run(method="basic", flights_per_day=2, h_ft=41000, M=0.85, L_D=17, n_engines=2):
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

    fuel_burn_vec, LTO_NOx_vec = calc_LTO(NOx_ei_vec, fuel_flow_vec, LTO_time_vec) # don't actually need for LTO, only cruise emissions

    # LAX: 33°56'33"N, 118°24'29"W
    lax_lat = dms_to_deg(33, 56, 33, "N")
    lax_lon = dms_to_deg(118, 24, 29, "W")

    # JMK: 37°26'06"N, 25°20'53"E
    jmk_lat = dms_to_deg(37, 26, 6, "N")
    jmk_lon = dms_to_deg(25, 20, 53, "E")

    d_km, t = cruise_mission(lax_lat, lax_lon, jmk_lat, jmk_lon, M, T_alt)

    if method == "basic":
        m_fuel = cruise_fuel(L_D, d_km, 0)
    elif method == "advanced":
        m_fuel = cruise_fuel_ps(
            lax_lat, lax_lon, jmk_lat, jmk_lon,
            h_ft, M, T_alt, t,
        )
    else:
        raise ValueError(f"Unknown method: {method}")

    W_f = m_fuel / t / n_engines

    ff_vec = np.array([0.789, 0.650, 0.221, 0.085])          # fuel flow vector for RR BR725 [kg/s]
    NOx_vec = np.array([16.92, 13.32, 7.81, 3.38])

    # ---- NOx ----
    nox_method, pycycle_diag = "BFFM2", None
    if method == "advanced":
        try:
            m_mid = OEW_KG + PAYLOAD_KG + 0.5 * m_fuel          # mid-cruise mass
            F_req = m_mid * 9.81 / L_D / n_engines              # thrust = drag, per engine
            res = p3t3_nox.p3t3_cruise_ei(F_req, M, h_ft * 0.3048 / 0.3048)
            ei_nox = res["ei_nox"]                              # g/kg
            m_nox = ei_nox * m_fuel / 1000.0
            nox_method, pycycle_diag = "P3-T3 (pyCycle)", res
        except Exception as e:
            print(f"WARNING: pyCycle P3-T3 failed ({e}); falling back to BFFM2 for NOx")
    if nox_method == "BFFM2":
        m_nox = cruise_emissions_functions.cruise_emissions_NOx(
            M, T_alt, P_alt, W_f, m_fuel, ff_vec, NOx_vec)
        ei_nox = m_nox / m_fuel * 1000.0
    m_nox_SAF = 0.95 * m_nox

    # ---- nvPM ----
    if method == "basic":
        m_nvPM, N_nvPM = cruise_emissions_functions.nvPM_bffm2(M, T_alt, P_alt, W_f, m_fuel, ff_vec)
    else:
        m_nvPM, N_nvPM = cruise_emissions_functions.nvPM_ei(M, T_alt, P_alt, m_fuel)
    m_nvPM_SAF, N_nvPM_SAF = 0.5 * m_nvPM, 0.5 * N_nvPM

    n_flights = flights_per_day * 365.25
    return {

    # m_nox = cruise_emissions_functions.cruise_emissions_NOx(M, T_alt, P_alt, W_f, m_fuel, ff_vec, NOx_vec)
    # m_nox_SAF = m_nox*0.95
    # # m_nvPM, N_nvPM = cruise_emissions_functions.nvPM_ei(M, T_alt, P_alt, m_fuel)
    # if method == "basic":
    #     m_nvPM, N_nvPM = cruise_emissions_functions.nvPM_bffm2(M, T_alt, P_alt, W_f, m_fuel, ff_vec)
    # else:
    #     m_nvPM, N_nvPM = cruise_emissions_functions.nvPM_ei(M, T_alt, P_alt, m_fuel)
    # m_nvPM_SAF = 0.5 * m_nvPM
    # N_nvPM_SAF = 0.5 * N_nvPM

    # # Per-flight values (one way, cruise only) and annual totals
    # n_flights = flights_per_day * 365.25
    # return {
        "m_fuel_flight": m_fuel,
        "m_nox_flight": m_nox,
        "m_nox_SAF": m_nox_SAF,
        "m_nvpm_flight": m_nvPM,
        "m_nvpm_SAF": m_nvPM_SAF,
        "N_nvpm_flight": N_nvPM,
        "N_nvmp_SAF": N_nvPM_SAF,
        "distance_km": d_km,
        "cruise_time_s": t,
        "fuel_kg_year": m_fuel * n_flights,
        "co2_kg_year": m_fuel * n_flights * 3.16,
        "nox_kg_year": m_nox * n_flights,
        "nox_kg_year_SAF": m_nox_SAF * n_flights,
        "nvpm_number_year": N_nvPM * n_flights,
        "nvpm_number_year_SAF": N_nvPM_SAF * n_flights,
        "route": (lax_lat, lax_lon, jmk_lat, jmk_lon),   # for gridding fuel burn later
        "nox_ei_gkg": ei_nox,
        "nox_method": nox_method,
        "pycycle": pycycle_diag,    
    }


if __name__ == "__main__":
    # lets you test this file alone with: python emissions.py
    results = run()
    for k, v in results.items():
        print(f"{k}: {v}")