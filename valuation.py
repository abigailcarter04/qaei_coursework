import numpy as np
from pathlib import Path
import math
import xarray as xr


# trying to find total monetary value, broken down by climate and air quality

def load_population(data_dir):
    """Population per cell, shape (6, 48, 48)."""
    gc = Path(data_dir) / "GC_Output"
    area = np.load(gc / "long_data_v2.npz")["cs_area"]                   # m2
    with xr.open_dataset(gc / "Population_2015_c48.nc") as ds:
        a = ds["pop"].values[0]
        b = ds["pop_per_m2"].values[0] * area
    # print(f"sum(pop) = {a.sum():.3e}; sum(pop_per_m2 * area) = {b.sum():.3e}  (world 2015 is about 7.3e9)")
    return a if abs(np.log(a.sum() / 7.3e9)) < abs(np.log(b.sum() / 7.3e9)) else b

def pm25_to_morts(delta_pm25, delta_pm25_SAF, pop):
    RR = 1.01
    beta = math.log(RR)/10
    # print(f"beta: {beta:.6e}")
    p_eff = pop.sum() * 0.65  # sum of population grid data
    # print(f"p_eff: {p_eff:.3e}")
    allcause_mortality_rate = 0.007    
    I_obs = p_eff * allcause_mortality_rate
    # print(f"I_obs: {I_obs:.3e}")
    # print(f"delta_pm25: {delta_pm25}")
    pm25 = np.sum(delta_pm25 * pop) / np.sum(pop)
    pm25_mort = I_obs * (np.exp(beta*pm25)-1) 
    pm25_SAF = np.sum(delta_pm25_SAF * pop) / np.sum(pop)
    pm25_mort_SAF = I_obs * (np.exp(beta*pm25_SAF)-1)   
    # print(f"pm25_mort: {pm25_mort:.3e}")
    return pm25_mort, pm25_mort_SAF

def o3_to_morts(delta_o3_pptv, pop):
    RR = 1.14
    beta = math.log(RR)/10     
    p_eff = pop.sum() * 0.65  # sum of population grid data
    annual_respiratory_mortality_rate = 490 / 1e6    
    I_obs = p_eff * annual_respiratory_mortality_rate
    # print(f"I_obs: {I_obs:.3e}")
    # print(f"delta_o3: {delta_o3_pptv}")
    delta_o3_ppbv = np.sum(((delta_o3_pptv) / 1000) * pop )/np.sum(pop) # convert pptv to ppbv
    o3_mort = I_obs * (np.exp(beta*delta_o3_ppbv)-1)   
    # print(f"o3_mort: {o3_mort:.3e}")
    return o3_mort

def valrun(data_dir, gc, clim, con):
    pop = load_population(data_dir)
    # print(f"population sum: {pop.sum():.3e}")
    # d_pm = calc_exposure(gc["d_sfc_pm_ngm3"]/1e3, pop)
    # d_o3 = calc_exposure(gc["d_sfc_o3_pptv"]/1e3, pop)
    pm25_mort, pm25_mort_SAF = pm25_to_morts(gc["d_sfc_pm_ngm3"],gc["d_sfc_pm_ngm3_SAF"], pop)
    # print(pm25_mort)
    # print(pm25_mort_SAF)
    return {
        # "pm_exposure_ugm3": d_pm,
        # "o3_exposure_ppbv": d_o3,
        "pm25_mort": pm25_mort,
        "pm25_mort_SAF": pm25_mort_SAF,
        "o3_mort": o3_to_morts(gc["d_sfc_o3_pptv"], pop),
        "vsl_us": calc_vsl_us(2026),
        "o3_pm25_cost": aq_cost(calc_vsl_us(2026), pm25_mort, o3_to_morts(gc["d_sfc_o3_pptv"], pop)),
        "o3_pm25_cost_SAF": aq_cost(calc_vsl_us(2026), pm25_mort_SAF, o3_to_morts(gc["d_sfc_o3_pptv"], pop)),
#TODO: checking that PM2.5 differs for SAF and conventional
        "clim_cost": climate_cost(clim, con),
    }

#TODO: implement for different years, not hardcoded for 2026 
def calc_vsl_us(year=2026):
    """Value of statistical life in USD, based on EPA guidance."""
    g_us_2006 = 55216
    g_us_2026 = 71909
    e1 = 0.7            # from US EPA guidance
    Dy_D2006 = 1.49     # TODO: check!!!!!!!!!!!!!!!!!!!!!!!!
    v_us_2006 = 7.4      # million usd
    vsl_us = v_us_2006 * (g_us_2026/g_us_2006)**e1 * Dy_D2006
    return vsl_us

def aq_cost(vsl_us, pm25_mort, o3_mort):
    total_mort = pm25_mort + o3_mort
    o3_pm25_cost = total_mort * vsl_us
    return o3_pm25_cost

def climate_cost(clim, con):
    """returns total monetary value of climate impacts (co2,nox, contrail)"""
    EPA_2024 = 226          # $ / tonne CO2 in USD 2024
    total_climate_emissions = clim["co2_nox_tco2e"] + con["contrail_ef_tCO2e"]
    climate_total_cost = EPA_2024 * total_climate_emissions
    return climate_total_cost