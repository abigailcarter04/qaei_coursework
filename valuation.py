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
    return a if abs(np.log(a.sum() / 7.3e9)) < abs(np.log(b.sum() / 7.3e9)) else b

def pm25_to_morts(delta_pm25, delta_pm25_SAF, pop):
    RR = 1.01
    beta = math.log(RR)
    p_eff = pop.sum() * 0.65  # sum of population grid data
    allcause_mortality_rate = 0.007    
    I_obs = p_eff * allcause_mortality_rate
    pm25 = np.sum(delta_pm25 / 1e3 * pop) / np.sum(pop)
    pm25_mort = I_obs * (np.exp(beta*pm25)-1) 
    pm25_SAF = np.sum(delta_pm25_SAF / 1e3 * pop) / np.sum(pop)
    pm25_mort_SAF = I_obs * (np.exp(beta*pm25_SAF)-1)   
    return pm25_mort, pm25_mort_SAF

def o3_to_morts(delta_o3_pptv, pop):
    RR = 1.14
    beta = math.log(RR)/10     
    p_eff = pop.sum() * 0.65  # sum of population grid data
    annual_respiratory_mortality_rate = 490 / 1e6    
    I_obs = p_eff * annual_respiratory_mortality_rate
    delta_o3_ppbv = np.sum(((delta_o3_pptv) / 1000) * pop )/np.sum(pop) # convert pptv to ppbv
    o3_mort = I_obs * (np.exp(beta*delta_o3_ppbv)-1)   
    return o3_mort

def valrun(data_dir, gc, clim, con):
    pop = load_population(data_dir)
    pm25_mort, pm25_mort_SAF = pm25_to_morts(gc["d_sfc_pm_ngm3"],gc["d_sfc_pm_ngm3_SAF"], pop)
    clim_cost, clim_cost_SAF = climate_cost(clim, con)
    return {
        "pm25_mort": pm25_mort,
        "pm25_mort_SAF": pm25_mort_SAF,
        "o3_mort": o3_to_morts(gc["d_sfc_o3_pptv"], pop),
        "o3_mort_SAF": o3_to_morts(gc["d_sfc_o3_pptv_SAF"], pop),
        "vsl_us": calc_vsl_us(2026),
        "o3_pm25_cost": aq_cost(calc_vsl_us(2026), pm25_mort, o3_to_morts(gc["d_sfc_o3_pptv"], pop)),
        "o3_pm25_cost_SAF": aq_cost(calc_vsl_us(2026), pm25_mort_SAF, o3_to_morts(gc["d_sfc_o3_pptv_SAF"], pop)),
        "clim_cost": clim_cost,
        "clim_cost_SAF": clim_cost_SAF,
    }


def calc_vsl_us(year=2024):
    """Value of statistical life in USD, based on EPA guidance."""
    g_us_2006 = 55216
    g_us_2024 = 69330
    e1 = 0.7            # from US EPA guidance
    Dy_D2006 = 1.56     
    v_us_2006 = 7.4 * 1e6      #  usd
    vsl_us = v_us_2006 * (g_us_2024/g_us_2006)**e1 * Dy_D2006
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
    total_climate_emissions_SAF = clim["co2_nox_tco2e_SAF"] + con["contrail_ef_tCO2e_SAF"]
    climate_total_cost_SAF = EPA_2024 * total_climate_emissions_SAF
    return climate_total_cost, climate_total_cost_SAF

