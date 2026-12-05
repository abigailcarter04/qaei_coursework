import numpy as np
import math

def cruise_emissions_CO2(m_fuel):
    m_co2 = 3.16 * m_fuel
    return m_co2

def cruise_emissions_H2O(m_fuel):
    m_h2o = 1.24 * m_fuel
    return m_h2o

def cruise_emissions_SO2(m_fuel):
    m_so2 = 1.18 / 1000 * m_fuel    # kgSO2/kgfuel
    return m_so2

def cruise_emissions_SO4(m_fuel):
    m_so4 = 37 / (10e6) * m_fuel    # kgSO4/kgfuel
    return m_so4

def cruise_emissions_bffm2(P, T, M, W_f):
    # i am using T and P at altitude... is that correct?!!!!
    theta_amb = T / 288.15          # [K]
    del_amb = P / 101325            # [Pa]
    # W_ff is mass fuel flow at sea level, W_alt is mass fuel flow at altitude 
    W_ff = W_f * ((theta_amb**3.8)/(del_amb))*math.exp(0.2*M**2)
    # print(f"W_ff = {W_ff:.3f} kg/s")
    return W_ff

def cruise_emissions_NOx(M, T, P, W_f, m_fuel, ff_vec, NOx_vec):
    theta_amb = T / 288.15
    del_amb = P / 101325
    W_ff = cruise_emissions_bffm2(P, T, M, W_f)       
    if not (ff_vec.min() <= W_ff <= ff_vec.max()):
        raise ValueError(f"W_ff = {W_ff:.3f} kg/s is outside [{ff_vec.min()}, {ff_vec.max()}]")
    order = np.argsort(ff_vec)
    ei_sl = math.exp( np.interp(math.log(W_ff),
                            np.log(ff_vec[order]),
                            np.log(NOx_vec[order])) )      # NOx emission index vector for RR BR725 [g/kg fuel]
    q = 0                   # kg H20/kgN3 ????.
    H = -19*(q - 0.0063)
    ei_nox_alt = ei_sl * ((del_amb**1.02)/(theta_amb**3.3))**0.5 * math.exp(H)
    m_nox = ei_nox_alt * m_fuel / 1000

    return m_nox

def nvPM_ei(M, T_alt, P_alt, m_fuel):
    eta_comp = 0.88                     # for cruise
    pi_alt = 0.95                       # for cruise
    pi00 = 26.2                         # OPR, given in slides
    gamma = 1.4
    # ----- Step 1 -----
    # note: use climb/descent? or assume cruise
    TT_alt = T_alt * (1 + ((gamma-1)/2)*M**2)       
    PT_alt = P_alt * (1+((gamma-1)/2)*M**2)**(gamma/(gamma-1))  
    P3_alt = PT_alt * (1+pi_alt*(pi00-1))       # eqn 6
    T3_alt = TT_alt * ( 1 + (1/eta_comp)*((P3_alt/PT_alt)**((gamma-1)/gamma) - 1))        # eqn 10
    # ----- Step 2 - Estimation of Ground Reference Conditions -----
    P_amb = 101325                  # Pa
    T_amb = 288.15                  # K

    T3_gr = T3_alt                  # given
    P3_gr = P_amb * ( (1 + eta_comp * ( (T3_gr/T_amb) - 1))**(gamma/(gamma-1)) )       # eqn 11

    Fgr_F00 = ((P3_gr/P_amb)-1) / (pi00-1)        # eqn 12
    # print(f"Fgr_F00 = {Fgr_F00:.3f}")

    # ----- Step 3 - Interpolation -----
    # doing 4 point method. is that correct? should i look for 5th point in easa database?
    Fgr_F00_vec = np.array([0.07, 0.30, 0.85, 1.00])        # from paper, step 3
    nvPM_mgkg_vec = np.array([22.4, 20.8, 227.3, 216.7])   
    nvPM_numkg_vec = np.array([1.34e15, 1.09e15, 1.65e15, 1.13e15])
    EI_mass_gr = np.interp(Fgr_F00,Fgr_F00_vec,nvPM_mgkg_vec)        # mg/kg fuel
    EI_num_gr = np.interp(Fgr_F00,Fgr_F00_vec,nvPM_numkg_vec)        # #/kg fuel
    # ----- Step 4 -----
    EI_mass_alt = EI_mass_gr * ((P3_alt/P3_gr)**1.35)*(1.1**2.5)
    EI_num_alt = EI_mass_alt * EI_num_gr / EI_mass_gr
    m_nvPM = EI_mass_alt * m_fuel / 1e6        # kg
    N_nvPM = EI_num_alt * m_fuel
    return m_nvPM, N_nvPM