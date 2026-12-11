# cruise_mission_func.py
import math
import numpy as np

# note: make it into a class

def haversine(lat1, lon1, lat2, lon2, R=6371.0):
    """Great-circle distance in km between two points given in decimal degrees."""
    lat1, lon1, lat2, lon2 = np.radians([lat1, lon1, lat2, lon2])
    a = (np.sin((lat2 - lat1) / 2)**2
         + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2)**2)
    return 2 * R * np.arcsin(np.sqrt(a))

def cruise_mission(lax_lat, lax_lon, jmk_lat, jmk_lon, M, T):
    # constants
    M_air = 0.02896 # Molar Mass of air [kg/mol]
    # z = 51,000 ft I think
    R = 8.3144                      # universal gas constant [J/K/mol]
    gamma = 1.4
    a = math.sqrt(gamma*R*T/M_air)
    v = a * M
    # calculate distance
    d_km = haversine(lax_lat, lax_lon, jmk_lat, jmk_lon)
    t = d_km / v * 1000             # time [s]
    # print(t/3600)

    return d_km, t

def cruise_fuel(L_D, d_km, m_initial):
    # constants
    LHV = 43.2 * 1000000  #J/kg !! check this value
    eta0 = 0.3          # check this !!
    mtow = 47000        # kg
    max_fuel = 21.9e3   # kg
    g = 9.81            # gravity [m/s]
    load_factor = 0.60  # from coursework specification
    max_pax = 19        # it says most do around 13-16
    mass_pax = 100      # what FAA says [kg/pax]
    # calcs
    c = g / (L_D*LHV*eta0)
    # m_empty = mtow - max_fuel # - (load_factor * max_pax * mass_pax) # account for reserve?????!!!!!!
    operating_empty_mass = 24494  #from g650 published data sheet
    payload = load_factor * max_pax * mass_pax
    m_final = operating_empty_mass + payload
    m_fuel = m_final*(np.exp(c*d_km*1000)-1) # TODO: check if this is correct, or if I need to account for m_initial

    return m_fuel