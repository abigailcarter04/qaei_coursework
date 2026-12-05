def calc_LTO(NOx_ei_vec, fuel_flow_vec, LTO_time_vec):
    # for the rolls royce br725
    # vector structure: takeoff, climbout, approach, idle
    fuel_burn_vec = fuel_flow_vec * LTO_time_vec # [kg]
    LTO_NOx_vec = NOx_ei_vec * fuel_burn_vec # [g]
    return fuel_burn_vec, LTO_NOx_vec