# p3t3_nox.py
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

EDB_NOX  = np.array([16.92, 13.32, 7.81, 3.38])   # g/kg BR725: takeoff, climb-out, approach, idle
LTO_FRAC = np.array([1.00, 0.85, 0.30, 0.07])
BPR, OPR = 4.4, 26.2
fan_PR, lpc_PR = 1.55, 1.60
hpc_PR = OPR / (fan_PR * lpc_PR)
CACHE = Path(__file__).with_name("pycycle_cache.json")

# import warnings
# warnings.filterwarnings("ignore")

def _build():
    import openmdao.api as om                      # lazy: only needed on a cache miss
    import warnings; warnings.simplefilter("ignore")   # after the import, or OpenMDAO resets it
    from hbtf_example import MPhbtf    
    from hbtf_example import MPhbtf
    p = om.Problem(); p.model = MPhbtf(); p.setup(); p.set_solver_print(level=-1)
    p.set_val('DESIGN.fan.PR', fan_PR); p.set_val('DESIGN.fan.eff', 0.90)
    p.set_val('DESIGN.lpc.PR', lpc_PR); p.set_val('DESIGN.lpc.eff', 0.92)
    p.set_val('DESIGN.hpc.PR', hpc_PR); p.set_val('DESIGN.hpc.eff', 0.87)
    p.set_val('DESIGN.hpt.eff', 0.89);  p.set_val('DESIGN.lpt.eff', 0.90)
    p.set_val('DESIGN.fc.alt', 35000., units='ft'); p.set_val('DESIGN.fc.MN', 0.8)
    p.set_val('DESIGN.T4_MAX', 2700, units='degR'); p.set_val('DESIGN.splitter.BPR', BPR)
    p.set_val('DESIGN.Fn_DES', 3500., units='lbf')
    p.set_val('OD_full_pwr.T4_MAX', 2700, units='degR'); p.set_val('OD_part_pwr.PC', 1.0)
    p['DESIGN.balance.FAR'] = 0.025; p['DESIGN.balance.W'] = 100.
    p['DESIGN.balance.lpt_PR'] = 4.0; p['DESIGN.balance.hpt_PR'] = 3.0
    p['DESIGN.fc.balance.Pt'] = 5.2; p['DESIGN.fc.balance.Tt'] = 440.0
    for pt in ('OD_full_pwr', 'OD_part_pwr'):
        p[pt+'.balance.FAR'] = 0.02467; p[pt+'.balance.W'] = 300; p[pt+'.balance.BPR'] = BPR
        p[pt+'.balance.lp_Nmech'] = 5000; p[pt+'.balance.hp_Nmech'] = 15000
        p[pt+'.hpt.PR'] = 3.; p[pt+'.lpt.PR'] = 4.
        for c in ('fan', 'lpc', 'hpc'): p[pt+f'.{c}.map.RlineMap'] = 2.0
    p.run_model()
    
    return p


def _walk(p, path, steps=3):
    cur = (p.get_val('OD_full_pwr.fc.MN')[0], p.get_val('OD_full_pwr.fc.alt')[0])
    for (m1, a1) in path:
        for f in np.linspace(0, 1, steps + 1)[1:]:
            for pt in ('OD_full_pwr', 'OD_part_pwr'):
                p[pt+'.fc.MN']  = cur[0] + f * (m1 - cur[0])
                p[pt+'.fc.alt'] = cur[1] + f * (a1 - cur[1])
            p['OD_part_pwr.PC'] = 1.0
            p.run_model()
            print(f"  walk: M={p.get_val('OD_full_pwr.fc.MN')[0]:.2f}, "
                  f"alt={p.get_val('OD_full_pwr.fc.alt')[0]:.0f} ft", flush=True)
        cur = (m1, a1)


def _set_pc(p, target, n=4):
    start = float(p.get_val('OD_part_pwr.PC')[0])
    for pc in np.linspace(start, target, n + 1)[1:]:
        p['OD_part_pwr.PC'] = pc
        p.run_model()


def _read(p):
    g = lambda n, u=None: float(p.get_val('OD_part_pwr.' + n, units=u)[0])
    return dict(P3=g('hpc.Fl_O:tot:P', 'Pa'), T3=g('hpc.Fl_O:tot:T', 'K'),
                P2=g('inlet.Fl_O:tot:P', 'Pa'), wf=g('burner.Wfuel', 'kg/s'), Fn=g('perf.Fn', 'N'))


def _on_target(rd, target_N, tol=0.01):
    return abs(rd['Fn'] - target_N) / target_N < tol


def _fit(P3, T3, ei, n_bounds=(0.3, 0.6)):
    """ln EI = a + n ln(P3/P3ref) + c (T3-T3ref), with n bounded to the literature range."""
    P3, T3, ei = map(np.asarray, (P3, T3, ei))
    x1, x2, y = np.log(P3 / P3[0]), T3 - T3[0], np.log(ei)
    sol = least_squares(lambda th: th[0] + th[1]*x1 + th[2]*x2 - y, x0=[y[0], 0.45, 0.0],
                        bounds=([-np.inf, n_bounds[0], -np.inf], [np.inf, n_bounds[1], np.inf]))
    A = np.column_stack([np.ones_like(x1), x1, x2])
    free, *_ = np.linalg.lstsq(A, y, rcond=None)      # unconstrained fit, diagnostic only
    return dict(ref=[float(P3[0]), float(T3[0])], theta=sol.x.tolist(), free=free.tolist(),
                resid_pct=(100 * (np.exp(sol.fun) - 1)).tolist())


def _eval(fit, P3, T3):
    a, n, c = fit['theta']; P0, T0 = fit['ref']
    return float(np.exp(a + n*np.log(P3 / P0) + c*(T3 - T0)))


def _run_pycycle(F_req_N, M, alt_ft, q):
    p = _build(); print("pyCycle: built", flush=True)
    # 1) cruise first (closest to the design point)
    _walk(p, [(M, alt_ft)], steps=6)
    Fmax = p.get_val('OD_full_pwr.perf.Fn', units='N')[0]
    if F_req_N > Fmax:
        raise RuntimeError(f"need {F_req_N/1e3:.1f} kN/engine but the model gives only "
                           f"{Fmax/1e3:.1f} kN at M={M}, {alt_ft:.0f} ft; lower the cruise altitude")
    _set_pc(p, F_req_N / Fmax, n=6)
    cruise = _read(p)
    print("pyCycle: cruise done", flush=True)
    if not _on_target(cruise, F_req_N):
        raise RuntimeError("pyCycle cruise point did not converge to the required thrust")

    # 2) LTO calibration at sea level (M=0.25: static M~0 stalls the solver)
    _walk(p, [(0.4, 35000.), (0.4, 20000.), (0.4, 10000.), (0.4, 0.), (0.25, 0.)])
    print("pyCycle: LTO point", k, flush=True)
    Fmax0 = float(p.get_val('OD_full_pwr.perf.Fn', units='N')[0])
    lto, used = [], []
    for k, frac in enumerate(LTO_FRAC):
        print("pyCycle: LTO point", k, flush=True)
        try:
            _set_pc(p, frac, n=4)
            rd = _read(p)
            ok = _on_target(rd, frac * Fmax0)
        except Exception:
            ok = False
        if ok:
            lto.append(rd); used.append(k)
    if len(used) < 3:
        raise RuntimeError(f"only {len(used)} LTO points converged; need at least 3")

    fit = _fit([r['P3'] for r in lto], [r['T3'] for r in lto], EDB_NOX[used])
    ei = _eval(fit, cruise['P3'], cruise['T3']) * float(np.exp(-19.0 * (q - 0.0063)))
    return dict(ei_nox=float(ei), cruise=cruise, fit=fit, points_used=used,
                opr_takeoff=lto[0]['P3'] / lto[0]['P2'], fmax_sls_N=Fmax0)


def p3t3_cruise_ei(F_req_N, M, alt_ft, q=0.0, tol=0.05):
    """Cruise NOx EI [g/kg] by P3-T3. F_req_N = per-engine thrust. Returns a dict; EI is ['ei_nox']."""
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    for k, v in cache.items():                      # reuse a stored run if inputs are close
        F0, M0, a0, q0 = (float(x) for x in k.split('|'))
        if abs(M0 - M) < 1e-6 and abs(a0 - alt_ft) < 1 and abs(q0 - q) < 1e-6 \
                and abs(F0 - F_req_N) / F_req_N <= tol:
            return v
    res = _run_pycycle(F_req_N, M, alt_ft, q)      # slow: minutes
    cache[f"{F_req_N:.0f}|{M:.3f}|{alt_ft:.0f}|{q:.4f}"] = res
    CACHE.write_text(json.dumps(cache, indent=1))
    return res