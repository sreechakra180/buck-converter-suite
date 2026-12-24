"""The same converter as a PySpice circuit, simulated by ngspice. Shares only component values with buck.py."""
import dataclasses, logging, warnings
import numpy as np
warnings.filterwarnings("ignore"); logging.disable(logging.WARNING)      # PySpice 1.5 warns that ngspice 44 is newer than it knows
from PySpice.Spice.Netlist import Circuit


def _stage(c, p):
    c.V("in", "vin", c.gnd, p.vin)
    c.VCS("hs", "vin", "sw", "gh", c.gnd, model="shs"); c.VCS("ls", "sw", c.gnd, "gl", c.gnd, model="sls")
    c.model("shs", "SW", ron=p.rhs, roff=1e7, vt=0.5, vh=0.0); c.model("sls", "SW", ron=p.rls, roff=1e7, vt=0.5, vh=0.0)
    c.model("body", "D", IS=p.d_is, RS=p.d_rs, N=1)
    c.D("ls", c.gnd, "sw", model="body"); c.D("hs", "sw", "vin", model="body")
    c.L(1, "sw", "lx", p.l * 1e-6, initial_condition=p.iout); c.R("dcr", "lx", "vo", p.dcr)
    c.R("esr", "vo", "cx", p.esr); c.C(1, "cx", c.gnd, p.c * 1e-6, initial_condition=p.vout)


def _tran(c, step, end, start=0.0):
    a = c.simulator(simulator="ngspice-shared", temperature=27, nominal_temperature=27).transient(
        step_time=step, end_time=end, start_time=start, max_time=step, use_initial_condition=True)
    return np.asarray(a.time, float) * 1e6, a


def steady(p, ton, settle=2500.0, cycles=5, step=5e-9):
    """Open loop at a fixed on-time (us), started from a plain guess, recorded after `settle` us."""
    c = Circuit("buck"); _stage(c, p)
    e = 1e-3; T = p.T                                                      # 1 ns gate edges; the switch flips at mid-edge
    pulse = lambda v1, v2, td, pw: f"PULSE({v1} {v2} {td - e / 2}u {e}u {e}u {pw - e}u {T}u)"
    c.raw_spice = (f"Vgh gh 0 {pulse(0, 1, p.tdead + T, ton - p.tdead)}\nVgl gl 0 {pulse(1, 0, T, ton + p.tdead)}\nIload vo 0 {p.iout}\n")
    n = round(settle / T)
    t, a = _tran(c, step, (n + cycles) * T * 1e-6, n * T * 1e-6)
    v, i, iin = np.asarray(a["vo"], float), np.asarray(a.branches["l1"], float), -np.asarray(a.branches["vin"], float)
    mean = lambda y: np.trapezoid(y, t) / np.ptp(t)
    # The circuit still creeps by microvolts per cycle. That is not ripple, and it stores energy that is not loss, so both are corrected.
    ends = np.interp([t[0], t[-1]], t, v); drift = (ends[1] - ends[0]) * (t - t[0]) / np.ptp(t)
    i2 = np.interp([t[0], t[-1]], t, i)
    stored = (0.5 * p.c * (ends[1] ** 2 - ends[0] ** 2) + 0.5 * p.l * (i2[1] ** 2 - i2[0] ** 2)) / np.ptp(t)
    return {"t": t - t[0], "v": v, "i": i, "vavg": mean(v), "di": np.ptp(i), "dv": np.ptp(v - drift),
            "loss": p.vin * mean(iin) - mean(v) * p.iout - stored, "pin": p.vin * mean(iin)}


def load_step(p, k, i0, i1, before=600.0, after=300.0, step=10e-9):
    """Closed loop with an op-amp type-III network, ramp and comparator. No dead time."""
    c = Circuit("buck loop"); _stage(c, dataclasses.replace(p, iout=i0)); n = k.network(); T = p.T
    before = round(before / T) * T; d0 = p.vout / p.vin * k.vramp
    c.raw_spice = f"""
Iload vo 0 PWL(0 {i0} {before}u {i0} {before + 0.001}u {i1})
Vref ref 0 {p.vout}
R11 vo fb {n['r1']}
R13 vo m1 {n['r3']}
C13 m1 fb {n['c3']} IC=0
R12 fb m2 {n['r2']}
C11 m2 vc {n['c1']} IC={p.vout - d0}
C12 fb vc {n['c2']} IC={p.vout - d0}
Eamp vc 0 ref fb 1e6
Vramp ramp 0 PULSE(0 {k.vramp} 0 {T - 0.002}u 1n 1n {T}u)
Bgh gh 0 V=0.5+0.5*tanh(2000*(V(vc)-V(ramp)))
Bgl gl 0 V=1-V(gh)
"""
    t, a = _tran(c, step, (before + after) * 1e-6, (before - 20 * T) * 1e-6)
    t = t - t[0] - 20 * T if t[0] < 1 else t - before
    v = np.asarray(a["vo"], float); post = t > 0
    return {"t": t, "v": v, "i": np.asarray(a.branches["l1"], float), "dip": p.vout - v[post].min(), "peak": v[post].max() - p.vout}
