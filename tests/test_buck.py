import dataclasses, pathlib, sys
import numpy as np, pytest
from scipy.integrate import solve_ivp
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
import spice
from buck import Buck, Stage, TypeIII, gvd, load_step, losses, margins, measured_gvd, ripple

P = Buck()
POINTS = {"nominal": P, "light_load_reverse_current": dataclasses.replace(P, iout=0.2), "2MHz": dataclasses.replace(P, fsw=2.0),
          "low_duty_1V": dataclasses.replace(P, vout=1.0), "high_duty_9V": dataclasses.replace(P, vout=9.0)}


def disagreements(p, circuit=None, **kw):
    """Exact solver against ngspice. Tolerances: ngspice's 5 ns step moves each switching edge by up to 1 % of the
    shortest on-time, and its loss is a small difference between two large powers."""
    a = Stage(p).solve(); b = spice.steady(circuit or p, a["ton"], **kw)
    tol = {"di": 0.01, "dv": 0.03, "loss": 0.03}
    bad = [k for k, r in tol.items() if abs(a[k] / b[k] - 1) > r]
    print({k: (round(float(a[k]), 6), round(float(b[k]), 6)) for k in tol})
    return bad + (["vavg"] if abs(b["vavg"] - p.vout) > 2e-3 * p.vout else [])


@pytest.mark.parametrize("name", POINTS)
def test_exact_solver_matches_ngspice(name):
    assert disagreements(POINTS[name]) == []


WRONG = {"inductor_20pct_low": {"l": 0.8 * P.l}, "capacitor_20pct_low": {"c": 0.8 * P.c}, "esr_missing": {"esr": 1e-6},
         "low_side_resistance_doubled": {"rls": 2 * P.rls}, "dead_time_doubled": {"tdead": 2 * P.tdead}}


@pytest.mark.parametrize("name", WRONG)
def test_comparison_notices_a_wrong_component(name):
    bad = disagreements(P, dataclasses.replace(P, **WRONG[name])); print(name, bad); assert bad


def test_exact_solver_matches_ode_integration():
    st = Stage(P); s = st.solve(); x = s["x0"]
    for mode, d in st.intervals(s["ton"]):
        vs, r = {"on": (P.vin, P.rhs), "off": (0, P.rls), "dead+": (-P.vf(), P.d_rs)}[mode]
        f = lambda t, y: [(vs - y[0] * (r + P.dcr) - y[1] - P.esr * (y[0] - P.iout)) / P.l, (y[0] - P.iout) / P.c]
        x = solve_ivp(f, (0, d), x, rtol=1e-10, atol=1e-12).y[:, -1]
    assert x == pytest.approx(s["x0"], abs=1e-7)                      # back at the start after one period


def test_ripple_formula_in_the_lossless_limit():
    q = dataclasses.replace(P, dcr=1e-6, rhs=1e-6, rls=1e-6, esr=1e-7, tdead=0); s, r = Stage(q).solve(), ripple(q)
    assert s["di"] == pytest.approx(r["di"], rel=1e-3) and s["dv"] == pytest.approx(r["dv_c"], rel=2e-3)


def test_loss_budget_matches_simulated_loss():
    b = losses(P); part = sum(b[k] for k in ("conduction_fets", "conduction_inductor", "esr", "dead_time"))
    assert part == pytest.approx(Stage(P).solve()["loss"], rel=0.02)


@pytest.mark.parametrize("f", [0.005, 0.01, 0.025, 0.05])
def test_averaged_model_matches_switched_model(f):
    q = measured_gvd(P, f) / gvd(P, f); assert abs(abs(q) - 1) < 0.01 and abs(np.degrees(np.angle(q))) < 1


def test_op_amp_network_realizes_the_compensator():
    k = TypeIII(P, 0.05); n = k.network(); f = np.logspace(-3, 0, 50); s = 2j * np.pi * f * 1e6
    par = lambda a, b: a * b / (a + b)
    h = par(n["r2"] + 1 / (s * n["c1"]), 1 / (s * n["c2"])) / par(n["r1"], n["r3"] + 1 / (s * n["c3"]))
    assert np.allclose(h, k.h(f), rtol=0.01)                          # C1 + C2 and wp2 are the usual approximations


def test_loop_targets_and_a_bad_compensator():
    m = margins(P, TypeIII(P, 0.05)); assert m["pm"] >= 55
    bad = TypeIII(P, 0.05, fz=(0.2, 0.4)); assert margins(P, bad)["pm"] < 0
    assert load_step(P, bad, 1, 3)["peak"] > 5 * load_step(P, TypeIII(P, 0.05), 1, 3)["peak"]     # negative margin: the switched loop rings


@pytest.mark.parametrize("i0,i1", [(1, 3), (3, 1)])
def test_load_step_matches_ngspice(i0, i1):
    k = TypeIII(P, 0.05); a, b = load_step(P, k, i0, i1), spice.load_step(P, k, i0, i1)
    for q in ("dip", "peak"):
        assert a[q] == pytest.approx(b[q], abs=2e-3)
    t = np.linspace(-20, 200, 4000)
    assert np.abs(np.interp(t, a["t"], a["v"]) - np.interp(t, b["t"], b["v"])).max() < 4e-3       # 0.12 % of 3.3 V, at every instant
    assert max(a["dip"], a["peak"]) < 0.03 * P.vout and a["settle"] < 50
