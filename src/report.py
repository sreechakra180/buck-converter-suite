"""Sweeps and figures. Writes results/{efficiency.csv,duty.csv,summary.json,converter.png,sweeps.png}."""
import csv, dataclasses, json, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spice
from buck import Buck, Stage, TypeIII, cycle_mean, efficiency, gvd, load_step, losses, margins, measured_gvd, ripple

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
BLUE, ORANGE, INK, GREY = "#2a78d6", "#eb6834", "#222222", "#b9bdc4"
r4 = lambda x: float(f"{x:.4g}")


def table(name, rows):
    with open(RES / name, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n"); w.writeheader(); w.writerows({k: r4(v) for k, v in r.items()} for r in rows)


def total(p):
    """Simulated conduction and dead-time loss plus the three estimated switching terms."""
    s, b = Stage(p).solve(), losses(p); extra = b["switching_overlap"] + b["coss"] + b["gate"]
    return s, p.vout * p.iout / (p.vout * p.iout + s["loss"] + extra), extra


def main():
    p = Buck(); k = TypeIII(p, 0.05); m = margins(p, k); RES.mkdir(exist_ok=True)
    freqs, loads = (0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0), (0.3, 1.0, 3.0)
    eff = []
    for f in freqs:
        for i in loads:
            q = dataclasses.replace(p, fsw=f, iout=i); s, e, extra = total(q)
            eff.append({"fsw_mhz": f, "iout_a": i, "di_a": s["di"], "dv_mv": s["dv"] * 1e3, "simulated_loss_w": s["loss"], "estimated_switching_loss_w": extra, "efficiency": e})
    table("efficiency.csv", eff)
    duty = []
    for v in (0.8, 1.2, 1.8, 2.5, 3.3, 5.0, 6.0, 7.5, 9.0, 10.5):
        q = dataclasses.replace(p, vout=v); s, e, _ = total(q)
        duty.append({"vout_v": v, "ideal_duty": v / p.vin, "duty": s["duty"], "di_a": s["di"], "di_formula_a": ripple(q)["di"], "dv_mv": s["dv"] * 1e3, "efficiency": e})
    table("duty.csv", duty)

    s, e, extra = total(p); q = spice.steady(p, s["ton"])
    a = {d: load_step(p, k, *d) for d in ((1, 3), (3, 1))}; b = {d: spice.load_step(p, k, *d) for d in a}
    best = {i: max((r for r in eff if r["iout_a"] == i), key=lambda r: r["efficiency"]) for i in loads}
    out = {"steady_state": {"exact": {n: r4(s[n]) for n in ("duty", "di", "dv", "loss")}, "ngspice": {n: r4(q[n]) for n in ("vavg", "di", "dv", "loss")},
                            "formula": {n: r4(v) for n, v in ripple(p).items()}},
           "loss_budget_w": {n: r4(v) for n, v in losses(p).items()}, "efficiency_full_load": r4(e), "efficiency_all_formula": r4(efficiency(p)),
           "loop": {"crossover_khz": r4(m["fc"] * 1e3), "phase_margin_deg": r4(m["pm"]), "network": {n: r4(v) for n, v in k.network().items()}},
           "load_step_mv": {f"{d[0]}A_to_{d[1]}A": {"exact_dip": r4(a[d]["dip"] * 1e3), "ngspice_dip": r4(b[d]["dip"] * 1e3), "exact_peak": r4(a[d]["peak"] * 1e3),
                                                    "ngspice_peak": r4(b[d]["peak"] * 1e3), "settle_1pct_us": r4(a[d]["settle"])} for d in a},
           "best_frequency": {str(i): {"fsw_mhz": r["fsw_mhz"], "efficiency": r4(r["efficiency"])} for i, r in best.items()}}
    (RES / "summary.json").write_text(json.dumps(out, indent=1) + "\n"); print(json.dumps(out))

    plt.rcParams.update({"axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True, "font.size": 9, "legend.frameon": False})
    fig, ax = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True)
    for x, y, u, t in ((ax[0, 0], "i", "inductor current (A)", "Inductor current, 3 A load"), (ax[0, 1], "v", "output voltage (V)", "Output ripple")):
        w = q["t"] <= 3 * p.T; x.plot(q["t"][w], q[y][w], color=ORANGE, lw=3, label="ngspice")
        tt = np.concatenate([s["t"] + n * p.T for n in range(3)]); x.plot(tt, np.tile(s[y], 3), color=INK, lw=1, label="exact solver")
        x.set(title=t, xlabel="time (µs)", ylabel=u); x.legend(loc="upper right"); x.margins(y=0.2)
    for d, c in (((1, 3), BLUE), ((3, 1), ORANGE)):
        ax[1, 0].plot(b[d]["t"], b[d]["v"], color=c, lw=3, alpha=.45, label=f"{d[0]} to {d[1]} A, ngspice")
        ax[1, 0].plot(a[d]["t"], a[d]["v"], color=INK, lw=.8, label="exact solver" if d == (1, 3) else None)
    ax[1, 0].set(title="Closed-loop load step", xlabel="time after the step (µs)", ylabel="output voltage (V)", xlim=(-10, 80)); ax[1, 0].legend()
    x = ax[1, 1]; f = m["f"] * 1e3
    x.semilogx(f, 20 * np.log10(np.abs(m["t"])), color=BLUE, label="loop gain"); x.semilogx(f, 20 * np.log10(np.abs(gvd(p, m["f"]))), color=GREY, label="control to output, averaged model")
    fm = np.array([0.0025, 0.005, 0.01, 0.025, 0.05, 0.1]); x.semilogx(fm * 1e3, [20 * np.log10(abs(measured_gvd(p, u))) for u in fm], "o", color=INK, ms=5, label="control to output, measured on the switched model")
    x.axvline(m["fc"] * 1e3, color=INK, lw=.8, ls="--"); x.set(title=f"Loop gain: {m['fc'] * 1e3:.0f} kHz crossover, {m['pm']:.0f}° phase margin", xlabel="frequency (kHz)", ylabel="gain (dB)", ylim=(-60, 90)); x.legend()
    fig.savefig(RES / "converter.png", dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4), constrained_layout=True)
    for i, c in zip(loads, (GREY, ORANGE, BLUE)):
        ax[0].semilogx([r["fsw_mhz"] * 1e3 for r in eff if r["iout_a"] == i], [100 * r["efficiency"] for r in eff if r["iout_a"] == i], "o-", color=c, label=f"{i:g} A", ms=4)
    ax[0].set(title="Efficiency, 12 V to 3.3 V", xlabel="switching frequency (kHz)", ylabel="efficiency (%)"); ax[0].legend(title="load")
    full = [r for r in eff if r["iout_a"] == 3.0]
    ax[1].loglog([r["fsw_mhz"] * 1e3 for r in full], [r["dv_mv"] for r in full], "o", color=BLUE, label="exact solver")
    ff = np.array(freqs); rp = [ripple(dataclasses.replace(p, fsw=u)) for u in ff]
    ax[1].loglog(ff * 1e3, [r["dv_c"] * 1e3 for r in rp], color=INK, lw=1, label="formula, capacitor only"); ax[1].loglog(ff * 1e3, [(r["dv_c"] + r["dv_esr"]) * 1e3 for r in rp], color=INK, lw=1, ls="--", label="formula, capacitor + ESR")
    ax[1].set(title="Output ripple, 3 A", xlabel="switching frequency (kHz)", ylabel="peak-to-peak (mV)"); ax[1].legend()
    ax[2].plot([r["duty"] for r in duty], [r["di_a"] for r in duty], "o", color=BLUE, label="exact solver")
    d = np.linspace(0.02, 0.98, 100); ax[2].plot(d, p.vin * d * (1 - d) / (p.l * p.fsw), color=INK, lw=1, label="lossless formula")
    ax[2].set(title="Current ripple against duty cycle, 500 kHz", xlabel="duty cycle", ylabel="peak-to-peak (A)", ylim=(0, None)); ax[2].legend()
    fig.savefig(RES / "sweeps.png", dpi=130)


if __name__ == "__main__":
    main()
