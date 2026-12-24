"""Synchronous buck converter: closed-form design equations, loss model, exact switched solution, averaged model, type-III control.

Units inside this file: volt, ampere, ohm, microsecond, microhenry, microfarad, megahertz, microjoule (so watt = uJ/us).
Between switching instants the circuit is linear, so each interval is solved exactly with eigenvalues; there is no time-step error.
"""
import dataclasses, math
import numpy as np
from scipy import signal
from scipy.optimize import brentq

VT = 0.025865                                     # kT/q at 300.15 K


@dataclasses.dataclass(frozen=True)
class Buck:
    vin: float = 12.0
    vout: float = 3.3
    iout: float = 3.0
    fsw: float = 0.5
    l: float = 4.7
    dcr: float = 0.015
    c: float = 88.0
    esr: float = 0.002
    rhs: float = 0.030                            # high-side and low-side on-resistance
    rls: float = 0.015
    tdead: float = 0.030                          # each edge
    d_is: float = 1e-12                           # body diode: saturation current and series resistance
    d_rs: float = 0.010
    tsw: float = 0.010                            # total voltage-current overlap per cycle (turn-on plus turn-off)
    qg: float = 0.020                             # gate charge of both devices, uC
    vdrv: float = 5.0
    coss: float = 400e-6                          # switch-node capacitance, uF

    @property
    def T(self): return 1 / self.fsw
    def vf(self, i=None): return VT * math.log(max(i or self.iout, 1e-3) / self.d_is)


# ---------- closed form ----------
def ripple(p):
    """Lossless textbook ripple. The capacitor part and the ESR part peak at different times, so the true output ripple lies between
    the larger of the two and their sum."""
    d = p.vout / p.vin; di = (p.vin - p.vout) * d / (p.l * p.fsw)
    return {"di": di, "dv_c": di / (8 * p.fsw * p.c), "dv_esr": di * p.esr}


def losses(p):
    """Loss budget in watts. Conduction and dead time are also simulated; overlap, gate and Coss are data-sheet style estimates."""
    d = p.vout / p.vin; di = ripple(p)["di"]; i2 = p.iout ** 2 + di ** 2 / 12
    return {"conduction_fets": i2 * (d * p.rhs + (1 - d) * p.rls), "conduction_inductor": i2 * p.dcr, "esr": di ** 2 / 12 * p.esr,
            "dead_time": 2 * p.tdead * p.fsw * p.iout * (p.vf() + p.iout * p.d_rs),
            "switching_overlap": 0.5 * p.vin * p.iout * p.tsw * p.fsw, "coss": 0.5 * p.coss * p.vin ** 2 * p.fsw, "gate": p.qg * p.vdrv * p.fsw}


def efficiency(p):
    po = p.vout * p.iout
    return po / (po + sum(losses(p).values()))


# ---------- exact switched model ----------
class Linear:
    """x' = A x + b, solved with eigenvalues."""
    def __init__(self, a, b):
        self.w, self.v = np.linalg.eig(np.asarray(a, complex)); self.vi = np.linalg.inv(self.v); self.xf = -np.linalg.solve(a, b)

    def at(self, x0, t):
        """States at the times t, shape (len(t), n)."""
        return self.xf + ((np.exp(np.outer(np.atleast_1d(t), self.w)) * (self.vi @ (x0 - self.xf))) @ self.v.T).real

    def map(self, t):
        m = (self.v * np.exp(self.w * t) @ self.vi).real
        return m, self.xf - m @ self.xf


class Stage:
    """Power stage with states [inductor current, capacitor voltage], optionally followed by controller states."""
    def __init__(self, p, ctrl=None, iload=None):
        self.p, self.io, self.ctrl = p, p.iout if iload is None else iload, ctrl
        vf = p.vf(self.io)
        self.modes = {"on": self._mode(p.vin, p.rhs), "off": self._mode(0, p.rls), "dead+": self._mode(-vf, p.d_rs), "dead-": self._mode(p.vin + vf, p.d_rs)}

    def _mode(self, vs, r):
        p, n = self.p, 2 + (len(self.ctrl.a) if self.ctrl else 0)
        a, b = np.zeros((n, n)), np.zeros(n)
        a[0, :2] = -(r + p.dcr + p.esr) / p.l, -1 / p.l; b[0] = (vs + p.esr * self.io) / p.l
        a[1, 0] = 1 / p.c; b[1] = -self.io / p.c
        if self.ctrl:                              # controller input is vref - vout, vout = vc + esr (i - io)
            k = self.ctrl; a[2:, 2:] = k.a; a[2:, 0] = -k.b * p.esr; a[2:, 1] = -k.b; b[2:] = k.b * (p.vout + p.esr * self.io)
        return Linear(a, b)

    def vo(self, x): return x[..., 1] + self.p.esr * (x[..., 0] - self.io)

    def intervals(self, ton, i=(1, 1)):
        """One period as (mode, duration): dead time, high side, dead time, low side. i: inductor current sign at the two dead times."""
        p = self.p; td = p.tdead; name = lambda s: "dead+" if s > 0 else "dead-"
        return [(name(i[0]), td), ("on", max(ton - td, 0)), (name(i[1]), td), ("off", p.T - max(ton, td) - td)]

    def steady(self, ton):
        """Periodic solution, from x = M x + n over one period."""
        s = (1, 1)
        for _ in range(4):
            m, n = np.eye(2), np.zeros(2); seq = self.intervals(ton, s)
            for k, t in seq:
                a, b = self.modes[k].map(t); m, n = a @ m, a @ n + b
            x0 = np.linalg.solve(np.eye(2) - m, n); x = x0
            for k, t in seq[:2]: x = self.modes[k].at(x, t)[0]
            new = (1 if x0[0] >= 0 else -1, 1 if x[0] >= 0 else -1)
            if new == s: break
            s = new
        return x0, seq

    def waveform(self, x0, seq, n=400):
        t0, T, X, V = 0.0, [], [], []
        for k, d in seq:
            if d <= 0: continue
            t = np.linspace(0, d, n); x = self.modes[k].at(x0, t); T.append(t + t0); X.append(x); V.append([k] * n); x0, t0 = x[-1], t0 + d
        return np.concatenate(T), np.concatenate(X), np.concatenate(V)

    def solve(self):
        """Finds the on-time that gives the target average output, then ripple and simulated losses."""
        p = self.p
        def mean(ton):
            t, x, _ = self.waveform(*self.steady(ton)); return np.trapezoid(self.vo(x), t) / p.T
        ton = brentq(lambda u: mean(u) - p.vout, 0.02 * p.T, 0.98 * p.T, xtol=1e-9)
        x0, seq = self.steady(ton); t, x, k = self.waveform(x0, seq); i, v = x[:, 0], self.vo(x)
        # power from the input: the high-side switch, or its diode, carries the inductor current
        pin = p.vin * np.trapezoid(np.where((k == "on") | (k == "dead-"), i, 0), t) / p.T
        pout = np.trapezoid(v * self.io, t) / p.T
        return {"ton": ton, "duty": ton / p.T, "di": np.ptp(i), "dv": np.ptp(v), "loss": pin - pout, "pin": pin, "t": t, "i": i, "v": v, "x0": x0, "mode": k}


# ---------- averaged model and controller ----------
def gvd(p, f, duty=None):
    """Averaged control-to-output transfer function for a constant-current load, V per unit duty. f in MHz."""
    s = 2j * np.pi * np.asarray(f); d = duty or p.vout / p.vin
    r = d * p.rhs + (1 - d) * p.rls + p.dcr
    return (p.vin - p.iout * (p.rhs - p.rls)) * (1 + s * p.esr * p.c) / (1 + s * (r + p.esr) * p.c + s ** 2 * p.l * p.c)


class TypeIII:
    """H(s) = wi/(s+w0) (1+s/wz1)(1+s/wz2) / ((1+s/wp1)(1+s/wp2)); w0 stands for the op-amp's finite DC gain."""
    W0 = 1e-6                                      # rad/us

    def __init__(self, p, fc, fz=None, fp=None, vramp=1.0):
        f0 = 1 / (2 * np.pi * math.sqrt(p.l * p.c)); self.vramp = vramp
        fz = fz or (0.5 * f0, 1.2 * f0); fp = fp or (0.5 * p.fsw, 1.0 * p.fsw)
        self.wz, self.wp, self.wi = [2 * np.pi * f for f in fz], [2 * np.pi * f for f in fp], 1.0
        self.wi = 1 / abs(self.h(fc) * gvd(p, fc) / vramp)      # unity loop gain at fc
        num = self.wi * np.polymul([1 / self.wz[0], 1], [1 / self.wz[1], 1])
        den = np.polymul([1, self.W0], np.polymul([1 / self.wp[0], 1], [1 / self.wp[1], 1]))
        self.a, b, c, _ = signal.tf2ss(num, den); self.b, self.c = b[:, 0], c[0]

    def h(self, f):
        s = 2j * np.pi * np.asarray(f)
        return self.wi / (s + self.W0) * (1 + s / self.wz[0]) * (1 + s / self.wz[1]) / ((1 + s / self.wp[0]) * (1 + s / self.wp[1]))

    def network(self, r1=10e3):
        """Op-amp network values in ohm and farad (inputs through R1 and R3-C3, feedback R2-C1 and C2)."""
        w = lambda x: x * 1e6
        cs = 1 / (r1 * w(self.wi)); c2 = cs * self.wz[0] / self.wp[1]; c1 = cs - c2
        r3 = r1 / (self.wp[0] / self.wz[1] - 1)
        return {"r1": r1, "r2": 1 / (w(self.wz[0]) * c1), "c1": c1, "c2": c2, "r3": r3, "c3": 1 / (w(self.wp[0]) * r3)}


def margins(p, k):
    f = np.logspace(-4, np.log10(p.fsw / 2), 6000); t = k.h(f) * gvd(p, f) / k.vramp
    m, ph = np.abs(t), np.degrees(np.unwrap(np.angle(t)))
    i = np.where((m[:-1] >= 1) & (m[1:] < 1))[0][-1]; g = np.where((ph[:-1] > -180) & (ph[1:] <= -180))[0]
    return {"f": f, "t": t, "fc": f[i], "pm": 180 + ph[i], "gm_db": float(-20 * np.log10(m[g[-1]])) if len(g) else math.inf}


def load_step(p, k, i0, i1, periods=(20, 150), n=24):
    """Closed loop, cycle by cycle, dead time zero. The comparator trips when the control voltage meets the rising ramp (natural sampling)."""
    p = dataclasses.replace(p, tdead=0.0)
    a, b = Stage(p, k, i0), Stage(p, k, i1)
    s = Stage(dataclasses.replace(p, iout=i0)).solve()
    z = np.linalg.lstsq(np.vstack([k.a, k.c]), np.r_[np.zeros(len(k.a)), s["duty"] * k.vramp], rcond=None)[0]
    x = np.r_[s["x0"], z]; T, V, I, D = [], [], [], []
    settle = 400                                   # periods for the loop to find its own operating point
    for c in range(-settle - periods[0], periods[1]):
        st = a if c < 0 else b; g = np.linspace(0, p.T, 41)
        e = st.modes["on"].at(x, g)[:, 2:] @ k.c - k.vramp * g / p.T
        if e[0] <= 0: ton = 0.0
        elif (e > 0).all(): ton = p.T
        else:
            j = np.argmax(e <= 0)
            ton = brentq(lambda u: float(st.modes["on"].at(x, u)[0, 2:] @ k.c - k.vramp * u / p.T), g[j - 1], g[j], xtol=1e-10)
        for mode, d in (("on", ton), ("off", p.T - ton)):
            if d <= 0: continue
            t = np.linspace(0, d, n); y = st.modes[mode].at(x, t)
            if c >= -periods[0]: T.append(c * p.T + t + (ton if mode == "off" else 0)); V.append(st.vo(y)); I.append(y[:, 0])
            x = y[-1]
        if c >= -periods[0]: D.append(ton / p.T)
    t, v, i = map(np.concatenate, (T, V, I)); post = t > 0
    out = np.where(np.abs(cycle_mean(t, v, p.T, periods[1]) - p.vout) > 0.01 * p.vout)[0]
    return {"t": t, "v": v, "i": i, "duty": np.array(D), "dip": p.vout - v[post].min(), "peak": v[post].max() - p.vout,
            "settle": (out[-1] + 1) * p.T if len(out) else 0.0}


def cycle_mean(t, v, period, n):
    """Mean output of each of the first n periods after t = 0."""
    out = []
    for c in range(n):
        s = (t >= c * period) & (t <= (c + 1) * period); out.append(np.trapezoid(v[s], t[s]) / np.ptp(t[s]))
    return np.array(out)


def measured_gvd(p, f, amp=0.01):
    """Control-to-output gain measured on the switched model: wobble the duty at f and correlate. f must divide fsw."""
    n = round(p.fsw / f); st = Stage(dataclasses.replace(p, tdead=0.0)); p0 = st.solve(); d0, x = p0["duty"], p0["x0"]
    warm = max(1, math.ceil(5 * 2 * p.l / (p.dcr + p.rls + p.esr) / (n * p.T))) * n
    acc_v, w = 0j, 2 * np.pi * f
    for c in range(warm + 4 * n):
        t0 = c * p.T
        ton = brentq(lambda u: d0 + amp * math.sin(w * (t0 + u)) - u / p.T, 0, p.T)
        for mode, d, off in (("on", ton, 0), ("off", p.T - ton, ton)):
            t = np.linspace(0, d, 30); y = st.modes[mode].at(x, t)
            if c >= warm: acc_v += np.trapezoid((st.vo(y) - p.vout) * np.exp(-1j * w * (t0 + off + t)), t)
            x = y[-1]
    return 2 * acc_v / (4 * n * p.T) / (amp / 1j)
