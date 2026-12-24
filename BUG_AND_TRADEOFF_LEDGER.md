# Bugs and trade-offs

## Bug
**Drift counted as ripple and loss.** The solver and ngspice agreed at the nominal point but missed at three others (2 MHz, 1 V output, light
load). The ngspice circuit still creeps by tens of microvolts per cycle after 2.5 ms. My measurement counted that creep as ripple, and the
energy going into the 88 uF capacitor as loss. At 2 MHz that was 3.6 mW of a 4.2 mW gap. The measurement now removes the drift and the change
in stored energy. Tolerances were not touched, and ripple then agreed within 0.2 %.

The models themselves agreed on their first run, so there is no other bug to report.

## Trade-offs
- **Exact solver instead of small time steps.** It solves a steady state in milliseconds, which makes sweeps cheap, but diodes must be linearized.
- **50 kHz crossover,** a tenth of the switching frequency. Higher would cut the dip; the averaged model is less trustworthy there.
- **500 kHz** costs 1.1 points of efficiency against 150 kHz at 3 A, and cuts output ripple from 33 mV to 3.4 mV.
- **Low-side switch at half the resistance of the high-side,** because it conducts for 70 % of the period.
- **PySpice 1.5** is old and warns about ngspice 44. The results are cross-checked, so the warning is silenced.
