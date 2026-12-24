# Synchronous buck converter: research and plan

## Problem
A converter design is usually checked on an evaluation board with a load box, a current probe and a network analyser. Most of what they
show (ripple, efficiency trends, loop stability, load-step dip) can be computed first.

## Design
12 V to 3.3 V, 3 A, 500 kHz, 4.7 uH (15 mohm), 88 uF (2 mohm), switches 30 and 15 mohm, 30 ns dead time per edge.

## Equations
- Current ripple `(Vin - Vo) D / (L f)`; output ripple `di/(8 f C)` plus `di ESR`.
- Between switching instants `x' = A x + b`, solved exactly with eigenvalues. Steady state: `x0 = (I - M)^-1 n` over one period.
- Averaged control-to-output `Gvd = Vin (1 + s ESR C)/(1 + s R C + s^2 L C)`; loop `T = H Gvd / Vramp`.
- Type-III compensator: an integrator, two zeros near the LC resonance, two poles near and at the switching frequency.
- Loss: conduction and dead time are simulated. Overlap `V I t f/2`, gate `Q V f` and `Coss V^2 f/2` are estimates.

## Architecture
```
buck.py   closed form | exact switched solver | averaged model + type III | closed-loop load step
spice.py  the same circuit in PySpice --> ngspice shared library (real switches, diodes, op-amp network, comparator)
report.py frequency, load and duty sweeps, figures
```

## Failure modes
Reverse inductor current at light load, which changes the diode that conducts in dead time; a negative phase margin hidden by an averaged
model; measuring before steady state; taking a loss as a small difference of large powers.

## Pass/fail criteria
1. Exact solver against ngspice at 5 operating points: current ripple 1 %, output ripple 3 %, loss 3 %.
2. Averaged model against the wobbled switched model: 1 % and 1 degree up to a tenth of the switching frequency.
3. Load steps agree within 4 mV at every instant, stay within 3 % of 3.3 V, and settle to 1 % in 50 us. Phase margin at least 55 degrees.
4. Each wrong component value is noticed; a bad compensator rings.
