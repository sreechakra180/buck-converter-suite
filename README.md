# Buck converter: three models that must agree

<!-- demo:start -->
[![Watch the demo of Buck Converter Design Suite](https://sreechakra180.github.io/project-videos/buck-converter-suite/thumb.jpg)](https://sreechakra180.github.io/project-videos/buck-converter-suite/)

**[Watch the video](https://sreechakra180.github.io/project-videos/buck-converter-suite/)** (1:05, AI voice) · [Google Drive](https://drive.google.com/file/d/19h34NNZGddbUaHG4_yvNIyDFVSBS-zuJ/view) · **[MP4 file](https://sreechakra180.github.io/project-videos/buck-converter-suite/video.mp4)**
<!-- demo:end -->

A 12 V to 3.3 V, 3 A synchronous buck converter, modelled as design equations, as an exact switched state-space solution in NumPy/SciPy, and
as a PySpice circuit run by ngspice. It stands in for an evaluation board, a load box and a loop analyser at the design stage.

## Results at 500 kHz, 3 A
| | Exact solver | ngspice | Lossless formula |
|---|---|---|---|
| Inductor current ripple | 1.040 A | 1.040 A | 1.018 A |
| Output ripple | 3.39 mV | 3.39 mV | 2.89 mV (capacitor) to 4.93 mV (plus ESR) |
| Conduction and dead-time loss | 377 mW | 377 mW | 380 mW |
| Dip on a 1 to 3 A step | 59.0 mV | 59.2 mV | |
| Peak on a 3 to 1 A step | 59.7 mV | 59.6 mV | |

- Loop: 50 kHz crossover, 62° phase margin; output back within 1 % after 14 µs.
- Efficiency at 3 A: 94.9 % at 500 kHz, highest 96.0 % at 150 kHz, 89.3 % at 2 MHz. At 0.3 A: 94.1 % at 200 kHz, 75.5 % at 2 MHz.
- The averaged model matches the switched one within 1 % and 1° up to 50 kHz.

![Converter](results/converter.png)
![Sweeps](results/sweeps.png)

Tables: [efficiency.csv](results/efficiency.csv), [duty.csv](results/duty.csv).

## Reproduce
```
docker build -t ece-analog docker/analog
python run_all_checks.py
```

## Limits
- Overlap, gate-charge and output-capacitance losses (154 mW of 532 mW at 500 kHz) are estimates from assumed device values. They set the
  slope of the efficiency curves at high frequency. A bench measurement is **PENDING_EXTERNAL_TOOL**.
- Inductor core loss, diode reverse recovery, and the drop of ceramic capacitance with DC voltage are not modelled.
- The diode is linearized at the load current, which makes the light-load loss 2.7 % low.
- The load-step comparison has no dead time, and the op-amp and comparator are ideal.
- The averaged loop never crosses −180° below half the switching frequency. A real controller has delay, so this is not a gain-margin claim.

Latest run of every check: [VERIFICATION_REPORT.md](VERIFICATION_REPORT.md).
