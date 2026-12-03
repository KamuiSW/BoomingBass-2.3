# BoomingBass-2.3

## Electrical crossover Q search

`simulate_filters.py` models a fourth-order woofer low-pass, an eighth-order
midrange band-pass and a fourth-order tweeter high-pass. It compares voltages
at the three speaker/Zobel entry points, like the LTspice expression
`V(w_out) + V(m_out) + V(t_out)`. It does not use acoustic measurements.

The voltage functions use explicit impedance formulas with comments. Importing the script does
not start a search. No result is produced until you explicitly run it.

### Calculation

1. Read numeric values from `list_of_components.xlsx`, sheet `Components`.
   Use `symbol`, `value` and `unit`, with numeric values in SI units.
2. Try four independent design Qs from 0.01 to 0.99 in steps of 0.01: woofer LP,
   midrange HP, midrange LP and tweeter HP. Each Q generates four components
   for two identical target pole pairs. The design frequencies are 400 and
   3000 Hz; the design load references are 4.05, 4.14 and 4.06 ohm.
3. Round each generated component to its nearest listed value and keep unique
   component sets. A Q step of 0.01 can miss rounded outcomes between samples.
4. Pass complex frequency `s`, rounded component values, load and coil
   resistance to `low_pass_voltage()`, `high_pass_voltage()` or
   `band_pass_voltage()`. Each function calculates its impedances and
   substitutes them into the explicit output-voltage formula.
   Combined impedances include stage loading and the fixed speaker/Zobel load.
   The BP8 expression includes all eight components and its optional resistor.
5. Add the three complex output voltages. Only then take the magnitude and
   convert to dB relative to the 1 V input.
6. Rank every combination of the rounded section choices by highest minus
   lowest dB on the selected frequency grid. RMS unevenness about the mean
   breaks exact ripple ties. Cache branch responses to avoid repeated solves.
   Pass the winning cached voltages to the output function for the graph and CSV.

The fixed speaker RL and Zobel RC branches remain in the calculation. The
16 adjustable components are eight inductors and eight capacitors.

### Names and connections

Names are unique in the code and exported LTspice netlist. From input to load:

| Branch | Series / shunt-to-ground sequence |
| --- | --- |
| Woofer | Lw1 / Cw1, Lw2 / Cw2 |
| Midrange | Cm1 / Lm1, Cm2 / Lm2, Lm3 / Cm3, Lm4 / Cm4 |
| Tweeter | Ct1 / Lt1, Ct2 / Lt2 |

The midrange damping resistor sits after Cm4's node and before the
speaker/Zobel entry. By default, every resistor value from Excel is tested.
All three default source signs are positive; no polarity sweep is performed.
Zobel values are fixed.

### Run when ready

```sh
python -m pip install -r requirements.txt
python simulate_filters.py
```

Defaults sweep all Excel resistor values over 10 Hz–20 kHz with 1000 points
per decade. Each resistor is tested with all generated L/C combinations.
Only one resistor's candidate responses are cached at a time. To test a
fixed 1.5-ohm midrange damping resistor instead:

```sh
python simulate_filters.py --mid-resistor 1.5
```

Use `--polarity 1 -1 1` for reversed midrange polarity, or
`--coil-resistance 0` for ideal inductors. The default 0.001-ohm resistance
is an explicit simulation assumption on all 11 inductors, not a measured
physical value. Set it consistently when comparing with LTspice.

### Outputs and limits

The default output folder is `results_fourth_order`. It contains the chosen
components, complex-voltage CSV, winning response graph, settings/score JSON and
an LTspice `.cir` netlist. The netlist includes source polarity, so do not
reverse it a second time in the summed trace.

The winner is the flattest sampled electrical sum within this Q-generated
family. This is not a search of every independent catalogue combination or
a guarantee between frequency samples. Changing the scoring band, polarity
or damping resistor can change the winner. The representative design Qs do
not claim exact pole Qs or crossover frequencies after rounding and loading.

### Direct voltage formulas

Each filter function calculates its impedances from the component values,
then uses its explicit voltage formula. For example, LP4 uses:

```python
Zb = (ZC2 * Zload) / (ZC2 + Zload)
Vout = Vin * (ZC1 * Zb) / ((ZL1 + ZC1) * (ZL2 + Zb) + ZL1 * ZC1)
```

The search calls the functions directly, with a default 1 V input:

```python
Vlow = low_pass_voltage(s, parts, loads[0], coil_resistance)
Vmid = band_pass_voltage(s, parts, loads[1], coil_resistance, Rmid)
Vhigh = high_pass_voltage(s, parts, loads[2], coil_resistance)
```

Source polarity is applied once before adding the complex voltages. There
is no branch dispatcher. The winning cached voltages are reused for the
graph and CSV, so the output function does not repeat circuit calculations.

### Winning resistor and design Qs

The terminal report, plot title, component CSV and summary JSON include the
winning R-mid. The terminal, plot and component CSV also show the four design
Qs; JSON stores them under `example_design_q`. These are representative Q
inputs before rounding, not measured Q values of the rounded loaded circuit.
Several Q inputs can produce the same rounded component set.

`best_filter.cir` uses the winning resistor. The JSON report records every
tested resistor and the total circuit count across the sweep. Only listed
resistor values are included by default; `--mid-resistor 0` explicitly tests
a wire/no damping resistor. A fixed override may be any nonnegative value.

### Matching the LTspice measurement points

The Python result is measured at the speaker/Zobel entry of each branch.
The midrange point is after Rmid, not before it. The tweeter point is after
its second series capacitor, not between its two capacitors.

The export now provides a dedicated `sum_out` observation node:

```text
Bsum sum_out 0 V=V(w_out)+V(m_out)+V(t_out)
```

Open the generated `best_filter.cir` in LTspice and run it. The accompanying
`best_filter.plt` selects `V(sum_out)`. This is the same phasor sum as Python.
The observation source draws no current from the three filter outputs.
Automatic names such as n038 or n040 from a separate schematic need not refer
to these same nodes. When using your own drawing, label the three intended
speaker/Zobel entry points and add those labeled voltages.

To verify a saved winner without running the optimization again:

```sh
python verify_ltspice.py
```

The checker finds the standard Windows LTspice installation, or accepts
`--ltspice "C:/path/to/LTspice.exe"`. It exports the saved winner into
`results_fourth_order/ltspice_check`, runs one AC analysis, and compares each
complex terminal voltage and their sum with the Python formulas on LTspice's
own frequency grid. A mismatch fails the check. It saves numerical error
metrics and an overlaid graph. It does not rerun the Q/resistor search.

### Second-order polarity search

Run `python simulate_second_order.py` to test all eight woofer/midrange/tweeter
polarity combinations for every generated component set and R7 value. Signs
are applied to the complex branch voltages before summing and converting to dB.
The winner minimizes peak-to-peak ripple, with RMS variation as the tie-breaker.
Globally reversed combinations (such as `+ + +` and `- - -`) have the same
magnitude response; both are included, and the first equal-scoring result is kept.

Use `python simulate_second_order.py --polarity 1 -1 1` to test only that polarity.
The terminal and `results_second_order/summary.json` report the winning signs.
`polarity_comparison.csv` records the best ripple, RMS variation, R7 and L/C
values for each tested polarity across the resistor sweep. `response.csv`
contains the signed branch responses and their complex sum for the overall winner.
