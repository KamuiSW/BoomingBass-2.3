# Simplified extended search

Run inside the GitHub folder:

```sh
python search_fourth_order_extended.py
```

`speaker_loads()` contains the fixed speaker/Zobel impedance formula.
`voltages()` contains the explicit LP4, BP8 and HP4 impedance and voltage
formulas. `evaluate()` adds the complex voltages, then calculates dB ripple.
There is no evaluator class. Both search scripts use these same formulas.

The 16 LC positions vary independently using values from Excel. Rmid also
varies; the Zobel and speaker values stay fixed. All four distinct relative
polarity patterns are allowed. Reversing all three branches together would
produce the same magnitude, so the woofer source stays positive.

The search starts with `results_fourth_order/summary.json`. It tries every
one-position replacement plus random changes to several positions together.
Some random candidates use the entire catalogue. Better candidates are kept;
this is a heuristic search, not an exhaustive search or proof of optimality.

The default exploration budget is 80,000 candidate evaluations. Every circuit
uses the fixed `frequencies` list at the top of the Python file: 3,303
logarithmically spaced points from 10 Hz to 20 kHz. This preserves your chosen
`np.logspace` setting; it approximates LTspice's 1,000 intervals per decade.
The original circuit and up to eight finalists are then checked and polished
with up to three improvement passes each, on that same grid. Those passes are
additional work beyond the exploration budget. The original is a fallback.

The command-line frequency-density options were removed because the sweep is
now fixed explicitly in the code. There is no separate coarse frequency grid.

For more exploration:

```sh
python search_fourth_order_extended.py --evaluations 500000 --finalists 16
```

Use `--seed 123` for different random candidates. `--radius 2` optionally
restricts each LC position to two catalogue steps either side of its starting
value. Default: all listed values. `--include-zero-resistor` also allows no
damping resistor. Reusing the same listed value in several positions is allowed;
available inventory quantities are not enforced.

Outputs go to `results_fourth_order_extended`: component CSV, complex response
CSV, summary JSON and matching LTspice `.cir`/`.plt` files. No Python plot is
made. Open `best_filter.cir` in LTspice and plot `V(sum_out)` after running it.
To check the saved winner against actual LTspice:

```sh
python verify_ltspice.py --results results_fourth_order_extended
```

Components are independent, so there is no single generating Q per block.
Crossovers are not constrained: inspect individual branches as well as their
sum. A flat electrical sum does not establish a flat acoustic response, and
peaks between sampled frequencies can require a denser grid.

The Python around the formulas now uses ordinary loops, descriptive variable
names and separate assignments. `is_better()` compares ripple first, then
unevenness. `remember_finalist()` keeps the best distinct candidates with an
explicit loop. `save_result()` writes the CSV rows one at a time. The existing
`speaker_loads()`, `voltages()` and single-circuit `evaluate()` calculations
are preserved. This style is easier to trace, but not a speed improvement.
