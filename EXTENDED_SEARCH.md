# Broader fourth-order search

Run inside the BoomingBass GitHub folder:

```sh
python search_fourth_order_extended.py
```

This keeps the LP4 / BP8 / HP4 circuit, speaker models, Zobel networks and
voltage measurement points from `simulate_filters.py`. It imports that file's
verified voltage formulas and LTspice exporter without running its Q search.

The original search generates four components together from one Q per block.
This search instead selects all 16 filter components independently from Excel.
It also tests the listed damping resistors and all four distinct relative
polarity arrangements. Woofer polarity stays positive; reversing all three
branches together would leave the summed magnitude unchanged.

The default starting point is your saved `results_fourth_order/summary.json`.
The program tries individual component changes, then changes several components
together or restarts elsewhere in the catalogue. It scores the complex voltage
sum by peak-to-peak dB ripple; standard deviation breaks exact ripple ties.
This is a finite heuristic search, not an exhaustive search of every combination.

By default, exploration uses 80,000 candidate evaluations at 200 frequency
points per decade. It rechecks the best candidates at 1,000 points per decade,
then performs up to three single-component improvement passes per finalist on
that dense grid. The original saved circuit is also a final candidate, so the
saved sampled-grid ripple cannot be worse than that starting circuit's ripple.
The final passes are additional work beyond the exploration budget.

For a larger run:

```sh
python search_fourth_order_extended.py --evaluations 500000 --finalists 16
```

For a different exploration, change `--seed`. To explore near the saved parts
instead of the entire catalogue, use `--radius 2`; each L/C can then move up to
two listed values smaller or larger. `--include-zero-resistor` also allows no
damping resistor. The fixed Zobel resistors are never changed.

To continue from a previous extended winner and keep both result folders:

```sh
python search_fourth_order_extended.py --start results_fourth_order_extended/summary.json --output results_fourth_order_extended_2 --evaluations 500000 --seed 123
```

Results go to `results_fourth_order_extended`: component CSV, complex response
CSV, summary JSON, and a matching LTspice `best_filter.cir` / `best_filter.plt`.
Open the circuit in LTspice, run, and plot `V(sum_out)`. To independently compare
the saved winner with actual LTspice:

```sh
python verify_ltspice.py --results results_fourth_order_extended
```

No Python plot is made by the search. Since components are varied independently,
there is no single generating Q for each fourth-order block. The summary states
this instead of reporting misleading Q values.

A lower electrical ripple is possible, not guaranteed. The search does not
constrain crossover frequencies or individual branch shapes, so inspect those
in LTspice before deciding the design is useful. A flat electrical voltage sum
does not establish the loudspeaker's acoustic response. Narrow peaks between
sampled frequencies can also require a denser final grid.
