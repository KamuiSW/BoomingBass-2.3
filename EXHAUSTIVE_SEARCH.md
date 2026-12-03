# Limited sequential search: one million circuits

The existing filename is retained. Run from the GitHub folder:

```sh
python search_fourth_order_exhaustive.py
```

It now checks the first **1,000,000 consecutive combinations**, saves the best
circuit among them, and stops. It does not search the entire catalogue.
`CIRCUIT_LIMIT = 1000000` near the top of the file sets this cap.
If the selected catalogue space contains fewer circuits, it checks that smaller
space and stops. No random selection or improvement-guided selection is used.

The beginner-style code and direct circuit formulas are written inside this
file. `speaker_loads()`, `voltages()` and `evaluate()` appear before the search,
followed by the component reader, result writer and local LTspice exporter.
No other project Python file is imported. Only standard Python modules and the
installed NumPy/openpyxl packages are required. The Excel component list and
starting summary JSON remain input data. The fixed sweep is 3,303 logarithmic
points from 10 Hz to 20 kHz, with the same formulas as the extended search.

To preview the count without starting a search:

```sh
python search_fourth_order_exhaustive.py --count-only
```

Results go to **results_fourth_order_limited**, keeping older exhaustive results
and checkpoints untouched. Outputs are the component CSV, complex response CSV,
summary JSON, matching LTspice circuit/plot settings, and a checkpoint.
The summary distinguishes completion of the limited range from completion of
the entire chosen catalogue space. A million-circuit winner is only the best
among those million, not a global optimum.

## Selection order

The lists of available component values are sorted. A counter steps through
every combination in order, starting at index zero. The last position changes
fastest: polarity first, then Rmid, then the last filter component, and so on.
Early ranges therefore explore only a small portion of the full space; many
earlier component positions remain fixed. This is intentionally a limited
ordered enumeration, rather than a sample spread across the entire catalogue.

## Resume

Ctrl+C saves progress and the best result so far. To resume the SAME run:

```sh
python search_fourth_order_exhaustive.py --resume
```

The million-circuit cap applies across the whole run, including resumed work.
Resuming does not add another million. The source files, catalogue, frequency
grid and selected index range must match the checkpoint. Older checkpoints are
preserved but incompatible with the rewritten source. Never run two processes
against the same output folder.

## Other ranges

To test the next million in a separate result folder:

```sh
python search_fourth_order_exhaustive.py --start-index 1000000 --output limited_part_2
```

`--stop-index` optionally sets a smaller exclusive endpoint. No requested range
may exceed one million circuits. `--max-batches 10` pauses early for a bounded
run; resuming without that option continues to the same endpoint.
`--radius` can restrict LC choices around the saved starting design and
`--include-zero-resistor` also allows no midrange damping resistor. The fixed
speaker/Zobel components are never varied.
