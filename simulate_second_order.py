import argparse
import csv
import json
from itertools import product
from pathlib import Path
from time import perf_counter

import numpy as np
from openpyxl import load_workbook

SPEAKER_R = (4.05, 4.14, 4.06)
SPEAKER_L = (0.18e-3, 0.25e-3, 0.10e-3)
ZOBEL_R = (4.7, 4.7, 4.7)
ZOBEL_C = (8.2e-6, 15e-6, 5.6e-6)

# Signs are ordered woofer, midrange, tweeter. Test all eight by default.
POLARITIES = tuple(product((1, -1), repeat=3))

SECTIONS = (
    ("woofer_lp", "LP", 4.05, 400.0, ("L1", "C1")),
    ("midrange_hp", "HP", 4.14, 400.0, ("L2", "C2")),
    ("midrange_lp", "LP", 4.14, 3000.0, ("L3", "C3")),
    ("tweeter_hp", "HP", 4.06, 3000.0, ("L4", "C4")),
)

def read_components(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = book["Components"].iter_rows(values_only=True)
        headers = [str(x).strip().lower() for x in next(rows)]

        symbol_col = headers.index("symbol")
        value_col = headers.index("value")

        values = {"C": [], "L": [], "R": []}
        
        for row in rows:
            if all(cell is None for cell in row):
                continue

            symbol = row[symbol_col]
            value = row[value_col]

            values[symbol].append(float(value))

        return values

    finally:
        book.close()

def ideal_components(q, resistance, frequency):
    omega = 2*np.pi*frequency
    L = resistance/(omega*q)
    C = q/(omega*resistance)
    return L, C


def rounded_q_choices(section, catalogue):
    _, kind, resistance, frequency, names = section
    candidates = []
    seen = set()
    for number in range(1, 100):
        q = number/100
        L, C = ideal_components(q, resistance, frequency)
        rounded = tuple(min(sorted(catalogue[symbol]), key=lambda v: abs(v-ideal))
                        for symbol, ideal in (("L", L), ("C", C)))
        if rounded not in seen:
            seen.add(rounded)
            candidates.append({"q": q, "parts": dict(zip(names, rounded))})
    return candidates


def low_pass_voltage(s, parts, Zload, coil_resistance, Vin=1.0):
    ZL1 = coil_resistance + s*parts["L1"]
    ZC1 = 1/(s*parts["C1"])
    Za = (ZC1*Zload)/(ZC1+Zload)
    Vout = Vin*Za/(ZL1+Za)
    return Vout


def high_pass_voltage(s, parts, Zload, coil_resistance, Vin=1.0):
    ZC4 = 1/(s*parts["C4"])
    ZL4 = coil_resistance + s*parts["L4"]
    Za = (ZL4*Zload)/(ZL4+Zload)
    Vout = Vin*Za/(ZC4+Za)
    return Vout


def band_pass_voltage(s, parts, Zload, coil_resistance, Rmid, Vin=1.0):
    ZC2 = 1/(s*parts["C2"])
    ZL2 = coil_resistance + s*parts["L2"]
    ZL3 = coil_resistance + s*parts["L3"]
    ZC3 = 1/(s*parts["C3"])

    Za = (ZC3*(Rmid+Zload))/(ZC3+Rmid+Zload)
    Zb = (ZL2*(ZL3+Za))/(ZL2+ZL3+Za)
    Vout = Vin*(Zb/(ZC2+Zb))*(Za/(ZL3+Za))*(Zload/(Rmid+Zload))
    return Vout


def parallel(z1, z2):
    return 1 / (1 / z1 + 1 / z2)

def speaker_loads(s, coil_resistance):
    loads = []
    for r, l, rz, cz in zip(SPEAKER_R, SPEAKER_L, ZOBEL_R, ZOBEL_C):
        speaker = r + coil_resistance + s*l
        zobel = rz + 1/(s*cz)
        loads.append(parallel(speaker, zobel))
    return loads

def db(voltage):
    return 20 * np.log10(np.maximum(np.abs(voltage), 1e-15))

def search(frequencies, choices, args):
    s = 2j * np.pi * frequencies

    loads = speaker_loads(s, args.coil_resistance)

    lows, mid_hps, mid_lps, highs = choices

    low_voltages = []
    for low in lows:
        voltage = low_pass_voltage(
            s, low["parts"], loads[0], args.coil_resistance
        )
        low_voltages.append(voltage)

    mids = []
    mid_voltages = []

    for mid_hp in mid_hps:
        for mid_lp in mid_lps:
            parts = mid_hp["parts"].copy()
            parts.update(mid_lp["parts"])

            voltage = band_pass_voltage(
                s, parts, loads[1], args.coil_resistance, args.mid_resistor
            )

            mids.append((mid_hp, mid_lp))
            mid_voltages.append(voltage)

    high_voltages = []

    for high in highs:
        voltage = high_pass_voltage(
            s, high["parts"], loads[2], args.coil_resistance
        )

        high_voltages.append(voltage)

    high_voltages = np.array(high_voltages)

    best_score = (float("inf"), float("inf"))
    best_choices = None
    best_voltages = None
    checked = 0
    polarities = [tuple(args.polarity)] if args.polarity is not None else POLARITIES
    polarity_results = {polarity: None for polarity in polarities}
    best_polarity = None

    for low_index in range(len(lows)):
        v_low = low_voltages[low_index]

        for mid_index in range(len(mids)):
            v_mid = mid_voltages[mid_index]

            # Sum signed COMPLEX voltages before converting to magnitude/dB.
            for polarity in polarities:
                w, m, t = polarity
                total_voltage = w*v_low + m*v_mid + t*high_voltages
                levels = db(total_voltage)

                if not np.isfinite(levels).all():
                    raise ValueError("Invalid circuit response encountered.")

                ripples = np.max(levels, axis=1) - np.min(levels, axis=1)
                rms_values = np.std(levels, axis=1)

                for high_index in range(len(highs)):
                    score = (float(ripples[high_index]), float(rms_values[high_index]))
                    mid_hp, mid_lp = mids[mid_index]
                    chosen = (lows[low_index], mid_hp, mid_lp, highs[high_index])
                    previous = polarity_results[polarity]
                    if previous is None or score < previous["score"]:
                        polarity_results[polarity] = {
                            "score": score,
                            "midrange_resistor_ohm": args.mid_resistor,
                            "components_si": {name: value for choice in chosen
                                              for name, value in choice["parts"].items()},
                        }
                    if score < best_score:
                        best_score = score
                        best_polarity = polarity
                        best_voltages = (w*v_low, m*v_mid, t*high_voltages[high_index])
                        best_choices = chosen
                    checked += 1

        print(
            f"Checked {checked:,} circuit/polarity combinations; "
            f"best ripple: {best_score[0]:.6f} dB"
        )

    best_parts = {}

    for choice in best_choices:
        best_parts.update(choice["parts"])

    return best_parts, best_choices, best_score, checked, best_voltages, best_polarity, polarity_results

def save_results(frequencies, parts, chosen, score, checked, best_voltages, args):
    """Save values for copying into your own LTspice schematic; no plotting."""
    args.output.mkdir(parents=True, exist_ok=True)
    design_qs = {section[0]: choice["q"] for section, choice in zip(SECTIONS, chosen)}
    with (args.output/"best_components.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["component", "value", "unit", "section", "design_q_before_rounding"])
        for section, choice in zip(SECTIONS, chosen):
            for name, value in choice["parts"].items():
                writer.writerow([name, value, "H" if name.startswith("L") else "F", section[0], choice["q"]])
        writer.writerow(["R7", args.mid_resistor, "ohm", "midrange_damping", ""])
    with (args.output/"polarity_comparison.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        component_names = [name for section in SECTIONS for name in section[4]]
        writer.writerow(["woofer_polarity", "midrange_polarity", "tweeter_polarity",
                         "peak_to_peak_db", "rms_about_mean_db", "R7_ohm", *component_names])
        for polarity, result in args.polarity_results.items():
            writer.writerow([*polarity, *result["score"], result["midrange_resistor_ohm"],
                             *(result["components_si"][name] for name in component_names)])
    # Preserve the complex winner as numbers, including phases, for inspection.
    total = np.sum(best_voltages, axis=0)
    headers, columns = ["frequency_hz"], [frequencies]
    for name, voltage in zip(("woofer", "midrange", "tweeter", "sum"), (*best_voltages, total)):
        headers += [name+"_real_v", name+"_imag_v", name+"_db", name+"_phase_deg"]
        columns += [voltage.real, voltage.imag, db(voltage), np.angle(voltage, deg=True)]
    np.savetxt(args.output/"response.csv", np.column_stack(columns), delimiter=",",
               header=",".join(headers), comments="")
    summary = {
        "filter_orders": {"woofer": 2, "midrange": 4, "tweeter": 2},
        "frequency_range_hz": [args.fmin, args.fmax],
        "points_per_decade": args.points_per_decade,
        "polarity_woofer_midrange_tweeter": args.polarity,
        "tested_polarities_woofer_midrange_tweeter": list(args.polarity_results),
        "polarity_note": "All signs are applied to complex branch voltages before summing. Globally reversed signs have identical magnitude scores.",
        "best_midrange_series_resistor_ohm": args.mid_resistor,
        "tested_midrange_resistors_ohm": args.tested_mid_resistors,
        "series_resistance_each_inductor_ohm": args.coil_resistance,
        "combinations_evaluated": checked,
        "best_peak_to_peak_db": score[0],
        "best_rms_about_mean_db": score[1],
        "best_components_si": parts,
        "example_design_q": design_qs,
        "scope": "Independent Q=0.01..0.99 in steps of 0.01; rounded catalogue pairs, listed R7 values and selected polarities.",
        "q_note": "Design Q before rounding, not the actual Q of the interacting loaded circuit.",
        "measurement_points": "At each speaker/Zobel entry; midrange AFTER R7.",
        "limitation": "Best sampled electrical voltage sum, not a proof over all catalogue combinations, continuous Q or acoustic response.",
    }
    (args.output/"summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    here = Path(__file__).resolve().parent
    parser.add_argument("--components", type=Path, default=here / "list_of_components.xlsx")
    parser.add_argument("--output", type=Path, default=here / "results_second_order")
    parser.add_argument("--fmin", type=float, default=10.0)
    parser.add_argument("--fmax", type=float, default=20000.0)
    parser.add_argument("--points-per-decade", type=int, default=1000)
    parser.add_argument("--polarity", type=int, nargs=3, choices=(-1, 1), default=None, metavar=("W", "M", "T"),
                        help="Fix W/M/T signs to +1 or -1; default tests all eight combinations.")
    # By default, try every resistor listed in Excel. A number overrides
    # the sweep; --mid-resistor 0 represents a wire/no damping resistor.
    parser.add_argument("--mid-resistor", type=float, default=None,
                        help="Use one fixed R-mid in ohm instead of sweeping Excel values.")
    parser.add_argument("--coil-resistance", type=float, default=0.001)
    args = parser.parse_args()
    polarities = [tuple(args.polarity)] if args.polarity is not None else POLARITIES
    print("Testing polarities W/M/T:", polarities)
    if not (np.isfinite(args.fmin) and np.isfinite(args.fmax) and 0 < args.fmin < args.fmax):
        parser.error("Require finite 0 < fmin < fmax.")
    if args.points_per_decade < 1:
        parser.error("points-per-decade must be positive.")
    for name in ("mid_resistor", "coil_resistance"):
        value = getattr(args, name)
        if value is None:
            continue
        if not np.isfinite(value) or value < 0:
            parser.error(f"{name} must be finite and nonnegative.")

    started = perf_counter()
    catalogue = read_components(args.components)

    if args.mid_resistor is None:
        resistor_values = sorted(set(catalogue["R"]))
        if not resistor_values:
            parser.error("The Excel list contains no resistors to test.")
    else:
        resistor_values = [args.mid_resistor]

    if any(not np.isfinite(r) or r < 0 for r in resistor_values):
        parser.error("R-mid values must be finite and nonnegative.")
    args.tested_mid_resistors = resistor_values
    for symbol in ("L", "C"):
        if not catalogue[symbol] or any(not np.isfinite(v) or v <= 0 for v in catalogue[symbol]):
            parser.error(f"Catalogue {symbol} values must be finite and positive.")
    choices = [rounded_q_choices(section, catalogue) for section in SECTIONS]
    print("Rounded section choices:", [len(c) for c in choices])
    circuits_per_resistor = int(np.prod([len(c) for c in choices]))
    print("R-mid values (ohm):", resistor_values)
    print(f"Searching {circuits_per_resistor * len(resistor_values) * len(polarities):,} circuit/polarity combinations "
          f"across {len(resistor_values)} resistor values and {len(polarities)} polarities.", flush=True)
    count = int(np.floor(np.log10(args.fmax / args.fmin) * args.points_per_decade))
    frequencies = args.fmin * 10**(np.arange(count+1) / args.points_per_decade)
    targets = [f for f in (400.0, 3000.0) if args.fmin <= f <= args.fmax]
    frequencies = np.unique(np.concatenate((frequencies, [args.fmax], targets)))
    # Run the existing component search once per R-mid value. Keep only
    # the best result, so cached responses for all resistors need not
    # stay in memory together. The Zobel resistors are never changed.
    winning_result = None
    winning_resistor = None
    total_checked = 0
    polarity_results = {polarity: None for polarity in polarities}
    for Rmid in resistor_values:
        args.mid_resistor = Rmid
        print(f"\nTesting R-mid = {Rmid:g} ohm", flush=True)
        result = search(frequencies, choices, args)
        total_checked += result[3]
        for polarity, candidate in result[6].items():
            previous = polarity_results[polarity]
            if previous is None or candidate["score"] < previous["score"]:
                polarity_results[polarity] = candidate
        if winning_result is None or result[2] < winning_result[2]:
            winning_result = result
            winning_resistor = Rmid

    # Use the winning resistor in EVERY output, including the CSV and JSON.
    args.mid_resistor = winning_resistor
    parts, chosen, score, _, best_voltages, best_polarity, _ = winning_result
    args.polarity = list(best_polarity)
    args.polarity_results = polarity_results
    save_results(frequencies, parts, chosen, score, total_checked, best_voltages, args)
    print(f"Best sampled ripple: {score[0]:.6f} dB")
    print("Best polarity W/M/T:", " ".join("+" if sign == 1 else "-" for sign in best_polarity))
    print(f"Best R-mid: {winning_resistor:g} ohm")
    print("Design Q values (before component rounding):")
    for section, choice in zip(SECTIONS, chosen):
        print(f"  {section[0]}: Q = {choice['q']:.2f}")
    for name, value in parts.items():
        scale, unit = (1e3, "mH") if name.startswith("L") else (1e6, "uF")
        print(f"  {name} = {value*scale:g} {unit}")
    print(f"Saved to {args.output.resolve()} ({perf_counter()-started:.1f} seconds)")
    print("Copy L1-L4, C1-C4 and R7 into your schematic. Midrange output is AFTER R7.")


if __name__ == "__main__":
    main()
