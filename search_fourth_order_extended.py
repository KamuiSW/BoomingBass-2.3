import argparse
import csv
import json
from pathlib import Path

import numpy as np
import simulate_filters as original

NAMES = (
    "Lw1", "Cw1", "Lw2", "Cw2",
    "Cm1", "Lm1", "Cm2", "Lm2", "Lm3", "Cm3", "Lm4", "Cm4",
    "Ct1", "Lt1", "Ct2", "Lt2"
)

POLARITIES = ((1, 1, 1), (1, -1, 1), (1, 1, -1), (1, -1, -1))

frequencies = np.logspace(np.log10(10), np.log10(20000), 3303)

def speaker_loads(s, r):
    Zw_speaker = 4.05 + r + s * 0.18e-3
    Zw_zobel = 4.7 + 1 / (s * 8.2e-6)

    Zm_speaker = 4.14 + r + s * 0.25e-3
    Zm_zobel = 4.7 + 1 / (s * 15e-6)

    Zt_speaker = 4.06 + r + s * 0.10e-3
    Zt_zobel = 4.7 + 1 / (s * 5.6e-6)

    Zw = (Zw_speaker * Zw_zobel) / (Zw_speaker + Zw_zobel)
    Zm = (Zm_speaker * Zm_zobel) / (Zm_speaker + Zm_zobel)
    Zt = (Zt_speaker * Zt_zobel) / (Zt_speaker + Zt_zobel)

    return Zw, Zm, Zt


def voltages(parts, s, loads, r):
    Zw, Zm, Zt = loads

    ZL1 = r + s * parts["Lw1"]
    ZL2 = r + s * parts["Lw2"]
    ZC1 = 1 / (s * parts["Cw1"])
    ZC2 = 1 / (s * parts["Cw2"])

    Zb = (ZC2 * Zw) / (ZC2 + Zw)

    Vwoofer = (ZC1 * Zb) / ((ZL1 + ZC1) * (ZL2 + Zb) + ZL1 * ZC1)

    ZC1 = 1 / (s * parts["Cm1"])
    ZC2 = 1 / (s * parts["Cm2"])
    ZL1 = r + s * parts["Lm1"]
    ZL2 = r + s * parts["Lm2"]
    ZL3 = r + s * parts["Lm3"]
    ZL4 = r + s * parts["Lm4"]
    ZC3 = 1 / (s * parts["Cm3"])
    ZC4 = 1 / (s * parts["Cm4"])
    Rmid = parts["Rmid"]

    Za = (ZC4 * (Rmid + Zm)) / (ZC4 + Rmid + Zm)
    Zb = (ZC3 * (ZL4 + Za)) / (ZC3 + ZL4 + Za)
    Zc = (ZL2 * (ZL3 + Zb)) / (ZL2 + ZL3 + Zb)
    Zd = (ZL1 * (ZC2 + Zc)) / (ZL1 + ZC2 + Zc)

    Vmid = ((Zd / (ZC1 + Zd)) * (Zc / (ZC2 + Zc)) * (Zb / (ZL3 + Zb)) * (Za / (ZL4 + Za)) * (Zm / (Rmid + Zm)))

    ZC1 = 1 / (s * parts["Ct1"])
    ZC2 = 1 / (s * parts["Ct2"])
    ZL1 = r + s * parts["Lt1"]
    ZL2 = r + s * parts["Lt2"]

    Zb = (ZL2 * Zt) / (ZL2 + Zt)

    Vtweeter = (ZL1 * Zb) / ((ZC1 + ZL1) * (ZC2 + Zb) + ZC1 * ZL1)

    return Vwoofer, Vmid, Vtweeter


def evaluate(rows, domains, s, loads, r):
    rows = np.atleast_2d(rows)
    scores = []

    names = list(NAMES) + ["Rmid"]

    for row in rows:
        parts = {}

        for i in range(len(names)):
            name = names[i]
            selected_index = row[i]
            parts[name] = domains[i][selected_index]

        polarity = POLARITIES[row[-1]]

        Vwoofer, Vmid, Vtweeter = voltages(parts, s, loads, r)

        Vsum = (polarity[0] * Vwoofer + polarity[1] * Vmid + polarity[2] * Vtweeter)

        magnitude = np.maximum(abs(Vsum), 1e-15)
        level = 20 * np.log10(magnitude)

        ripple = level.max() - level.min()
        unevenness = np.std(level)

        scores.append((ripple, unevenness))

    return scores


def is_better(score, best_score):
    if best_score is None:
        return True
    if score[0] < best_score[0]:
        return True
    if score[0] == best_score[0]:
        if score[1] < best_score[1]:
            return True
    return False


def setup(args):
    with args.start.open("r", encoding="utf-8") as file:
        saved = json.load(file)

    expected_orders = {"woofer": 4, "midrange": 8, "tweeter": 4}
    if saved.get("filter_orders") != expected_orders:
        raise ValueError("The starting circuit must be LP4 / BP8 / HP4.")

    args.fmin = float(frequencies[0])
    args.fmax = float(frequencies[-1])
    args.coil_resistance = saved["series_resistance_each_inductor_ohm"]
    if not np.isfinite(args.coil_resistance):
        raise ValueError("Coil resistance must be finite.")
    if args.coil_resistance < 0:
        raise ValueError("Coil resistance cannot be negative.")

    catalogue = original.read_components(args.components)
    domains = []

    for name in NAMES:
        symbol = name[0]
        values = []

        for value in catalogue[symbol]:
            if not np.isfinite(value):
                raise ValueError("Catalogue L/C values must be finite.")
            if value <= 0:
                raise ValueError("Catalogue L/C values must be positive.")
            if value not in values:
                values.append(float(value))

        if len(values) == 0:
            raise ValueError("The catalogue needs both inductors and capacitors.")
        values.sort()

        if args.radius is not None:
            starting_value = saved["best_components_si"][name]
            closest_index = 0
            closest_difference = abs(values[0] - starting_value)

            for index in range(len(values)):
                difference = abs(values[index] - starting_value)
                if difference < closest_difference:
                    closest_index = index
                    closest_difference = difference

            first = max(0, closest_index - args.radius)
            last = min(len(values), closest_index + args.radius + 1)
            nearby_values = []
            for index in range(first, last):
                nearby_values.append(values[index])
            values = nearby_values

        domains.append(values)

    resistors = []
    for value in catalogue["R"]:
        if not np.isfinite(value):
            raise ValueError("Catalogue resistors must be finite.")
        if value < 0:
            raise ValueError("Catalogue resistors cannot be negative.")
        if value not in resistors:
            resistors.append(float(value))

    if args.include_zero_resistor:
        if 0.0 not in resistors:
            resistors.append(0.0)
    if len(resistors) == 0:
        raise ValueError("The catalogue needs at least one resistor.")

    resistors.sort()
    domains.append(resistors)
    domains.append([0, 1, 2, 3])
    return saved, domains


def starting_row(saved, domains):
    # A row contains catalogue INDICES, rather than actual component values.
    signs = list(saved["polarity_woofer_midrange_tweeter"])
    if signs[0] == -1:
        for index in range(3):
            signs[index] = -signs[index]

    polarity_index = None
    for index in range(len(POLARITIES)):
        if list(POLARITIES[index]) == signs:
            polarity_index = index
    if polarity_index is None:
        raise ValueError("Invalid starting polarity.")

    starting_values = []
    for name in NAMES:
        starting_values.append(saved["best_components_si"][name])
    starting_values.append(saved["best_midrange_series_resistor_ohm"])
    starting_values.append(polarity_index)

    row = []
    for column in range(len(starting_values)):
        starting_value = starting_values[column]
        found_index = None

        for index in range(len(domains[column])):
            value = domains[column][index]
            if np.isclose(value, starting_value, rtol=1e-10, atol=0):
                found_index = index
                break

        if found_index is None:
            raise ValueError("A starting value is missing from the selected catalogue.")
        row.append(found_index)

    return row


def neighbours(row, domains):
    # Make every possible replacement of ONE position, keeping the rest fixed.
    rows = []
    for column in range(len(domains)):
        for index in range(len(domains[column])):
            if index != row[column]:
                candidate = row.copy()
                candidate[column] = index
                rows.append(candidate)
    return rows


def remember_finalist(finalists, row, score, maximum):
    # Keep a short list of the best DISTINCT circuits, ordered best first.
    for finalist in finalists:
        if finalist["row"] == row:
            return

    finalist = {"row": row.copy(), "score": score}
    insert_at = len(finalists)
    for index in range(len(finalists)):
        if is_better(score, finalists[index]["score"]):
            insert_at = index
            break

    finalists.insert(insert_at, finalist)
    if len(finalists) > maximum:
        finalists.pop()


def save_result(row, score, domains, args, extra):
    # Turn the winning indices back into actual component values.
    names = list(NAMES) + ["Rmid"]
    parts = {}
    for column in range(len(names)):
        name = names[column]
        selected_index = row[column]
        parts[name] = float(domains[column][selected_index])

    args.output.mkdir(parents=True, exist_ok=True)
    s = 2j * np.pi * frequencies
    loads = speaker_loads(s, args.coil_resistance)
    polarity = POLARITIES[row[-1]]

    Vwoofer, Vmid, Vtweeter = voltages(parts, s, loads, args.coil_resistance)
    Vwoofer = polarity[0] * Vwoofer
    Vmid = polarity[1] * Vmid
    Vtweeter = polarity[2] * Vtweeter
    Vsum = Vwoofer + Vmid + Vtweeter

    # Check that the exported voltages reproduce the winning score.
    level = 20 * np.log10(np.maximum(abs(Vsum), 1e-15))
    ripple = float(level.max() - level.min())
    unevenness = float(np.std(level))
    if not np.allclose([ripple, unevenness], score, rtol=1e-10, atol=1e-10):
        raise ValueError("Saved voltages and search score disagree.")

    with (args.output / "best_components.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["component", "value", "unit"])
        for name in names:
            if name == "Rmid":
                unit = "ohm"
            elif name.startswith("L"):
                unit = "H"
            else:
                unit = "F"
            writer.writerow([name, parts[name], unit])

    # Write one frequency per CSV row, with the three voltages and their sum.
    branch_names = ["woofer", "midrange", "tweeter", "sum"]
    branch_voltages = [Vwoofer, Vmid, Vtweeter, Vsum]
    headers = ["frequency_hz"]
    for name in branch_names:
        headers.append(name + "_real_v")
        headers.append(name + "_imag_v")
        headers.append(name + "_db")
        headers.append(name + "_phase_deg")

    with (args.output / "response.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(headers)
        for index in range(len(frequencies)):
            values = [float(frequencies[index])]
            for voltage in branch_voltages:
                value = voltage[index]
                magnitude = max(abs(value), 1e-15)
                values.append(float(value.real))
                values.append(float(value.imag))
                values.append(float(20 * np.log10(magnitude)))
                values.append(float(np.angle(value, deg=True)))
            writer.writerow(values)

    # Summary values remain compatible with the existing LTspice checker.
    filter_parts = {}
    for name in NAMES:
        filter_parts[name] = parts[name]

    summary = {}
    summary["filter_orders"] = {"woofer": 4, "midrange": 8, "tweeter": 4}
    summary["frequency_range_hz"] = [args.fmin, args.fmax]
    summary["frequency_points"] = len(frequencies)
    summary["frequency_grid"] = "3303 logarithmically spaced points from 10 Hz to 20000 Hz"
    summary["points_per_decade"] = 1000  # Sweep setting for the LTspice export.
    summary["best_components_si"] = filter_parts
    summary["best_midrange_series_resistor_ohm"] = parts["Rmid"]
    summary["polarity_woofer_midrange_tweeter"] = list(polarity)
    summary["series_resistance_each_inductor_ohm"] = args.coil_resistance
    summary["best_peak_to_peak_db"] = ripple
    summary["best_rms_about_mean_db"] = unevenness
    summary["example_design_q"] = None
    summary["q_note"] = "Independent components; no single generating Q per block."
    summary["limitation"] = "Electrical sum on a finite frequency grid; crossover frequencies are not constrained."
    for name in extra:
        summary[name] = extra[name]

    with (args.output / "summary.json").open("w", encoding="utf-8") as file:
        json.dump(summary, file, indent=2)

    # Keep using the verified exporter, so the LTspice connections stay the same.
    export = argparse.Namespace()
    export.polarity = polarity
    export.mid_resistor = parts["Rmid"]
    export.coil_resistance = args.coil_resistance
    export.points_per_decade = 1000
    export.fmin = args.fmin
    export.fmax = args.fmax
    original.save_netlist(args.output / "best_filter.cir", filter_parts, export)

    print(f"Best ripple: {ripple:.6f} dB")
    print("Polarity W/M/T:", polarity)
    print("Rmid:", parts["Rmid"], "ohm")
    for name in NAMES:
        if name.startswith("L"):
            value = parts[name] * 1000
            unit = "mH"
        else:
            value = parts[name] * 1000000
            unit = "uF"
        print(f"  {name} = {value:g} {unit}")
    print("Saved:", args.output.resolve())


def parser_for_search(description="Search the LP4 / BP8 / HP4 circuit."):
    # Command-line options let you change settings without editing formulas.
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--components", type=Path, default=here / "list_of_components.xlsx")
    parser.add_argument("--start", type=Path, default=here / "results_fourth_order/summary.json")
    parser.add_argument("--output", type=Path, default=here / "results_fourth_order_extended")
    parser.add_argument("--radius", type=int, help="Optional LC catalogue steps from starting values.")
    parser.add_argument("--include-zero-resistor", action="store_true")
    parser.add_argument("--batch-size", type=int, default=64)
    return parser


def main():
    parser = parser_for_search()
    parser.add_argument("--evaluations", type=int, default=80000)
    parser.add_argument("--finalists", type=int, default=8)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    if args.evaluations < 1:
        parser.error("evaluations must be positive.")
    if args.finalists < 1:
        parser.error("finalists must be positive.")
    if args.batch_size < 1:
        parser.error("batch-size must be positive.")
    if args.radius is not None:
        if args.radius < 0:
            parser.error("radius cannot be negative.")
    if args.seed < 0:
        parser.error("seed cannot be negative.")

    saved, domains = setup(args)
    starting_circuit = starting_row(saved, domains)
    s = 2j * np.pi * frequencies
    loads = speaker_loads(s, args.coil_resistance)
    rng = np.random.default_rng(args.seed)

    best = starting_circuit.copy()
    best_score = evaluate([best], domains, s, loads, args.coil_resistance)[0]
    starting_ripple = best_score[0]
    finalists = []
    remember_finalist(finalists, best, best_score, args.finalists)
    checked = 1

    print("Exploration budget:", args.evaluations, "evaluations, not all combinations.")
    print("Repeated circuits can occur; this is a limit on calculation attempts.")
    print("Single-position changes per full round:", len(neighbours(best, domains)))
    print("Additional random candidates per round:", args.batch_size)
    print("Frequency points per circuit:", len(frequencies), flush=True)

    # Explore one-component replacements and random changes to several parts.
    while checked < args.evaluations:
        rows = neighbours(best, domains)

        for trial in range(args.batch_size):
            candidate = best.copy()
            if rng.random() < 0.2:
                columns = list(range(len(domains)))
            else:
                columns = rng.choice(len(domains), size=4, replace=False)

            for column in columns:
                number_of_choices = len(domains[column])
                candidate[column] = int(rng.integers(number_of_choices))
            rows.append(candidate)

        rng.shuffle(rows)
        remaining = args.evaluations - checked
        rows = rows[:remaining]

        for first in range(0, len(rows), args.batch_size):
            last = first + args.batch_size
            batch = rows[first:last]
            scores = evaluate(batch, domains, s, loads, args.coil_resistance)

            for index in range(len(batch)):
                row = batch[index]
                score = scores[index]
                remember_finalist(finalists, row, score, args.finalists)
                if is_better(score, best_score):
                    best = row.copy()
                    best_score = score
            checked = checked + len(batch)

        print(f"Checked {checked:,}; best ripple {best_score[0]:.6f} dB", flush=True)

    # Keep the original as a fallback, then polish each promising candidate.
    candidates = [starting_circuit.copy()]
    for finalist in finalists:
        candidates.append(finalist["row"].copy())

    best = starting_circuit.copy()
    best_score = evaluate([best], domains, s, loads, args.coil_resistance)[0]

    for row in candidates:
        score = evaluate([row], domains, s, loads, args.coil_resistance)[0]
        for pass_number in range(3):
            previous_score = score
            rows = neighbours(row, domains)

            for first in range(0, len(rows), args.batch_size):
                last = first + args.batch_size
                batch = rows[first:last]
                scores = evaluate(batch, domains, s, loads, args.coil_resistance)

                for index in range(len(batch)):
                    if is_better(scores[index], score):
                        row = batch[index].copy()
                        score = scores[index]

            if score == previous_score:
                break

        if is_better(score, best_score):
            best = row.copy()
            best_score = score

    extra = {}
    extra["search"] = "Finite heuristic, not exhaustive"
    extra["exploration_evaluations"] = checked
    extra["seed"] = args.seed
    extra["starting_design_ripple_db"] = float(starting_ripple)
    save_result(best, best_score, domains, args, extra)


if __name__ == "__main__":
    main()


