"""Standalone limited search: up to one million consecutive circuits.

All circuit formulas, Excel reading and result exports are written in this file.
No other project Python file is imported. Importing this file starts no search.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np
from openpyxl import load_workbook

NAMES = (
    "Lw1", "Cw1", "Lw2", "Cw2",
    "Cm1", "Lm1", "Cm2", "Lm2", "Lm3", "Cm3", "Lm4", "Cm4",
    "Ct1", "Lt1", "Ct2", "Lt2"
)
POLARITIES = ((1, 1, 1), (1, -1, 1), (1, 1, -1), (1, -1, -1))
CIRCUIT_LIMIT = 1000000
frequencies = np.logspace(np.log10(10), np.log10(20000), 3303)


def read_components(path):
    # The Excel sheet has a symbol column (L/C/R) and an SI value column.
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        sheet = book["Components"]
        rows = sheet.iter_rows(values_only=True)
        first_row = next(rows)
        headers = []
        for cell in first_row:
            headers.append(str(cell).strip().lower())
        symbol_column = headers.index("symbol")
        value_column = headers.index("value")
        catalogue = {"L": [], "C": [], "R": []}

        for row in rows:
            symbol = row[symbol_column]
            value = row[value_column]
            if symbol is None and value is None:
                continue
            symbol = str(symbol).strip().upper()
            if symbol not in catalogue:
                raise ValueError("Component symbol must be L, C or R.")
            catalogue[symbol].append(float(value))
        return catalogue
    finally:
        book.close()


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

    catalogue = read_components(args.components)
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

    # Export the same circuit using the function written below in this file.
    export = argparse.Namespace()
    export.polarity = polarity
    export.mid_resistor = parts["Rmid"]
    export.coil_resistance = args.coil_resistance
    export.points_per_decade = 1000
    export.fmin = args.fmin
    export.fmax = args.fmax
    save_netlist(args.output / "best_filter.cir", filter_parts, export)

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
    # Command-line options let you change settings without editing 
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--components", type=Path, default=here / "list_of_components.xlsx")
    parser.add_argument("--start", type=Path, default=here / "results_fourth_order/summary.json")
    parser.add_argument("--output", type=Path, default=here / "results_fourth_order_extended")
    parser.add_argument("--radius", type=int, help="Optional LC catalogue steps from starting values.")
    parser.add_argument("--include-zero-resistor", action="store_true")
    parser.add_argument("--batch-size", type=int, default=64)
    return parser


def combination_count(domains):
    total = 1
    for domain in domains:
        total = total * len(domain)
    return total


def combination_at(number, domains):
    total = combination_count(domains)
    if number < 0:
        raise ValueError("Combination index cannot be negative.")
    if number >= total:
        raise ValueError("Combination index is outside the search space.")

    row = []
    for column in range(len(domains)):
        row.append(0)

    for column in range(len(domains) - 1, -1, -1):
        number_of_choices = len(domains[column])
        row[column] = number % number_of_choices
        number = number // number_of_choices

    return row


def file_hash(path):
    with path.open("rb") as file:
        data = file.read()
    fingerprint = hashlib.sha256(data)
    return fingerprint.hexdigest()


def signature(args, domains, frequencies, begin, end):
    settings = {}
    settings["names"] = NAMES
    settings["domains"] = domains
    settings["polarities"] = POLARITIES
    settings["frequencies"] = frequencies.tolist()
    settings["coil_resistance"] = args.coil_resistance
    settings["begin"] = begin
    settings["end"] = end
    settings["script_sha256"] = file_hash(Path(__file__))

    text = json.dumps(settings, sort_keys=True)
    data = text.encode("utf-8")
    fingerprint = hashlib.sha256(data)
    return fingerprint.hexdigest()


def write_checkpoint(path, state):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8") as file:
        json.dump(state, file, indent=2)
    temporary.replace(path)


def main():
    parser = parser_for_search(__doc__)
    here = Path(__file__).resolve().parent
    parser.set_defaults(output=here / "results_fourth_order_limited")
    parser.add_argument("--count-only", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--start-index", type=int, default=0)
    parser.add_argument("--stop-index", type=int)
    parser.add_argument("--checkpoint-seconds", type=float, default=30.0)
    parser.add_argument("--max-batches", type=int)
    args = parser.parse_args()

    if args.batch_size < 1:
        parser.error("batch-size must be positive.")
    if args.radius is not None:
        if args.radius < 0:
            parser.error("radius cannot be negative.")
    if not math.isfinite(args.checkpoint_seconds):
        parser.error("checkpoint-seconds must be finite.")
    if args.checkpoint_seconds <= 0:
        parser.error("checkpoint-seconds must be positive.")
    if args.max_batches is not None:
        if args.max_batches < 1:
            parser.error("max-batches must be positive.")

    saved, domains = setup(args)
    total = combination_count(domains)
    begin = args.start_index

    if args.stop_index is None:
        end = min(begin + CIRCUIT_LIMIT, total)
    else:
        end = args.stop_index

    if begin < 0 or begin >= end or end > total:
        parser.error("Require 0 <= start-index < stop-index <= total combinations.")
    if end - begin > CIRCUIT_LIMIT:
        parser.error("The requested range cannot exceed 1,000,000 circuits.")

    choices_per_position = []
    for domain in domains:
        choices_per_position.append(len(domain))
    print("LIMITED SEQUENTIAL SEARCH: at most 1,000,000 circuits.")
    print("Choices per position:", choices_per_position)
    print(f"Entire chosen space: {total:,} circuits")
    print(f"Requested range: [{begin}, {end}) = {end - begin:,} circuits")
    print("This checks consecutive combinations in catalogue order, not every possible circuit.")
    print("The formulas and fixed frequency list are written directly in this file.")
    if args.count_only:
        return

    s = 2j * math.pi * frequencies
    loads = speaker_loads(s, args.coil_resistance)
    identity = signature(args, domains, frequencies, begin, end)
    args.output.mkdir(parents=True, exist_ok=True)
    checkpoint = args.output / "checkpoint.json"

    if args.resume:
        if not checkpoint.is_file():
            parser.error("No checkpoint found in the selected output folder.")
        with checkpoint.open("r", encoding="utf-8") as file:
            state = json.load(file)
        if state["signature"] != identity:
            parser.error("Checkpoint does not match the formulas, catalogue, frequency grid or range.")
    else:
        if checkpoint.exists():
            parser.error("Checkpoint already exists. Use --resume or another --output folder.")
        state = {}
        state["signature"] = identity
        state["total_combinations"] = total
        state["start_index"] = begin
        state["stop_index"] = end
        state["next_index"] = begin
        state["best_row"] = None
        state["best_score"] = None
        state["best_index"] = None
        state["elapsed_seconds"] = 0.0

    if state["next_index"] < begin or state["next_index"] > end:
        parser.error("Checkpoint next_index is outside its requested range.")

    previous_elapsed = state["elapsed_seconds"]
    started = perf_counter()
    last_checkpoint = started
    batches = 0
    interrupted = False
    print(f"Continuing at index {state['next_index']:,}.", flush=True)

    try:
        while state["next_index"] < end:
            first = state["next_index"]
            stop = min(first + args.batch_size, end)

            # Build the next consecutive group of circuits. None are skipped.
            rows = []
            for number in range(first, stop):
                row = combination_at(number, domains)
                rows.append(row)

            scores = evaluate(rows, domains, s, loads, args.coil_resistance)

            # Find this group's best circuit using an ordinary loop.
            best_index = 0
            for index in range(1, len(scores)):
                if is_better(scores[index], scores[best_index]):
                    best_index = index

            score = scores[best_index]
            if is_better(score, state["best_score"]):
                state["best_row"] = rows[best_index].copy()
                state["best_score"] = [float(score[0]), float(score[1])]
                state["best_index"] = first + best_index

            # Only advance after all scores in this group have been calculated.
            state["next_index"] = stop
            batches = batches + 1
            now = perf_counter()

            if now - last_checkpoint >= args.checkpoint_seconds:
                state["elapsed_seconds"] = previous_elapsed + now - started
                write_checkpoint(checkpoint, state)

                done = stop - begin
                seconds = max(state["elapsed_seconds"], 1e-12)
                rate = done / seconds
                circuits_left = end - stop
                seconds_left = circuits_left / max(rate, 1e-12)
                hours_left = seconds_left / 3600

                print(f"Checked {done:,} / {end - begin:,}", flush=True)
                print(f"Best ripple: {state['best_score'][0]:.6f} dB", flush=True)
                print(f"Speed: {rate:.1f} circuits/second", flush=True)
                print(f"Estimated remaining: {hours_left:.2f} hours", flush=True)
                last_checkpoint = now

            if args.max_batches is not None:
                if batches >= args.max_batches:
                    break

    except KeyboardInterrupt:
        interrupted = True
        print("\nInterrupted; saving progress. An unfinished group is retried on resume.")

    finally:
        state["elapsed_seconds"] = previous_elapsed + perf_counter() - started
        write_checkpoint(checkpoint, state)

    range_complete = state["next_index"] == end
    full_complete = False
    if range_complete and begin == 0 and end == total:
        full_complete = True

    print("Limited search complete:", range_complete)
    print("ENTIRE catalogue space complete:", full_complete)

    if state["best_row"] is not None:
        extra = {}
        extra["search"] = "Limited sequential enumeration on one fixed frequency grid"
        extra["circuit_limit"] = CIRCUIT_LIMIT
        extra["requested_circuit_count"] = end - begin
        extra["limited_search_complete"] = range_complete
        extra["full_search_complete"] = full_complete
        extra["requested_range_complete"] = range_complete
        extra["total_combinations"] = total
        extra["range_start"] = begin
        extra["range_stop"] = end
        extra["next_index"] = state["next_index"]
        extra["combinations_evaluated"] = state["next_index"] - begin
        extra["best_combination_index"] = state["best_index"]
        extra["elapsed_seconds"] = state["elapsed_seconds"]
        extra["catalogue_radius"] = args.radius
        if full_complete:
            extra["result_status"] = "Complete exhaustive winner"
        elif range_complete:
            extra["result_status"] = "Complete limited-range winner; entire catalogue not searched"
        else:
            extra["result_status"] = "Best so far; limited search still unfinished"

        save_result(state["best_row"], state["best_score"], domains, args, extra)

    if not range_complete:
        print("Repeat the SAME command with --resume to continue.")
        print("No full-search winner has been established.")
    if interrupted:
        raise SystemExit(130)


def save_netlist(path, parts, args):
    # Write every LTspice connection explicitly, using the winning values.
    # Rser gives every inductor the same resistance used in the formulas.
    r = args.coil_resistance
    lines = ["* Standalone limited search: LP4 / BP8 / HP4"]

    if args.polarity[0] == 1:
        phase = 0
    else:
        phase = 180
    lines.append(f"Vw w_in 0 AC 1 {phase}")
    lines.append(f"Lw1 w_in w_n1 {parts['Lw1']:.12g} Rser={r:.12g}")
    lines.append(f"Cw1 w_n1 0 {parts['Cw1']:.12g}")
    lines.append(f"Lw2 w_n1 w_out {parts['Lw2']:.12g} Rser={r:.12g}")
    lines.append(f"Cw2 w_out 0 {parts['Cw2']:.12g}")
    lines.append("Rspw w_out w_sp 4.05")
    lines.append(f"Lspw w_sp 0 0.00018 Rser={r:.12g}")
    lines.append("Rzw w_out w_z 4.7")
    lines.append("Czw w_z 0 8.2e-06")

    # With no damping resistor, the last filter node IS the load entry.
    if args.mid_resistor > 0:
        mid_last = "m_n4"
    else:
        mid_last = "m_out"
    if args.polarity[1] == 1:
        phase = 0
    else:
        phase = 180
    lines.append(f"Vm m_in 0 AC 1 {phase}")
    lines.append(f"Cm1 m_in m_n1 {parts['Cm1']:.12g}")
    lines.append(f"Lm1 m_n1 0 {parts['Lm1']:.12g} Rser={r:.12g}")
    lines.append(f"Cm2 m_n1 m_n2 {parts['Cm2']:.12g}")
    lines.append(f"Lm2 m_n2 0 {parts['Lm2']:.12g} Rser={r:.12g}")
    lines.append(f"Lm3 m_n2 m_n3 {parts['Lm3']:.12g} Rser={r:.12g}")
    lines.append(f"Cm3 m_n3 0 {parts['Cm3']:.12g}")
    lines.append(f"Lm4 m_n3 {mid_last} {parts['Lm4']:.12g} Rser={r:.12g}")
    lines.append(f"Cm4 {mid_last} 0 {parts['Cm4']:.12g}")
    if args.mid_resistor > 0:
        lines.append(f"Rmid m_n4 m_out {args.mid_resistor:.12g}")
    lines.append("Rspm m_out m_sp 4.14")
    lines.append(f"Lspm m_sp 0 0.00025 Rser={r:.12g}")
    lines.append("Rzm m_out m_z 4.7")
    lines.append("Czm m_z 0 1.5e-05")

    if args.polarity[2] == 1:
        phase = 0
    else:
        phase = 180
    lines.append(f"Vt t_in 0 AC 1 {phase}")
    lines.append(f"Ct1 t_in t_n1 {parts['Ct1']:.12g}")
    lines.append(f"Lt1 t_n1 0 {parts['Lt1']:.12g} Rser={r:.12g}")
    lines.append(f"Ct2 t_n1 t_out {parts['Ct2']:.12g}")
    lines.append(f"Lt2 t_out 0 {parts['Lt2']:.12g} Rser={r:.12g}")
    lines.append("Rspt t_out t_sp 4.06")
    lines.append(f"Lspt t_sp 0 0.0001 Rser={r:.12g}")
    lines.append("Rzt t_out t_z 4.7")
    lines.append("Czt t_z 0 5.6e-06")

    # This observation source adds the three voltages without loading them.
    lines.append("Bsum sum_out 0 V=V(w_out)+V(m_out)+V(t_out)")
    lines.append(f".ac dec {args.points_per_decade} {args.fmin} {args.fmax}")
    lines.append(".options plotwinsize=0 numdgt=15")
    lines.append(".save V(w_out) V(m_out) V(t_out) V(sum_out)")
    lines.append(".end")
    with path.open("w", encoding="utf-8") as file:
        for line in lines:
            file.write(line + "\n")

    # Select the intended summed voltage when viewing the results in LTspice.
    plot_lines = [
        "[AC Analysis]", "{", "   Npanes: 1", "   {",
        '      traces: 1 {2,0,"V(sum_out)"}',
        f"      X: ('K',0,{args.fmin},0,{args.fmax})",
        "      Log: 1 2 0", "      PltMag: 1", "      PltPhi: 0 0",
        "   }", "}"
    ]
    with path.with_suffix(".plt").open("w", encoding="utf-8") as file:
        for line in plot_lines:
            file.write(line + "\n")


if __name__ == "__main__":
    main()


