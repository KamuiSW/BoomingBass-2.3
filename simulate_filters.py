import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from openpyxl import load_workbook

SPEAKER_R = (4.05, 4.14, 4.06)
SPEAKER_L = (0.18e-3, 0.25e-3, 0.10e-3)
ZOBEL_R = (4.7, 4.7, 4.7)
ZOBEL_C = (8.2e-6, 15e-6, 5.6e-6)

SECTIONS = (
    ("woofer_lp", "LP", 4.05, 400.0, ("Lw1", "Lw2", "Cw1", "Cw2")),
    ("midrange_hp", "HP", 4.14, 400.0, ("Lm1", "Lm2", "Cm1", "Cm2")),
    ("midrange_lp", "LP", 4.14, 3000.0, ("Lm3", "Lm4", "Cm3", "Cm4")),
    ("tweeter_hp", "HP", 4.06, 3000.0, ("Lt1", "Lt2", "Ct1", "Ct2")),
)

WOOFER = ("Lw1", "Cw1", "Lw2", "Cw2")
MIDRANGE = ("Cm1", "Lm1", "Cm2", "Lm2", "Lm3", "Cm3", "Lm4", "Cm4")
TWEETER = ("Ct1", "Lt1", "Ct2", "Lt2")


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

def ideal_components(q, kind, resistance, frequency):
    omega = 2 * np.pi * frequency

    if kind == "LP":
        La = (2 * resistance / (omega * q * (1 + q**2)))
        Lb = (2 * resistance * q / (omega * (1 + q**2)))

        Ca = ((1 + q**2)**2 / (2 * resistance * omega * q))
        Cb = (q / (2 * resistance * omega))

        return La, Lb, Ca, Cb

    if kind == "HP":
        La = (2 * resistance * q / (omega * (1 + q**2)**2))
        Lb = (2 * resistance / (omega * q))

        Ca = (q * (1 + q**2) / (2 * resistance * omega))
        Cb = ((1 + q**2) / (2 * resistance * omega * q))

        return La, Lb, Ca, Cb

    raise ValueError("section isn't lp nor hp")

def rounded_q_choices(section, catalogue):
    _, kind, resistance, frequency, names = section

    inductors = sorted(catalogue["L"])
    capacitors = sorted(catalogue["C"])

    component_lists = [
        inductors,
        inductors,
        capacitors,
        capacitors,
    ]

    candidates = []
    seen_components = set()

    for number in range(1, 1000):
        q = number / 100

        ideal_values = ideal_components(
            q, kind, resistance, frequency
        )

        rounded_values = []
        #written by AI
        for available_values, ideal_value in zip(component_lists, ideal_values):
            nearest = min(available_values, key=lambda value: abs(value - ideal_value),)
            rounded_values.append(float(nearest))

        rounded_values = tuple(rounded_values)

        if rounded_values in seen_components:
            continue

        seen_components.add(rounded_values)

        candidates.append({
            "q": q,
            "parts": dict(zip(names, rounded_values)),
        })

    return candidates

def parallel(z1, z2):
    return 1 / (1 / z1 + 1 / z2)


#written by AI
def speaker_loads(s, coil_resistance):
    loads = []
    for r, l, rz, cz in zip(SPEAKER_R, SPEAKER_L, ZOBEL_R, ZOBEL_C):
        speaker = r + coil_resistance + s*l
        zobel = rz + 1/(s*cz)
        loads.append(parallel(speaker, zobel))
    return loads

def low_pass_voltage(s, parts, Zload, coil_resistance, Vin=1.0):
    ZL1 = coil_resistance + s * parts["Lw1"]
    ZL2 = coil_resistance + s * parts["Lw2"]
    ZC1 = 1 / (s * parts["Cw1"])
    ZC2 = 1 / (s * parts["Cw2"])

    Zb = (ZC2 * Zload) / (ZC2 + Zload)

    Vout = Vin * (ZC1 * Zb) / ((ZL1 + ZC1) * (ZL2 + Zb) + ZL1 * ZC1)

    return Vout

def high_pass_voltage(s, parts, Zload, coil_resistance, Vin=1.0):
    ZC1 = 1 / (s * parts["Ct1"])
    ZC2 = 1 / (s * parts["Ct2"])
    ZL1 = coil_resistance + s * parts["Lt1"]
    ZL2 = coil_resistance + s * parts["Lt2"]

    Zb = (ZL2 * Zload) / (ZL2 + Zload)

    Vout = Vin * (ZL1 * Zb) / ((ZC1 + ZL1) * (ZC2 + Zb) + ZC1 * ZL1)

    return Vout


def band_pass_voltage(s, parts, Zload, coil_resistance, Rmid, Vin=1.0):
    ZC1 = 1 / (s * parts["Cm1"])
    ZC2 = 1 / (s * parts["Cm2"])
    ZL1 = coil_resistance + s * parts["Lm1"]
    ZL2 = coil_resistance + s * parts["Lm2"]
    ZL3 = coil_resistance + s * parts["Lm3"]
    ZL4 = coil_resistance + s * parts["Lm4"]
    ZC3 = 1 / (s * parts["Cm3"])
    ZC4 = 1 / (s * parts["Cm4"])

    Za = (ZC4 * (Rmid + Zload)) / (ZC4 + Rmid + Zload)

    Zb = (ZC3 * (ZL4 + Za)) / (ZC3 + ZL4 + Za)

    Zc = (ZL2 * (ZL3 + Zb)) / (ZL2 + ZL3 + Zb)

    Zd = (ZL1 * (ZC2 + Zc)) / (ZL1 + ZC2 + Zc)

    Vout = (
        Vin * (Zd / (ZC1 + Zd)) * (Zc / (ZC2 + Zc)) * (Zb / (ZL3 + Zb)) * (Za / (ZL4 + Za)) * (Zload / (Rmid + Zload))
    )

    return Vout


def db(voltage):
    return 20 * np.log10(np.maximum(np.abs(voltage), 1e-15))

#following code is written with AI
def search(frequencies, choices, args):
    s = 2j * np.pi * frequencies

    loads = speaker_loads(s, args.coil_resistance)

    lows, mid_hps, mid_lps, highs = choices

    # Each filter function includes its impedance calculation and voltage formula.
    # Apply the configured source sign here before storing its response.
    low_voltages = []
    for low in lows:
        voltage = args.polarity[0] * low_pass_voltage(
            s, low["parts"], loads[0], args.coil_resistance
        )
        low_voltages.append(voltage)

    mids = []
    mid_voltages = []

    for mid_hp in mid_hps:
        for mid_lp in mid_lps:
            parts = mid_hp["parts"].copy()
            parts.update(mid_lp["parts"])

            voltage = args.polarity[1] * band_pass_voltage(
                s, parts, loads[1], args.coil_resistance, args.mid_resistor
            )

            mids.append((mid_hp, mid_lp))
            mid_voltages.append(voltage)

    high_voltages = []

    for high in highs:
        voltage = args.polarity[2] * high_pass_voltage(
            s, high["parts"], loads[2], args.coil_resistance
        )

        high_voltages.append(voltage)

    high_voltages = np.array(high_voltages)

    best_score = (float("inf"), float("inf"))
    best_choices = None
    best_voltages = None
    checked = 0

    for low_index in range(len(lows)):
        v_low = low_voltages[low_index]

        for mid_index in range(len(mids)):
            v_mid = mid_voltages[mid_index]

            total_voltage = v_low + v_mid + high_voltages

            levels = db(total_voltage)

            if not np.isfinite(levels).all():
                raise ValueError("Invalid circuit response encountered.")

            ripples = np.max(levels, axis=1) - np.min(levels, axis=1)
            rms_values = np.std(levels, axis=1)

            for high_index in range(len(highs)):
                score = (
                    float(ripples[high_index]),
                    float(rms_values[high_index]),
                )

                if score < best_score:
                    best_score = score
                    # Reuse these exact responses for the plot and CSV.
                    best_voltages = (v_low, v_mid, high_voltages[high_index])

                    mid_hp, mid_lp = mids[mid_index]

                    best_choices = (
                        lows[low_index],
                        mid_hp,
                        mid_lp,
                        highs[high_index],
                    )

                checked += 1

        print(
            f"Checked {checked:,} circuits; "
            f"best ripple: {best_score[0]:.6f} dB"
        )

    best_parts = {}

    for choice in best_choices:
        best_parts.update(choice["parts"])

    return best_parts, best_choices, best_score, checked, best_voltages

#following code is written with AI
def save_results(frequencies, parts, chosen, score, checked, best_voltages, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    args.output.mkdir(parents=True, exist_ok=True)
    # The search already calculated these winning complex voltages.
    best = np.array(best_voltages)
    # Add the three winning branch voltages as complex phasors.
    total = best.sum(axis=0)
    design_qs = {section[0]: choice["q"] for section, choice in zip(SECTIONS, chosen)}

    with (args.output / "best_components.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["component", "value", "unit", "section", "example_design_q", "target_hz"])
        for section, choice in zip(SECTIONS, chosen):
            for name, value in choice["parts"].items():
                writer.writerow([name, value, "H" if name.startswith("L") else "F",
                                 section[0], choice["q"], section[3]])
        # R-mid has no design Q; blank fields keep the same CSV columns.
        writer.writerow(["Rmid", args.mid_resistor, "ohm", "midrange_damping", "", ""])

    headers, columns = ["frequency_hz"], [frequencies]
    for name, voltage in zip(("woofer", "midrange", "tweeter", "sum"),
                             (*best, total)):
        headers += [name+"_real_v", name+"_imag_v", name+"_db", name+"_phase_deg"]
        columns += [voltage.real, voltage.imag, db(voltage), np.angle(voltage, deg=True)]
    np.savetxt(args.output / "response.csv", np.column_stack(columns), delimiter=",",
               header=",".join(headers), comments="")

    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
    axes[0].semilogx(frequencies, db(total), label="Best Q-generated sum")
    axes[0].set_title(f"Electrical phasor sum: ripple {score[0]:.4f} dB")
    fig.suptitle(
        f"R-mid = {args.mid_resistor:g} ohm\n"
        f"Design Q before rounding: W LP={design_qs['woofer_lp']:.2f}, "
        f"M HP={design_qs['midrange_hp']:.2f}, "
        f"M LP={design_qs['midrange_lp']:.2f}, "
        f"T HP={design_qs['tweeter_hp']:.2f}"
    )
    for name, voltage in zip(("Woofer LP4", "Midrange BP8", "Tweeter HP4"), best):
        axes[1].semilogx(frequencies, db(voltage), label=name)
    axes[1].set_title("Individual voltages entering the fixed speaker/Zobel loads")
    for ax in axes:
        ax.set_ylabel("dB relative to 1 V")
        ax.grid(True, which="both", alpha=.25)
        ax.legend()
    axes[1].set_xlabel("Frequency (Hz)")
    axes[1].set_xlim(args.fmin, args.fmax)
    fig.savefig(args.output / "comparison.png", dpi=160)
    plt.close(fig)

    summary = {
        "component_workbook": str(args.components.resolve()),
        "output_nodes": {"woofer": "w_out", "midrange": "m_out (after Rmid)",
                         "tweeter": "t_out (after the second series capacitor)"},
        "ltspice_sum_trace": "V(sum_out)",
        "ltspice_sum_definition": "V(w_out)+V(m_out)+V(t_out)",
        "filter_orders": {"woofer": 4, "midrange": 8, "tweeter": 4},
        "frequency_range_hz": [args.fmin, args.fmax],
        "frequency_points": len(frequencies),
        "points_per_decade": args.points_per_decade,
        "polarity_woofer_midrange_tweeter": args.polarity,
        "best_midrange_series_resistor_ohm": args.mid_resistor,
        "tested_midrange_resistors_ohm": args.tested_mid_resistors,
        "series_resistance_each_inductor_ohm": args.coil_resistance,
        "combinations_evaluated": checked,
        "best_peak_to_peak_db": score[0],
        "best_rms_about_mean_db": score[1],
        "best_mean_level_db": float(db(total).mean()),
        "best_components_si": parts,
        "example_design_q": design_qs,
        "scope": "Four independent design Qs from 0.01 to 0.99 in steps of 0.01, with nearest catalogue rounding; each R-mid value is tested with every generated component combination.",
        "limitation": "Winner is best among the sampled Qs and selected R-mid values on the sampled frequency grid; not a proof over continuous Q/frequency or all independent catalogue choices.",
        "q_note": "Design Qs generate parts under an ideal resistive-load approximation. The ranking uses the complete fixed complex loads and interacting midrange ladder.",
    }
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    save_netlist(args.output / "best_filter.cir", parts, args)

#following code is written with AI
def save_netlist(path, parts, args):
    """Export the SAME connections and explicit coil resistances to LTspice."""
    lines = ["* Fourth-order LP/HP and eighth-order BP: electrical Q search"]
    for i, (prefix, names) in enumerate(zip(("w", "m", "t"), (WOOFER, MIDRANGE, TWEETER))):
        phase = 0 if args.polarity[i] == 1 else 180
        lines.append(f"V{prefix} {prefix}_in 0 AC 1 {phase}")
        previous = prefix + "_in"
        stages = len(names) // 2
        for stage in range(stages):
            last = stage == stages-1
            node = prefix+"_out" if last and not (i == 1 and args.mid_resistor > 0) else f"{prefix}_n{stage+1}"
            for name, node1, node2 in ((names[2*stage], previous, node), (names[2*stage+1], node, "0")):
                extra = f" Rser={args.coil_resistance:.12g}" if name.startswith("L") else ""
                lines.append(f"{name} {node1} {node2} {parts[name]:.12g}{extra}")
            previous = node
        if i == 1 and args.mid_resistor > 0:
            lines.append(f"Rmid {previous} m_out {args.mid_resistor:.12g}")
        lines += [f"Rsp{prefix} {prefix}_out {prefix}_sp {SPEAKER_R[i]}",
                  f"Lsp{prefix} {prefix}_sp 0 {SPEAKER_L[i]:.12g} Rser={args.coil_resistance:.12g}",
                  f"Rz{prefix} {prefix}_out {prefix}_z {ZOBEL_R[i]}",
                  f"Cz{prefix} {prefix}_z 0 {ZOBEL_C[i]:.12g}"]
    # An ideal, unloaded observation source adds the SAME three terminal
    # voltages as Python. Plot this named sum instead of numbered nodes.
    lines += ["* m_out is AFTER Rmid; t_out is AFTER the second series capacitor.",
              "Bsum sum_out 0 V=V(w_out)+V(m_out)+V(t_out)",
              f".ac dec {args.points_per_decade} {args.fmin} {args.fmax}",
              ".options plotwinsize=0 numdgt=15",
              ".save V(w_out) V(m_out) V(t_out) V(sum_out)",
              "* Plot V(sum_out); source polarity is already included.", ".end"]
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")

    # LTspice loads a same-name .plt file with the waveform results.
    # This selects the intended sum without choosing probe locations.
    plot_settings = (
        "[AC Analysis]\n{\n   Npanes: 1\n   {\n"
        '      traces: 1 {2,0,"V(sum_out)"}\n'
        f"      X: ('K',0,{args.fmin},0,{args.fmax})\n"
        "      Log: 1 2 0\n      PltMag: 1\n      PltPhi: 0 0\n   }\n}\n"
    )
    path.with_suffix(".plt").write_text(plot_settings, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    here = Path(__file__).resolve().parent
    parser.add_argument("--components", type=Path, default=here / "list_of_components.xlsx")
    parser.add_argument("--output", type=Path, default=here / "results_fourth_order")
    parser.add_argument("--fmin", type=float, default=10.0)
    parser.add_argument("--fmax", type=float, default=20000.0)
    parser.add_argument("--points-per-decade", type=int, default=1000)
    parser.add_argument("--polarity", type=int, nargs=3, choices=(-1, 1), default=[1, 1, 1], metavar=("W", "M", "T"))
    # By default, try every resistor listed in Excel. A number overrides
    # the sweep; --mid-resistor 0 represents a wire/no damping resistor.
    parser.add_argument("--mid-resistor", type=float, default=None,
                        help="Use one fixed R-mid in ohm instead of sweeping Excel values.")
    parser.add_argument("--coil-resistance", type=float, default=0.001)
    args = parser.parse_args()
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
    choices = [rounded_q_choices(section, catalogue) for section in SECTIONS]
    print("Rounded section choices:", [len(c) for c in choices])
    circuits_per_resistor = int(np.prod([len(c) for c in choices]))
    print("R-mid values (ohm):", resistor_values)
    print(f"Searching {circuits_per_resistor * len(resistor_values):,} circuits "
          f"across {len(resistor_values)} resistor values.", flush=True)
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
    for Rmid in resistor_values:
        args.mid_resistor = Rmid
        print(f"\nTesting R-mid = {Rmid:g} ohm", flush=True)
        result = search(frequencies, choices, args)
        total_checked += result[3]
        if winning_result is None or result[2] < winning_result[2]:
            winning_result = result
            winning_resistor = Rmid

    # Use the winning resistor in EVERY output, including the netlist.
    args.mid_resistor = winning_resistor
    parts, chosen, score, _, best_voltages = winning_result
    save_results(frequencies, parts, chosen, score, total_checked, best_voltages, args)
    print(f"Best sampled ripple: {score[0]:.6f} dB")
    print(f"Best R-mid: {winning_resistor:g} ohm")
    print("Design Q values (before component rounding):")
    for section, choice in zip(SECTIONS, chosen):
        print(f"  {section[0]}: Q = {choice['q']:.2f}")
    for name, value in parts.items():
        scale, unit = (1e3, "mH") if name.startswith("L") else (1e6, "uF")
        print(f"  {name} = {value*scale:g} {unit}")
    print(f"Saved to {args.output.resolve()} ({perf_counter()-started:.1f} seconds)")
    print("LTspice: open best_filter.cir and run. The plot file selects V(sum_out).")


if __name__ == "__main__":
    main()
