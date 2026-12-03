import argparse
import csv
import json
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np
import simulate_filters as circuit

NAMES = circuit.WOOFER + circuit.MIDRANGE + circuit.TWEETER
POLARITIES = ((1, 1, 1), (1, -1, 1), (1, 1, -1), (1, -1, -1))


def frequency_grid(fmin, fmax, points_per_decade):
    count = int(np.floor(np.log10(fmax/fmin)*points_per_decade))
    frequencies = fmin*10**(np.arange(count+1)/points_per_decade)
    targets = [f for f in (400., 3000.) if fmin <= f <= fmax]
    return np.unique(np.concatenate((frequencies, [fmax], targets)))


def make_domains(catalogue, saved, radius, include_zero):
    domains = []
    for name in NAMES:
        values = np.array(sorted(set(catalogue[name[0]])), dtype=float)
        if not len(values) or np.any(~np.isfinite(values)) or np.any(values <= 0):
            raise ValueError(f'Catalogue {name[0]} values must be finite and positive.')
        original = saved['best_components_si'][name]
        matches = np.flatnonzero(np.isclose(values, original, rtol=1e-10, atol=0))
        if not len(matches):
            raise ValueError(f'Saved {name} is absent from the current catalogue.')
        index = int(matches[0])
        if radius is not None:
            values = values[max(0, index-radius):index+radius+1]
        domains.append(values)
    resistors = sorted(set(catalogue['R']))
    if include_zero:
        resistors = sorted(set(resistors+[0.]))
    if not resistors or any(not np.isfinite(r) or r < 0 for r in resistors):
        raise ValueError('Catalogue resistors must be finite and nonnegative.')
    domains += [np.array(resistors), np.arange(len(POLARITIES))]
    return domains


def saved_indices(saved, domains):
    polarity = tuple(saved['polarity_woofer_midrange_tweeter'])
    if polarity[0] == -1:
        polarity = tuple(-p for p in polarity)
    values = [saved['best_components_si'][name] for name in NAMES]
    values += [saved['best_midrange_series_resistor_ohm'], POLARITIES.index(polarity)]
    result = []
    for value, domain in zip(values, domains):
        matches = np.flatnonzero(np.isclose(domain, value, rtol=1e-10, atol=0))
        if not len(matches):
            raise ValueError('Saved resistor is absent from catalogue; use --include-zero-resistor if needed.')
        result.append(int(matches[0]))
    return np.array(result, dtype=int)


class Evaluator:
    def __init__(self, frequencies, domains, coil_resistance):
        self.frequencies = frequencies
        self.domains = domains
        self.coil_resistance = coil_resistance
        self.s = 2j*np.pi*frequencies
        self.loads = circuit.speaker_loads(self.s, coil_resistance)
        self.checked = 0

    def voltages(self, rows):
        rows = np.atleast_2d(rows)
        parts = {name: self.domains[i][rows[:, i], None] for i, name in enumerate(NAMES)}
        resistor = self.domains[-2][rows[:, -2], None]
        signs = np.array(POLARITIES)[rows[:, -1]]
        low = signs[:, 0, None]*circuit.low_pass_voltage(
            self.s, parts, self.loads[0], self.coil_resistance)
        mid = signs[:, 1, None]*circuit.band_pass_voltage(
            self.s, parts, self.loads[1], self.coil_resistance, resistor)
        high = signs[:, 2, None]*circuit.high_pass_voltage(
            self.s, parts, self.loads[2], self.coil_resistance)
        return low, mid, high

    def scores(self, rows):
        low, mid, high = self.voltages(rows)
        levels = circuit.db(low+mid+high)
        if not np.isfinite(levels).all():
            raise ValueError('Nonfinite circuit response.')
        self.checked += len(levels)
        return list(zip(np.ptp(levels, axis=1).tolist(), np.std(levels, axis=1).tolist()))


def neighbours(row, domains, rng):
    """Try every allowed value of one component, keeping the others fixed."""
    rows = []
    for column, domain in enumerate(domains):
        for value in range(len(domain)):
            if value != row[column]:
                candidate = row.copy()
                candidate[column] = value
                rows.append(candidate)
    rng.shuffle(rows)
    return rows


def search(evaluator, seed, budget, batch_size, rng, archive, keep=32):
    domains = evaluator.domains
    current = seed.copy()
    current_score = evaluator.scores([current])[0]
    archive[tuple(current)] = current_score
    best = current.copy()
    best_score = current_score
    started = perf_counter()
    next_report = 0

    while evaluator.checked < budget:
        candidates = neighbours(current, domains, rng)
        improved = False
        for offset in range(0, len(candidates), batch_size):
            remaining = budget-evaluator.checked
            if remaining <= 0:
                break
            batch = candidates[offset:offset+min(batch_size, remaining)]
            scores = evaluator.scores(batch)
            for candidate, score in zip(batch, scores):
                archive[tuple(candidate)] = score
                if score < current_score:
                    current, current_score = candidate.copy(), score
                    improved = True
                if score < best_score:
                    best, best_score = candidate.copy(), score
            # Keep memory bounded; retain the best distinct sampled circuits.
            archive = dict(sorted(archive.items(), key=lambda item: item[1])[:keep])
        if evaluator.checked >= next_report:
            print(f'Checked {evaluator.checked:,}; best sampled ripple {best_score[0]:.6f} dB; '
                  f'{perf_counter()-started:.1f} seconds', flush=True)
            next_report = evaluator.checked+5000
        if improved:
            continue

        # At a single-component local minimum: test a batch of larger moves.
        remaining = budget-evaluator.checked
        if remaining <= 0:
            break
        mutations = []
        for _ in range(min(batch_size, remaining)):
            if rng.random() < .20:
                candidate = np.array([rng.integers(len(d)) for d in domains])
            else:
                candidate = best.copy()
                columns = rng.choice(len(domains), size=int(rng.integers(2, 7)), replace=False)
                for column in columns:
                    candidate[column] = rng.integers(len(domains[column]))
            mutations.append(candidate)
        scores = evaluator.scores(mutations)
        # Allow a worse restart so the following local pass explores elsewhere.
        index = min(range(len(scores)), key=lambda i: scores[i])
        current, current_score = mutations[index].copy(), scores[index]
        for candidate, score in zip(mutations, scores):
            archive[tuple(candidate)] = score
            if score < best_score:
                best, best_score = candidate.copy(), score
        archive = dict(sorted(archive.items(), key=lambda item: item[1])[:keep])
    return best, best_score, archive


def save_result(row, score, evaluator, args, saved, original_score, coarse_count):
    domains = evaluator.domains
    parts = {name: float(domains[i][row[i]]) for i, name in enumerate(NAMES)}
    Rmid = float(domains[-2][row[-2]])
    polarity = list(POLARITIES[row[-1]])
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output/'best_components.csv').open('w', newline='', encoding='utf-8') as file:
        writer = csv.writer(file)
        writer.writerow(['component', 'value', 'unit'])
        for name, value in parts.items():
            writer.writerow([name, value, 'H' if name.startswith('L') else 'F'])
        writer.writerow(['Rmid', Rmid, 'ohm'])
    low, mid, high = [v[0] for v in evaluator.voltages([row])]
    headers, columns = ['frequency_hz'], [evaluator.frequencies]
    for name, voltage in zip(('woofer','midrange','tweeter','sum'), (low,mid,high,low+mid+high)):
        headers += [name+'_real_v',name+'_imag_v',name+'_db',name+'_phase_deg']
        columns += [voltage.real,voltage.imag,circuit.db(voltage),np.angle(voltage,deg=True)]
    np.savetxt(args.output/'response.csv', np.column_stack(columns), delimiter=',',
               header=','.join(headers), comments='')
    report = {
        'filter_orders': {'woofer':4,'midrange':8,'tweeter':4},
        'component_workbook':str(args.components.resolve()),
        'frequency_range_hz':[args.fmin,args.fmax],
        'points_per_decade':args.final_points_per_decade,
        'polarity_woofer_midrange_tweeter':polarity,
        'best_midrange_series_resistor_ohm':Rmid,
        'series_resistance_each_inductor_ohm':args.coil_resistance,
        'best_components_si':parts,
        'best_peak_to_peak_db':score[0],
        'best_rms_about_mean_db':score[1],
        'saved_starting_design_ripple_db_on_final_grid':original_score[0],
        'coarse_candidate_evaluations':coarse_count,
        'dense_candidate_evaluations':evaluator.checked,
        'random_seed':args.seed,
        'catalogue_radius':args.radius,
        'example_design_q':None,
        'q_note':'Components are varied independently; there is no single generating Q per fourth-order block.',
        'search':'Independent catalogue components, Rmid and relative source polarities; local improvement plus random multicomponent restarts.',
        'limitation':'Finite heuristic search on sampled frequency grids, not every combination or a guaranteed global optimum. Crossover frequencies are not constrained; inspect individual branches. Electrical sum only.',
        'starting_result':str(args.start.resolve()),
    }
    (args.output/'summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    # Reuse the already verified LTspice exporter with the actual winning values.
    export_args = SimpleNamespace(polarity=polarity,mid_resistor=Rmid,
        coil_resistance=args.coil_resistance,points_per_decade=args.final_points_per_decade,
        fmin=args.fmin,fmax=args.fmax)
    circuit.save_netlist(args.output/'best_filter.cir',parts,export_args)
    print(f'\nFinal dense-grid ripple: {score[0]:.6f} dB (starting design: {original_score[0]:.6f} dB)')
    print('Polarity W/M/T:',polarity)
    print(f'Rmid = {Rmid:g} ohm')
    for name,value in parts.items():
        factor,unit=(1000,'mH') if name.startswith('L') else (1e6,'uF')
        print(f'{name} = {value*factor:g} {unit}')
    print('Saved:',args.output.resolve())
    print('LTspice: open best_filter.cir, run, and plot V(sum_out).')


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--components',type=Path,default=here/'list_of_components.xlsx')
    parser.add_argument('--start',type=Path,default=here/'results_fourth_order'/'summary.json')
    parser.add_argument('--output',type=Path,default=here/'results_fourth_order_extended')
    parser.add_argument('--evaluations',type=int,default=80000,help='Coarse search budget; larger means a longer search.')
    parser.add_argument('--points-per-decade',type=int,default=200,help='Frequency density during exploration.')
    parser.add_argument('--final-points-per-decade',type=int,default=1000,help='Density used to choose and save the winner.')
    parser.add_argument('--finalists',type=int,default=8,help='Number of coarse finalists to polish on the dense grid.')
    parser.add_argument('--radius',type=int,default=None,help='Optional maximum catalogue steps from saved LC values; default uses all values.')
    parser.add_argument('--include-zero-resistor',action='store_true',help='Also allow a wire instead of Rmid.')
    parser.add_argument('--seed',type=int,default=42,help='Use another integer for a different random exploration.')
    parser.add_argument('--batch-size',type=int,default=64)
    args = parser.parse_args()
    for name in ('evaluations','points_per_decade','final_points_per_decade','finalists','batch_size'):
        if getattr(args,name)<1:
            parser.error(f'{name} must be positive.')
    if args.radius is not None and args.radius<0:
        parser.error('radius must be nonnegative.')
    saved=json.loads(args.start.read_text(encoding='utf-8'))
    if saved.get('filter_orders') != {'woofer':4,'midrange':8,'tweeter':4}:
        parser.error('Starting summary must describe the fourth-order LP/HP and eighth-order BP.')
    args.fmin,args.fmax=saved['frequency_range_hz']
    args.coil_resistance=saved['series_resistance_each_inductor_ohm']
    if not (0<args.fmin<args.fmax and np.isfinite([args.fmin,args.fmax,args.coil_resistance]).all() and args.coil_resistance>=0):
        parser.error('Invalid saved frequency range or coil resistance.')
    catalogue=circuit.read_components(args.components)
    domains=make_domains(catalogue,saved,args.radius,args.include_zero_resistor)
    seed=saved_indices(saved,domains)
    total=1
    for domain in domains:
        total *= len(domain)
    print(f'Allowed circuits: {total:,}. This samples that space; it does not enumerate it.')
    print('Zobel/speaker models are fixed. All 16 filter components, Rmid and relative polarities can vary.')
    print('No single design Q is assigned, and crossover frequencies are not constrained.',flush=True)
    rng=np.random.default_rng(args.seed)
    coarse=Evaluator(frequency_grid(args.fmin,args.fmax,args.points_per_decade),domains,args.coil_resistance)
    _,_,archive=search(coarse,seed,args.evaluations,args.batch_size,rng,{},keep=max(32,args.finalists))

    # A coarse grid can miss narrow peaks. Recheck the finalists densely,
    # ALWAYS including the original saved design so the reported sampled
    # winner cannot be worse than that design on the final frequency grid.
    dense=Evaluator(frequency_grid(args.fmin,args.fmax,args.final_points_per_decade),domains,args.coil_resistance)
    original_score=dense.scores([seed])[0]
    finalists=[seed]+[np.array(row) for row,_ in sorted(archive.items(),key=lambda item:item[1])[:args.finalists]]
    best=seed.copy()
    best_score=original_score
    for number,row in enumerate(finalists,1):
        score=dense.scores([row])[0]
        # Polish each finalist with at most three complete single-component
        # passes on the dense grid. All final rankings use that grid.
        for _ in range(3):
            candidates=neighbours(row,domains,rng)
            improved=False
            for offset in range(0,len(candidates),args.batch_size):
                batch=candidates[offset:offset+args.batch_size]
                for candidate,candidate_score in zip(batch,dense.scores(batch)):
                    if candidate_score<score:
                        row,score=candidate.copy(),candidate_score
                        improved=True
            if not improved:
                break
        if score<best_score:
            best,best_score=row.copy(),score
        print(f'Dense finalist {number}/{len(finalists)}; best ripple {best_score[0]:.6f} dB',flush=True)
    save_result(best,best_score,dense,args,saved,original_score,coarse.checked)


if __name__ == '__main__':
    main()
