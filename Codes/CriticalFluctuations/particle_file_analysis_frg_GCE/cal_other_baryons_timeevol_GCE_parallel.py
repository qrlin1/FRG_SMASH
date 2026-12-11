#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Count baryon charge of all baryonic species EXCEPT p, pbar, n, nbar.

Each row: time  B_other_positive  B_other_antibaryon
Net other-baryon charge = B_other_positive - B_other_antibaryon.
Includes baryon resonances, hyperons, their antiparticles, and (hyper)nuclei
(if present, weighted by their baryon charge A). Not a conserved quantity.

Run four separate jobs, e.g.:
    python cal_other_baryons_timeevol_GCE_parallel.py 4.9 --start 1 --end 100
    python cal_other_baryons_timeevol_GCE_parallel.py 4.9 --start 101 --end 200
    python cal_other_baryons_timeevol_GCE_parallel.py 4.9 --start 201 --end 300
    python cal_other_baryons_timeevol_GCE_parallel.py 4.9 --start 301 --end 400
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

EXCLUDED_PDG = {2212, -2212, 2112, -2112}


def baryon_number(pdg):
    """Baryon charge for standard SMASH/PDG hadrons and (hyper)nuclei."""
    code = abs(int(pdg))
    if code >= 1_000_000_000:
        # PDG nuclear code +/- 10LZZZAAAI: A is the three-digit mass number.
        if code // 100_000_000 == 10:
            A = (code // 10) % 1000
            if A > 0:
                return A if pdg > 0 else -A
        return 0
    if code < 1000 or code >= 100_000_000:
        return 0
    q3 = (code // 10) % 10
    q2 = (code // 100) % 10
    q1 = (code // 1000) % 10
    if all(1 <= q <= 6 for q in (q1, q2, q3)):
        return 1 if pdg > 0 else -1
    return 0


def analyze_particle_data_by_event(input_file, output_file, pmin=None, pmax=None):
    """Keep original OSCAR event/time layout and count only other baryons."""
    stats = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    event_headers = []
    species_seen = Counter()
    current_event = None

    try:
        with open(input_file, 'r') as f:
            for raw in f:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith('#'):
                    parts = line.split()
                    if len(parts) >= 3 and parts[:2] == ['#', 'event']:
                        try:
                            current_event = int(parts[2])
                        except ValueError:
                            current_event = None
                        if len(parts) >= 6 and parts[5] == 'in':
                            event_headers.append(('in', line, current_event))
                        elif len(parts) >= 6 and parts[5] == 'out':
                            pass
                        else:
                            event_headers.append(('header', line, None))
                    else:
                        event_headers.append(('header', line, None))
                    continue
                if current_event is None:
                    continue
                parts = line.split()
                if len(parts) < 10:
                    continue
                try:
                    t = float(parts[0])
                    pdg = int(parts[9])
                    px, py, pz = map(float, (parts[6], parts[7], parts[8]))
                except ValueError:
                    continue

                # Create an event/time row even when no selected baryons are present.
                counts = stats[current_event][t]
                if pdg in EXCLUDED_PDG:
                    continue
                B = baryon_number(pdg)
                if B == 0:
                    continue
                if pmin is not None or pmax is not None:
                    p2 = px * px + py * py + pz * pz  # total momentum, not pT
                    if pmin is not None and p2 <= pmin * pmin:
                        continue
                    if pmax is not None and p2 >= pmax * pmax:
                        continue
                if B > 0:
                    counts[0] += B
                else:
                    counts[1] -= B
                species_seen[pdg] += 1
    except FileNotFoundError:
        print('Missing:', input_file)
        return False

    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open('w') as f:
        f.write('# columns: time B_other_positive B_other_antibaryon\n')
        for tag, line, event_id in event_headers:
            f.write(line + '\n')
            if tag == 'in' and event_id is not None:
                for time, (bplus, bminus) in sorted(stats[event_id].items()):
                    f.write('{:g} {} {}\n'.format(time, bplus, bminus))
    print('Saved:', output_file, '| events:', len(stats),
          '| selected PDG species:', len(species_seen))
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sqrts', help='collision energy, e.g. 4.9')
    parser.add_argument('--start', type=int, default=1)
    parser.add_argument('--end', type=int, default=100)
    parser.add_argument('--root', default='../../../CriticalFluctuations_frg/energyscan')
    parser.add_argument('--system', default='critical_only_nucleons_timeevol_GCE_forest')
    parser.add_argument('--pmin', type=float, default=None, help='total momentum lower cut (GeV/c)')
    parser.add_argument('--pmax', type=float, default=None, help='total momentum upper cut (GeV/c)')
    args = parser.parse_args()
    if args.start < 1 or args.end < args.start:
        parser.error('require 1 <= --start <= --end')
    if args.pmin is not None and args.pmax is not None and args.pmin >= args.pmax:
        parser.error('--pmin must be smaller than --pmax')
    has_cut = args.pmin is not None or args.pmax is not None
    out_name = ('particle_lists_test_other_baryons_momcut.oscar' if has_cut
                else 'particle_lists_test_other_baryons.oscar')
    print('Processing folders {} through {}'.format(args.start, args.end))
    for number in range(args.start, args.end + 1):
        folder = Path(args.root) / args.sqrts / str(number) / args.system
        analyze_particle_data_by_event(folder / 'particle_lists.oscar', folder / out_name,
                                       args.pmin, args.pmax)


if __name__ == '__main__':
    main()
