#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Count all baryon charge in SMASH OSCAR time snapshots, event by event.

Output for every event and time: time  B_positive  B_antibaryon
Net baryon number = B_positive - B_antibaryon.
Ordinary baryons (p, n, Delta, N*, Lambda, Sigma, Xi, Omega, ...) carry |B|=1;
nuclei (PDG 10LZZZAAAI) carry |B|=A. Mesons and leptons are ignored.

Usage:
    python cal_all_baryons_timeevol_GCE.py 4.9
    python cal_all_baryons_timeevol_GCE.py 4.9 --pmin 0.4 --pmax 2.0
    python cal_all_baryons_timeevol_GCE_parallel.py 4.9 --start 1 --end 100
    python cal_all_baryons_timeevol_GCE_parallel.py 4.9 --start 101 --end 200
    python cal_all_baryons_timeevol_GCE_parallel.py 4.9 --start 201 --end 300
    python cal_all_baryons_timeevol_GCE_parallel.py 4.9 --start 301 --end 400

The no-cut output is particle_lists_test_all_baryons.oscar;
with cuts it is particle_lists_test_all_baryons_momcut.oscar.
"""
import argparse
from collections import defaultdict, Counter
from pathlib import Path


def baryon_number(pdg):
    """Baryon charge for standard SMASH/PDG hadrons and (hyper)nuclei."""
    code = abs(int(pdg))
    if code >= 1_000_000_000:
        # Nuclear PDG format: +/- 10LZZZAAAI, with A in the 3 digits before I.
        if code // 100_000_000 == 10:
            A = (code // 10) % 1000
            if A > 0:
                return A if pdg > 0 else -A
        return 0
    # Ordinary baryon and excited baryon PDG codes contain q1,q2,q3
    # in the hundreds, tens, and units of code // 10.
    # For example: p=2212, Delta++=2224, N(1440)=12212,
    # and SMASH's N(2220)=19922119 all pass this check.
    if code < 1000 or code >= 100_000_000:
        return 0
    q3 = (code // 10) % 10
    q2 = (code // 100) % 10
    q1 = (code // 1000) % 10
    if all(1 <= q <= 6 for q in (q1, q2, q3)):
        return 1 if pdg > 0 else -1
    return 0


def analyze_particle_data_by_event(input_file, output_file, pmin=None, pmax=None):
    """Keep original event/time structure, replacing four-species counts by total B."""
    stats = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    event_headers = []
    pdg_seen = Counter()
    current_event = None

    try:
        with open(input_file, 'r') as f:
            for raw in f:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith('#'):
                    parts = line.split()
                    if len(parts) >= 3 and parts[0] == '#' and parts[1] == 'event':
                        try:
                            current_event = int(parts[2])
                        except ValueError:
                            current_event = None
                        # Original script writes only 'in' event records.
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
                counts = stats[current_event][t]  # create time entry even if no baryons
                B = baryon_number(pdg)
                if B == 0:
                    continue
                if pmin is not None or pmax is not None:
                    p2 = px * px + py * py + pz * pz  # TOTAL momentum, NOT pT
                    if pmin is not None and p2 <= pmin * pmin:
                        continue
                    if pmax is not None and p2 >= pmax * pmax:
                        continue
                if B > 0:
                    counts[0] += B
                else:
                    counts[1] -= B
                pdg_seen[pdg] += 1
    except FileNotFoundError:
        print('Missing:', input_file)
        return False

    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open('w') as f:
        f.write('# columns: time B_positive B_antibaryon\n')
        for tag, line, event_id in event_headers:
            f.write(line + '\n')
            if tag == 'in' and event_id is not None:
                for time, (Bplus, Bminus) in sorted(stats[event_id].items()):
                    f.write('{:g} {} {}\n'.format(time, Bplus, Bminus))
    print('Saved:', output_file, '| events:', len(stats),
          '| baryon species:', len(pdg_seen))
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sqrts', help='e.g. 4.9')
    parser.add_argument('--nfolders', type=int, default=100,
                        help='legacy option: end folder if --end omitted (default 100)')
    parser.add_argument('--start', type=int, default=1,
                        help='starting folder index, inclusive (default 1)')
    parser.add_argument('--end', type=int, default=None,
                        help='ending folder index, inclusive (default --nfolders)')
    parser.add_argument('--root', default='../../../CriticalFluctuations_frg/energyscan')
    parser.add_argument('--system', default='critical_only_nucleons_timeevol_GCE_forest')
    parser.add_argument('--pmin', type=float, default=None, help='lower total momentum cut (GeV/c)')
    parser.add_argument('--pmax', type=float, default=None, help='upper total momentum cut (GeV/c)')
    args = parser.parse_args()
    if args.pmin is not None and args.pmax is not None and args.pmin >= args.pmax:
        parser.error('--pmin must be smaller than --pmax')
    end_folder = args.end if args.end is not None else args.nfolders
    if args.start < 1 or end_folder < args.start:
        parser.error('require 1 <= --start <= --end')
    cut = args.pmin is not None or args.pmax is not None
    out_name = ('particle_lists_test_all_baryons_momcut.oscar' if cut
                else 'particle_lists_test_all_baryons.oscar')
    print('Processing folders {} through {} (inclusive)'.format(args.start, end_folder))
    for file_num in range(args.start, end_folder + 1):
        folder = Path(args.root) / args.sqrts / str(file_num) / args.system
        analyze_particle_data_by_event(folder / 'particle_lists.oscar', folder / out_name,
                                       args.pmin, args.pmax)


if __name__ == '__main__':
    main()
