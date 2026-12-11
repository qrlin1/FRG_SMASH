#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Calculate full net-baryon cumulants from cal_all_baryons_timeevol_CE_parallel.py.

Input per event/time:
    time  B_positive  B_antibaryon
Here B_positive and B_antibaryon are sums of baryon-number units, so nuclei
(if any) have already been weighted by A in the preceding counting script.

Usage (400 folders, full phase space):
    python calculate_cumulants_timeevol_fpl_CE_all_baryon_fixed.py \
        4.9 critical_only_nucleons_timeevol_CE_forest baryon

With momentum cut (requires the corresponding counting files):
    python calculate_cumulants_timeevol_fpl_CE_all_baryon_fixed.py \
        4.9 critical_only_nucleons_timeevol_CE_forest baryon --mode cut

Uses the SAME project's ../src/statistics.py and SAME 7 observable/error pairs
as the original script. The primary output has 15 whitespace-delimited columns:
    time C1 eC1 C2 eC2 C3 eC3 C4 eC4 sigma_M e_sigma_M
         skew_std e_skew_std kurt_var e_kurt_var
"""
import argparse
from collections import defaultdict
from pathlib import Path
import importlib.util
import sys
import numpy as np

TIME_STEPS = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0,
              9.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0,
              70.0, 80.0, 90.0, 100.0, 101.0]
RSPHERE = 5.89


def load_project_statistics():
    """Load project-local statistics.py, not Python's standard library module."""
    script_dir = Path(__file__).resolve().parent
    candidates = [Path.cwd().parent / 'src' / 'statistics.py',
                  script_dir.parent / 'src' / 'statistics.py']
    for path in candidates:
        if path.is_file():
            spec = importlib.util.spec_from_file_location('smash_project_statistics', str(path))
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            if not hasattr(module, 'STATISTICAL_ANALYSIS'):
                raise ImportError('{} has no STATISTICAL_ANALYSIS'.format(path))
            print('Using statistics module:', path)
            return module.STATISTICAL_ANALYSIS()
    raise FileNotFoundError('Cannot find project statistics.py in ../src. '
                            'Please run from the original analysis directory, '
                            'or place this script beside the old one.')


def read_counts_file(path, folder_idx, values_by_time):
    """Read all rows once and keep event identities to check consistent samples."""
    event_id = None
    n_rows = 0
    seen = set()
    with path.open('r') as f:
        for line_no, raw in enumerate(f, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith('#'):
                parts = line.split()
                if len(parts) >= 3 and parts[0] == '#' and parts[1] == 'event':
                    # Header may be '# event 1 in' or '# event 1 ... in'.
                    if 'in' in parts[3:] and 'out' not in parts[3:]:
                        try:
                            event_id = int(parts[2])
                        except ValueError:
                            event_id = None
                    else:
                        event_id = None
                continue
            if event_id is None:
                raise ValueError('{}:{}: data row without an active "# event ... in" header'.format(path, line_no))
            fields = line.split()
            if len(fields) != 3:
                raise ValueError('{}:{}: expected 3 columns: time B_positive B_antibaryon; got {}'.format(
                    path, line_no, len(fields)))
            try:
                t = round(float(fields[0]), 6)
                bplus = int(fields[1])
                bminus = int(fields[2])
            except ValueError as exc:
                raise ValueError('{}:{}: invalid number: {}'.format(path, line_no, exc))
            if t not in values_by_time:
                # The user chooses the existing predefined snapshot times.
                continue
            if bplus < 0 or bminus < 0:
                raise ValueError('{}:{}: negative baryon/antibaryon count'.format(path, line_no))
            event_key = (folder_idx, event_id)
            if event_key in values_by_time[t]:
                raise ValueError('{}:{}: duplicate event/time {}'.format(path, line_no, (event_id, t)))
            # Net baryon charge is B - anti-B, NOT a sum of separately computed cumulants.
            values_by_time[t][event_key] = bplus - bminus
            seen.add(event_key)
            n_rows += 1
    return len(seen), n_rows


def calculate_cumulants(sample, analyzer):
    """Preserve the exact estimators and error routines used by the old script."""
    value = [analyzer.cumulant_1(sample), analyzer.cumulant_2(sample),
             analyzer.cumulant_3(sample), analyzer.cumulant_4(sample),
             analyzer.sigma_M(sample), analyzer.skew_std(sample),
             analyzer.kurt_var(sample)]
    error = [analyzer.error_c1(sample), analyzer.error_c2(sample),
             analyzer.error_c3(sample), analyzer.error_c4(sample),
             analyzer.error_sigma_M(sample), analyzer.error_skew_std(sample),
             analyzer.error_kurt_var(sample)]
    return value, error


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('sqrts', help='collision energy, e.g. 4.9')
    parser.add_argument('system', help='system folder, e.g. critical_only_nucleons_timeevol_CE_forest')
    parser.add_argument('particle', nargs='?', default='baryon', choices=['baryon'],
                        help='for compatibility with old command; only baryon is supported')
    parser.add_argument('--nfolder', type=int, default=400, help='folders to combine, numbered 1..N')
    parser.add_argument('--root', default='/lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan')
    parser.add_argument('--outdir', default='./results_cumulants_d')
    parser.add_argument('--mode', choices=['full', 'cut'], default='full', help='input full phase space or momentum-cut')
    parser.add_argument('--input-name', default=None, help='override file basename if needed')
    args = parser.parse_args()
    if args.nfolder <= 0:
        parser.error('--nfolder must be positive')

    filename = args.input_name or ('particle_lists_test_all_baryons.oscar' if args.mode == 'full'
                                   else 'particle_lists_test_all_baryons_momcut.oscar')
    values_by_time = {t: {} for t in TIME_STEPS}
    missing = []
    loaded_files = 0
    events_per_file = 0
    for folder_idx in range(1, args.nfolder + 1):
        path = Path(args.root) / args.sqrts / str(folder_idx) / args.system / filename
        if not path.is_file():
            missing.append(folder_idx)
            continue
        nevents, nrows = read_counts_file(path, folder_idx, values_by_time)
        loaded_files += 1
        events_per_file += nevents
        print('folder {:>3}: {:>6} events, {:>7} rows'.format(folder_idx, nevents, nrows))
    if not loaded_files:
        raise FileNotFoundError('No counting files found; checked {}/<1..{}>/{}/{}'.format(
            Path(args.root) / args.sqrts, args.nfolder, args.system, filename))
    print('Loaded {}/{} files, {} events; missing folders: {}'.format(
        loaded_files, args.nfolder, events_per_file, len(missing)))
    if missing:
        print('First missing folder IDs:', missing[:30])

    present_times = [t for t in TIME_STEPS if values_by_time[t]]
    if not present_times:
        raise ValueError('No rows at expected time steps. Check time labels and input data.')
    # If the same event set is not present at each time, a spurious variation in C2/C4
    # can arise purely from missing data. Use a common set of complete events instead.
    common_events = set(values_by_time[present_times[0]])
    for t in present_times[1:]:
        common_events.intersection_update(values_by_time[t])
    if not common_events:
        raise ValueError('No events have ALL available snapshot times. Check incomplete files.')
    if any(len(values_by_time[t]) != len(common_events) for t in present_times):
        print('WARNING: unequal event coverage across times. Using the SAME {} complete events at every time.'.format(
            len(common_events)))
    print('Common events at all available times:', len(common_events))
    if len(common_events) < 10:
        print('WARNING: fewer than 10 complete events; cumulant estimates and errors may be unreliable.')
    if len(present_times) < len(TIME_STEPS):
        print('WARNING: time steps absent entirely:', [t for t in TIME_STEPS if t not in present_times])

    analyzer = load_project_statistics()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    base = 's-{}_{}_R-{}fm_{}'.format(args.sqrts, args.system, RSPHERE,
                                   'fullphase' if args.mode == 'full' else 'momcut')
    out_main = outdir / ('baryon_net_cumulants_' + base + '.dat')
    out_quick = outdir / ('baryon_C2_C4_ratio_' + base + '.dat')
    with out_main.open('w') as f, out_quick.open('w') as fq:
        f.write('# time C1 eC1 C2 eC2 C3 eC3 C4 eC4 sigma_M esigma_M skew_std eskew_std kurt_var ekurt_var\n')
        fq.write('# time C2 C4 C4_over_C2 N_events\n')
        for t in present_times:
            sample = np.array([values_by_time[t][key] for key in sorted(common_events)], dtype=float)
            cum, err = calculate_cumulants(sample, analyzer)
            items = [str(z) for pair in zip(cum, err) for z in pair]
            f.write('{}\t{}\n'.format(t, '\t'.join(items)))
            ratio = cum[3] / cum[1] if cum[1] != 0 else float('nan')
            fq.write('{}\t{}\t{}\t{}\t{}\n'.format(t, cum[1], cum[3], ratio, len(sample)))
            print('t={:>5g} fm/c  N={:>7}  C2={:.7g}  C4={:.7g}  C4/C2={:.7g}'.format(
                t, len(sample), cum[1], cum[3], ratio))
    # Deterministic consistency diagnostic: each event's full-space net B must be constant.
    if args.mode == 'full' and len(present_times) > 1:
        ref_t = present_times[0]
        bad = sum(any(values_by_time[t][key] != values_by_time[ref_t][key]
                      for t in present_times[1:]) for key in common_events)
        if bad:
            print('WARNING: {} events change total net baryon number across time. Check PDG classification, '
                  'missing particles, snapshot/event parsing, and SMASH input.'.format(bad))
        else:
            print('CHECK PASSED: full-phase-space net baryon number is constant per event.')
    print('Saved:', out_main)
    print('Saved:', out_quick)
    print('NOTE: ratio error is not included; C2, C4 errors come from ../src/statistics.py.')


if __name__ == '__main__':
    main()
