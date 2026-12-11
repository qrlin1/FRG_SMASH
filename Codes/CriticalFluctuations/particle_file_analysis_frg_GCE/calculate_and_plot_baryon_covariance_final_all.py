#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compute C2, C4 of net protons, net nucleons and baryon sectors from COUNTED OSCAR files.

No raw particle_lists.oscar rereading or SMASH rerun is required.
Works with the previous counting scripts:
  p+n:    particle_lists_test_full_pn.oscar (8 columns) OR
          particle_lists_test_pn.oscar (5 columns, when generated without cuts)
  other:  particle_lists_test_other_baryons.oscar (3 columns)
  all:    particle_lists_test_all_baryons.oscar (3 columns)

Definitions for each event i at time t:
  X_i = Np + Nn - Npbar - Nnbar
  P_i = Np - Npbar  (net proton, a subset of X; NOT an extra term in X+Y)
  Y_i = B_other_positive - B_other_antibaryon
  B_i = B_all_positive - B_all_antibaryon
  Cov(X,Y) = <(X-<X>)(Y-<Y>)>    [divide by N, as in C2]
  C2(B) = C2(X) + C2(Y) + 2*Cov(X,Y)
  C4(B) = C4(X) + C4(Y) + 4*kappa31 + 6*kappa22 + 4*kappa13

Here C4(Z) = <(Z-<Z>)^4> - 3*<(Z-<Z>)^2>^2, and
  kappa31 = <x^3 y> - 3*<x^2>*<xy>
  kappa22 = <x^2 y^2> - <x^2>*<y^2> - 2*<xy>^2
  kappa13 = <x y^3> - 3*<y^2>*<xy>
where x=X-<X> and y=Y-<Y>. All moments use 1/N.

The script preserves the original C2/C4 columns and decomposition checks,
appends net-proton C2/C4 columns, and creates a net-proton comparison plot.
This is FULL PHASE SPACE provided that the input counting files were generated
without any kinematic cuts. The script itself does not apply acceptance cuts.
t=40 fm/c does not necessarily mean that all resonances have decayed.

Usage:
  python calculate_and_plot_baryon_covariance.py 4.9 --nfolder 400

If necessary specify:
  --pn-file particle_lists_test_full_pn.oscar
  --root /lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan
  --system critical_only_nucleons_timeevol_GCE_forest
  --outdir results_covariance

Requires: Python >=3.7, numpy, matplotlib.
"""
import argparse
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')  # works on remote servers without a display
import matplotlib.pyplot as plt

TIMES = (0., 0.5, 1., 2., 3., 4., 5., 6., 7., 8., 9., 10., 15., 20., 30., 40.)
PN_AUTO_NAMES = ('particle_lists_test_full_pn.oscar', 'particle_lists_test_pn.oscar')


def read_counts_file(path, kind):
    """Return mapping (event_id, time) -> signed baryon charge.

    For kind='pn', return (net nucleons, net protons) from the SAME count row.

    The event header may be '# event 1 in' or '# event 1 ... ... in'.
    'out' event headers deactivate the current event.
    """
    result = {}
    event_id = None
    with path.open('r') as handle:
        for number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith('#'):
                tokens = line.split()
                if len(tokens) >= 3 and tokens[:2] == ['#', 'event']:
                    labels = tokens[3:]
                    if 'in' in labels and 'out' not in labels:
                        try:
                            event_id = int(tokens[2])
                        except ValueError:
                            raise ValueError('{}:{}: invalid event number'.format(path, number))
                    else:
                        event_id = None
                continue
            if event_id is None:
                raise ValueError('{}:{}: counts without preceding "# event ... in"'.format(path, number))
            fields = line.split()
            try:
                t = round(float(fields[0]), 6)
                if t not in TIMES:
                    continue
                if kind == 'pn':
                    if len(fields) < 5:
                        raise ValueError('expected: time p pbar n nbar [...optional columns]')
                    p, pbar, n, nbar = [int(v) for v in fields[1:5]]
                    if min(p, pbar, n, nbar) < 0:
                        raise ValueError('negative particle count')
                    net_nucleons = p + n - pbar - nbar
                    net_protons = p - pbar
                    if len(fields) >= 8 and int(fields[7]) != net_nucleons:
                        raise ValueError('stored net nucleon != p+n-pbar-nbar')
                    value = (net_nucleons, net_protons)
                else:
                    if len(fields) != 3:
                        raise ValueError('expected: time B_positive B_antibaryon')
                    bplus, bminus = int(fields[1]), int(fields[2])
                    if bplus < 0 or bminus < 0:
                        raise ValueError('negative positive/antibaryon count')
                    value = bplus - bminus
            except (ValueError, IndexError) as exc:
                raise ValueError('{}:{}: {}'.format(path, number, exc))
            key = (event_id, t)
            if key in result:
                raise ValueError('{}:{}: duplicate event {} at t={}'.format(path, number, event_id, t))
            result[key] = value
    return result


def variance(x):
    """Second cumulant: population variance with 1/N normalization."""
    return float(np.mean((x - np.mean(x)) ** 2))


def analyze(args):
    # Store per-time event values, with folder id included to avoid repeated event IDs.
    values = {kind: defaultdict(dict) for kind in ('pn', 'other', 'all')}
    missing = defaultdict(list)
    folders_used = []
    counts_rows = defaultdict(int)

    for folder in range(args.start, args.nfolder + 1):
        base = Path(args.root) / args.sqrts / str(folder) / args.system
        if args.pn_file is None:
            pn_path = next((base / name for name in PN_AUTO_NAMES
                            if (base / name).is_file()), base / PN_AUTO_NAMES[0])
        else:
            pn_path = base / args.pn_file
        paths = {
            'pn': pn_path,
            'other': base / args.other_file,
            'all': base / args.all_file,
        }
        absent = [kind for kind, path in paths.items() if not path.is_file()]
        if absent:
            for kind in absent:
                missing[kind].append(folder)
            continue

        per_kind = {kind: read_counts_file(path, kind) for kind, path in paths.items()}
        folders_used.append(folder)
        for kind, rows in per_kind.items():
            counts_rows[kind] += len(rows)
            for (event, t), value in rows.items():
                values[kind][t][(folder, event)] = value
        if len(folders_used) % 25 == 0:
            print('Read {} complete folders (last folder {})'.format(len(folders_used), folder), flush=True)

    print('\nFolders containing all three files: {} / {}'.format(len(folders_used), args.nfolder - args.start + 1))
    for kind in ('pn', 'other', 'all'):
        print('  {}: {} input rows; {} missing folders'.format(kind, counts_rows[kind], len(missing[kind])))
        if missing[kind]:
            print('    first missing folder indices: {}'.format(missing[kind][:15]))
    if not folders_used:
        raise RuntimeError('No folders contain all 3 count files. Confirm --root, --system and file names.')
    if len(folders_used) < args.nfolder - args.start + 1:
        print('WARNING: Only folders containing ALL THREE files are included.')

    present_times = []
    for t in TIMES:
        if all(values[kind][t] for kind in ('pn', 'other', 'all')):
            present_times.append(t)
    if not present_times:
        raise RuntimeError('No overlapping time snapshots across the three datasets.')
    missing_times = [t for t in TIMES if t not in present_times]
    if missing_times:
        print('WARNING: time steps without overlapping data:', missing_times)

    # Exactly the same (folder,event) pairs at every time AND in all three datasets.
    keys = None
    for t in present_times:
        common_t = (set(values['pn'][t]) & set(values['other'][t]) & set(values['all'][t]))
        keys = common_t if keys is None else keys & common_t
    if not keys:
        raise RuntimeError('No complete event sample shared by every time and every species group.')
    event_keys = sorted(keys)
    n = len(event_keys)
    print('Using exactly {} matched events at {} times'.format(n, len(present_times)))
    if n < 20:
        print('WARNING: very few events; statistics may be unstable.')
    for t in present_times:
        sizes = tuple(len(values[kind][t]) for kind in ('pn', 'other', 'all'))
        if any(size != n for size in sizes):
            print('NOTE: time {} had {} raw samples; restricted to {} common events'.format(t, sizes, n))
            break

    # Validate the group-by-group accounting and eventwise conservation.
    # Keep ONLY the baseline total-baryon array, not all time arrays: this
    # significantly reduces peak RAM relative to retaining 3 arrays/time.
    failures = []
    conservation_fails = []
    baseline = None

    # Preserve the original C2/C4 .dat columns; append net-proton columns.
    c2_rows = []
    c4_rows = []
    for t in present_times:
        x = np.asarray([values['pn'][t][key][0] for key in event_keys], dtype=np.float64)
        proton = np.asarray([values['pn'][t][key][1] for key in event_keys], dtype=np.float64)
        y = np.asarray([values['other'][t][key] for key in event_keys], dtype=np.float64)
        b = np.asarray([values['all'][t][key] for key in event_keys], dtype=np.float64)
        invalid = np.flatnonzero(x + y != b)
        if invalid.size:
            for idx in invalid[:3]:
                failures.append((t, event_keys[int(idx)], x[idx], y[idx], b[idx]))
            break
        if baseline is None:
            baseline = b.copy()
        nonconserved = np.flatnonzero(b != baseline)
        if nonconserved.size:
            conservation_fails.append((t, int(nonconserved.size), event_keys[int(nonconserved[0])]))

        # All input arrays correspond to the EXACT same events at this time.
        cx = x - x.mean()
        cp = proton - proton.mean()
        cy = y - y.mean()
        cb = b - b.mean()
        m20 = float(np.mean(cx ** 2))
        m02 = float(np.mean(cy ** 2))
        m11 = float(np.mean(cx * cy))
        mB2 = float(np.mean(cb ** 2))
        mP2 = float(np.mean(cp ** 2))
        se_c2_proton = (float(np.std(cp ** 2, ddof=1) / math.sqrt(n))
                        if n > 1 else float('nan'))
        cov_se = float(np.std(cx * cy, ddof=1) / math.sqrt(n)) if n > 1 else float('nan')
        rhs2 = m20 + m02 + 2.0 * m11
        residual2 = mB2 - rhs2
        rho = m11 / math.sqrt(m20 * m02) if m20 > 0 and m02 > 0 else float('nan')
        c2_rows.append([t, n, float(x.mean()), float(y.mean()), float(b.mean()),
                        m20, m02, mB2, m11, cov_se, 2 * m11,
                        rho, rhs2, residual2,
                        float(proton.mean()), mP2, se_c2_proton])

        # Fourth-order joint cumulants. Unlike C2, C4(X+Y) is NOT simply
        # C4(X) + C4(Y): the three mixed cumulants must be included.
        m40 = float(np.mean(cx ** 4))
        m04 = float(np.mean(cy ** 4))
        mB4 = float(np.mean(cb ** 4))
        mP4 = float(np.mean(cp ** 4))
        m31 = float(np.mean(cx ** 3 * cy))
        m22 = float(np.mean((cx ** 2) * (cy ** 2)))
        m13 = float(np.mean(cx * (cy ** 3)))

        c4x = m40 - 3.0 * m20 ** 2
        c4y = m04 - 3.0 * m02 ** 2
        c4b = mB4 - 3.0 * mB2 ** 2
        c4p = mP4 - 3.0 * mP2 ** 2
        k31 = m31 - 3.0 * m20 * m11
        k22 = m22 - m20 * m02 - 2.0 * m11 ** 2
        k13 = m13 - 3.0 * m02 * m11
        sum4 = c4x + c4y + 4.0 * k31 + 6.0 * k22 + 4.0 * k13
        residual4 = c4b - sum4

        # Approximate iid-event standard errors via the influence function
        # (delta method). For independent events, std(IF)/sqrt(N).
        # Available in .dat even if --show-errors is not used for plotting.
        def se_c4(centered, m2, m4):
            if n < 2:
                return float('nan')
            m3 = float(np.mean(centered ** 3))
            z2 = centered ** 2
            influence = (z2 ** 2 - m4) - 4.0 * m3 * centered - 6.0 * m2 * (z2 - m2)
            return float(np.std(influence, ddof=1) / math.sqrt(n))

        sec4x = se_c4(cx, m20, m40)
        sec4y = se_c4(cy, m02, m04)
        sec4b = se_c4(cb, mB2, mB4)
        sec4p = se_c4(cp, mP2, mP4)
        c4_rows.append([t, n, c4x, c4y, c4b,
                        k31, k22, k13, 4.0 * k31, 6.0 * k22, 4.0 * k13,
                        sum4, residual4, sec4x, sec4y, sec4b,
                        c4p, sec4p])
        print('t={:>5g} N={:>8} C2_pn={:>11.5f} C2_all={:>11.5f} '
              'C2_netp={:>11.5f} C4_pn={:>13.5f} C4_netp={:>13.5f} '
              'C4_all={:>13.5f} residual_C4={:>+10.3g}'.format(
                  t, n, m20, mB2, mP2, c4x, c4p, c4b, residual4), flush=True)
        del x, proton, y, b, cx, cp, cy, cb

    if failures:
        print('\nERROR: B_pn + B_other != B_all for individual events!')
        for t, key, x, y, b in failures[:8]:
            print('  t={} event={} B_pn={} B_other={} B_all={}'.format(t, key, x, y, b))
        raise RuntimeError('STOP: counting files disagree. C2/C4 decomposition would be untrustworthy.')
    print('PASS: for EVERY event/time: B_pn + B_other == B_all')
    if conservation_fails:
        print('WARNING: B_all is not eventwise constant across time! Examples:', conservation_fails[:5])
        print('This is unexpected for full-phase-space net baryon number; check counting codes and OSCAR output.')
    else:
        print('PASS: every event conserves its full-phase-space net baryon number')

    table = np.asarray(c2_rows, dtype=float)
    table4 = np.asarray(c4_rows, dtype=float)
    if np.max(np.abs(table[:, 13])) > 1e-7:
        raise RuntimeError('C2 decomposition does not close numerically; inspect calculations.')
    # Floating-point rounding affects high-order moments: use scale-aware tolerance.
    c4_scale = np.maximum(1.0, np.abs(table4[:, 4]) + np.abs(table4[:, 11]))
    if np.any(np.abs(table4[:, 12]) > 1e-8 * c4_scale):
        raise RuntimeError('C4 decomposition does not close numerically; inspect calculations.')

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = 'net_baryon_covariance_{}GeV'.format(args.sqrts)
    dat = outdir / (prefix + '.dat')
    header = ('time N_events mean_pn mean_other mean_all C2_pn C2_other C2_all '
              'Cov_pn_other approx_SE_Cov two_times_Cov Pearson_r C2_from_parts residual '
              'mean_netproton C2_netproton approx_SE_C2_netproton')
    np.savetxt(str(dat), table, fmt='%.12g', header=header)

    dat4 = outdir / (prefix + '_C4.dat')
    header4 = ('time N_events C4_pn C4_other C4_all kappa31_pn3_other '
               'kappa22_pn2_other2 kappa13_pn_other3 four_kappa31 '
               'six_kappa22 four_kappa13 C4_from_parts residual_C4 '
               'approx_SE_C4_pn approx_SE_C4_other approx_SE_C4_all '
               'C4_netproton approx_SE_C4_netproton')
    np.savetxt(str(dat4), table4, fmt='%.12g', header=header4)

    # Standalone output makes it easy to plot/reuse net-proton results.
    dat_proton = outdir / (prefix + '_net_proton.dat')
    proton_table = np.column_stack((table[:, 0], table[:, 1], table[:, 14],
                                    table[:, 15], table4[:, 16],
                                    table[:, 16], table4[:, 17]))
    np.savetxt(str(dat_proton), proton_table, fmt='%.12g',
               header='time N_events mean_netproton C2_netproton C4_netproton '
                      'approx_SE_C2_netproton approx_SE_C4_netproton')

    t = table[:, 0]
    fig, ax = plt.subplots(figsize=(7.3, 4.8))
    ax.plot(t, table[:, 8], 'o-', label='Cov(net nucleons, other baryons)')
    if args.show_errors:
        ax.fill_between(t, table[:, 8] - table[:, 9], table[:, 8] + table[:, 9],
                        alpha=0.2, label='approx. statistical SE')
    ax.axhline(0, linewidth=0.8, linestyle='--', color='gray')
    ax.set(xlabel=r'$t$ (fm/$c$)', ylabel=r'Cov($B_{p+n}$, $B_{\mathrm{other}}$)',
           title=r'{} GeV (GCE, full phase space)'.format(args.sqrts))
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)
    fig.tight_layout()
    png_cov = outdir / (prefix + '_vs_time.png')
    fig.savefig(str(png_cov), dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.3, 4.8))
    ax.plot(t, table[:, 5], 'o-', label=r'$C_2^{p+n}$')
    ax.plot(t, table[:, 6], 's-', label=r'$C_2^{\mathrm{other}}$')
    ax.plot(t, table[:, 10], '^-', label=r'$2\mathrm{Cov}(p+n,\mathrm{other})$')
    ax.plot(t, table[:, 7], 'D-', label=r'$C_2^{\mathrm{all}}$')
    ax.plot(t, table[:, 12], 'k--', linewidth=1.3,
            label=r'$C_2^{p+n}+C_2^{\mathrm{other}}+2\mathrm{Cov}$')
    ax.plot(t, table[:, 15], 'P-.', color='teal',
            label=r'$C_2^{p-\bar p}$ (net proton; not in sum)')
    ax.set(xlabel=r'$t$ (fm/$c$)', ylabel=r'Second cumulant / covariance',
           title=r'{} GeV: decomposition of $C_2^{{\mathrm{{all}}}}$'.format(args.sqrts))
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    png_parts = outdir / (prefix + '_C2_decomposition.png')
    fig.savefig(str(png_parts), dpi=200)
    plt.close(fig)
    # NEW: direct comparison of net-nucleon, other-baryon and all-baryon C4.
    # This is the plot most directly relevant to referee question (g).
    fig, ax = plt.subplots(figsize=(7.5, 5.0))
    ax.plot(t, table4[:, 2], 'o-', label=r'$C_4^{p+n}$ (net nucleons)')
    ax.plot(t, table4[:, 3], 's-', label=r'$C_4^{\mathrm{other}}$')
    ax.plot(t, table4[:, 4], 'D-', label=r'$C_4^{\mathrm{all}}$')
    ax.plot(t, table4[:, 16], 'P-.', color='teal',
            label=r'$C_4^{p-\bar p}$ (net proton)')
    if args.show_errors:
        for col, ecol in ((2, 13), (3, 14), (4, 15)):
            ax.fill_between(t, table4[:, col] - table4[:, ecol],
                            table4[:, col] + table4[:, ecol], alpha=0.15)
    ax.set(xlabel=r'$t$ (fm/$c$)', ylabel=r'Fourth cumulant $C_4$',
           title=r'{} GeV: full-phase-space net-baryon $C_4$'.format(args.sqrts))
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)
    fig.tight_layout()
    png_c4 = outdir / (prefix + '_C4_comparison.png')
    fig.savefig(str(png_c4), dpi=200)
    plt.close(fig)

    # NEW: full fourth-order decomposition, including mixed cumulants.
    fig, ax = plt.subplots(figsize=(8.3, 5.3))
    ax.plot(t, table4[:, 2], 'o-', label=r'$C_4^{p+n}$')
    ax.plot(t, table4[:, 3], 's-', label=r'$C_4^{\mathrm{other}}$')
    ax.plot(t, table4[:, 8], '^-', label=r'$4\kappa_{3,1}$')
    ax.plot(t, table4[:, 9], 'v-', label=r'$6\kappa_{2,2}$')
    ax.plot(t, table4[:, 10], '>-', label=r'$4\kappa_{1,3}$')
    ax.plot(t, table4[:, 4], 'D-', label=r'$C_4^{\mathrm{all}}$')
    ax.plot(t, table4[:, 11], 'k--', linewidth=1.5,
            label=r'$C_4^{p+n}+C_4^{\mathrm{other}}+4\kappa_{3,1}+6\kappa_{2,2}+4\kappa_{1,3}$')
    ax.plot(t, table4[:, 16], 'P-.', color='teal',
            label=r'$C_4^{p-\bar p}$ (net proton; not in sum)')
    ax.set(xlabel=r'$t$ (fm/$c$)', ylabel=r'Fourth cumulant / mixed cumulants',
           title=r'{} GeV: decomposition of $C_4^{{\mathrm{{all}}}}$'.format(args.sqrts))
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    png_c4_parts = outdir / (prefix + '_C4_decomposition.png')
    fig.savefig(str(png_c4_parts), dpi=200)
    plt.close(fig)

    # Compare net protons directly with net nucleons (both from the PN count file).
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
    axes[0].plot(t, table[:, 5], 'o-', label=r'$C_2^{p+n}$ (net nucleons)')
    axes[0].plot(t, table[:, 15], 'P-.', color='teal',
                 label=r'$C_2^{p-\bar p}$ (net protons)')
    axes[0].set(xlabel=r'$t$ (fm/$c$)', ylabel=r'$C_2$')
    axes[1].plot(t, table4[:, 2], 'o-', label=r'$C_4^{p+n}$ (net nucleons)')
    axes[1].plot(t, table4[:, 16], 'P-.', color='teal',
                 label=r'$C_4^{p-\bar p}$ (net protons)')
    axes[1].set(xlabel=r'$t$ (fm/$c$)', ylabel=r'$C_4$')
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend(fontsize=9)
        ax.set_title('{} GeV (same full-phase-space events)'.format(args.sqrts))
    fig.tight_layout()
    png_proton = outdir / (prefix + '_net_proton_vs_nucleon_C2_C4.png')
    fig.savefig(str(png_proton), dpi=200)
    plt.close(fig)

    if len(t) > 1:
        print('\nNet nucleon C4: at t={:g}: {:.6g}; at t={:g}: {:.6g}; difference: {:+.6g}'.format(
            t[0], table4[0, 2], t[-1], table4[-1, 2], table4[-1, 2] - table4[0, 2]))
    print('\nSaved numerical data:', dat)
    print('Saved C4 numerical data:', dat4)
    print('Saved net-proton C2/C4 numerical data:', dat_proton)
    print('Saved net-proton vs net-nucleon comparison:', png_proton)
    print('Saved C4 comparison plot:', png_c4)
    print('Saved C4 decomposition plot:', png_c4_parts)
    print('Saved covariance plot:', png_cov)
    print('Saved C2 decomposition plot:', png_parts)
    print('Please share the C4 comparison PNG and C4 .dat file to assess question (g).')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('sqrts', help='sqrt(s_NN), e.g. 4.9')
    parser.add_argument('--start', type=int, default=1, help='first folder index (default 1)')
    parser.add_argument('--nfolder', type=int, default=400, help='last folder index, inclusive (default 400)')
    parser.add_argument('--root', default='/lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan')
    parser.add_argument('--system', default='critical_only_nucleons_timeevol_GCE_forest')
    parser.add_argument('--pn-file', default=None, help='full-space PN count filename (otherwise autodetect)')
    parser.add_argument('--other-file', default='particle_lists_test_other_baryons.oscar')
    parser.add_argument('--all-file', default='particle_lists_test_all_baryons.oscar')
    parser.add_argument('--outdir', default='results_covariance')
    parser.add_argument('--show-errors', action='store_true', help='show approximate 1-sigma covariance errors')
    args = parser.parse_args()
    if args.start < 1 or args.nfolder < args.start:
        parser.error('require 1 <= --start <= --nfolder')
    analyze(args)


if __name__ == '__main__':
    main()
