from __future__ import print_function
import numpy as np
import matplotlib
# matplotlib.use('Agg')
import matplotlib.pyplot as plt
import re
import mplhep as hep

plt.style.use(hep.style.ROOT)

ENERGY_Title = 7.2
ENERGY = "7p2" 
file_path = '../../../CriticalFluctuations_frg/energyscan/{}/1/critical_only_nucleons_timeevol_GCE_forest_extend/full_event_history.oscar'.format(ENERGY)


event_num = 12500

sqrts_by_type = {}

interaction_pattern = re.compile(
    r'#\s+interaction\s+in\s+(\d+)\s+out\s+(\d+).*type\s+(\d+)'
)

with open(file_path, 'r') as f:
    while True:
        header_line = f.readline()
        if not header_line:
            break
        header_line = header_line.strip()
        if not header_line.startswith('# interaction'):
            continue

        match = interaction_pattern.match(header_line)
        if not match:
            continue

        nin = int(match.group(1))
        nout = int(match.group(2))
        itype = int(match.group(3))
        nlines = nin + nout

        if itype == 5:
            for _ in range(nlines):
                f.readline()
            continue

        particles = []
        has_proton = False
        valid = True

        for _ in range(nlines):
            pline = f.readline()
            if not pline:
                valid = False
                break
            pline = pline.strip()
            if not pline or pline.startswith('#'):
                valid = False
                break

            cols = pline.split()
            if len(cols) < 10:
                valid = False
                break

            try:
                p0 = float(cols[5])
                px = float(cols[6])
                py = float(cols[7])
                pz = float(cols[8])
                pdg = int(cols[9])
            except (ValueError, IndexError):
                valid = False
                break
            
            pt = np.sqrt(px**2+py**2+pz**2)
            if 0.4 < pt < 2:
                particles.append((pdg, p0, px, py, pz))
                if pdg == 2212:
                    has_proton = True

        if not valid or len(particles) != nlines or not has_proton:
            continue

        E_tot = 0.0
        Px_tot = 0.0
        Py_tot = 0.0
        Pz_tot = 0.0

        for k in range(nin):
            _, p0, px, py, pz = particles[k]
            pt = np.sqrt(px**2+py**2+pz**2)
            if 0.4 < pt < 2:
                E_tot += p0
                Px_tot += px
                Py_tot += py
                Pz_tot += pz

        s = E_tot**2 - (Px_tot**2 + Py_tot**2 + Pz_tot**2)
        if s <= 0:
            continue
        sqrts = np.sqrt(s)

        if itype not in sqrts_by_type:
            sqrts_by_type[itype] = []
        sqrts_by_type[itype].append(sqrts)




color_lens=7
label_list=['Elastic','Resonance','Inelastic']



if not sqrts_by_type:
    print("No proton scatterings found!")
else:
    plt.figure(figsize=(8, 6))
#     ax = fig.add_subplot(111)

    all_vals = np.concatenate(list(sqrts_by_type.values()))
    smin = all_vals.min()
    smax = np.percentile(all_vals, 99.9)
    bins = np.linspace(smin, smax, 50)
    bin_width = bins[1] - bins[0]

    sorted_types = sorted(sqrts_by_type.keys())
    colors = plt.cm.tab20(np.linspace(0, 1, color_lens))

    for idx, itype in enumerate(sorted_types):
        if idx <= 2:
            vals = np.array(sqrts_by_type[itype])
            weights = np.ones_like(vals) / (float(event_num) * bin_width)
            plt.hist(
                vals,
                bins=bins,
                weights=weights,
                alpha=0.6,
                label=label_list[idx],
                color=colors[idx],
                histtype='stepfilled',
                edgecolor='black',
                linewidth=0.3,
            )

    plt.xlabel(r"$\sqrt{s}$ [GeV]")
    plt.ylabel(r"$\frac{1}{N_{\mathrm{event}}} \frac{\mathrm{d}N}{\mathrm{d}\sqrt{s}}$")
#     ax.legend(loc='upper right')
    plt.title(fr'$\sqrt{{s_{{NN}}}} = {ENERGY_Title} \ \mathrm{{GeV}}$',fontsize=25)  # 标题（含能量）
    plt.legend(
        loc='best', 
        fontsize=18,
        frameon=True,        # 显示边框
        edgecolor='gray',    # 边框颜色（灰色）
    #     linewidth=1,         # 边框线宽
        facecolor='white',   # 背景色（白色）
        framealpha=0.9       # 透明度（90%不透明）
    )

    plt.xlim(smin, smax)
    plt.savefig("sqrts_proton_%s_GCE_cutp.png"%ENERGY, dpi=300, bbox_inches='tight')
    plt.show()
matplotlib.pyplot.close()


