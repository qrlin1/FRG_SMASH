# -*- coding: utf-8 -*-

import numpy as np

def calculate_cumulants(data):
    n = float(len(data))
    mean = np.mean(data)
    
    m2 = np.mean((data - mean) ** 2)
    m3 = np.mean((data - mean) ** 3)
    m4 = np.mean((data - mean) ** 4)
    m6 = np.mean((data - mean) ** 6)
    m8 = np.mean((data - mean) ** 8)
    
    C1 = mean
    C2 = m2
    C3 = m3
    C4 = m4 - 3 * m2 ** 2
    
    err_C1 = np.sqrt(m2 / n)
    err_C2 = np.sqrt((m4 - m2 ** 2) / n)
    err_C3 = np.sqrt(abs((m6 - m3 ** 2 - 9 * m2 * m4 + 15 * m2 ** 3) / n))
    err_C4 = np.sqrt(abs((m8 - C4 ** 2) / n))
    
    return {
        'C1': C1, 'C1_err': err_C1,
        'C2': C2, 'C2_err': err_C2,
        'C3': C3, 'C3_err': err_C3,
        'C4': C4, 'C4_err': err_C4
    }

data = []
with open('particle_samples_2212_set1_0.0_sqrts-3_R-5p89fm.dat', 'r') as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) == 2:
            try:
                p = int(parts[0])
                ap = int(parts[1])
                data.append([p, ap])
            except:
                pass

data = np.array(data)
print("Total events: {}".format(len(data)))

protons = data[:, 0]
antiprotons = data[:, 1]

p_minus_pbar = protons[0:5000000] - antiprotons[0:5000000]
p_plus_pbar = protons[0:5000000] + antiprotons[0:5000000]

print("=" * 60)
print("Cumulants for p - anti-p (Nnet)")
print("=" * 60)
cum_diff = calculate_cumulants(p_minus_pbar)
print("C1 = {:.4f} +/- {:.4f}".format(cum_diff['C1'], cum_diff['C1_err']))
print("C2 = {:.4f} +/- {:.4f}".format(cum_diff['C2'], cum_diff['C2_err']))
print("C3 = {:.4f} +/- {:.4f}".format(cum_diff['C3'], cum_diff['C3_err']))
print("C4 = {:.4f} +/- {:.4f}".format(cum_diff['C4'], cum_diff['C4_err']))

print("\n" + "=" * 60)
print("Cumulants for p + anti-p (Ntot)")
print("=" * 60)
cum_sum = calculate_cumulants(p_plus_pbar)
print("C1 = {:.4f} +/- {:.4f}".format(cum_sum['C1'], cum_sum['C1_err']))
print("C2 = {:.4f} +/- {:.4f}".format(cum_sum['C2'], cum_sum['C2_err']))
print("C3 = {:.4f} +/- {:.4f}".format(cum_sum['C3'], cum_sum['C3_err']))
print("C4 = {:.4f} +/- {:.4f}".format(cum_sum['C4'], cum_sum['C4_err']))

def calculate_ratio(C4, C4_err, C2, C2_err):
    ratio = C4 / C2
    ratio_err = ratio * ((C4_err / C4)**2 + (C2_err / C2)**2)**0.5
    return ratio, ratio_err

ratio_net, ratio_net_err = calculate_ratio(
    cum_diff['C4'], cum_diff['C4_err'],
    cum_diff['C2'], cum_diff['C2_err']
)
ratio_tot, ratio_tot_err = calculate_ratio(
    cum_sum['C4'], cum_sum['C4_err'],
    cum_sum['C2'], cum_sum['C2_err']
)

print("\n" + "=" * 60)
print("C4/C2 Ratios")
print("=" * 60)
print("p - anti-p (Nnet): C4/C2 = {:.4f} +/- {:.4f}".format(ratio_net, ratio_net_err))
print("p + anti-p (Ntot): C4/C2 = {:.4f} +/- {:.4f}".format(ratio_tot, ratio_tot_err))

with open('cumulants_results.txt', 'w') as f:
    f.write("Total events: {}\n\n".format(len(data)))
    f.write("Cumulants for p - anti-p (Nnet)\n")
    f.write("C1 = {:.4f} +/- {:.4f}\n".format(cum_diff['C1'], cum_diff['C1_err']))
    f.write("C2 = {:.4f} +/- {:.4f}\n".format(cum_diff['C2'], cum_diff['C2_err']))
    f.write("C3 = {:.4f} +/- {:.4f}\n".format(cum_diff['C3'], cum_diff['C3_err']))
    f.write("C4 = {:.4f} +/- {:.4f}\n".format(cum_diff['C4'], cum_diff['C4_err']))
    f.write("\nCumulants for p + anti-p (Ntot)\n")
    f.write("C1 = {:.4f} +/- {:.4f}\n".format(cum_sum['C1'], cum_sum['C1_err']))
    f.write("C2 = {:.4f} +/- {:.4f}\n".format(cum_sum['C2'], cum_sum['C2_err']))
    f.write("C3 = {:.4f} +/- {:.4f}\n".format(cum_sum['C3'], cum_sum['C3_err']))
    f.write("C4 = {:.4f} +/- {:.4f}\n".format(cum_sum['C4'], cum_sum['C4_err']))
    
    f.write("\nC4/C2 Ratios\n")
    f.write("p - anti-p (Nnet): C4/C2 = {:.4f} +/- {:.4f}\n".format(ratio_net, ratio_net_err))
    f.write("p + anti-p (Ntot): C4/C2 = {:.4f} +/- {:.4f}\n".format(ratio_tot, ratio_tot_err))

# print("\nResults saved to: /Users/lifupeng/Downloads/toQRL/data/cumulants_results.txt")

