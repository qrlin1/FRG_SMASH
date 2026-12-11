import numpy as np
import os

import sys
sys.path.insert(1, "./../src")
import statistics


#data_cparticles = np.loadtxt("./../data/critical_particles.dat", unpack=True, dtype=int)
data_cparticles = [int(2212)]
statistic_functions = statistics.STATISTICAL_ANALYSIS()

R = 9

g_cp = "0.0"
#sqrts = [7, 11, 15, 19, 23, 35, 50]
sqrts = [7]
for pdg in data_cparticles:
    fname_out = "./samples/cumulants_samples_{}_gcritical-{}_R-{}fm.dat".format(pdg, g_cp, R)
    write_cumulants = open(fname_out, "a")
    for s in sqrts:
        print("run pdg =", pdg, " @ √s =", s, "GeV", end="\r")
        fname_samples = "./samples/particle_samples_{}_set1_{}_sqrts-{}_R-{}fm.dat".format(pdg, g_cp, s, R)
        if not os.path.isfile(fname_samples):
            print("### failed to find: ", fname_samples, " ###")
            continue

        samples = np.loadtxt(fname_samples, unpack=True, dtype=int)
        net_sample = samples[0] - samples[1]
        tot_sample = samples[0] + samples[1]

        CNET = [statistic_functions.cumulant_1(net_sample),     
                statistic_functions.error_c1(net_sample),
                statistic_functions.cumulant_2(net_sample),
                statistic_functions.error_c2(net_sample),
                statistic_functions.cumulant_3(net_sample),
                statistic_functions.error_c3(net_sample),
                statistic_functions.cumulant_4(net_sample),
                statistic_functions.error_c4(net_sample),
                statistic_functions.sigma_M(net_sample),
                statistic_functions.error_sigma_M(net_sample),
                statistic_functions.skew_std(net_sample),
                statistic_functions.error_skew_std(net_sample),
                statistic_functions.kurt_var(net_sample),
                statistic_functions.error_kurt_var(net_sample)]

        CTOT = [statistic_functions.cumulant_1(tot_sample),
                statistic_functions.error_c1(tot_sample),
                statistic_functions.cumulant_2(tot_sample),
                statistic_functions.error_c2(tot_sample),
                statistic_functions.cumulant_3(tot_sample),
                statistic_functions.error_c3(tot_sample),
                statistic_functions.cumulant_4(tot_sample),
                statistic_functions.error_c4(tot_sample),
                statistic_functions.sigma_M(tot_sample),
                statistic_functions.error_sigma_M(tot_sample),
                statistic_functions.skew_std(tot_sample),
                statistic_functions.error_skew_std(tot_sample),
                statistic_functions.kurt_var(tot_sample),
                statistic_functions.error_kurt_var(tot_sample)]
        CUMULANTS = CNET + CTOT
        write_cumulants.write(str(s) + "  " + "  ".join(str(c) for c in CUMULANTS) + "\n")
    write_cumulants.close()
