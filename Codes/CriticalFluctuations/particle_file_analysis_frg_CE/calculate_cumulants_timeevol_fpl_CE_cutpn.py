import numpy as np
import sys
import os
sys.path.insert(1, "./../src")
import statistics

sqrts = sys.argv[1]
system = sys.argv[2]
particle = sys.argv[3]
nfolder = 400
time_steps = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0, 101.0]
#time_steps = [0.001]
n_cumulants = 7
Rsphere = 5.89 # fm

#map = {"proton":[1,2,15,16],
#       "neutron":[3,4,17,18],
#       "Delta":[5,6,19,20],
#       "pion":[7,8,21,22],
#       "Kaon":[9,10,23,24],
#       "Lambda":[11,12,25,26],
#       "Baryon":[13,14,27,28],
#       "nucleon":[]}
map = {"proton":[1,2],
       "neutron":[3,4]}

# statistic functions
statistic_functions = statistics.STATISTICAL_ANALYSIS()

def run_calculate_cumulants(sample):
    NEV = len(sample)
    C1, C1err = statistic_functions.cumulant_1(sample), statistic_functions.error_c1(sample)
    C2, C2err = statistic_functions.cumulant_2(sample), statistic_functions.error_c2(sample)
    C3, C3err = statistic_functions.cumulant_3(sample), statistic_functions.error_c3(sample)
    C4, C4err = statistic_functions.cumulant_4(sample), statistic_functions.error_c4(sample)
    
    sigma_M, sigma_M_err = statistic_functions.sigma_M(sample), statistic_functions.error_sigma_M(sample)
    skew_std, skew_std_err = statistic_functions.skew_std(sample), statistic_functions.error_skew_std(sample)
    kurt_var, kurt_var_std = statistic_functions.kurt_var(sample), statistic_functions.error_kurt_var(sample)

    Cum = [C1, C2, C3, C4, sigma_M, skew_std, kurt_var]
    CumErr = [C1err, C2err, C3err, C4err, sigma_M_err, skew_std_err, kurt_var_std]
    return Cum, CumErr, NEV

def read_file(fname, time):
    p, pb, p_cut, pb_cut = [], [], [], []
    #NEV = 0 
    for line in open(fname, "r"):
        line = line.split()
        #if NEV == 10:
        #    break
        if line[0] == "#" or line[0] == "#!OSCAR2013":
            continue
        if float(line[0]) == time:
        #    NEV += 1
            #pt = np.sqrt(float(line[6])**2 + float(line[7])**2)
            #if pt > 0.4:
            p.append(int(line[map[particle][0]]))
            pb.append(int(line[map[particle][1]]))
            p_cut.append(int(line[map[particle][0]]))
            pb_cut.append(int(line[map[particle][1]]))
    return [np.array(p), np.array(pb), np.array(p_cut), np.array(pb_cut)]

def read_file_nucleons(fname, time):
    p, pb, p_cut, pb_cut = [], [], [], []
    # NEV = 0 
    for line in open(fname, "r"):
        line = line.split()
        # if NEV == 100:
        #     break
        if line[0] == "#" or line[0] == "#!OSCAR2013":
            continue
        if float(line[0]) == time:
            # NEV += 1
            p.append(int(line[1])+int(line[3]))
            pb.append(int(line[2])+int(line[4]))
            p_cut.append(int(line[15])+int(line[17]))
            pb_cut.append(int(line[16])+int(line[18]))
    return [np.array(p), np.array(pb), np.array(p_cut), np.array(pb_cut)]

def check_file(f):
    if os.path.isfile(f):
        os.remove(f)
    return

# f_net = "./results_cumulants_d/{}_net_cumulants_s-{}_{}_R-{}fm_cutp.dat".format(particle, sqrts, system, Rsphere)
# f_cut_net = "./results_cumulants_d/{}_net_cumulants_momcut_s-{}_{}_R-{}fm_cutp.dat".format(particle, sqrts, system, Rsphere)
# f_tot = "./results_cumulants_d/{}_tot_cumulants_s-{}_{}_R-{}fm_cutp.dat".format(particle, sqrts, system, Rsphere)
# f_cut_tot = "./results_cumulants_d/{}_tot_cumulants_momcut_s-{}_{}_R-{}fm_cutp.dat".format(particle, sqrts, system, Rsphere)
f_lqr_NP = "./results_cumulants_d/{}_lqr_NP_cumulants_s-{}_{}_R-{}fm_cutp.dat".format(particle, sqrts, system, Rsphere)
# check_file(f_net)
# check_file(f_cut_net)
# check_file(f_tot)
# check_file(f_cut_tot)
check_file(f_lqr_NP)
# write_particle_net = open(f_net, "a")
# write_particle_cut_net = open(f_cut_net, "a")
# write_particle_tot = open(f_tot, "a")
# write_particle_cut_tot = open(f_cut_tot, "a")
write_particle_lqr_NP = open(f_lqr_NP, "a")
for time in time_steps:
    print("... running t =", time, end="\r")

    # write_particle_net.write(str(time) + "\t")
    # write_particle_cut_net.write(str(time) + "\t")

    # write_particle_tot.write(str(time) + "\t")
    # write_particle_cut_tot.write(str(time) + "\t")

    write_particle_lqr_NP.write(str(time) + "\t")

    # net_type, net_type_cut = [], []
    # tot_type, tot_type_cut = [], []
    lqr_NP_type = []

    for i in range(1, nfolder+1):
        print("running f#", i)
        fname = "/lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan/{}/{}/{}/particle_lists_test_cutp.oscar".format(sqrts, i, system)
       # if not os.path.isfile(fname):
        #    fname = "/lustre/hyihp/jhammelm/CriticalFluctuations/energyscan/{}/{}/{}/particle_lists.oscar.unfinished".format(sqrts, i, system)
        if not os.path.isfile(fname):
          #      print(fname, " not available")
            continue
        if particle != "nucleon":
            particle_numbers = read_file(fname, time)
            #print(particle_numbers)
        else:
            particle_numbers = read_file_nucleons(fname, time)

        # netP = particle_numbers[0] - particle_numbers[1]
        # netPcut = particle_numbers[2] - particle_numbers[3]

        # totP = particle_numbers[0] + particle_numbers[1]
        # totPcut = particle_numbers[2] + particle_numbers[3]

        lqr_NP = particle_numbers[0] - particle_numbers[1] + particle_numbers[2] - particle_numbers[3]

        # net_type = np.append(net_type, netP)
        # net_type_cut = np.append(net_type_cut, netPcut)
        # tot_type = np.append(tot_type, totP)
        # tot_type_cut = np.append(tot_type_cut, totPcut)

        lqr_NP_type = np.append(lqr_NP_type, lqr_NP)

    #print("### ", time, len(net_type))
    # net_particle_results = run_calculate_cumulants(net_type)
    # net_particle_cut_results = run_calculate_cumulants(net_type_cut)
    # tot_particle_results = run_calculate_cumulants(tot_type)
    # tot_particle_cut_results = run_calculate_cumulants(tot_type_cut)
    lqr_NP_particle_results = run_calculate_cumulants(lqr_NP_type)

    for i in range(n_cumulants):

        # write_particle_net.write("{}\t{}\t".format(net_particle_results[0][i], net_particle_results[1][i]))
        # write_particle_cut_net.write("{}\t{}\t".format(net_particle_cut_results[0][i], net_particle_cut_results[1][i]))

        # write_particle_tot.write("{}\t{}\t".format(tot_particle_results[0][i], tot_particle_results[1][i]))
        # write_particle_cut_tot.write("{}\t{}\t".format(tot_particle_cut_results[0][i], tot_particle_cut_results[1][i]))

        write_particle_lqr_NP.write("{}\t{}\t".format(lqr_NP_particle_results[0][i], lqr_NP_particle_results[1][i]))
    # write_particle_net.write("\n")
    # write_particle_cut_net.write("\n")
    # write_particle_tot.write("\n")
    # write_particle_cut_tot.write("\n")
    write_particle_lqr_NP.write("\n")

# write_particle_net.close()
# write_particle_cut_net.close()
# write_particle_tot.close()
# write_particle_cut_tot.close()
write_particle_lqr_NP.close()
