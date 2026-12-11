import numpy as np
import matplotlib.pyplot as plt
import sys
sys.path.insert(1, "./../src")
import lists_reader
import chiral_phase_transition
import critical_field_parameter
import freezeout_parametrizations
import critical_cumulants
import ising_model_solver

# freeze-out parametrization
fo_alba = freezeout_parametrizations.T_MUB_PARAMETRIZATION_ALBA()

chiral_ft = chiral_phase_transition.CHIRAL_TRANSITION_LINE()
cumulants = critical_cumulants.RETURN_COUPLED_CUMULANTS()

# load all parameters
parameter = critical_field_parameter.CRITICAL_FIELD_PARAMETER()

# density file reader
density_reader = lists_reader.READ_DENSITY_LIST()

# particle info
# is_stable	2*Spin	m_0	widt_at_pole	m_min	lifetime_factor	B	Q	S
plist_reader = lists_reader.READ_SMASH_PLIST()
fname_particles = "./../data/smash_plist.dat"
plist = plist_reader.read_list(fname_particles)

# load critical particles
fname_critical_particles = "./../data/critical_particles.dat"
#critical_particles = np.loadtxt(fname_critical_particles, unpack=True, dtype=int)
critical_particles = [2212]

# parameter for √s scan
sqrts_start = 7
sqrts_end = 8
sqrts_n = 1
sqrts = np.arange(sqrts_start, sqrts_end, sqrts_n)

# loop through particles
for affected_particle in critical_particles:

    particle = plist[affected_particle]
    anti_particle = plist[-1*affected_particle]

    # mass and degeneracy should be equivalent
    # particle 
    mass = particle[2]
    d = particle[1] + 1 # 2*s+1
    B, Q, S = particle[5], particle[6], particle[7]
    # anti particle
    amass = anti_particle[2]
    ad = anti_particle[1] + 1 # 2*s+1
    aB, aQ, aS = anti_particle[5], anti_particle[6], anti_particle[7]

    for g_critical in [2.0]:

        g_i = cumulants.g_i(mass, S, g_critical)
        func_net = [[] for i in range(5)]
        func_tot = [[] for i in range(5)]

        for s in sqrts:

            fname_density = "./../data/densities_alba_s-{}GeV.dat".format(s)
            densities = density_reader.read_list(fname_density)
            # T, muB, muQ, muS = fo_alba.T_param(s), fo_alba.muB_param(s), fo_alba.muQ_param(s), fo_alba.muS_param(s)
            T, muB, muQ, muS = fo_alba.T_param(s), fo_alba.muB_param(s), fo_alba.muQ_param(s), fo_alba.muS_param(s)
            im_solver = ising_model_solver.ISING_MODEL_SOLVER(T, muB, parameter.T_cp, parameter.Delta_T_cp, parameter.muB_cp, parameter.Delta_muB_cp, parameter.alpha_1, parameter.alpha_2)
            r, h = im_solver.solve_for_rh()
            R, theta = im_solver.solve_for_RTheta(r, h)

            # spin cumulant and coupling
            C2V2_spin, C3V3_spin, C4V4_spin = cumulants.return_critical_cumulants(R, theta, T, parameter.V)

            # check if solver worked
            if not im_solver.check_solution(r, h, R, theta):
                for i in range(4):
                    func_net[i].append(0)
                    func_tot[i].append(0)
            
            # chemical potentials
            mu_p = muB * B + muQ * Q + muS * S
            mu_ap = muB * aB + muQ * aQ + muS * aS

            # HRG Cumulants
            NP = densities[affected_particle]*parameter.V
            NPb = densities[-1*affected_particle]*parameter.V
            CPtot_hrg = NP + NPb
            CPnet_hrg = NP - NPb
            print("densities=%s,V=%s"%(densities[affected_particle],parameter.V))
            print("s=%s,NP=%s"%(s,NP))
            # calculate integrals
            I_p = cumulants.I(g_i, T, mu_p, mass, d)
            I_ap = cumulants.I(g_i, T, mu_ap, amass, ad)
            print("g_c=%s, T=%s, mu_p=%s, mass=%s, d=%s"%(g_i, T, mu_p, mass, d))

            # calculate differences
            I_p_minus = (I_p - I_ap)
            I_p_plus = (I_p + I_ap)
            print("I_p=%s,I_ap=%s"%(I_p,I_ap))

            # final critical net cumulant
            C2net_crit = C2V2_spin * I_p_minus ** 2 # fm^3 GeV^3
            print("C2V2_spin=%s,I_p_minus=%s"%(C2V2_spin,I_p_minus))
            C3net_crit = C3V3_spin * I_p_minus ** 3 # fm^3 GeV^3
            C4net_crit = C4V4_spin * I_p_minus ** 4 # fm^3 GeV^3

            # final critical tot cumulant
            C2tot_crit = C2V2_spin * I_p_plus ** 2 # fm^3 GeV^3
            C3tot_crit = C3V3_spin * I_p_plus ** 3 # fm^3 GeV^3
            C4tot_crit = C4V4_spin * I_p_plus ** 4 # fm^3 GeV^3

            # match units with SMASH
            C2net_crit /= (parameter.hbarc**3)
            print("hbarc=%s"%parameter.hbarc)
            C3net_crit /= (parameter.hbarc**3)
            C4net_crit /= (parameter.hbarc**3)

            C2tot_crit /= (parameter.hbarc**3)
            C3tot_crit /= (parameter.hbarc**3)
            C4tot_crit /= (parameter.hbarc**3)

            # baseline for net cumulants is skellam distribution
            C1net = CPnet_hrg
            C2net = CPtot_hrg + C2net_crit
            C3net = CPnet_hrg - C3net_crit
            C4net = CPtot_hrg + C4net_crit
            print("C1-C4=%s"%[C1net,C2net,C3net,C4net])
            print("CPnet_hrg=%s,CPtot_hrg=%s,C2net_crit=%s,C3net_crit=%s,C4net_crit=%s"%(CPnet_hrg,CPtot_hrg,C2net_crit,C3net_crit,C4net_crit))
            # baseline for tot cumulants is poisson distribution
            C1tot = CPtot_hrg
            C2tot = CPtot_hrg + C2tot_crit
            C3tot = CPtot_hrg - C3tot_crit
            C4tot = CPtot_hrg + C4tot_crit

            func_net[0].append(C1net)
            func_net[1].append(C2net)
            func_net[2].append(C3net)
            func_net[3].append(C4net)

            func_tot[0].append(C1tot)
            func_tot[1].append(C2tot)
            func_tot[2].append(C3tot)
            func_tot[3].append(C4tot)

        func_net = [np.array(i) for i in func_net]
        func_tot = [np.array(i) for i in func_tot]
        # func = [i/(parameter.hbarc**3) for i in func] # if SMASH is used, the conversion is as follows
        np.savetxt("./analytic_cumulants/critical_cumulants_p-{}_gc-{}_R-{}.dat".format(affected_particle, g_critical, parameter.radius), np.c_[sqrts, func_net[0], func_net[1], func_net[2], func_net[3], func_tot[0], func_tot[1], func_tot[2], func_tot[3]])
