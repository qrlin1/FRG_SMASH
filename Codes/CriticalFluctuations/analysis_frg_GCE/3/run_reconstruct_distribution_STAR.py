import numpy as np
import sys
from pyrsistent import v
from scipy.stats import skellam
from scipy.stats import poisson
import matplotlib.pyplot as plt
import subprocess 

sys.path.insert(1, "./../src")
import lists_reader
import critical_field_parameter
import freezeout_parametrizations
import critical_cumulants
import ising_model_solver
import statistics
import reconstruct_distribution

# read in sqrts value for trivial parallelization
sqrts = float(sys.argv[1])
affected_particle = int(sys.argv[2])
g_critical = float(sys.argv[3])

# statistic functions
statistic_functions = statistics.STATISTICAL_ANALYSIS()

# functions to reconstruct a distribution from a set of moments
reconstruction_functions = reconstruct_distribution.RECONSTRUCT_DISTRIBUTION()

# freeze-out parametrization
fo_alba = freezeout_parametrizations.T_MUB_PARAMETRIZATION_ALBA()

# load all parameters
parameter = critical_field_parameter.CRITICAL_FIELD_PARAMETER()

# density file reader
density_reader = lists_reader.READ_DENSITY_LIST()

# path of julia file
fname_julia = "./../src/max_entropy_solution.jl"

# particle info
# is_stable	2*Spin	m_0	widt_at_pole	m_min	lifetime_factor	B	Q	S
plist_reader = lists_reader.READ_SMASH_PLIST()
fname_particles = "./../data/smash_plist.dat"
plist = plist_reader.read_list(fname_particles)

# load critical particles
fname_critical_particles = "./../data/critical_particles.dat"
critical_particles = np.loadtxt(fname_critical_particles, unpack=True, dtype=int)

# cumulants
cumulants = critical_cumulants.RETURN_COUPLED_CUMULANTS()

# run one value of sqrts
# for sqrts in [7, 11, 15, 19, 23, 35, 50]:

print("RUNNING √s =", sqrts)
#fname_density = "./../data/densities_alba_s-{}GeV.dat".format(sqrts)
#densities = density_reader.read_list(fname_density)

T, muB, muQ, muS = fo_alba.T_param(sqrts), fo_alba.muB_param(sqrts), fo_alba.muQ_param(sqrts), fo_alba.muS_param(sqrts)
# print("running thermodynamics @ ", T, muB, muQ, muS)
im_solver = ising_model_solver.ISING_MODEL_SOLVER(T, muB, parameter.T_cp, parameter.Delta_T_cp,
                                                            parameter.muB_cp, parameter.Delta_muB_cp,
                                                            parameter.alpha_1, parameter.alpha_2)
r, h = im_solver.solve_for_rh()
R, theta = im_solver.solve_for_RTheta(r, h)
# check if solver worked
if not im_solver.check_solution(r, h, R, theta):
    print("  -> solver fucked up break")                                                                                                                     
    sys.exit()

# loop through particles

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
# chemical potentials
mu_p = muB * B + muQ * Q + muS * S
mu_ap = muB * aB + muQ * aQ + muS * aS

# spin cumulant and coupling
C2V2_spin, C3V3_spin, C4V4_spin = cumulants.return_critical_cumulants(R, theta, T, parameter.V)

print("  RUNNING g_critical (protons) =", g_critical, "   particle = ", affected_particle)
g_i = cumulants.g_i(mass, S, g_critical)

# hrg cumulants
#NP = densities[affected_particle]*parameter.V
#print("density:%s"%densities[affected_particle])
#NPb = densities[-1*affected_particle]*parameter.V
#CPtot_hrg = NP + NPb
#CPnet_hrg = NP - NPb
print(1111111111)
NP=200
NPb=0

# calculate integrals
I_p = cumulants.I(g_i, T, mu_p, mass, d)
I_ap = cumulants.I(g_i, T, mu_ap, amass, ad)

print(2222222222)
# calculate differences
I_p_minus = (I_p - I_ap)
I_p_plus = (I_p + I_ap)

# final critical net cumulant
C2net_crit = C2V2_spin * I_p_minus ** 2 # fm^3 GeV^3
C3net_crit = C3V3_spin * I_p_minus ** 3 # fm^3 GeV^3
C4net_crit = C4V4_spin * I_p_minus ** 4 # fm^3 GeV^3

# final critical tot cumulant
C2tot_crit = C2V2_spin * I_p_plus ** 2 # fm^3 GeV^3
C3tot_crit = C3V3_spin * I_p_plus ** 3 # fm^3 GeV^3
C4tot_crit = C4V4_spin * I_p_plus ** 4 # fm^3 GeV^3

# match units with SMASH
C2net_crit /= (parameter.hbarc**3)
C3net_crit /= (parameter.hbarc**3)
C4net_crit /= (parameter.hbarc**3)

C2tot_crit /= (parameter.hbarc**3)
C3tot_crit /= (parameter.hbarc**3)
C4tot_crit /= (parameter.hbarc**3)

print(33333333333)
# baseline for net cumulants is skellam distribution
#C1net = CPnet_hrg
#C2net = CPtot_hrg + C2net_crit
#C3net = CPnet_hrg - C3net_crit
#C4net = CPtot_hrg + C4net_crit
#Cnet = [1.0, C1net, C2net, C3net, C4net]
Cnet = [1.0, 41.2105, 36.5726, 27.1902, 15.0646]
# transform to moments 
mu_net = statistic_functions.cumulant_to_moment(Cnet)
string_mu_net = str(mu_net).replace("[","").replace("]","").replace(",","")
print(444444444444)
# baseline for tot cumulants is poisson distribution
#C1tot = CPtot_hrg
#C2tot = CPtot_hrg + C2tot_crit
#C3tot = CPtot_hrg - C3tot_crit
#C4tot = CPtot_hrg + C4tot_crit
#Ctot = [1.0, C1tot, C2tot, C3tot, C4tot]
Ctot = [1.0, 41.4408, 36.4921, 27.4316, 18.1792]
# transform to moments 
mu_tot = statistic_functions.cumulant_to_moment(Ctot)
string_mu_tot = str(mu_tot).replace("[","").replace("]","").replace(",","")

### reconstruct the distributions ###
# initial conditions by checking limits of the skellam / poisson distribution
initial_conditions_net = reconstruction_functions.initial_conditions_net(NP, NPb, parameter.skellam_limit)
string_ic_net = str(initial_conditions_net).replace("(","").replace(")","").replace(",","")
initial_conditions_tot = reconstruction_functions.initial_conditions_tot(NP, NPb, parameter.poisson_limit)
string_ic_tot = str(initial_conditions_tot).replace("(","").replace(")","").replace(",","")
print(555555555555555)
### reconstruct function using the julia script ###
# note that julia runs inclusive bounds
# net
run_julia_net = 'julia {} "{}" "{}"'.format(fname_julia, string_ic_net, string_mu_net)
output_net = subprocess.check_output(run_julia_net, shell=True).decode("utf-8").split("\t")
conv_net = bool(output_net[0])
lambdas_net = np.array([float(i) for i in output_net[1].replace("[","").replace("]","").replace(",","").split(" ")])
bounds_discrete_net = np.arange(initial_conditions_net[0], initial_conditions_net[1]+1, 1)
# tot
run_julia_tot = 'julia {} "{}" "{}"'.format(fname_julia, string_ic_tot, string_mu_tot)
output_tot = subprocess.check_output(run_julia_tot, shell=True).decode("utf-8").split("\t")
conv_tot = bool(output_tot[0])
lambdas_tot = np.array([float(i) for i in output_tot[1].replace("[","").replace("]","").replace(",","").split(" ")])
bounds_discrete_tot = np.arange(initial_conditions_tot[0], initial_conditions_tot[1]+1, 1)

print("  nsolver converge: ", conv_net, conv_tot)
# reconstruct function
PCritical_Net = reconstruction_functions.max_entropy_P(bounds_discrete_net, lambdas_net)
PCritical_Tot = reconstruction_functions.max_entropy_P(bounds_discrete_tot, lambdas_tot)

OUTFILE_DISTRIBUTION = "./distributions/distributions_{}_gcritical-{}_sqrts-{}_R-{}fm.dat".format(affected_particle, g_critical, sqrts, parameter.radius)
HEADER_DISTRIBUTIONS = 'V = 4π/3 ({})^3 fm^3,  T={}GeV,  mu_B={}GeV, mu_Q={}GeV, mu_S={}GeV,  sqrts={}GeV\
                    \nCumulants used to reconstruct the probability distribution:\
                    \nC1_netP = {}\
                    \nC2_netP = {}\
                    \nC3_netP = {}\
                    \nC4_netP = {}\
                    \nC1_totP = {}\
                    \nC2_totP = {}\
                    \nC3_totP = {}\
                    \nC4_totP = {}\
                    \n(Lower, Upper Bound)(net) = {},{}\
                    \n(Lower, Upper Bound)(tot) = {},{}\
                    \nk λ_k_net λ_k_tot for g_c,proton={}'.format(parameter.radius, T, muB, muQ, muS, sqrts,
                                                    Cnet[1],
                                                    Cnet[2],
                                                    Cnet[3],
                                                    Cnet[4],
                                                    Ctot[1],
                                                    Ctot[2],
                                                    Ctot[3],
                                                    Ctot[4],            
                                                    initial_conditions_net[0], initial_conditions_net[1]+1,
                                                    initial_conditions_tot[0], initial_conditions_tot[1]+1,
                                                    g_critical)

np.savetxt(OUTFILE_DISTRIBUTION, np.c_[range(5), lambdas_net, lambdas_tot], header=HEADER_DISTRIBUTIONS)
