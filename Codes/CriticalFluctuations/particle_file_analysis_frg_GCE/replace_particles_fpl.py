import numpy as np
import sys
import os
import random

sys.path.insert(1, "./../src")
import freezeout_parametrizations_frg
import particle_creation
import lists_reader


SQRTS = sys.argv[1]
BOOL_ONLY_PROTONS = int(sys.argv[2])
FOLDERNUMBER = sys.argv[3]
PATH = "/lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan"
PATH_SAMPLES = "/lustre/hyihp/qlin/hamm/Codes/CriticalFluctuations/analysis_frg_GCE/{}/samples".format(SQRTS) #3, 4p9, 7p7

f_idx = int(FOLDERNUMBER)-1

# freeze-out parametrization
fo_alba = freezeout_parametrizations_frg.T_MUB_PARAMETRIZATION_ALBA()

plist_reader = lists_reader.READ_SMASH_PLIST()
fname_particles = "./../data/smash_plist.dat"
smash_plist = plist_reader.read_list(fname_particles)
is_stable_idx = 0
plist_mass_idx = 2
NEV = 12500

#INFILE = "./test_lqr/particle_lists_boost_0"
INFILE = PATH + "/{}/{}/particle_lists_boost_0".format(SQRTS, FOLDERNUMBER)
radius = 5.89 # fm
#beta_sphere = 0.3 # 3GeV:0.3,3.9GeV:0.352,4.9GeV:0.4,7.2GeV:0.425,7.7GeV:0.463
# g_critical = "4.0"
beta_sphere_dict = {
    "3": 0.3,
    "3p9": 0.352,
    "4p9": 0.4,
    "7p2": 0.425,
    "7p7": 0.463,
}

if SQRTS not in beta_sphere_dict:
    raise ValueError(f"SQRTS={SQRTS} not found in beta_sphere_dict. Available keys: {list(beta_sphere_dict.keys())}")

beta_sphere = beta_sphere_dict[SQRTS]


# choose whether only to change protons
if BOOL_ONLY_PROTONS:
    #CriticalParticles = np.array([2212, 2112])
    CriticalParticles = np.array([2212])
    #OUTFILE = "./test_lqr/particle_lists_critical_set1_only_nucleons_0"
    #OUTFILE = PATH + "/{}/{}/particle_lists_critical_g-0.0_only_protons_0".format(SQRTS, FOLDERNUMBER)
    OUTFILE = PATH + "/{}/{}/particle_lists_critical_g-0.0_only_protons_0_GCE_forest".format(SQRTS, FOLDERNUMBER)
#else:
#    CriticalParticles = np.loadtxt("./../data/critical_particles.dat", dtype=int, unpack=True)
 #   OUTFILE = PATH_ME + "/{}/{}/particle_lists_critical_set1_all_particles_0".format(SQRTS, FOLDERNUMBER)

n_critical_particles = {}
mass_samples_particles = {}

print("load precalculated particle spectra and masses ...")
for particle in CriticalParticles:
    anti_particle = -1 * particle
    distribution_file = PATH_SAMPLES + "/particle_samples_{}_set1_0.0_sqrts-{}_R-5p89fm.dat".format(particle, SQRTS)
    print(distribution_file)
    mass_file = PATH + "/mass_samples/mass_samples_{}_s-{}.dat".format(particle, SQRTS)
    # structure of data:     number_of_particles    number_of_anti-particles
    data_samples = np.loadtxt(distribution_file, unpack=True, dtype=int)
    # take a predefined set of particles out of the total sample. This requires the total list to be exactly 5000000 events
    n_critical_particles[particle] = data_samples[0][f_idx*NEV:(f_idx+1)*NEV]
    n_critical_particles[anti_particle] = data_samples[1][f_idx*NEV:(f_idx+1)*NEV]
    # load precalculated masses if unstable
    if smash_plist[particle][is_stable_idx]:
        continue
    else:
        mass_samples = np.loadtxt(mass_file, unpack=True)
        mass_samples_particles[particle] = mass_samples
        # anti-particle have the same mass distribution
    

# append all anti particles to the Affected list
CriticalAntiParticles = -1 * CriticalParticles
CriticalParticles = np.append(CriticalParticles, CriticalAntiParticles)


def convert_special_float(s: str) -> float:
    """
    将类似 '4p9' 的字符串转换为 4.9
    假设 p 代表小数点，且只出现一次
    """
    # 将 'p' 替换为点号 '.'
    normal_str = s.replace('p', '.')
    # 转换为浮点数
    return float(normal_str)

# 测试
# SQRTS = "4p9"
SQRTS = convert_special_float(SQRTS)



# (T, mu_B, mu_Q, mu_S) information
SQRTS = float(SQRTS)
T = fo_alba.T_param(SQRTS)

CREATE_PARTICLES = particle_creation.READ_AND_CREATE_PARTICLES(PATH, T, radius)

def lorentz_boost(u, v):
    ''' boost u into the frame of v '''
    # four vector u
    # three vector v
    u_three = np.array([u[1], u[2], u[3]])
    velocity_squared = np.dot(v, v)
    gamma = 1.0 / np.sqrt(1.0 - velocity_squared)
    xprime_0 = gamma * (u[0] - np.dot(u_three, v))
    constantpart = gamma / (gamma + 1) * (xprime_0 + u[0])
    xprime_i = u_three - v * constantpart
    return np.array([xprime_0, xprime_i[0], xprime_i[1], xprime_i[2]])

################ RECONSTRUCT PARTICLES ################
if os.path.isfile(OUTFILE):
    os.remove(OUTFILE)

print("write them into the file ...")

HEADER_PARTICLES = '#!OSCAR2013 particle_lists t x y z mass p0 px py pz pdg ID charge\
                  \n# Units: fm fm fm fm GeV GeV GeV GeV GeV none none e\
                  \n# SMASH-2.2.1\n'
EVENT_LINE = '# event '
EVENT_END = ' end'

event_idx = 0
particle_idx = 0
write_to_file = open(OUTFILE, 'a')
write_to_file.write(HEADER_PARTICLES)
write_to_file.write(EVENT_LINE + str(particle_idx) + '\n')    

for line in open(INFILE, 'r'):
    line = line.split()
    if '#!OSCAR2013' in line:   continue
    elif 'end' in line:
        for particle_pdg in CriticalParticles:
            # read the number of each modified particle
            No_P = n_critical_particles[particle_pdg][event_idx]
            for i in range(No_P):
                # write particles to file
                if smash_plist[particle_pdg][is_stable_idx]:
                    mass = smash_plist[particle_pdg][plist_mass_idx]
                else:
                    if particle_pdg < 0: # anti-particles are not in the mass list
                        mass = random.choice(mass_samples_particles[-1*particle_pdg])
                    else:
                        mass = random.choice(mass_samples_particles[particle_pdg])
                particle_line = CREATE_PARTICLES.create_particle(particle_pdg, mass, particle_idx)
                # boost particles
                four_momentum = np.array([ float(particle_line[5]), float(particle_line[6]), float(particle_line[7]), float(particle_line[8]) ])
                position = np.array([ float(particle_line[1]), float(particle_line[2]), float(particle_line[3]) ])
                particle_radius = np.sqrt( position[0]**2 + position[1]**2 + position[2]**2 )
                e_r = position / particle_radius
                # Boost has to be in the other direction otherwise the resulting boost will be into the center
                radial_velocity = -1.0 * beta_sphere * e_r * particle_radius / radius
                four_momentum = lorentz_boost(four_momentum, radial_velocity)
                # replace four momentum with boosted
                particle_line[5] = str(four_momentum[0])
                particle_line[6] = str(four_momentum[1])
                particle_line[7] = str(four_momentum[2])
                particle_line[8] = str(four_momentum[3])
                # write to the file
                write_to_file.write("\t".join(particle_line) + '\n')
                particle_idx += 1
        particle_idx = 0
        write_to_file.write(EVENT_LINE + str(event_idx) + EVENT_END + '\n')
        event_idx += 1
        write_to_file.write(EVENT_LINE + str(event_idx) + '\n')
    elif ('#' in line) or (len(line) != 12):
        continue
    elif (int(line[9]) in CriticalParticles):
        continue
    else:
        # write particle and adjust the particle index
        line[-2] = str(particle_idx)
        write_to_file.write("\t".join(line) + '\n')
        particle_idx += 1
write_to_file.close()
