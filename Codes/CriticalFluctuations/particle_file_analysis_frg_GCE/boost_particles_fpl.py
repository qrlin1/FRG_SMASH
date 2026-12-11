import os
import numpy as np
import sys

SQRTS = sys.argv[1]
FOLDERNUMBER = sys.argv[2]
#PATH = "/lustre/hyihp/qlin/hamm/CriticalFluctuations/config/data/13"
PATH = "/lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan/{}/{}".format(SQRTS,FOLDERNUMBER)
INFILE = PATH + '/particle_lists.oscar'
betas = 0.352 # Fixed hardcoded, determined by fits 7.7with0.463 7.2with0.425 4.9with0.4 3.9with0.352 3with0.3
RadiusSphere = 5.89 # fm
print(INFILE)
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

HEADER_PARTICLES = '#!OSCAR2013 particle_lists t x y z mass p0 px py pz pdg ID charge\
                  \n# Units: fm fm fm fm GeV GeV GeV GeV GeV none none e\
                  \n# SMASH-2.2.1\n' # fixed version
EVENT_LINE = '# event '
EVENT_END = ' end'

event_idx = 0
particle_idx = 0
OUTFILE = PATH + '/particle_lists_boost_0'
#OUTFILE = PATH + '/particle_lists_boost_0'
#OUTFILE = './test_lqr/particle_lists_boost_0'
if os.path.isfile(OUTFILE):
    os.remove(OUTFILE)

write_to_file = open(OUTFILE, 'a')
write_to_file.write(HEADER_PARTICLES)
write_to_file.write(EVENT_LINE + str(event_idx) + '\n')

for line in open(INFILE, 'r'):
    line = line.split()
    if '#!OSCAR2013' in line:   continue
#    elif line[0] == "0.01": continue 
    elif 'end' in line:
        write_to_file.write(EVENT_LINE + str(event_idx) + EVENT_END + '\n')
        write_to_file.write(EVENT_LINE + str(event_idx) + '\n')
        event_idx += 1
    elif ('#' in line) or (len(line) != 12):
    #elif ('#' in line):
        continue
    else:
        four_momentum = np.array([ float(line[5]), float(line[6]), float(line[7]), float(line[8]) ])
        position = np.array([ float(line[1]), float(line[2]), float(line[3]) ])
        particle_radius = np.sqrt( position[0]**2 + position[1]**2 + position[2]**2 )
        e_r = position / particle_radius
        # Boost has to be in the other direction otherwise the resulting boost will be into the center
        radial_velocity = -1.0 * betas * e_r * particle_radius / RadiusSphere
        four_momentum = lorentz_boost(four_momentum, radial_velocity)
        # replace four momentum with boosted
        line[5] = str(four_momentum[0])
        line[6] = str(four_momentum[1])
        line[7] = str(four_momentum[2])
        line[8] = str(four_momentum[3])
        write_to_file.write("\t".join(line) + '\n')
write_to_file.close()
