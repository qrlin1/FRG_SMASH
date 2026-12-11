
import numpy as np
import os
from tqdm import tqdm
#import matplotlib.pyplot as plt
import sys


file_path = '../../../CriticalFluctuations_frg/energyscan/4p9/1/critical_only_nucleons_timeevol_extend_new/full_event_history.oscar'
#start_line = 5
#end_line = 17371812



#filtered_lines = []
d_ver_type_list = []
with open(file_path, 'r', encoding='utf-8') as f:
    for line_num, line in tqdm(enumerate(f, 1)):  # enumerate 从1开始计数
#        if line_num < start_line:
#            continue
        
#        if line_num > end_line:
#            break
        
        if not line.strip().startswith('#'):
            #filtered_lines.append(line)
            data = line.split()
            if float(data[0]) != 0 and float(data[0]) <= 40:
                if int(data[18]) == 2212 or int(data[19]) == 2212:
                    d_ver_type_list.append(int(data[16]))




hist, bins = np.histogram(d_ver_type_list, bins=44)
#hist, bins = np.histogram(d_ver_type_list, bins=44, density=True)
print("hist:",hist)
print("bins:", bins)





