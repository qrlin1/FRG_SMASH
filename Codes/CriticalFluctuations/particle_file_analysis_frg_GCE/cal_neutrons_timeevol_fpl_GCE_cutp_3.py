import numpy as np
import sys
sqrts = sys.argv[1]

def analyze_particle_data_by_event(input_file, output_file):
    try:
        with open(input_file, 'r') as f:
            lines = f.readlines()
    except FileNotFoundError:
        print(f"error: couldn't find file '{input_file}'")
        return

    event_stats = {}
    current_event = None
    
    for line in lines:
        stripped_line = line.strip()
        if not stripped_line:
            continue
            
        if stripped_line.startswith('#'):
            if '# event' in stripped_line:
#                print("111111:%s"%stripped_line)
                parts = stripped_line.split()
                for i, part in enumerate(parts):
                    if part.isdigit():
                        if i == 2:  
                            current_event = int(part)
                            if current_event not in event_stats:
                                event_stats[current_event] = {}
                        break
        else:
            if current_event is not None:
                parts = stripped_line.split()
                if len(parts) >= 10:
                    t = float(parts[0])
                    pdg = int(parts[9])
                    px = float(parts[6])
                    py = float(parts[7])
                    pz = float(parts[8])

                    
                    if t not in event_stats[current_event]:
                        event_stats[current_event][t] = {
                            2212: 0,
                            -2212: 0,
                            2112: 0,
                            -2112: 0
                        }
                    
                    if pdg in event_stats[current_event][t]:
                        pt = np.sqrt(px**2+py**2+pz**2)
                        if 0.4 < pt < 2:
                            event_stats[current_event][t][pdg] += 1
    
    output_lines = []
    
    for line in lines:
        stripped_line = line.strip()
        if not stripped_line:
            continue
            
        if stripped_line.startswith('#'):
            if '# event' in stripped_line:
#                print(stripped_line)
                parts = stripped_line.split()
                if len(parts) >= 6:
                    if parts[5] == 'out': 
                        continue
                    elif parts[5] == 'in':
                        output_lines.append(stripped_line)

                        event_num = int(parts[2])
                        
                        if event_num in event_stats and event_stats[event_num]:
                            for time in sorted(event_stats[event_num].keys()):
                                counts = event_stats[event_num][time]
                                if time.is_integer():
                                    time_str = f"{int(time)}"
                                else:
                                    time_str = f"{time:.1f}"
                                
                                output_lines.append(f"{time_str} {counts[2212]} {counts[-2212]} {counts[2112]} {counts[-2112]}")
                        continue
                    else:
                        output_lines.append(stripped_line)
                        continue
            output_lines.append(stripped_line)
        else:
            continue
    
    with open(output_file, 'w') as f:
        for line in output_lines:
            f.write(line + '\n')
    
    print(f"analysis done! results are saved in: {output_file}")


for file_num in range(301,401):
    print("event=%s"%file_num)
    input_file = '../../../CriticalFluctuations_frg/energyscan/{}/{}/critical_only_nucleons_timeevol_GCE_forest/particle_lists.oscar'.format(sqrts,file_num)
    output_file = '../../../CriticalFluctuations_frg/energyscan/{}/{}/critical_only_nucleons_timeevol_GCE_forest/particle_lists_test_cutp.oscar'.format(sqrts,file_num)

    analyze_particle_data_by_event(input_file, output_file)



