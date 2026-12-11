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
                if len(parts) >= 13:  # 确保有足够的列
                    t = float(parts[0])
                    pdg = int(parts[9])
                    n_collisions = int(parts[12])  # 碰撞次数

                    if t not in event_stats[current_event]:
                        event_stats[current_event][t] = {
                            'count': 0,  # 质子数量
                            'total_collisions': 0,  # 总碰撞次数
                        }

                    if pdg == 2212:  # 只统计质子
                        event_stats[current_event][t]['count'] += 1
                        event_stats[current_event][t]['total_collisions'] += n_collisions

    output_lines = []

    for line in lines:
        stripped_line = line.strip()
        if not stripped_line:
            continue

        if stripped_line.startswith('#'):
            if '# event' in stripped_line:
                parts = stripped_line.split()
                if len(parts) >= 6:
                    if parts[5] == 'out':
                        continue
                    elif parts[5] == 'in':
                        output_lines.append(stripped_line)

                        event_num = int(parts[2])
                        if event_num in event_stats and event_stats[event_num]:
                            for time in sorted(event_stats[event_num].keys()):
                                stats = event_stats[event_num][time]
                                proton_count = stats['count']
                                
                                if time.is_integer():
                                    time_str = f"{int(time)}"
                                else:
                                    time_str = f"{time:.1f}"
                                
                                # 计算平均碰撞次数
                                if proton_count > 0:
                                    avg_collisions = stats['total_collisions'] / proton_count
                                else:
                                    avg_collisions = 0.0
                                
                                output_lines.append(f"{time_str} {proton_count} {avg_collisions:.3f}")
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


for file_num in range(101, 201):
#for file_num in range(1, 2):
    print(f"event={file_num}")
    input_file = f'../../../CriticalFluctuations_frg/energyscan/3p9/{file_num}/critical_only_nucleons_timeevol_extend/particle_lists.oscar'
    output_file = f'../../../CriticalFluctuations_frg/energyscan/3p9/{file_num}/critical_only_nucleons_timeevol_extend/particle_lists_proton_ncoll.oscar'

    analyze_particle_data_by_event(input_file, output_file)
