import numpy as np
import os
from tqdm import tqdm
import sys

SQRTS = sys.argv[1]
file_path = '../../../CriticalFluctuations_frg/energyscan/{}/1/critical_only_nucleons_timeevol_GCE_forest_extend/full_event_history.oscar'.format(SQRTS)

# 定义要统计的时刻点
#time_points = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 
#               15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0, 101.0]

time_points = np.arange(0.0, 40.0 + 1.0, 1.0)

event_num = 12500
# 创建数据结构来存储结果
coll_type_by_time = {}
initial_proton_count = {}  # 存储每个时间区间开始时的质子数（data[9]==2212）

# 初始化数据结构
for i in range(len(time_points)-1):
    coll_type_by_time[i] = {}  # 每个时间区间一个字典，键为散射种类，值为计数
    initial_proton_count[i] = 0  # 初始时刻质子数为0

# 先读取总行数用于进度条
with open(file_path, 'r', encoding='utf-8') as f:
    total_lines = sum(1 for _ in f)

# 第一遍：统计每个时间区间开始时的质子数
print("第一次扫描：统计每个时间区间开始时的质子数...")
with open(file_path, 'r', encoding='utf-8') as f:
    for line_num, line in tqdm(enumerate(f, 1), total=total_lines, 
                              desc="First pass: counting initial protons"):
        if not line.strip() or line.strip().startswith('#'):
            continue
            
        data = line.split()
        
        # 确保数据足够长
        if len(data) < 10:  # 至少需要data[9]
            continue
            
        try:
            time_val = float(data[0])
            # 检查时间是否在有效范围内
            if time_val < 0 or time_val > time_points[-1]:
                continue
                
            # 检查是否为质子 (2212) 在data[9]位置
            if int(data[9]) == 2212:
                # 确定时间属于哪个区间
                for i in range(len(time_points)-1):
                    if time_points[i] <= time_val < time_points[i+1]:
                        px = float(data[6])
                        py = float(data[7])
                        pz = float(data[8])
                        pt = np.sqrt(px**2+py**2+pz**2)
                        if 0.4 < pt < 2:
                            initial_proton_count[i] += 1
                            break
        except (ValueError, IndexError):
            continue

# 第二遍：统计散射种类和dNcoll/dt
print("\n第二次扫描：统计散射种类和dNcoll/dt...")
with open(file_path, 'r', encoding='utf-8') as f:
    for line_num, line in tqdm(enumerate(f, 1), total=total_lines, 
                              desc="Second pass: counting collision types"):
        if not line.strip() or line.strip().startswith('#'):
            continue
            
        data = line.split()
        
        # 确保数据足够长
        if len(data) < 20:
            continue
            
        try:
            time_val = float(data[0])
            # 检查时间是否在有效范围内
            if time_val < 0 or time_val > time_points[-1]:
                continue
                
            # 检查是否为质子 (2212) 在data[18]或data[19]位置
            if int(data[18]) == 2212 or int(data[19]) == 2212:
                coll_type = int(data[16])
                
                # 确定时间属于哪个区间
                for i in range(len(time_points)-1):
                    if time_points[i] <= time_val < time_points[i+1]:
                        px = float(data[6])
                        py = float(data[7])
                        pz = float(data[8])
                        pt = np.sqrt(px**2+py**2+pz**2)
                        if 0.4 < pt < 2:
                            # 统计该散射种类
                            if coll_type in coll_type_by_time[i]:
                                coll_type_by_time[i][coll_type] += 1
                            else:
                                coll_type_by_time[i][coll_type] = 1
                            break
        except (ValueError, IndexError):
            continue

# 计算 dNcoll/dt
print("\n时间区间\t散射种类\t计数\tdNcoll/dt\tdNcoll/dy (归一化)")
print("=" * 70)

output_file = "coll_type_statistics_normalized_{}_GCE_cutp.txt".format(SQRTS)
with open(output_file, 'w', encoding='utf-8') as f:
    f.write("时间区间\t散射种类\t计数\tdNcoll/dt\tdNcoll/dy (归一化)\n")
    f.write("=" * 70 + "\n")

    for i in range(len(time_points)-1):
        time_interval_start = time_points[i]
        time_interval_end = time_points[i+1]
        delta_t = time_interval_end - time_interval_start

        if delta_t <= 0:
            continue

        # 对该时间区间内的所有散射种类进行统计
        for coll_type in sorted(coll_type_by_time[i].keys()):
            count = coll_type_by_time[i][coll_type]
            dNcoll_dt = count / delta_t / event_num if delta_t > 0 else 0

            # 计算归一化值：dNcoll/dt / 初始质子数
            normalized_value = dNcoll_dt / (initial_proton_count[i]/event_num) if initial_proton_count[i] > 0 else 0

            print(f"[{time_interval_start:.1f}, {time_interval_end:.1f}]\t"
                  f"{coll_type}\t\t{count}\t{dNcoll_dt:.4f}\t{normalized_value:.6f}")
            f.write(f"[{time_interval_start:.1f}, {time_interval_end:.1f}]\t"
                   f"{coll_type}\t\t{count}\t{dNcoll_dt:.4f}\t{normalized_value:.6f}\n")

        # 输出该时间区间的汇总信息
        total_in_interval = sum(coll_type_by_time[i].values())
        total_dNcoll_dt = total_in_interval / delta_t if delta_t > 0 else 0
        normalized_total = total_dNcoll_dt / initial_proton_count[i] if initial_proton_count[i] > 0 else 0

        print(f"[{time_interval_start:.1f}, {time_interval_end:.1f}] 区间总计: "
              f"{total_in_interval} 次散射, "
              f"dNcoll/dt = {total_dNcoll_dt:.4f} 次/时间单位, "
              f"initial proton = {initial_proton_count[i]/event_num}, "
              f"归一化值 = {normalized_total:.6f}")
        print("-" * 70)
        f.write(f"[{time_interval_start:.1f}, {time_interval_end:.1f}] 区间总计: "
               f"{total_in_interval} 次散射, "
               f"dNcoll/dt = {total_dNcoll_dt:.4f} 次/时间单位, "
               f"归一化值 = {normalized_total:.6f}\n")
        f.write("-" * 70 + "\n")
print(f"\n结果已保存到: {output_file}")


# In[ ]:




