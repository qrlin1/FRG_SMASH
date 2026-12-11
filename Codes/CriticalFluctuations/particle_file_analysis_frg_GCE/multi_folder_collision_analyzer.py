"""
碰撞数统计分析脚本
功能：读取SMASH输出的粒子碰撞数据文件，计算每个时间点的平均碰撞数
"""

import numpy as np
import sys
import os
from typing import List, Tuple, Dict

# 预定义的时间点
TIME_STEPS = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 
              15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0, 101.0]

def read_collision_data(filepath: str) -> Tuple[List[float], List[float], int]:
    """
    读取碰撞数据文件
    
    参数:
    filepath: 数据文件路径
    
    返回:
    time_steps: 时间点列表
    avg_collisions: 每个时间点的平均碰撞数
    num_events: 事件总数
    """
    
    # 初始化数据结构
    time_dict = {t: [] for t in TIME_STEPS}  # 每个时间点对应的事件碰撞数列表
    current_event_data = []  # 当前事件的数据
    reading_event = False
    num_events = 0
    
    print(f"开始读取文件: {filepath}")
    
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            for line_num, line in enumerate(f, 1):
                line = line.strip()
                
                # 跳过空行
                if not line:
                    continue
                
                # 检查是否开始新的事件
                if line.startswith("# event") and "in" in line:
                    if reading_event and current_event_data:
                        # 处理上一个事件的数据
                        process_event_data(current_event_data, time_dict)
                        num_events += 1
                    
                    reading_event = True
                    current_event_data = []
                    continue
                
                # 检查是否结束当前事件
                if line.startswith("# event") and "end" in line:
                    if reading_event and current_event_data:
                        process_event_data(current_event_data, time_dict)
                        num_events += 1
                        reading_event = False
                        current_event_data = []
                    continue
                
                # 如果是数据行（非注释行）
                if not line.startswith("#") and reading_event:
                    parts = line.split()
                    if len(parts) >= 3:
                        try:
                            time_val = float(parts[0])
                            collision_val = float(parts[2])
                            current_event_data.append((time_val, collision_val))
                        except ValueError as e:
                            print(f"警告: 第{line_num}行数据格式错误: {line}")
                            continue
    
        # 处理最后一个事件（如果文件不以"end"结束）
        if reading_event and current_event_data:
            process_event_data(current_event_data, time_dict)
            num_events += 1
            
    except FileNotFoundError:
        print(f"错误: 找不到文件 {filepath}")
        sys.exit(1)
    except Exception as e:
        print(f"读取文件时发生错误: {str(e)}")
        sys.exit(1)
    
    print(f"读取完成，共处理 {num_events} 个事件")
    
    # 计算每个时间点的平均值
    avg_collisions = []
    for time in TIME_STEPS:
        collisions_list = time_dict[time]
        if collisions_list:
            avg = sum(collisions_list) / len(collisions_list)
        else:
            avg = 0.0
        avg_collisions.append(avg)
    
    return TIME_STEPS, avg_collisions, num_events

def process_event_data(event_data: List[Tuple[float, float]], 
                       time_dict: Dict[float, List[float]]) -> None:
    """
    处理单个事件的数据
    
    参数:
    event_data: 事件的(时间, 碰撞数)列表
    time_dict: 时间字典
    """
    for time_val, collision_val in event_data:
        if time_val in time_dict:
            time_dict[time_val].append(collision_val)

def calculate_total_collisions(avg_collisions: List[float], num_events: int) -> List[float]:
    """
    计算总碰撞数
    
    参数:
    avg_collisions: 平均碰撞数列表
    num_events: 事件总数
    
    返回:
    total_collisions: 总碰撞数列表
    """
    return [avg * num_events for avg in avg_collisions]

def export_results(times: List[float], 
                   avg_collisions: List[float], 
                   total_collisions: List[float], 
                   num_events: int,
                   input_file: str,
                   ener: str) -> None:
    """
    导出结果到文件
    
    参数:
    times: 时间点列表
    avg_collisions: 平均碰撞数列表
    total_collisions: 总碰撞数列表
    num_events: 事件总数
    input_file: 输入文件名
    """
    
    # 创建输出文件名
    base_name = os.path.splitext(os.path.basename(input_file))[0]
    output_dir = "results_multi"
    os.makedirs(output_dir, exist_ok=True)
    
    # 导出为文本文件
    txt_file = os.path.join(output_dir, f"{base_name}_results_{ener}.txt")
    with open(txt_file, 'w', encoding='utf-8') as f:
        '''f.write("=" * 60 + "\n")
        f.write("碰撞数统计分析结果\n")
        f.write("=" * 60 + "\n")
        f.write(f"输入文件: {input_file}\n")
        f.write(f"事件总数: {num_events}\n")
        f.write(f"时间点数量: {len(times)}\n")
        f.write("=" * 60 + "\n")
        f.write(f"{'时间':<8} | {'总碰撞数':<12} | {'平均碰撞数':<12}\n")
        f.write("-" * 40 + "\n")
        '''
        for i, time in enumerate(times):
            f.write(f"{time:<8.1f} {total_collisions[i]:<12.4f} {avg_collisions[i]:<12.6f}\n")
            #f.write(f"{time:<8.1f} | {total_collisions[i]:<12.4f} | {avg_collisions[i]:<12.6f}\n")
    
    print(f"结果已保存到文本文件: {txt_file}")
    
    # 导出为CSV文件（适合用Excel打开）
'''    csv_file = os.path.join(output_dir, f"{base_name}_results.csv")
    with open(csv_file, 'w', encoding='utf-8') as f:
        f.write("Time,Total_Collisions,Average_Collisions\n")
        for i, time in enumerate(times):
            f.write(f"{time},{total_collisions[i]},{avg_collisions[i]}\n")
    
    print(f"结果已保存到CSV文件: {csv_file}")
    
    # 导出为numpy二进制格式（便于Python程序读取）
    npz_file = os.path.join(output_dir, f"{base_name}_results.npz")
    np.savez(npz_file, 
             times=times, 
             avg_collisions=avg_collisions, 
             total_collisions=total_collisions,
             num_events=num_events)
    
    print(f"数据已保存到numpy文件: {npz_file}")
'''

def display_results(times: List[float], 
                    avg_collisions: List[float], 
                    total_collisions: List[float], 
                    num_events: int) -> None:
    """
    在控制台显示结果
    
    参数:
    times: 时间点列表
    avg_collisions: 平均碰撞数列表
    total_collisions: 总碰撞数列表
    num_events: 事件总数
    """
    print("\n" + "="*60)
    print("碰撞数统计分析结果")
    print("="*60)
    print(f"事件总数: {num_events}")
    print(f"时间点数量: {len(times)}")
    print("="*60)
    print(f"{'时间':<8} | {'总碰撞数':<12} | {'平均碰撞数':<12}")
    print("-"*40)
    
    for i, time in enumerate(times):
        print(f"{time:<8.1f} | {total_collisions[i]:<12.4f} | {avg_collisions[i]:<12.6f}")
    
    # 显示一些统计信息
    print("\n" + "="*60)
    print("统计摘要:")
    print("-"*60)
    print(f"初始时刻 (t=0.0) 平均碰撞数: {avg_collisions[0]:.6f}")
    print(f"最终时刻 (t={times[-1]}) 平均碰撞数: {avg_collisions[-1]:.6f}")
    print(f"碰撞数总增长: {avg_collisions[-1] - avg_collisions[0]:.6f}")
    print(f"平均碰撞数最大值: {max(avg_collisions):.6f} (t={times[avg_collisions.index(max(avg_collisions))]})")
    print(f"平均碰撞数最小值: {min(avg_collisions):.6f} (t={times[avg_collisions.index(min(avg_collisions))]})")

def main():
    """
    主函数：批量处理1-100文件夹中的数据文件
    """

    base_dir1 = "/lustre/hyihp/qlin/hamm/CriticalFluctuations_frg/energyscan"
    ener=sys.argv[1]
    base_dir = os.path.join(base_dir1,ener)

    for i in range(1, 401):

        folder = os.path.join(base_dir, str(i))
        input_file = os.path.join(folder, "critical_only_nucleons_timeevol_extend/particle_lists_proton_ncoll.oscar")

        if not os.path.exists(input_file):
            print(f"跳过 {input_file} (文件不存在)")
            continue

        print("\n" + "="*70)
        print(f"开始处理文件夹 {i}")
        print("="*70)

        # 1 读取数据
        times, avg_collisions, num_events = read_collision_data(input_file)

        # 2 计算总碰撞
        total_collisions = calculate_total_collisions(avg_collisions, num_events)

        # 3 导出结果
        export_results(times, avg_collisions, total_collisions, num_events, input_file,ener)

    print("\n全部文件处理完成")

if __name__ == "__main__":
    main()
