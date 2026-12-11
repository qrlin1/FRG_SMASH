import sys
import numpy as np
from collections import defaultdict
import multiprocessing as mp
from functools import partial


def valid_input(sample_net, sample_tot):
    """验证输入条件"""
    net_evenodd = abs(sample_net % 2)
    tot_evenodd = abs(sample_tot % 2)
    is_greater = abs(sample_tot) >= abs(sample_net)
    is_equal = net_evenodd == tot_evenodd
    return is_greater and is_equal


def process_chunk(args):
    """处理数据块的并行函数"""
    net_chunk, tot_arr, start_idx = args
    net_valid = []
    tot_valid = []
    used_indices = []
    
    for net in net_chunk:
        net_parity = abs(net % 2)
        
        # 查找满足条件的候选者
        candidates_mask = (np.abs(tot_arr) >= abs(net)) & (np.abs(tot_arr % 2) == net_parity)
        candidate_indices = np.where(candidates_mask)[0]
        
        if len(candidate_indices) > 0:
            # 取第一个满足条件的候选者
            idx = candidate_indices[0]
            net_valid.append(net)
            tot_valid.append(tot_arr[idx])
            used_indices.append(idx)
    
    return net_valid, tot_valid, used_indices


def find_valid_pairs_parallel(tot_sample, net_sample, nsample_max, num_processes=None):
    """并行版本：使用多进程处理"""
    if num_processes is None:
        num_processes = mp.cpu_count()
    
    # 转换为numpy数组
    tot_arr = np.array(tot_sample, dtype=np.int64)
    net_arr = np.array(net_sample[:nsample_max], dtype=np.int64)
    
    # 将net_sample分成多个块
    chunk_size = len(net_arr) // num_processes
    chunks = []
    for i in range(num_processes):
        start = i * chunk_size
        end = start + chunk_size if i < num_processes - 1 else len(net_arr)
        chunks.append((net_arr[start:end], tot_arr.copy(), start))
    
    print(f"Using {num_processes} processes, chunk size: {chunk_size}")
    
    # 创建进程池
    with mp.Pool(processes=num_processes) as pool:
        results = pool.map(process_chunk, chunks)
    
    # 合并结果
    net_valid = []
    tot_valid = []
    all_used_indices = []
    
    for net_chunk, tot_chunk, used_indices in results:
        net_valid.extend(net_chunk)
        tot_valid.extend(tot_chunk)
        all_used_indices.extend(used_indices)
    
    print(f"Total pairs found: {len(net_valid)}")
    return np.array(net_valid, dtype=np.int64), np.array(tot_valid, dtype=np.int64)


def find_valid_pairs_optimized(tot_sample, net_sample, nsample_max):
    """单进程优化版本"""
    tot_arr = np.array(tot_sample, dtype=np.int64)
    net_arr = np.array(net_sample[:nsample_max], dtype=np.int64)
    
    net_parity = np.abs(net_arr % 2)
    
    net_valid = []
    tot_valid = []
    used_mask = np.zeros(len(tot_arr), dtype=bool)
    
    for i in range(len(net_arr)):
        if i % 100000 == 0 and i > 0:
            print(f" # pairs found of Nnet/Ntot = {i} / {nsample_max}", end="\r")
        
        net = net_arr[i]
        parity = net_parity[i]
        
        candidates_mask = ~used_mask & (np.abs(tot_arr) >= abs(net)) & (np.abs(tot_arr % 2) == parity)
        candidate_indices = np.where(candidates_mask)[0]
        
        if len(candidate_indices) > 0:
            idx = candidate_indices[0]
            net_valid.append(net)
            tot_valid.append(tot_arr[idx])
            used_mask[idx] = True
    
    print()
    return np.array(net_valid, dtype=np.int64), np.array(tot_valid, dtype=np.int64)


def main():
    if len(sys.argv) != 4:
        print("Usage: python search_for_pairs.py net.txt tot.txt output.txt")
        sys.exit(1)

    fname_net = sys.argv[1]
    fname_tot = sys.argv[2]
    fname_out = sys.argv[3]

    # ---- read input files ----
    net_sample = np.loadtxt(fname_net, dtype=np.float64).astype(np.int64).tolist()
    tot_sample = np.loadtxt(fname_tot, dtype=np.float64).astype(np.int64).tolist()

    max_sample = 10000000

    # ---- find valid pairs ----
    # 根据数据大小和CPU核心数选择算法
    data_size = len(net_sample)
    cpu_count = mp.cpu_count()
    
    print(f"Data size: {data_size}, CPU cores: {cpu_count}")
    
    if data_size > 500000 and cpu_count > 1:
        print("Using parallel processing...")
        net_valid, tot_valid = find_valid_pairs_parallel(tot_sample, net_sample, max_sample)
    else:
        print("Using optimized single process...")
        net_valid, tot_valid = find_valid_pairs_optimized(tot_sample, net_sample, max_sample)

    # ---- write output ----
    with open(fname_out, "w") as f:
        for net, tot in zip(net_valid, tot_valid):
            np_val = int(tot)
            npb_val = int(tot - net)
            f.write(f"{np_val}\t{npb_val}\n")
    
    print(f"Output written to {fname_out}")


if __name__ == "__main__":
    main()
