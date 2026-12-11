# -*- coding: utf-8 -*-

import numpy as np
import math

def convert_central_to_raw_moments(central_moments, mean=None):
    """
    将中心矩转换为原始矩
    
    参数:
    central_moments: 中心矩列表 [m₀=1, m₁=0, m₂, m₃, m₄, ...]
    mean: 均值（如果未提供，则从central_moments[1]推断或设为0）
    
    返回:
    raw_moments: 原始矩列表 [μ₀=1, μ₁, μ₂, μ₃, μ₄, ...]
    """
    # 如果输入的第一个元素不是1，可能是不同的格式
    if abs(central_moments[0] - 1.0) > 1e-10:
        print("警告: 中心矩的第一个元素应该是1，但得到的是 {}".format(central_moments[0]))
    
    n = len(central_moments)
    raw_moments = np.zeros(n)
    
    # 检查第二个元素是否为0（应该是中心矩的一阶矩）
    if abs(central_moments[1]) < 1e-10:
        # 标准格式：central_moments[1] = 0
        if mean is None:
            raise ValueError("中心矩的一阶为0，需要提供均值参数")
    else:
        # 非标准格式：可能第二个元素是均值
        print("注意: 中心矩的第二个元素是 {},不是0".format(central_moments[1]))
        if mean is None:
            # 假设第二个元素是均值
            mean = central_moments[1]
            # 调整中心矩列表
            actual_central = [1.0, 0.0] + list(central_moments[2:])
            print("假设第二个元素是均值: {}".format(mean))
            print("调整后的中心矩: {}".format(actual_central))
            # 使用调整后的中心矩
            central_moments = actual_central
    
    # 零阶原始矩 = 1
    raw_moments[0] = 1.0
    
    if n > 0:
        # 一阶原始矩 = 均值
        if mean is not None:
            raw_moments[1] = mean
        else:
            # 如果没有提供均值，设为0
            raw_moments[1] = 0.0
            print("警告: 未提供均值，设为一阶原始矩为0")
    
    # 使用二项式公式计算高阶原始矩
    # μ'_n = Σ_{k=0}^{n} C(n, k) * m_k * (mean)^{n-k}
    for n_order in range(2, n):
        raw_moment = 0.0
        for k in range(n_order + 1):
            if k < len(central_moments):
                coeff = math.comb(n_order, k)
                raw_moment += coeff * central_moments[k] * (mean ** (n_order - k))
        raw_moments[n_order] = raw_moment
    
    return raw_moments

def convert_raw_to_central_moments(raw_moments):
    """
    将原始矩转换为中心矩
    
    参数:
    raw_moments: 原始矩列表 [μ₀=1, μ₁, μ₂, μ₃, μ₄, ...]
    
    返回:
    central_moments: 中心矩列表 [m₀=1, m₁=0, m₂, m₃, m₄, ...]
    """
    n = len(raw_moments)
    central_moments = np.zeros(n)
    
    # 零阶中心矩 = 1
    central_moments[0] = 1.0
    
    if n > 1:
        mean = raw_moments[1]  # 均值
        
        # 一阶中心矩 = 0
        central_moments[1] = 0.0
        
        # 计算高阶中心矩
        for n_order in range(2, n):
            central_moment = 0.0
            for k in range(n_order + 1):
                if k < len(raw_moments):
                    coeff = math.comb(n_order, k)
                    sign = (-1) ** (n_order - k)
                    central_moment += coeff * sign * raw_moments[k] * (mean ** (n_order - k))
            central_moments[n_order] = central_moment
    
    return central_moments

def analyze_moments(moments, moment_type='unknown'):
    """
    分析矩数据
    """
    print("\n" + "="*60)
    print("矩数据分析 ({})".format(moment_type))
    print("="*60)
    
    if len(moments) >= 2:
        print("零阶矩 (m₀/μ₀): {:.10f}".format(moments[0]))
        print("一阶矩: {:.10f}".format(moments[1]))
        
        if len(moments) >= 3:
            print("二阶矩: {:.10f}".format(moments[2]))
            
            # 如果是原始矩，计算方差
            if moment_type == 'raw' and moments[0] > 0:
                mean = moments[1]
                variance = moments[2] - mean**2
                print("计算得到的方差: {:.10f}".format(variance))
            # 如果是中心矩，二阶矩就是方差
            elif moment_type == 'central':
                print("方差 (m₂): {:.10f}".format(moments[2]))
        
        if len(moments) >= 4:
            print("三阶矩: {:.10f}".format(moments[3]))
            if moment_type == 'central' and len(moments) >= 3 and moments[2] > 0:
                # 计算偏度
                skewness = moments[3] / (moments[2]**1.5)
                print("偏度 (m₃/σ³): {:.10f}".format(skewness))
        
        if len(moments) >= 5:
            print("四阶矩: {:.10f}".format(moments[4]))
            if moment_type == 'central' and len(moments) >= 3 and moments[2] > 0:
                # 计算峰度
                kurtosis = moments[4] / (moments[2]**2)
                print("峰度 (m₄/σ⁴): {:.10f}".format(kurtosis))
    
    print("="*60)

# 主程序
if __name__ == "__main__":
    # 您提供的中心矩
    central_moments = [
        1.0,                    # m₀
        54.630810102950406,      # m₁ (应该是0，但这里可能是均值)
        73.86313240592723,     # m₂ = 方差
        137.3300396654252,    # m₃
        16763.92227535053  # m₄
    ]
    # mu = [1.0, 41.2105, 36.5726, 
#       27.1902, 4027.729812]

    print("原始输入:")
    print("central_moments = {}".format(central_moments))
    
    # 先计算m₄的数值
    m4_value = 16763.92227535053
    print("\nm₄的实际值: {:.10f}".format(m4_value))
    
    # 分析输入的数据
    analyze_moments(central_moments, 'unknown')
    
    # 由于第二个元素不是0，我们假设它是均值
    mean = central_moments[1]
    
    # 创建标准格式的中心矩
    standard_central = [
        1.0,                         # m₀ = 1
        0.0,                         # m₁ = 0
        central_moments[2],          # m₂
        central_moments[3],          # m₃
        m4_value                     # m₄
    ]
    
    print("\n标准格式的中心矩:")
    print("standard_central = {}".format(standard_central))
    analyze_moments(standard_central, 'central')
    
    # 转换为原始矩
    raw_moments = convert_central_to_raw_moments(standard_central, mean=mean)
    
    print("\n转换后的原始矩:")
    print("raw_moments = {}".format(raw_moments))
    analyze_moments(raw_moments, 'raw')
    
    # 验证转换的正确性
    print("\n验证转换的正确性:")
    
    # 将原始矩转回中心矩
    reconverted_central = convert_raw_to_central_moments(raw_moments)
    
    print("重新转换的中心矩: {}".format(reconverted_central))
    
    # 计算误差
    errors = []
    for i, (orig, recon) in enumerate(zip(standard_central, reconverted_central)):
        error = abs(orig - recon)
        errors.append(error)
        print("m_{:d}: 原始={:.10f}, 重新转换={:.10f}, 误差={:.2e}".format(i, orig, recon, error))
    
    max_error = max(errors)
    print("\n最大转换误差: {:.2e}".format(max_error))
    
    if max_error < 1e-10:
        print("✓ 转换正确!")
    else:
        print("⚠ 转换有较大误差")
    
    # 显示最终结果
    print("\n" + "="*60)
    print("最终结果:")
    print("="*60)
    print("均值 (μ): {:.10f}".format(mean))
    print("方差 (σ²): {:.10f}".format(standard_central[2]))
    print("标准差 (σ): {:.10f}".format(np.sqrt(standard_central[2])))
    
    # 计算偏度和峰度
    if len(standard_central) >= 4:
        skewness = standard_central[3] / (standard_central[2]**1.5)
        print("偏度: {:.10f}".format(skewness))
    
    if len(standard_central) >= 5:
        kurtosis = standard_central[4] / (standard_central[2]**2)
        print("峰度: {:.10f}".format(kurtosis))
    
    print("\n用于最大熵分布的原始矩:")
    print("μ = {}".format(list(raw_moments)))
    
    # 保存结果
    np.savetxt("converted_raw_moments.txt", raw_moments, 
               header="原始矩 [μ₀, μ₁, μ₂, μ₃, μ₄]")
    print("\n原始矩已保存到: converted_raw_moments.txt")

