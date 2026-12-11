#import matplotlib.pyplot as plt
from scipy.optimize import root
import numpy as np
#from matplotlib import pyplot as plt
#import mplhep as hep
#plt.style.use(hep.style.ROOT)


class MaxEntropyDistribution:
    """最大熵分布：求解、重构与采样"""
    
    def __init__(self, bounds, mu):
        """
        初始化最大熵分布求解器
        
        参数:
        bounds: 分布范围 [最小值, 最大值]
        mu: 给定的矩，从0阶开始
        """
        self.bounds = bounds
        self.mu = np.array(mu)
        self.lmax = len(mu)
        self.Omega = np.arange(bounds[0], bounds[1] + 1)
        
        # 求解结果
        self.lmbda = None
        self.distribution = None
        self.samples = None
        
    def _Pmax(self, lmbda):
        """计算未归一化的分布"""
        # 计算指数部分: ∑ λ_i * x^i
        exponent = np.zeros_like(self.Omega, dtype=float)
        for i in range(self.lmax):
            exponent += lmbda[i] * self.Omega**i
        return np.exp(exponent)
    
    def _equations(self, lmbda):
        """定义非线性方程组"""
        func = self._Pmax(lmbda)
        F = np.zeros(self.lmax)
        
        for k in range(self.lmax):
            F[k] = np.sum(self.Omega**k * func) - self.mu[k]
        
        return F
    
    def solve(self):
        """求解拉格朗日乘子"""
        # 初始猜测（基于正态分布）
        lambguess = np.zeros(self.lmax)
        lambguess[0] = -np.log(np.sqrt(2 * np.pi))
        
        # 使用root函数求解非线性方程组
        result = root(self._equations, lambguess, method='lm',
                      options={'maxiter': 1000, 'ftol': 1e-12})
        
        if result.success:
            self.lmbda = result.x
            self.distribution = self._Pmax(self.lmbda)
            # 归一化
            self.distribution = self.distribution / np.sum(self.distribution)
            print("✓ 拉格朗日乘子求解成功!")
            return True
        else:
            print("✗ 求解失败:", result.message)
            return False
    
    def sample(self, n_samples=10000):
        """
        从最大熵分布中采样
        
        参数:
        n_samples: 采样数量
        """
        if self.distribution is None:
            print("请先调用solve()方法求解分布")
            return None
        
        # 使用numpy的choice函数采样
        self.samples = np.random.choice(self.Omega, size=n_samples, p=self.distribution)
        
        print(f"✓ 采样完成，共 {n_samples} 个样本")
        return self.samples
    
    def plot_comparison(self, n_show=500):
        """绘制采样直方图与真实分布对比图"""
        if self.samples is None:
            print("请先调用sample()方法进行采样")
            return
        
        #plt.figure(figsize=(10, 8))
        
        # 1. 直方图与真实分布对比
        # plt.subplot(1, 2, 1)
        
        # 绘制采样直方图
        #hist, bins, _ = plt.hist(self.samples, bins=len(self.Omega), 
                                 #density=True, alpha=0.6, 
                                 #color='skyblue', edgecolor='navy',
                                 #label=f'(n={len(self.samples)})')
        
        # 绘制真实概率分布
        #plt.plot(self.Omega, self.distribution, 'r-', linewidth=2.5, label='true')
        #plt.scatter(self.Omega, self.distribution, color='red', s=30, alpha=0.7)
        
        #plt.xlabel('x')
        #plt.ylabel('p(x)')
        # plt.title('采样直方图 vs 真实分布', fontsize=14, fontweight='bold')
        #plt.legend()
        # plt.grid(True, alpha=0.3)
        
        # 添加统计信息
        sample_mean = np.mean(self.samples)
        sample_std = np.std(self.samples)
        true_mean = np.sum(self.Omega * self.distribution)
        true_std = np.sqrt(np.sum((self.Omega - true_mean)**2 * self.distribution))
        
        info_text = f'sample mean: {sample_mean:.2f}\n sample std: {sample_std:.2f}\n'
        info_text += f'true mean: {true_mean:.2f}\true std: {true_std:.2f}\n'
        info_text += f'samples: {len(self.samples)}'
        # 计算经验CDF
        sorted_samples = np.sort(self.samples)
        ecdf = np.arange(1, len(sorted_samples) + 1) / len(sorted_samples)
        true_cdf = np.cumsum(self.distribution)

        
        # 计算并显示KS距离
        cdf_empirical_at_x = np.searchsorted(sorted_samples, self.Omega) / len(self.samples)
        ks_statistic = np.max(np.abs(cdf_empirical_at_x - true_cdf))
        
        cdf_info = f'KS统计量: {ks_statistic:.6f}\n'
        cdf_info += f'最可能值: {self.Omega[np.argmax(self.distribution)]}\n'
        cdf_info += f'采样范围: [{np.min(self.samples)}, {np.max(self.samples)}]'
        
        return ks_statistic
    
    def save_results(self, prefix="maxent"):
        """保存所有结果到文件"""
        if self.lmbda is None:
            print("请先调用solve()方法求解分布")
            return
        
        # 1. 保存拉格朗日乘子
        lambda_file = f"{prefix}_lambda.txt"
        np.savetxt(lambda_file, self.lmbda, header="拉格朗日乘子 λ")
        print(f"✓ 拉格朗日乘子已保存到: {lambda_file}")
        
        # 2. 保存分布函数
        dist_file = f"{prefix}_distribution.csv"
        dist_data = np.column_stack([self.Omega, self.distribution])
        np.savetxt(dist_file, dist_data, delimiter=",", 
                   header="x,probability", comments="")
        print(f"✓ 分布函数已保存到: {dist_file}")
        
        # 3. 保存采样结果（如果存在）
        if self.samples is not None:
            samples_file = f"{prefix}_samples_NnetP.txt"
            np.savetxt(samples_file, self.samples, delimiter=",", 
                       comments="")
            print(f"✓ 采样结果已保存到: {samples_file}")
            
            # 保存采样统计信息
            stats_file = f"{prefix}_statistics.txt"
            with open(stats_file, 'w') as f:
                f.write("最大熵分布采样统计信息\n")
                f.write("=" * 50 + "\n")
                f.write(f"样本数量: {len(self.samples)}\n")
                f.write(f"样本均值: {np.mean(self.samples):.6f}\n")
                f.write(f"样本方差: {np.var(self.samples):.6f}\n")
                f.write(f"样本标准差: {np.std(self.samples):.6f}\n")
                f.write(f"最小值: {np.min(self.samples)}\n")
                f.write(f"最大值: {np.max(self.samples)}\n")
                f.write(f"中位数: {np.median(self.samples)}\n")
                f.write("\n矩验证:\n")
                for k in range(len(self.mu)):
                    moment = np.sum(self.Omega**k * self.distribution)
                    f.write(f"M{k}: {moment:.10f} (目标: {self.mu[k]:.10f})\n")
            print(f"✓ 统计信息已保存到: {stats_file}")
    
    def print_summary(self):
        """打印结果摘要"""
        if self.lmbda is None:
            print("请先调用solve()方法求解分布")
            return
        
        print("\n" + "=" * 60)
        print("最大熵分布结果摘要")
        print("=" * 60)
        
        print(f"分布范围: [{self.bounds[0]}, {self.bounds[1]}]")
        print(f"离散点数: {len(self.Omega)}")
        print(f"矩的阶数: {self.lmax}")
        
        print("\n拉格朗日乘子:")
        for i, val in enumerate(self.lmbda):
            print(f"  λ_{i}: {val:.6e}")
        
        print("\n分布统计量:")
        mean = np.sum(self.Omega * self.distribution)
        variance = np.sum((self.Omega - mean)**2 * self.distribution)
        print(f"  均值: {mean:.6f}")
        print(f"  方差: {variance:.6f}")
        print(f"  标准差: {np.sqrt(variance):.6f}")
        
        print("\n矩验证:")
        for k in range(min(self.lmax, 5)):  # 显示前5个矩
            computed = np.sum(self.Omega**k * self.distribution)
            error = abs(computed - self.mu[k])
            print(f"  M{k}: 计算={computed:.6f}, 目标={self.mu[k]:.6f}, 误差={error:.2e}")
        
        if self.samples is not None:
            print(f"\n采样统计 (n={len(self.samples)}):")
            print(f"  样本均值: {np.mean(self.samples):.6f}")
            print(f"  样本标准差: {np.std(self.samples):.6f}")
            print(f"  样本最小值: {np.min(self.samples)}")
            print(f"  样本最大值: {np.max(self.samples)}")
        
        print("=" * 60)

# 主函数：从命令行读取参数并执行完整流程
def main():
    import sys
    
    print("最大熵分布求解与采样")
    print("=" * 50)
    
    # 检查命令行参数
    if len(sys.argv) == 3:
        # 从命令行读取参数
        bounds = list(map(int, sys.argv[1].split()))
        mu_str = sys.argv[2].split()
        
        # 尝试读取文件或直接解析矩
        if len(mu_str) == 1 and mu_str[0].endswith('.txt'):
            # 从文件读取矩
            mu_file = mu_str[0]
            try:
                mu = np.loadtxt(mu_file)
                print(f"从文件 {mu_file} 读取矩")
            except:
                print(f"无法读取文件 {mu_file}")
                return
        else:
            # 直接解析矩
            mu = list(map(float, mu_str))
            
        print(f"分布范围: {bounds}")
        print(f"矩 (共{len(mu)}个): {mu[:5]}...")  # 只显示前5个
        
    else:
        # 使用默认示例参数
        print("使用默认示例参数:")
        bounds = [10, 70]
        mu = [1.0, 37.34427104724965, 1444.0697757548087, 
              57644.677676595114, 2369537.0886191037]
        print(f"分布范围: {bounds}")
        print(f"矩: {mu}")
        print("\n提示: 您可以通过命令行指定参数:")
        print('  python maxent_full.py "10 70" "1.0 37.344 1444.07 57644.68 2369537.09"')
        print('  或者从文件读取矩: python maxent_full.py "10 70" "moments.txt"')
    
    print("\n" + "=" * 50)
    
    # 创建求解器
    solver = MaxEntropyDistribution(bounds, mu)
    
    # 1. 求解拉格朗日乘子
    print("\n[步骤1] 求解拉格朗日乘子...")
    if not solver.solve():
        print("求解失败，程序终止")
        return
    
    # 2. 打印结果摘要
    solver.print_summary()
    
    # 3. 询问采样数量
    print("\n[步骤2] 采样设置")
    try:
        n_samples = int(input("请输入采样数量 (默认: 10000): ") or "10000")
    except:
        n_samples = 10000
        print(f"使用默认采样数量: {n_samples}")
    
    # 4. 进行采样
    print(f"\n[步骤3] 从分布中采样 {n_samples} 个样本...")
    samples = solver.sample(n_samples=n_samples)
    
    # 5. 绘制对比图
    print("\n[步骤4] 绘制采样结果对比图...")
    ks_stat = solver.plot_comparison()
    
    # 6. 询问是否保存结果
    print("\n[步骤5] 保存结果")
    save_option = input("是否保存结果到文件？(y/n, 默认: y): ").lower()
    if save_option != 'n':
        prefix = input("请输入文件前缀 (默认: maxent): ") or "maxent"
        solver.save_results(prefix=prefix)
    
    print("\n✓ 所有步骤完成！")
    return solver

# 直接使用的函数
def process_maxent(bounds, mu, n_samples=10000, plot=True, save=False, prefix="maxent"):
    """
    直接处理最大熵分布的函数
    
    参数:
    bounds: 分布范围 [最小值, 最大值]
    mu: 给定的矩
    n_samples: 采样数量
    plot: 是否绘制对比图
    save: 是否保存结果
    prefix: 保存文件的前缀
    
    返回:
    solver: 求解器对象
    """
    # 创建求解器
    solver = MaxEntropyDistribution(bounds, mu)
    
    # 求解
    if not solver.solve():
        print("求解失败")
        return None
    
    # 采样
    solver.sample(n_samples=n_samples)
    
    # 绘图
    if plot:
        solver.plot_comparison()
    
    # 保存
    if save:
        solver.save_results(prefix=prefix)
    
    # 打印摘要
    solver.print_summary()
    
    return solver

bounds = [0, 120]
# mu = [1.0, 41.2105, 36.5726,
#       27.1902, 4027.72981228]
# mu = [1.0, 41.44082417096604, 1753.8339725194528,
#      75732.27933684964, 3333839.682626393]
mu = [1.000000000000000000e+00,
5.463081010295040585e+01,
3.058388544910555538e+03,
1.752899793778673629e+05,
1.027684403971094638e+07]
# 创建求解器
solver = MaxEntropyDistribution(bounds, mu)

# 求解
solver.solve()

# 查看拉格朗日乘子
print("拉格朗日乘子:", solver.lmbda)

# 采样
samples = solver.sample(n_samples=100000)

# 绘制对比图
solver.plot_comparison()

# 保存结果
solver.save_results(prefix="result")

# 打印摘要
solver.print_summary()
