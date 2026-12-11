#!/bin/bash
#SBATCH --job-name=batch_analysis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=256G
#SBATCH --cpus-per-task=1
#SBATCH --output=./batch_%A_%a.out
#SBATCH --error=./batch_%A_%a.err
#SBATCH --partition=long
#SBATCH --time=0-01:00:00
#SBATCH --array=1-110

export LUSTRE_HOME=/lustre/hyihp/$USER
export SLURM_WORKING_DIR=$LUSTRE_HOME
export CONTAINER=${LUSTRE_HOME}/smash-2.2-jammy_2022.10.05.sif

echo "=========================================="
echo "开始第 $SLURM_ARRAY_TASK_ID 个分析任务"
echo "时间: $(date)"
echo "=========================================="

# 定义基础路径
BASE_DIR=$LUSTRE_HOME/hamm/Codes/CriticalFluctuations/analysis_frg/3/multi
NP_DIR="$BASE_DIR/NP"
NNETP_DIR="$BASE_DIR/NnetP"

# 为每个任务创建独立的工作目录
TASK_ID=$(printf "%03d" $SLURM_ARRAY_TASK_ID)
WORK_DIR="$BASE_DIR/task_${TASK_ID}"
mkdir -p $WORK_DIR

# 复制必要文件到工作目录
cp -r $NP_DIR/*.py $WORK_DIR/
cp -r $NNETP_DIR/*.py $WORK_DIR/

# 步骤1: 运行NP脚本
echo "任务 ${TASK_ID}: 运行NP脚本..."
cd $WORK_DIR
singularity exec $CONTAINER python3 lap_max_NP.py
if [ $? -ne 0 ]; then
    echo "错误: NP脚本执行失败!"
    exit 1
fi

# 步骤2: 运行NnetP脚本
echo "任务 ${TASK_ID}: 运行NnetP脚本..."
singularity exec $CONTAINER python3 lap_max_NnetP.py
if [ $? -ne 0 ]; then
    echo "错误: NnetP脚本执行失败!"
    exit 1
fi

# 检查输出文件

# 步骤3: 运行比较分析
echo "任务 ${TASK_ID}: 运行比较分析..."
COMPARE_SCRIPT="$BASE_DIR/cal_compare_acc.py"
OUTPUT_FILE="$WORK_DIR/comparison_result_${TASK_ID}.txt"

singularity exec $CONTAINER python3 $COMPARE_SCRIPT "$WORK_DIR/result_samples_NnetP.txt" "$WORK_DIR/result_samples_NP.txt" "$OUTPUT_FILE"

if [ $? -ne 0 ]; then
    echo "错误: 比较分析失败!"
    exit 1
fi

echo "=========================================="
echo "任务 ${TASK_ID} 完成!"
echo "输出文件: $OUTPUT_FILE"
echo "结束时间: $(date)"
echo "=========================================="
