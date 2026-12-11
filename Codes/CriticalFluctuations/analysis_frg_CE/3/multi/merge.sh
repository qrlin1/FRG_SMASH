#!/bin/bash
# 简单拼接所有文件（无空行）

OUTPUT_FILE="./all_results_combined.txt"
echo "正在拼接文件到: $OUTPUT_FILE"

# 清空输出文件
> "$OUTPUT_FILE"

total_files=0
total_lines=0

# 按数字顺序处理task目录
for dir in $(ls -d ./task_*/ | sort -V); do
    task_id=$(basename "$dir" | grep -o '[0-9]\+')
    
    # 查找comparison_result文件
    file=$(find "$dir" -name "comparison_result_*.txt" | head -1)
    
    if [ -f "$file" ]; then
        # 统计行数
        lines=$(wc -l < "$file")
        
        # 输出进度
        echo "添加任务 $task_id: $lines 行"
        
        # 直接拼接文件内容（不加空行）
        cat "$file" >> "$OUTPUT_FILE"
        
        total_files=$((total_files + 1))
        total_lines=$((total_lines + lines))
    fi
done

# 最终统计
final_lines=$(wc -l < "$OUTPUT_FILE")
output_size=$(du -h "$OUTPUT_FILE" | cut -f1)

echo ""
echo "完成! 拼接了 $total_files 个文件"
echo "输出文件: $OUTPUT_FILE"
echo "总行数: $final_lines"
echo "文件大小: $output_size"
