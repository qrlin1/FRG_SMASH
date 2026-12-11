# 快速统计所有comparison_result文件的行数
for dir in ./task_*/; do 
    task_id=$(basename $dir | grep -o '[0-9]\+'); 
    file=$(find $dir -name "comparison_result_*.txt" | head -1); 
    if [ -f "$file" ]; then 
        lines=$(wc -l < "$file"); 
        echo "任务 $task_id: $lines 行 ($file)"; 
    fi; 
done
