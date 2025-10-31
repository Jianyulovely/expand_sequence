#!/usr/bin/env python3
"""调试序列扩充过程，分析为什么结果中有大量NNN填充"""

import csv
import os
import sys

def analyze_matching_results():
    """分析匹配结果，找出为什么有大量NNN填充"""
    
    # 读取原始TSV文件
    original_file = "e:\\processing\\AARS_K562.tsv"
    expanded_file = "e:\\processing\\AARS_K562_expanded.tsv"
    
    print("=== 分析序列扩充结果 ===")
    
    # 读取原始文件的前几行
    print("\n1. 原始TSV文件中的序列长度：")
    with open(original_file, 'r') as f:
        reader = csv.reader(f, delimiter='\t')
        for i, row in enumerate(reader):
            if i >= 5:  # 只分析前5行
                break
            if len(row) >= 3:
                seq = row[2]
                print(f"  行{i+1}: 长度={len(seq)}, 序列={seq[:50]}...")
    
    # 读取扩充后的文件
    print("\n2. 扩充后文件中的序列分析：")
    n_count_stats = []
    original_lengths = []
    expanded_lengths = []
    
    with open(expanded_file, 'r') as f:
        reader = csv.reader(f, delimiter='\t')
        for i, row in enumerate(reader):
            if len(row) >= 3:
                seq = row[2]
                original_seq = seq.rstrip('N')  # 移除末尾的N
                n_count = seq.count('N')
                original_length = len(original_seq)
                expanded_length = len(seq)
                
                original_lengths.append(original_length)
                expanded_lengths.append(expanded_length)
                n_count_stats.append(n_count)
                
                if i < 10:  # 只显示前10行的详细分析
                    print(f"  行{i+1}: 原长={original_length}, 扩长={expanded_length}, N数量={n_count}")
                    if n_count > 0:
                        # 找到第一个N的位置
                        first_n = seq.find('N')
                        print(f"          第一个N在位置{first_n}, 前面部分: {seq[max(0, first_n-10):first_n]}")
                        print(f"          后面部分: {seq[first_n:first_n+20]}...")
    
    # 统计信息
    print(f"\n3. 整体统计：")
    print(f"  总序列数: {len(n_count_stats)}")
    print(f"  平均原始长度: {sum(original_lengths)/len(original_lengths):.1f}")
    print(f"  平均扩充长度: {sum(expanded_lengths)/len(expanded_lengths):.1f}")
    print(f"  平均N数量: {sum(n_count_stats)/len(n_count_stats):.1f}")
    
    # 分析N数量分布
    high_n_count = sum(1 for n in n_count_stats if n > 50)
    full_n_count = sum(1 for n in n_count_stats if n >= 100)
    
    print(f"  N数量>50的序列: {high_n_count} ({high_n_count/len(n_count_stats)*100:.1f}%)")
    print(f"  N数量>=100的序列: {full_n_count} ({full_n_count/len(n_count_stats)*100:.1f}%)")

if __name__ == "__main__":
    analyze_matching_results()