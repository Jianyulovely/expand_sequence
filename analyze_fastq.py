#!/usr/bin/env python3
"""分析FASTQ文件中的序列长度分布"""

def analyze_fastq_lengths(filename, max_lines=1000):
    """读取FASTQ文件并统计序列长度"""
    lengths = []
    line_count = 0
    
    with open(filename, 'r') as f:
        for line_num, line in enumerate(f):
            line = line.strip()
            if not line:
                continue
                
            # FASTQ格式：@header, sequence, +, quality
            if line.startswith('@'):
                # 下一行是序列
                try:
                    seq_line = next(f).strip()
                    lengths.append(len(seq_line))
                    line_count += 1
                    
                    # 跳过+行和质量行
                    next(f)  # +行
                    next(f)  # 质量行
                    
                    if line_count >= max_lines:
                        break
                except StopIteration:
                    break
    
    return lengths

if __name__ == "__main__":
    # 分析序列长度
    lengths = analyze_fastq_lengths('e:\\processing\\SRR4422008_1.fastq', 1000)
    
    if lengths:
        print(f'分析了 {len(lengths)} 条序列')
        print(f'最小长度: {min(lengths)}')
        print(f'最大长度: {max(lengths)}')
        print(f'平均长度: {sum(lengths)/len(lengths):.1f}')
        
        # 统计长度分布
        from collections import Counter
        length_counts = Counter(lengths)
        print('长度分布 (前10个):')
        for length, count in length_counts.most_common(10):
            print(f'  长度 {length}: {count} 条')
    else:
        print('无法读取序列长度')