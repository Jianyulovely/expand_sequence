#!/usr/bin/env python3
"""
从源tsv文件中挑出不存在于已处理tsv文件中的行
通过比较每行的第二列内容进行去重
"""

import sys
import time

def read_second_column(file_path):
    """
    读取文件的第二列内容并返回集合
    """
    second_column_set = set()
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            for line_num, line in enumerate(f, 1):
                line = line.strip()
                if not line:
                    continue
                columns = line.split('\t')
                if len(columns) >= 2:
                    second_column_set.add(columns[1])
                else:
                    print(f"警告: 文件 {file_path} 第 {line_num} 行列数不足")
        return second_column_set
    except FileNotFoundError:
        print(f"错误: 文件 {file_path} 不存在")
        sys.exit(1)
    except Exception as e:
        print(f"读取文件 {file_path} 时出错: {e}")
        sys.exit(1)

def find_unique_lines(source_file, processed_file, output_file):
    """
    找出源文件中不存在于已处理文件中的行
    """
    print("开始读取已处理文件...")
    start_time = time.time()
    
    # 读取已处理文件的第二列内容到集合中
    processed_set = read_second_column(processed_file)
    
    read_time = time.time() - start_time
    print(f"已处理文件读取完成，耗时: {read_time:.2f} 秒")
    print(f"已处理文件包含 {len(processed_set)} 个唯一第二列值")
    
    print("\n开始比较源文件...")
    start_time = time.time()
    
    unique_lines = []
    total_lines = 0
    unique_count = 0
    
    try:
        with open(source_file, 'r', encoding='utf-8') as f:
            for line_num, line in enumerate(f, 1):
                line = line.strip()
                if not line:
                    continue
                
                total_lines += 1
                columns = line.split('\t')
                
                if len(columns) >= 2:
                    second_column = columns[1]
                    
                    # 如果第二列内容不在已处理文件中，则保留该行
                    if second_column not in processed_set:
                        unique_lines.append(line)
                        unique_count += 1
                else:
                    print(f"警告: 源文件第 {line_num} 行列数不足")
                
                # 每处理10000行输出一次进度
                if total_lines % 10000 == 0:
                    print(f"已处理 {total_lines} 行，找到 {unique_count} 个唯一行")
    
    except FileNotFoundError:
        print(f"错误: 源文件 {source_file} 不存在")
        sys.exit(1)
    except Exception as e:
        print(f"读取源文件 {source_file} 时出错: {e}")
        sys.exit(1)
    
    compare_time = time.time() - start_time
    print(f"比较完成，耗时: {compare_time:.2f} 秒")
    
    print(f"\n统计信息:")
    print(f"源文件总行数: {total_lines}")
    print(f"已处理文件唯一第二列数: {len(processed_set)}")
    print(f"找到的唯一行数: {unique_count}")
    
    # 写入输出文件
    if unique_lines:
        print(f"\n开始写入输出文件 {output_file}...")
        start_time = time.time()
        
        try:
            with open(output_file, 'w', encoding='utf-8') as f:
                for line in unique_lines:
                    f.write(line + '\n')
            
            write_time = time.time() - start_time
            print(f"写入完成，耗时: {write_time:.2f} 秒")
            print(f"成功保存 {len(unique_lines)} 行到 {output_file}")
        except Exception as e:
            print(f"写入输出文件时出错: {e}")
            sys.exit(1)
    else:
        print("警告: 没有找到任何唯一行，输出文件将为空")

def main():
    """
    主函数
    """
    # 默认文件路径
    source_file = "AARS_K562.tsv"
    processed_file = "AARS_K562_1156.tsv"
    output_file = "unique_lines.tsv"
    
    # 如果提供了命令行参数，则使用参数
    if len(sys.argv) >= 4:
        source_file = sys.argv[1]
        processed_file = sys.argv[2]
        output_file = sys.argv[3]
    elif len(sys.argv) == 2 and sys.argv[1] in ['-h', '--help']:
        print("用法: python select_rest.py [源文件] [已处理文件] [输出文件]")
        print("默认: python select_rest.py AARS_K562.tsv AARS_K562_1156.tsv unique_lines.tsv")
        return
    
    print("=" * 60)
    print("TSV文件去重工具")
    print("=" * 60)
    print(f"源文件: {source_file}")
    print(f"已处理文件: {processed_file}")
    print(f"输出文件: {output_file}")
    print("=" * 60)
    
    # 执行去重操作
    find_unique_lines(source_file, processed_file, output_file)
    
    print("\n" + "=" * 60)
    print("处理完成!")
    print("=" * 60)

if __name__ == "__main__":
    main()