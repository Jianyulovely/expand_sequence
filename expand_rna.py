import csv
import os
import sys
from multiprocessing import Pool, cpu_count
import concurrent.futures
from functools import lru_cache

def load_total_sequences_from_fastq(fastq_file, max_sequences=100000):
    """
    从fastq文件中加载总序列。
    fastq格式：每4行一个记录，第2行是序列
    
    Args:
        fastq_file (str): fastq文件名
        max_sequences (int): 最大加载的序列数量，用于控制内存使用。如果为0或负数，则加载所有序列
    
    Returns:
        dict: 行号到序列的映射
    """
    total_sequences = {}
    line_number = 0
    
    with open(fastq_file, mode='r', encoding='utf-8') as infile:
        # 批量读取整个文件，提高I/O性能
        lines = infile.readlines()
        
    i = 0
    while i < len(lines):
        # 限制加载的序列数量（仅在max_sequences > 0时生效）
        if max_sequences > 0 and line_number >= max_sequences:
            print(f"警告：达到最大序列加载限制 ({max_sequences})，只加载部分数据")
            break
            
        if i + 3 >= len(lines):
            break
            
        header_line = lines[i].strip()
        sequence_line = lines[i + 1].strip()
        plus_line = lines[i + 2].strip()
        quality_line = lines[i + 3].strip()
        
        # 验证FASTQ格式
        if (header_line.startswith('@') and 
            plus_line.startswith('+') and 
            len(sequence_line) == len(quality_line)):
            
            line_number += 1
            # 只存储序列行，跳过以@、+、？开头的序列
            if sequence_line and sequence_line[0] not in ['@', '+', '？']:
                total_sequences[f"line_{line_number}"] = sequence_line
        
        i += 4
    
    print(f"从 {fastq_file} 加载了 {len(total_sequences)} 条序列")
    if max_sequences <= 0:
        print(f"注意：已加载所有可用序列（无限制模式）")
    return total_sequences

def load_total_sequences(total_seq_file, max_sequences=100000):
    """
    加载总序列文件，支持fastq和txt格式。
    
    Args:
        total_seq_file (str): 总序列文件名
        max_sequences (int): 最大加载的序列数量，用于控制内存使用。如果为0或负数，则加载所有序列
    
    Returns:
        dict: 行号到序列的映射
    """
    # 根据文件扩展名判断格式
    if total_seq_file.lower().endswith('.fastq') or total_seq_file.lower().endswith('.fq'):
        return load_total_sequences_from_fastq(total_seq_file, max_sequences)
    else:
        # 原txt格式处理
        total_sequences = {}
        line_count = 0
        with open(total_seq_file, mode='r', encoding='utf-8') as infile:
            for line_num, line in enumerate(infile, 1):
                # 限制加载的序列数量（仅在max_sequences > 0时生效）
                if max_sequences > 0 and line_count >= max_sequences:
                    print(f"警告：达到最大序列加载限制 ({max_sequences})，只加载部分数据")
                    break
                    
                line = line.strip()
                if line and line[0] not in ['@', '+', '?']:  # 跳过以@、+、?开头的行
                    total_sequences[f"line_{line_num}"] = line
                    line_count += 1
        
        print(f"从 {total_seq_file} 加载了 {len(total_sequences)} 条序列")
        if max_sequences <= 0:
            print(f"注意：已加载所有可用序列（无限制模式）")
        return total_sequences



def preprocess_total_sequences(total_sequences, window_size=20, max_sequences=100000):
    """
    预处理总序列，构建哈希索引以加速搜索 - 使用更高效的数据结构
    
    Args:
        total_sequences (dict): 总序列字典
        window_size (int): 滑动窗口大小
        max_sequences (int): 最大处理的序列数量，用于控制内存使用。如果为0或负数，则处理所有序列
    
    Returns:
        tuple: (full_total_sequence, char_to_line_info, window_position_index, line_items)
    """
    from collections import defaultdict
    
    # 将所有序列拼接成一个完整的字符串
    full_total_sequence = ""
    char_to_line_info = {}  # 字符位置到行信息的映射
    window_position_index = defaultdict(list)  # 使用defaultdict避免重复键检查
    line_items = []
    
    current_char_pos = 0
    processed_count = 0
    
    # 按行号排序处理，确保顺序一致
    sorted_items = sorted(total_sequences.items())
    
    # 预计算窗口大小减1，避免循环内重复计算
    window_minus_1 = window_size - 1
    
    for line_key, sequence in sorted_items:
        # 限制处理的序列数量以避免内存不足（仅在max_sequences > 0时生效）
        if max_sequences > 0 and processed_count >= max_sequences:
            print(f"警告：达到最大序列处理限制 ({max_sequences})，只处理部分数据")
            break
            
        line_start_pos = current_char_pos
        full_total_sequence += sequence
        
        # 记录每个字符位置对应的行信息
        seq_len = len(sequence)
        for i in range(seq_len):
            char_to_line_info[current_char_pos + i] = (line_key, i)
        
        # 为该序列构建滑动窗口索引 - 使用更高效的循环
        if seq_len >= window_size:
            max_start = seq_len - window_size
            for i in range(max_start + 1):
                window = sequence[i:i + window_size]
                window_position_index[window].append((line_key, i))
        
        current_char_pos += seq_len
        line_items.append((line_key, sequence))
        processed_count += 1
    
    print(f"预处理完成：处理了 {processed_count} 条序列，总长度: {len(full_total_sequence)}")
    if max_sequences <= 0:
        print(f"注意：已处理所有可用序列（无限制模式）")
    return full_total_sequence, char_to_line_info, dict(window_position_index), line_items

def find_matching_sequence_by_suffix(partial_sequence, preprocessed_data, is_fastq_format=False):
    """
    使用预处理的哈希索引查找匹配序列 - 采用KMP算法优化匹配速度。
    
    Args:
        partial_sequence (str): 部分序列
        preprocessed_data (tuple): 预处理的数据 (full_total_sequence, char_to_line_info, window_position_index, line_items)
        is_fastq_format (bool): 是否为fastq格式，如果是则优先使用序列末尾20碱基进行匹配
    
    Returns:
        tuple: (匹配的行序列, 行号, 匹配位置) 或 (None, None, None)
    """
    if not preprocessed_data or len(partial_sequence) < 20:
        return None, None, None
    
    full_total_sequence, char_to_line_info, window_position_index, line_items = preprocessed_data
    
    # 提取所有可能的20碱基窗口
    window_size = 20
    possible_windows = []
    
    if is_fastq_format and len(partial_sequence) >= 20:
        # 对于fastq格式，优先使用序列末尾的20个碱基进行匹配
        # 先生成从序列末尾开始的窗口，按从后到前的顺序
        for start_pos in range(len(partial_sequence) - 20, -1, -1):
            if start_pos >= 0:
                window = partial_sequence[start_pos:start_pos + 20]
                possible_windows.append((window, start_pos))
    else:
        # 对于普通格式，使用传统的从前往后方式
        for i in range(len(partial_sequence) - window_size + 1):
            window = partial_sequence[i:i + window_size]
            possible_windows.append((window, i))
        # 从后往前查找（优先匹配序列末尾）
        possible_windows.reverse()
    
    # 使用哈希索引快速查找（已具备O(1)查找复杂度）
    for window, start_pos in possible_windows:
        if window in window_position_index:
            # 找到匹配，返回所有匹配位置，以便后续选择最优的
            for line_key, match_pos_in_line in window_position_index[window]:
                # 找到对应的行序列
                for item_line_key, sequence in line_items:
                    if item_line_key == line_key:
                        return sequence, line_key, match_pos_in_line
    
    return None, None, None

@lru_cache(maxsize=10000)
def needs_expansion_or_replacement(sequence, target_length=128):
    """
    判断序列是否需要进行扩充或N替换 - 使用LRU缓存优化性能
    
    规则：
    1. 如果序列长度小于目标长度（128），需要扩充
    2. 如果序列长度等于目标长度，但末尾存在N填补，需要替换N为真实碱基
    3. 如果序列中含有N，需要替换N为真实碱基
    
    Args:
        sequence (str): 原始序列
        target_length (int): 目标序列长度
    
    Returns:
        tuple: (是否需要处理, 处理类型) - 处理类型: 'expand' 或 'replace_n'
    """
    if len(sequence) < target_length:
        return True, 'expand'
    
    # 如果长度等于目标长度，检查末尾是否有N填补
    if len(sequence) == target_length:
        # 从后往前检查连续的N
        n_count = 0
        for i in range(len(sequence) - 1, -1, -1):
            if sequence[i] == 'N':
                n_count += 1
            else:
                break
        
        # 如果末尾有相当数量的N（比如超过10个），认为需要替换
        if n_count >= 10:
            return True, 'replace_n'
    
    # 检查是否含有N（任何位置的N都需要替换）
    if 'N' in sequence:
        return True, 'replace_n'
    
    return False, None

def expand_sequence_with_multiple_matches(original_sequence, preprocessed_data, target_length=128, padding_char='N', is_fastq_format=False):
    """
    使用多个匹配来扩充序列，直到达到目标长度或无法找到更多匹配。保持原始序列不变，只在末尾进行填充以扩充到目标长度。
    使用FASTQ文件中的序列匹配来提供填充碱基，优先使用真实碱基而非N填充。
    使用StringBuilder优化字符串拼接性能。
    
    Args:
        original_sequence (str): 原始序列
        preprocessed_data (tuple): 预处理的数据 (full_total_sequence, char_to_line_info, window_position_index, line_items)
        target_length (int): 目标序列长度
        padding_char (str): 填充字符
        is_fastq_format (bool): 是否为fastq格式
    
    Returns:
        str: 扩充后的序列（原始序列保持不变，只在末尾添加填充）
    """
    if not preprocessed_data:
        # 如果没有预处理数据，直接使用N填充到目标长度
        orig_len = len(original_sequence)
        if orig_len >= target_length:
            return original_sequence[:target_length]
        else:
            return original_sequence + padding_char * (target_length - orig_len)
    
    # 如果原始序列已经足够长，直接返回原始序列
    orig_len = len(original_sequence)
    if orig_len >= target_length:
        return original_sequence[:target_length]
    
    # 需要填充的长度
    padding_needed = target_length - orig_len
    
    # 从原始序列末尾提取20碱基作为搜索窗口
    search_window_size = 20
    if orig_len >= search_window_size:
        # 使用序列末尾的20碱基作为搜索窗口
        search_window = original_sequence[-search_window_size:]
    else:
        # 如果原始序列太短，使用整个序列
        search_window = original_sequence
    
    # 使用列表作为StringBuilder，避免频繁的字符串拼接
    filled_parts = []
    used_matches = set()  # 记录已经使用过的匹配，避免重复使用同一序列
    match_count = 0  # 记录匹配次数
    current_search_window = search_window
    filled_len = 0
    
    while filled_len < padding_needed:
        if len(current_search_window) < 20:  # 如果搜索窗口太短，停止搜索（必须使用20个碱基窗口）
            break
        
        # 查找匹配
        matched_line, matched_line_key, match_pos_in_line = find_matching_sequence_by_suffix(
            current_search_window, preprocessed_data, is_fastq_format
        )
        
        if matched_line is not None and matched_line_key not in used_matches:
            # 计算从匹配位置开始可以提取的碱基数量
            start_pos_in_match = match_pos_in_line + len(current_search_window)  # 从匹配窗口之后开始
            
            if start_pos_in_match < len(matched_line):
                # 提取新的碱基用于填充
                remaining_needed = padding_needed - filled_len
                available_bases = len(matched_line) - start_pos_in_match
                bases_to_add = min(remaining_needed, available_bases)
                
                new_bases = matched_line[start_pos_in_match:start_pos_in_match + bases_to_add]
                filled_parts.append(new_bases)
                filled_len += bases_to_add
                
                # 记录已使用的匹配
                used_matches.add(matched_line_key)
                match_count += 1
                
                # 更新搜索窗口为当前已填充序列的最后20个碱基（保持20碱基窗口大小）
                current_filled_sequence = ''.join(filled_parts)
                if len(current_filled_sequence) >= 20:
                    current_search_window = current_filled_sequence[-20:]
                else:
                    # 如果填充部分不足20个碱基，结合原始序列末尾重新构建20碱基窗口
                    combined_sequence = original_sequence + current_filled_sequence
                    if len(combined_sequence) >= 20:
                        current_search_window = combined_sequence[-20:]
                    else:
                        current_search_window = combined_sequence
            else:
                # 如果当前匹配序列没有足够的后续碱基，标记为已使用并继续寻找下一个匹配
                used_matches.add(matched_line_key)
                continue
        else:
            # 找不到新的匹配，停止扩充
            break
    
    # 组合结果：原始序列 + 真实碱基填充 + N填充（如果还有不足）
    final_parts = [original_sequence]
    final_parts.extend(filled_parts)
    
    # 如果还有不足，使用N填充
    if filled_len < padding_needed:
        remaining_fill = padding_needed - filled_len
        final_parts.append(padding_char * remaining_fill)
    
    return ''.join(final_parts)

def replace_n_in_sequence(sequence, total_seq_file, preprocessed_data=None, target_length=128, is_fastq_format=False):
    """
    替换序列中的N碱基，使用总序列文件中的真实碱基进行替换。
    只替换原始序列中存在的N碱基，保持原始序列的其他部分不变。
    
    Args:
        sequence (str): 包含N的序列
        total_seq_file (str): 总序列文件名
        preprocessed_data (tuple): 预处理的数据（可选，用于性能优化）
        target_length (int): 目标序列长度
        is_fastq_format (bool): 是否为fastq格式，影响匹配策略
    
    Returns:
        str: 替换N后的序列（保持原始序列不变，只替换N）
    """
    if 'N' not in sequence:
        return sequence
    
    # 如果提供了预处理数据，直接使用，否则进行预处理
    if preprocessed_data is None:
        total_sequences = load_total_sequences(total_seq_file)
        preprocessed_data = preprocess_total_sequences(total_sequences, window_size=20)
    
    # 将序列转换为列表以便逐个字符修改
    sequence_list = list(sequence)
    
    # 遍历序列中的每个位置
    for pos in range(len(sequence_list)):
        if sequence_list[pos] == 'N':  # 如果当前位置是N
            # 使用N之前的部分序列进行匹配查找（保持原始序列不变）
            prefix_for_search = ''.join(sequence_list[:pos])
            if len(prefix_for_search) < 20:  # 如果前缀太短，使用整个序列的前20个碱基
                prefix_for_search = ''.join(sequence_list[:min(pos + 20, len(sequence_list))])
            
            # 查找匹配
            matched_line, matched_line_key, match_pos_in_line = find_matching_sequence_by_suffix(prefix_for_search, preprocessed_data, is_fastq_format)
            
            if matched_line is not None:
                # 计算在匹配序列中对应的位置
                target_pos_in_match = match_pos_in_line + pos
                
                if target_pos_in_match < len(matched_line):
                    # 替换N为匹配序列中的真实碱基
                    sequence_list[pos] = matched_line[target_pos_in_match]
                # 如果匹配序列中没有对应位置，保持N不变
    
    # 返回替换后的序列
    return ''.join(sequence_list)

def process_batch_wrapper(args):
    """
    处理批次的包装函数，用于多进程调用
    
    Args:
        args: 包含所有参数的元组 (batch_data, preprocessed_data, target_length, padding_char, replace_n_mode, is_fastq_format, start_index, total_rows, completed_indices)
    
    Returns:
        tuple: (处理后的数据列表, 统计信息字典)
    """
    return process_batch(*args)

def process_batch(batch_data, preprocessed_data, target_length, padding_char, replace_n_mode, is_fastq_format=False, start_index=0, total_rows=0, completed_indices=None):
    """
    处理一批数据行，用于多进程并行处理。
    
    Args:
        batch_data (list): 一批数据行
        preprocessed_data (tuple): 预处理的数据
        target_length (int): 目标序列长度
        padding_char (str): 填充字符
        replace_n_mode (bool): 是否替换N模式（保持向后兼容，但新逻辑会自动判断）
        is_fastq_format (bool): 是否为fastq格式
        start_index (int): 批次开始索引，用于进度显示
        total_rows (int): 总行数，用于进度显示
        completed_indices (set): 已完成的索引集合，用于跳过已处理行
    
    Returns:
        tuple: (处理后的数据行, 统计信息)
    """
    processed_batch = []
    stats = {
        'total_processed': 0,
        'successful_expansions': 0,
        'failed_expansions': 0,
        'total_matches_used': 0,
        'total_n_filled': 0,
        'expand_count': 0,  # 扩充计数
        'replace_n_count': 0,  # N替换计数
        'completed_filled': 0,  # 完成填充的序列数（长度为128且无N）
        'incomplete_filled': 0,  # 未完成填充的序列数
        'completed_indices': set()  # 成功完成补全的序列索引
    }
    
    for batch_idx, (row_num, row) in enumerate(batch_data):
        if not row or len(row) < 3:
            continue
        
        # 跳过以@、+、？开头的行
        if row and row[0].strip() and row[0].strip()[0] in ['@', '+', '？']:
            continue
        
        # 如果这行已经完成，跳过处理
        if completed_indices is not None and row_num in completed_indices:
            continue
        
        original_sequence = row[2].strip()
        final_sequence = original_sequence
        
        # 使用新逻辑判断是否需要处理以及处理类型
        needs_processing, process_type = needs_expansion_or_replacement(original_sequence, target_length)
        
        if needs_processing:
            if process_type == 'expand':
                # 扩充模式
                final_sequence = expand_sequence_with_multiple_matches(original_sequence, preprocessed_data, target_length, padding_char, is_fastq_format)
                stats['expand_count'] += 1
            elif process_type == 'replace_n':
                # N替换模式
                final_sequence = replace_n_in_sequence(original_sequence, None, preprocessed_data, target_length, is_fastq_format)
                stats['replace_n_count'] += 1
        
        # 判断是否为完成填充：严格标准 - 只有长度等于目标长度且无N才算完成
        is_completed = False
        if len(final_sequence) == target_length and 'N' not in final_sequence:
            stats['completed_filled'] += 1
            stats['successful_expansions'] += 1  # 严格完成算成功
            is_completed = True
        elif len(final_sequence) >= target_length:  # 长度达标但含N，算部分成功
            stats['successful_expansions'] += 1
        else:
            stats['failed_expansions'] += 1
        
        # 处理序列，不显示调试信息
        
        new_row = row.copy()
        new_row[2] = final_sequence + "  "  # 在序列末尾添加两个空格，便于与后面的数据部分区分
        # 保存包含行号的处理结果
        processed_batch.append((row_num, new_row))
        
        # 统计处理结果
        stats['total_processed'] += 1
        
        # 如果成功完成补全，记录索引
        if is_completed:
            stats['completed_indices'].add(row_num)
        
        # 统计未完成填充的序列
        if len(final_sequence) != target_length or 'N' in final_sequence:
            stats['incomplete_filled'] += 1
            # 收集未完成序列数据（行号+行数据）
            stats.setdefault('incomplete_sequences', []).append((row_num, new_row.copy()))
        
        # 显示进度（每100条序列更新一次）
        if (batch_idx + 1) % 100 == 0:
            current_global_idx = start_index + batch_idx + 1
            progress = (current_global_idx / total_rows) * 100
            success_rate = (stats['successful_expansions'] / stats['total_processed'] * 100) if stats['total_processed'] > 0 else 0
            print(f"\r进度: {current_global_idx}/{total_rows} ({progress:.1f}%) | 成功率: {success_rate:.1f}%", end='', flush=True)
    
    # 确保显示最终进度
    if len(batch_data) > 0:
        current_global_idx = start_index + len(batch_data)
        progress = (current_global_idx / total_rows) * 100
        success_rate = (stats['successful_expansions'] / stats['total_processed'] * 100) if stats['total_processed'] > 0 else 0
        print(f"\r进度: {current_global_idx}/{total_rows} ({progress:.1f}%) | 成功率: {success_rate:.1f}%", end='', flush=True)
    
    # 调试输出：显示批次统计信息（仅在批次较大时显示）
    if stats['total_processed'] >= 100:  # 仅处理较大批次时显示统计信息
        print(f"\n批次统计 - 处理: {stats['total_processed']}, 成功: {stats['successful_expansions']}, "
              f"完成: {stats['completed_filled']}, 完成索引: {len(stats['completed_indices'])}")
    
    # 仅在调试模式下显示完成索引示例
    if len(stats['completed_indices']) > 0 and stats['total_processed'] < 10:
        sample_indices = list(stats['completed_indices'])[:3]
        print(f"完成索引示例: {sample_indices}")
    
    return processed_batch, stats

def expand_and_pad_rna_sequence(tsv_file, total_seq_file, output_file=None, target_length=128, padding_char='N', replace_n_mode=False, use_multiprocessing=True, max_sequences=100000, batch_size=5000, enable_batch_write=False, completed_batch_size=500):
    """
    扩充TSV文件中的RNA序列并填充至128长度。
    使用总序列文件中的完整序列来扩充TSV中的每行碱基。
    
    处理逻辑：
    1. 对于fastq文件：由于fastq文件中每行序列是独立的，使用TSV序列末尾的20个碱基
       作为搜索窗口，在fastq文件的序列中进行精确匹配，找到匹配后从匹配位置开始
       提取128个碱基作为扩充结果。
    2. 对于普通txt文件：使用传统的滑动窗口匹配方式，从TSV序列中提取所有可能的
       20碱基窗口，在总序列文件中查找匹配。
    
    Args:
        tsv_file (str): 输入的TSV文件名
        total_seq_file (str): 总序列文件名（包含完整RNA序列，支持fastq格式）
        output_file (str): 输出的TSV文件名，如果为None则自动生成
        target_length (int): 目标序列长度，默认为128
        padding_char (str): 用于填充的字符，默认为'N'
        replace_n_mode (bool): 是否替换N模式，用于处理已生成的expand文件，默认为False
        use_multiprocessing (bool): 是否使用多进程并行处理，默认为True
        max_sequences (int): 最大处理的序列数量，用于控制内存使用，默认100000
        batch_size (int): 每批次处理的FASTQ序列数量，默认5000，用于控制内存使用
        enable_batch_write (bool): 是否启用分批写入模式，默认为False
        completed_batch_size (int): 完成序列保存批次大小，默认500条
    """
    # 检测是否为fastq格式
    is_fastq_format = total_seq_file.lower().endswith('.fastq') or total_seq_file.lower().endswith('.fq')
    
    # 如果没有指定输出文件名，自动生成
    if output_file is None:
        base_name = os.path.splitext(tsv_file)[0]
        if replace_n_mode:
            output_file = f"{base_name}_no_n.tsv"
        else:
            output_file = f"{base_name}_expanded.tsv"
    
    # 读取所有数据行
    with open(tsv_file, mode='r', encoding='utf-8') as infile:
        reader = csv.reader(infile, delimiter='\t')
        all_rows = [(i+1, row) for i, row in enumerate(reader)]
    
    total_rows = len(all_rows)
    processed_data = []
    
    print(f"{'='*50}")
    print(f"开始处理...")
    print(f"输入文件: {total_seq_file}")
    print(f"TSV文件: {tsv_file}")
    print(f"目标长度: {target_length}")
    print(f"填充字符: '{padding_char}'")
    print(f"替换N模式: {replace_n_mode}")
    print(f"最大序列处理数量: {'无限制（加载所有序列）' if max_sequences <= 0 else max_sequences}")
    print(f"{'='*50}")
    
    total_stats = {
        'total_processed': 0,
        'successful_expansions': 0,
        'failed_expansions': 0,
        'total_matches_used': 0,
        'total_n_filled': 0,
        'expand_count': 0,  # 扩充计数
        'replace_n_count': 0,  # N替换计数
        'completed_filled': 0,  # 完成填充的序列数（长度为128且无N）
        'incomplete_filled': 0  # 未完成填充的序列数
    }
    
    # 跟踪已完成的TSV序列索引，避免重复处理
    completed_tsv_indices = set()
    
    # 跟踪已完成的TSV序列数据，用于按批次保存
    completed_sequences_data = []
    completed_save_batch_size = completed_batch_size  # 使用传入的参数值
    completed_save_counter = 0  # 完成序列计数器
    
    # 跟踪未完成的TSV序列数据，用于保存rest文件
    incomplete_sequences_data = []
    
    print(f"=== 初始化完成序列缓存：completed_sequences_data 大小 = {len(completed_sequences_data)} ===")
    
    print(f"完成序列保存批次大小设置为: {completed_save_batch_size} 条")
    print(f"智能保存机制：每{completed_save_batch_size}条完成序列保存一次，或累积超过250条且每5个批次保存一次")
    if is_fastq_format:
        # 对于FASTQ文件，采用分批次处理策略
        print(f"检测到fastq格式，将使用分批次处理，每批次{batch_size}条序列")
        
        # 初始化统计数据
        batch_count = 0
        total_fastq_sequences = 0
        
        # 首先计算FASTQ文件的总序列数（用于进度显示）
        total_fastq_count = 0
        print("正在计算FASTQ文件总序列数...")
        with open(total_seq_file, mode='r', encoding='utf-8') as fastq_file:
            while True:
                header_line = fastq_file.readline()
                if not header_line:
                    break
                sequence_line = fastq_file.readline().strip()
                plus_line = fastq_file.readline()
                quality_line = fastq_file.readline()
                
                if not all([header_line, sequence_line, plus_line, quality_line]):
                    break
                
                if sequence_line and sequence_line[0] not in ['@', '+', '？']:
                    total_fastq_count += 1
        
        print(f"FASTQ文件共有{total_fastq_count}条序列")
        
        # 分批次处理FASTQ文件
        with open(total_seq_file, mode='r', encoding='utf-8') as fastq_file:
            while True:
                batch_count += 1
                print(f"\n处理第{batch_count}批次FASTQ序列...")
                print(f"=== 调试：批次{batch_count}开始，completed_sequences_data缓存大小: {len(completed_sequences_data)} ===")
                
                # 加载当前批次的序列
                batch_sequences = {}
                batch_line_number = 0
                
                for _ in range(batch_size):
                    # 读取4行FASTQ记录
                    header_line = fastq_file.readline()
                    if not header_line:  # 文件结束
                        break
                        
                    sequence_line = fastq_file.readline().strip()
                    plus_line = fastq_file.readline()
                    quality_line = fastq_file.readline()
                    
                    if not all([header_line, sequence_line, plus_line, quality_line]):
                        break
                    
                    batch_line_number += 1
                    # 只存储序列行，跳过以@、+、？开头的header行
                    if sequence_line and sequence_line[0] not in ['@', '+', '？']:
                        batch_sequences[f"line_{batch_line_number}"] = sequence_line
                
                if not batch_sequences:
                    print("所有FASTQ序列处理完成")
                    break
                
                total_fastq_sequences += len(batch_sequences)
                fastq_progress = (total_fastq_sequences / total_fastq_count) * 100
                print(f"当前批次加载了{len(batch_sequences)}条序列，总计已处理{total_fastq_sequences}/{total_fastq_count}条序列 ({fastq_progress:.1f}%)")
                
                # 预处理当前批次的序列
                print("预处理当前批次序列...")
                batch_preprocessed = preprocess_total_sequences(batch_sequences, window_size=20, max_sequences=len(batch_sequences))
                
                # 过滤掉已完成的TSV序列，只处理未完成的
                remaining_rows = [(idx, row) for idx, row in all_rows if idx not in completed_tsv_indices]
                remaining_count = len(remaining_rows)
                
                print(f"TSV数据状态 - 总记录数: {total_rows}, 已补全: {len(completed_tsv_indices)}, 待处理: {remaining_count}")
                
                if remaining_count == 0:
                    print("所有TSV序列都已补全完成，跳过当前批次处理")
                    continue
                
                # 仅在批次处理初期显示完成索引状态
                if len(completed_tsv_indices) > 0 and batch_count <= 2:
                    sample_completed = list(completed_tsv_indices)[:5]
                    print(f"完成索引状态（前5个）: {sample_completed}")
                elif batch_count <= 2:
                    print("当前无已完成索引")
                
                # 处理TSV数据与当前批次FASTQ序列的匹配
                print("开始处理TSV数据匹配...")
                if use_multiprocessing and remaining_count > 1000:
                    # 多进程处理当前批次
                    # 根据CPU核心数和任务量动态调整进程数
                    cpu_count_val = cpu_count()
                    if remaining_count < 5000:
                        num_processes = min(2, cpu_count_val)  # 小任务使用较少进程
                    elif remaining_count < 20000:
                        num_processes = min(4, cpu_count_val)  # 中等任务使用中等进程数
                    else:
                        num_processes = min(8, cpu_count_val)  # 大任务使用较多进程
                    
                    mp_batch_size = max(100, remaining_count // (num_processes * 4))
                    
                    print(f"使用多进程处理：{num_processes}个进程，每进程处理约{mp_batch_size}条TSV记录")
                    
                    batches = []
                    for i in range(0, remaining_count, mp_batch_size):
                        batch = remaining_rows[i:i + mp_batch_size]
                        # 多进程模式下不传递completed_tsv_indices，避免序列化问题
                        batches.append((batch, batch_preprocessed, target_length, padding_char, 
                                      replace_n_mode, is_fastq_format, i, remaining_count, None))
                    
                    # 显示多进程处理进度
                    with Pool(processes=num_processes) as pool:
                        # 使用imap_unordered来实时显示进度
                        batch_results = list(pool.imap_unordered(process_batch_wrapper, batches))
                        print(f"多进程处理完成，处理了{len(batch_results)}个批次")
                    
                    # 合并当前批次结果
                    current_batch_data = []
                    current_batch_stats = {
                        'total_processed': 0, 'successful_expansions': 0, 'failed_expansions': 0,
                        'total_matches_used': 0, 'total_n_filled': 0, 'expand_count': 0,
                        'replace_n_count': 0, 'completed_filled': 0, 'incomplete_filled': 0,
                        'completed_indices': set()  # 初始化完成索引集合
                    }
                    
                    for batch_result, batch_stats in batch_results:
                        current_batch_data.extend(batch_result)
                        for key in current_batch_stats:
                            if key == 'completed_indices' and key in batch_stats:
                                # 合并完成索引集合
                                current_batch_stats[key].update(batch_stats[key])
                            else:
                                current_batch_stats[key] += batch_stats.get(key, 0)
                else:
                    # 单进程处理当前批次，显示实时进度
                    current_batch_data = []
                    current_batch_stats = {
                        'total_processed': 0, 'successful_expansions': 0, 'failed_expansions': 0,
                        'total_matches_used': 0, 'total_n_filled': 0, 'expand_count': 0,
                        'replace_n_count': 0, 'completed_filled': 0, 'incomplete_filled': 0,
                        'completed_indices': set()  # 初始化完成索引集合
                    }
                    
                    # 分批处理以显示进度
                    tsv_batch_size = 100
                    for i in range(0, remaining_count, tsv_batch_size):
                        batch = remaining_rows[i:i + tsv_batch_size]
                        batch_data, batch_stats = process_batch(
                            batch, batch_preprocessed, target_length, padding_char, 
                            replace_n_mode, is_fastq_format, i, remaining_count, completed_tsv_indices
                        )
                        current_batch_data.extend(batch_data)
                        for key in current_batch_stats:
                            if key == 'completed_indices' and key in batch_stats:
                                # 合并完成索引集合
                                current_batch_stats[key].update(batch_stats[key])
                            else:
                                current_batch_stats[key] += batch_stats.get(key, 0)
                        
                        # 显示进度
                        progress = min((i + tsv_batch_size) / remaining_count * 100, 100)
                        success_rate = (current_batch_stats['successful_expansions'] / current_batch_stats['total_processed'] * 100) if current_batch_stats['total_processed'] > 0 else 0
                        print(f"\rTSV处理进度: {min(i + tsv_batch_size, remaining_count)}/{remaining_count} ({progress:.1f}%) | 成功率: {success_rate:.1f}%", end='', flush=True)
                    print()  # 换行
                
                # 合并到总结果中
                processed_data.extend(current_batch_data)
                for key in total_stats:
                    total_stats[key] += current_batch_stats.get(key, 0)
                
                # 更新已完成的TSV序列索引 - 使用process_batch返回的完成索引
                if 'completed_indices' in current_batch_stats:
                    if batch_count <= 2:  # 仅在前几个批次显示详细信息
                        print(f"批次完成数: {len(current_batch_stats['completed_indices'])}, 总完成数: {len(completed_tsv_indices)} -> {len(completed_tsv_indices) + len(current_batch_stats['completed_indices'])}")
                    completed_tsv_indices.update(current_batch_stats['completed_indices'])
                
                # 处理从batch_stats返回的未完成序列数据
                if 'incomplete_sequences' in current_batch_stats:
                    incomplete_from_batch = current_batch_stats['incomplete_sequences']
                    if incomplete_from_batch:
                        incomplete_sequences_data.extend([row_data for _, row_data in incomplete_from_batch])
                
                # 收集已完成的序列数据用于按批次保存
                completed_in_batch = current_batch_stats.get('completed_indices', set())
                if completed_in_batch:
                    # 从当前批次数据中提取已完成的序列
                    extracted_count = 0
                    incomplete_count = 0
                    for row_info in current_batch_data:
                        # current_batch_data中的每个元素应该是(row_num, row_data)元组
                        if isinstance(row_info, tuple) and len(row_info) == 2:
                            row_num, row_data = row_info
                            if row_num in completed_in_batch:
                                completed_sequences_data.append(row_data)
                                extracted_count += 1
                            else:
                                # 收集未完成序列
                                incomplete_sequences_data.append(row_data)
                                incomplete_count += 1

                    
                    # 检查是否达到保存批次大小，或者累积了大量完成序列（即使未达到阈值也保存）
                    should_save = len(completed_sequences_data) >= completed_save_batch_size or (len(completed_sequences_data) >= 250 and batch_count % 5 == 0)
                    
                    if should_save:
                        
                        # 使用统一的完成序列文件（合并所有批次）
                        completed_output_file = f"{os.path.splitext(output_file)[0]}_completed.tsv"
                        
                        print(f"保存已完成序列: {len(completed_sequences_data)} 条序列到 {completed_output_file}")
                        
                        # 保存新累积的完成序列数据（追加模式，合并到统一文件）
                        with open(completed_output_file, mode='a', newline='', encoding='utf-8') as completed_file:
                            writer = csv.writer(completed_file, delimiter='\t')
                            writer.writerows(completed_sequences_data)
                        
                        # 清空已保存的数据
                        completed_sequences_data.clear()  # 使用clear()而不是重新赋值，避免作用域问题
                
                print(f"第{batch_count}批次处理完成，累计处理{total_stats['total_processed']}条TSV记录")
                
                # 显示当前批次统计信息（仅在前几个批次或较大批次时显示）
                if current_batch_stats['total_processed'] > 0 and (batch_count <= 2 or current_batch_stats['total_processed'] >= 500):
                    success_rate = (current_batch_stats['successful_expansions'] / current_batch_stats['total_processed']) * 100
                    completed_in_batch = len(current_batch_stats.get('completed_indices', set()))
                    print(f"批次统计 - 成功: {current_batch_stats['successful_expansions']}, 失败: {current_batch_stats['failed_expansions']}, 成功率: {success_rate:.1f}%")
                    if completed_in_batch > 0:
                        print(f"完成补全: {completed_in_batch}")
                
                # 显示总体进度（仅在前几个批次或关键节点显示）
                overall_progress = (total_fastq_sequences / total_fastq_count) * 100
                if total_stats['total_processed'] > 0 and (batch_count <= 2 or batch_count % 10 == 0):
                    overall_success_rate = (total_stats['successful_expansions'] / total_stats['total_processed']) * 100
                    print(f"总体进度: {overall_progress:.1f}% | 总体成功率: {overall_success_rate:.1f}%")
                
                # 清理内存
                del batch_sequences, batch_preprocessed, current_batch_data, current_batch_stats
                
    else:
        # 对于TXT文件，采用原有的处理方式
        print("检测到txt格式，将使用传统滑动窗口匹配")
        
        # 加载总序列并进行预处理
        total_sequences = load_total_sequences(total_seq_file, max_sequences)
        preprocessed_data = preprocess_total_sequences(total_sequences, window_size=20, max_sequences=max_sequences)
        
        if use_multiprocessing and total_rows > 1000:  # 只有数据量较大时才使用多进程
            # 根据CPU核心数和任务量动态调整进程数
            cpu_count_val = cpu_count()
            if total_rows < 5000:
                num_processes = min(2, cpu_count_val)  # 小文件使用较少进程
            elif total_rows < 20000:
                num_processes = min(4, cpu_count_val)  # 中等文件使用中等进程数
            else:
                num_processes = min(8, cpu_count_val)  # 大文件使用较多进程
            
            # 根据数据量和进程数优化批次大小
            if total_rows < 5000:
                batch_size = max(200, total_rows // 8)  # 小文件使用较大批次
            else:
                batch_size = max(100, total_rows // (num_processes * 4))  # 大文件使用较小批次
            
            print(f"使用多进程处理：{num_processes}个进程，批次大小：{batch_size}")
            
            # 将数据分成批次
            batches = []
            for i in range(0, total_rows, batch_size):
                batch = all_rows[i:i + batch_size]
                # 多进程模式下不传递completed_tsv_indices，避免序列化问题
                batches.append((batch, preprocessed_data, target_length, padding_char, 
                              replace_n_mode, is_fastq_format, i, total_rows, None))
            
            # 使用进程池并行处理
            with Pool(processes=num_processes) as pool:
                # 使用starmap处理所有批次
                batch_results = pool.starmap(process_batch, batches)
            
            # 合并所有批次的结果和统计信息
            for batch_result, batch_stats in batch_results:
                processed_data.extend(batch_result)
                # 合并统计信息
                for key in total_stats:
                    total_stats[key] += batch_stats.get(key, 0)
                
                # 更新已完成的TSV序列索引 - 使用每个批次返回的完成索引
                if 'completed_indices' in batch_stats:
                    completed_tsv_indices.update(batch_stats['completed_indices'])
                
                # 处理从batch_stats返回的未完成序列数据
                if 'incomplete_sequences' in batch_stats:
                    incomplete_from_batch = batch_stats['incomplete_sequences']
                    if incomplete_from_batch:
                        incomplete_sequences_data.extend([row_data for _, row_data in incomplete_from_batch])
                
                # 处理每个批次的完成和未完成序列
                completed_in_batch = batch_stats.get('completed_indices', set())
                if completed_in_batch:
                    extracted_count = 0
                    incomplete_count = 0
                    for row_info in batch_result:
                        if isinstance(row_info, tuple) and len(row_info) == 2:
                            row_num, row_data = row_info
                            if row_num in completed_in_batch:
                                completed_sequences_data.append(row_data)
                                extracted_count += 1
                            else:
                                # 收集未完成序列
                                incomplete_sequences_data.append(row_data)
                                incomplete_count += 1
                    
                    # 检查是否达到保存条件
                    should_save = len(completed_sequences_data) >= completed_save_batch_size
                    if should_save:
                        
                        # 使用统一的完成序列文件（合并所有批次）
                        completed_output_file = f"{os.path.splitext(output_file)[0]}_completed.tsv"
                        
                        # 保存新累积的完成序列数据（追加模式，合并到统一文件）
                        with open(completed_output_file, mode='a', newline='', encoding='utf-8') as completed_file:
                            writer = csv.writer(completed_file, delimiter='\t')
                            writer.writerows(completed_sequences_data)
                        
                        print(f"多进程模式：已完成序列合并保存完成（新增 {len(completed_sequences_data)} 条序列）")
                        completed_sequences_data.clear()  # 清空缓存
                        
                        # 同时保存未完成序列到rest文件（中间保存）
                        if incomplete_sequences_data:
                            rest_output_file = f"{os.path.splitext(output_file)[0]}_rest.tsv"
                            print(f"多进程模式：保存未完成序列: {len(incomplete_sequences_data)} 条序列到 {rest_output_file}")
                            
                            # 保存未完成序列数据（追加模式，合并到统一文件）
                            # 使用追加模式，如果文件不存在会自动创建
                            with open(rest_output_file, mode='a', newline='', encoding='utf-8') as rest_file:
                                writer = csv.writer(rest_file, delimiter='\t')
                                writer.writerows(incomplete_sequences_data)
                            
                            print(f"多进程模式：未完成序列合并保存完成（新增 {len(incomplete_sequences_data)} 条序列）")
                            incomplete_sequences_data.clear()  # 清空缓存
            
            # 分批保存处理结果（仅在启用分批写入时执行）
            if enable_batch_write and len(processed_data) >= 10000:  # 每10000条记录保存一次
                print(f"分批保存：当前已处理 {len(processed_data)} 条记录，开始保存...")
                
                # 创建处理中的临时文件
                progress_temp_file = output_file + '.progress.tmp'
                
                # 写入当前进度
                with open(progress_temp_file, mode='w', newline='', encoding='utf-8') as progress_file:
                    writer = csv.writer(progress_file, delimiter='\t')
                    writer.writerows(processed_data)
                
                # 重命名为主要的临时文件
                final_temp_file = output_file + '.tmp'
                if os.path.exists(final_temp_file):
                    os.remove(final_temp_file)
                os.rename(progress_temp_file, final_temp_file)
                
                print(f"分批保存完成，已保存 {len(processed_data)} 条记录到临时文件")
        else:
            # 单进程处理
            print("使用单进程处理...")
            processed_data, batch_stats = process_batch(all_rows, preprocessed_data, target_length, padding_char, replace_n_mode, is_fastq_format, 0, total_rows)
            for key in total_stats:
                total_stats[key] = batch_stats.get(key, 0)
            
            # 更新已完成的TSV序列索引 - 使用process_batch返回的完成索引
            if 'completed_indices' in batch_stats:
                completed_tsv_indices.update(batch_stats['completed_indices'])
            
            # 处理从batch_stats返回的未完成序列数据
            if 'incomplete_sequences' in batch_stats:
                incomplete_from_batch = batch_stats['incomplete_sequences']
                if incomplete_from_batch:
                    incomplete_sequences_data.extend([row_data for _, row_data in incomplete_from_batch])
                    print(f"=== 单进程模式：从batch_stats获取未完成序列 {len(incomplete_from_batch)} 条 ===")
            
            # 单进程模式下也需要处理完成序列提取
            completed_in_batch = batch_stats.get('completed_indices', set())
            if completed_in_batch:
                print(f"=== 单进程模式：开始提取完成序列，当前缓存大小: {len(completed_sequences_data)} ===")
                extracted_count = 0
                incomplete_count = 0
                for row_info in processed_data:
                    if isinstance(row_info, tuple) and len(row_info) == 2:
                        row_num, row_data = row_info
                        if row_num in completed_in_batch:
                            completed_sequences_data.append(row_data)
                            extracted_count += 1
                        else:
                            # 收集未完成序列
                            incomplete_sequences_data.append(row_data)
                            incomplete_count += 1
                
                print(f"=== 单进程模式：提取完成，新增完成序列 {extracted_count} 条，未完成序列 {incomplete_count} 条 ===")
                print(f"=== 单进程模式：当前完成缓存大小: {len(completed_sequences_data)}, 未完成缓存大小: {len(incomplete_sequences_data)} ===")
                
                # 检查是否达到保存条件
                should_save = len(completed_sequences_data) >= completed_save_batch_size
                if should_save:
                    print(f"*** 单进程模式触发保存！累积完成序列数 {len(completed_sequences_data)} ***")
                    
                    # 使用统一的完成序列文件（合并所有批次）
                    completed_output_file = f"{os.path.splitext(output_file)[0]}_completed.tsv"
                    
                    # 保存新累积的完成序列数据（追加模式，合并到统一文件）
                    with open(completed_output_file, mode='a', newline='', encoding='utf-8') as completed_file:
                        writer = csv.writer(completed_file, delimiter='\t')
                        writer.writerows(completed_sequences_data)
                    
                    print(f"单进程模式：已完成序列合并保存完成（新增 {len(completed_sequences_data)} 条序列）")
                    completed_sequences_data.clear()  # 清空缓存
                    
                    # 同时保存未完成序列到rest文件（中间保存）
                    if incomplete_sequences_data:
                        rest_output_file = f"{os.path.splitext(output_file)[0]}_rest.tsv"
                        print(f"单进程模式：保存未完成序列: {len(incomplete_sequences_data)} 条序列到 {rest_output_file}")
                        
                        # 保存未完成序列数据（追加模式，合并到统一文件）
                        # 使用追加模式，如果文件不存在会自动创建
                        with open(rest_output_file, mode='a', newline='', encoding='utf-8') as rest_file:
                            writer = csv.writer(rest_file, delimiter='\t')
                            writer.writerows(incomplete_sequences_data)
                        
                        print(f"单进程模式：未完成序列合并保存完成（新增 {len(incomplete_sequences_data)} 条序列）")
                        incomplete_sequences_data.clear()  # 清空缓存
            
            # 单进程处理也添加分批保存
            if enable_batch_write and len(processed_data) >= 10000:  # 每10000条记录保存一次
                print(f"分批保存：当前已处理 {len(processed_data)} 条记录，开始保存...")
                
                # 创建处理中的临时文件
                progress_temp_file = output_file + '.progress.tmp'
                
                # 写入当前进度
                with open(progress_temp_file, mode='w', newline='', encoding='utf-8') as progress_file:
                    writer = csv.writer(progress_file, delimiter='\t')
                    writer.writerows(processed_data)
                
                # 重命名为主要的临时文件
                final_temp_file = output_file + '.tmp'
                if os.path.exists(final_temp_file):
                    os.remove(final_temp_file)
                os.rename(progress_temp_file, final_temp_file)
                
                print(f"分批保存完成，已保存 {len(processed_data)} 条记录到临时文件")
    
    print()  # 换行
    print(f"处理完成，共处理{len(processed_data)}条记录")
    if len(completed_tsv_indices) > 0:
        print(f"已完成序列: {len(completed_tsv_indices)}")
        
        # 显示已保存的完成序列文件信息
        completed_output_file = f"{os.path.splitext(output_file)[0]}_completed.tsv"
        if os.path.exists(completed_output_file):
            try:
                with open(completed_output_file, 'r', encoding='utf-8') as f:
                    line_count = sum(1 for line in f)
                print(f"已保存的完成序列文件: {os.path.basename(completed_output_file)}: {line_count} 条序列")
            except:
                print(f"已保存的完成序列文件: {os.path.basename(completed_output_file)}: 无法读取行数")
        else:
            print("未找到已保存的完成序列文件")
    
    # 保存剩余的已完成序列（如果有的话）
    print(f"=== 程序结束前检查：completed_sequences_data缓存最终大小: {len(completed_sequences_data)} ===")
    if completed_sequences_data:
        # 使用统一的完成序列文件（合并所有批次）
        completed_output_file = f"{os.path.splitext(output_file)[0]}_completed.tsv"
        
        print(f"程序结束，保存剩余已完成序列: {len(completed_sequences_data)} 条序列到 {completed_output_file}")
        
        # 保存剩余的完成序列数据（追加模式，合并到统一文件）
        with open(completed_output_file, mode='a', newline='', encoding='utf-8') as completed_file:
            writer = csv.writer(completed_file, delimiter='\t')
            writer.writerows(completed_sequences_data)
        
        print(f"剩余已完成序列合并保存完成（新增 {len(completed_sequences_data)} 条序列）")
        print(f"*** 程序结束时的强制保存完成！***")
    
    # 保存未完成序列到rest文件（所有模式下）
    if 'incomplete_sequences_data' in locals() and incomplete_sequences_data:
        # 生成rest文件名
        rest_output_file = f"{os.path.splitext(output_file)[0]}_rest.tsv"
        
        # 保存未完成序列数据（追加模式，确保不覆盖之前的中间保存）
        # 使用追加模式，如果文件不存在会自动创建
        with open(rest_output_file, mode='a', newline='', encoding='utf-8') as rest_file:
            writer = csv.writer(rest_file, delimiter='\t')
            writer.writerows(incomplete_sequences_data)
        
        print(f"程序结束：保存剩余未完成序列 {len(incomplete_sequences_data)} 条到 {rest_output_file}")
        incomplete_sequences_data.clear()  # 清空缓存
    
    # 显示处理统计信息
    if total_stats['total_processed'] > 0:
        success_rate = (total_stats['successful_expansions'] / total_stats['total_processed']) * 100
        print(f"{'='*50}")
        print(f"处理完成！")
        print(f"{'='*50}")
        print(f"FASTQ文件处理统计:")
        print(f"  总序列数: {total_fastq_sequences if is_fastq_format else 'N/A'}")
        print(f"  处理批次: {batch_count if is_fastq_format else 'N/A'}")
        print(f"\nTSV文件处理统计:")
        print(f"  总处理记录数: {total_stats['total_processed']}")
        print(f"  成功扩展: {total_stats['successful_expansions']}")
        print(f"  失败扩展: {total_stats['failed_expansions']}")
        print(f"  成功率: {success_rate:.1f}%")
        print(f"\n填充统计:")
        print(f"  完成填充: {total_stats['completed_filled']}")
        print(f"  未完成填充: {total_stats['incomplete_filled']}")
        print(f"\n文件输出统计:")
        # 显示完成序列文件信息
        completed_output_file = f"{os.path.splitext(output_file)[0]}_completed.tsv"
        if os.path.exists(completed_output_file):
            try:
                with open(completed_output_file, 'r', encoding='utf-8') as f:
                    completed_count = sum(1 for line in f)
                print(f"  完成序列文件: {os.path.basename(completed_output_file)} ({completed_count} 条序列)")
            except:
                print(f"  完成序列文件: {os.path.basename(completed_output_file)} (无法读取行数)")
        else:
            print(f"  完成序列文件: 未生成")
        
        # 显示未完成序列文件信息
        rest_output_file = f"{os.path.splitext(output_file)[0]}_rest.tsv"
        if os.path.exists(rest_output_file):
            try:
                with open(rest_output_file, 'r', encoding='utf-8') as f:
                    rest_count = sum(1 for line in f)
                print(f"  未完成序列文件: {os.path.basename(rest_output_file)} ({rest_count} 条序列)")
            except:
                print(f"  未完成序列文件: {os.path.basename(rest_output_file)} (无法读取行数)")
        else:
            print(f"  未完成序列文件: 未生成")
        
        print(f"\n详细统计:")
        print(f"  总匹配数: {total_stats['total_matches_used']}")
        print(f"  总N填充数: {total_stats['total_n_filled']}")
        print(f"  扩展次数: {total_stats['expand_count']}")
        print(f"  替换N次数: {total_stats['replace_n_count']}")
        print(f"{'='*50}")
    
    # 写入处理后的数据到输出文件
    if output_file:
        print(f"正在写入输出文件: {output_file}")
        
        if enable_batch_write:
            # 分批写入策略 - 定期保存中间结果
            write_batch_size = 5000  # 每5000条记录写入一次
            total_written = 0
            
            # 如果存在临时文件，先加载之前的结果
            temp_file = output_file + '.tmp'
            if os.path.exists(temp_file):
                print(f"检测到临时文件 {temp_file}，加载之前的结果...")
                try:
                    with open(temp_file, mode='r', newline='', encoding='utf-8') as infile:
                        reader = csv.reader(infile, delimiter='\t')
                        existing_data = list(reader)
                        total_written = len(existing_data)
                        print(f"已加载 {total_written} 条之前的记录")
                        # 如果已有数据，跳过前面的记录
                        if total_written > 0:
                            processed_data = processed_data[total_written:]
                            print(f"继续处理剩余的 {len(processed_data)} 条记录")
                except Exception as e:
                    print(f"加载临时文件失败: {e}，重新开始处理")
                    total_written = 0
            
            # 分批写入新数据
            if len(processed_data) > 0:
                print(f"开始分批写入，共 {len(processed_data)} 条记录...")
                
                # 打开文件进行追加写入
                with open(temp_file, mode='a', newline='', encoding='utf-8') as outfile:
                    writer = csv.writer(outfile, delimiter='\t')
                    
                    for i in range(0, len(processed_data), write_batch_size):
                        batch_data = processed_data[i:i + write_batch_size]
                        writer.writerows(batch_data)
                        total_written += len(batch_data)
                        
                        # 定期刷新缓冲区并显示进度
                        outfile.flush()
                        # 仅在关键节点显示写入进度
                        if i == 0 or (i + write_batch_size) % 20000 == 0 or (i + write_batch_size) >= len(processed_data):
                            print(f"已写入 {total_written}/{len(processed_data) + (total_written - len(processed_data))} 条记录")
                        
                        # 每写入一批次就检查是否中断
                        if i + write_batch_size < len(processed_data) and (i == 0 or (i + write_batch_size) % 20000 == 0):
                            print(f"继续处理下一批次...")
                
                # 所有数据写入完成后，重命名为最终文件
                try:
                    if os.path.exists(output_file):
                        os.remove(output_file)
                    os.rename(temp_file, output_file)
                    print(f"处理完成！输出文件: {output_file}")
                except Exception as e:
                    print(f"重命名文件失败: {e}")
                    print(f"临时文件保留为: {temp_file}")
                    
            else:
                if total_written > 0:
                    # 只有已有数据，直接重命名临时文件
                    try:
                        if os.path.exists(output_file):
                            os.remove(output_file)
                        os.rename(temp_file, output_file)
                        print(f"使用之前的结果，输出文件: {output_file}")
                    except Exception as e:
                        print(f"重命名文件失败: {e}")
                        print(f"临时文件保留为: {temp_file}")
                else:
                    print("没有数据需要写入")
        else:
            # 正常的批量写入
            with open(output_file, mode='w', newline='', encoding='utf-8') as outfile:
                writer = csv.writer(outfile, delimiter='\t')
                writer.writerows(processed_data)
            print(f"写入完成，共 {len(processed_data)} 条记录")
            print(f"输出文件已生成: {output_file}")
    else:
        print("未指定输出文件，跳过写入步骤")

def main():
    """
    主函数：处理命令行参数并执行序列扩充和填充
    """
    import sys
    
    if len(sys.argv) < 3:
        print("用法: python expand_rna.py <tsv文件> <总序列txt文件> [输出文件名]")
        print("示例: python expand_rna.py input.tsv total_sequences.txt output.tsv")
        sys.exit(1)
    
    tsv_file = sys.argv[1]
    total_seq_file = sys.argv[2]
    
    if len(sys.argv) >= 4 and not sys.argv[3].startswith('--'):
        output_file = sys.argv[3]
    else:
        # 自动生成输出文件名
        base_name = os.path.splitext(tsv_file)[0]
        output_file = f"{base_name}_expanded.tsv"
    
    # 检查输入文件是否存在
    if not os.path.exists(tsv_file):
        print(f"错误: TSV文件 '{tsv_file}' 不存在")
        sys.exit(1)
    
    if not os.path.exists(total_seq_file):
        print(f"错误: 总序列文件 '{total_seq_file}' 不存在")
        sys.exit(1)
    
    # 解析命令行参数
    replace_n_mode = '--replace-n' in sys.argv
    
    # 解析最大序列数量参数
    max_sequences = 100000  # 默认值
    if '--max-seq' in sys.argv:
        try:
            max_seq_index = sys.argv.index('--max-seq')
            if max_seq_index + 1 < len(sys.argv):
                max_sequences = int(sys.argv[max_seq_index + 1])
                if max_sequences <= 0:
                    max_sequences = 0  # 设置为0表示无限制
                    print("注意：设置为无限制模式，将加载所有序列")
        except (ValueError, IndexError):
            print("警告：--max-seq参数值无效，使用默认值100000")
    
    # 解析批次大小参数（用于FASTQ文件的分批次处理）
    batch_size = 5000  # 默认批次大小
    if '--batch-size' in sys.argv:
        try:
            batch_size_index = sys.argv.index('--batch-size')
            if batch_size_index + 1 < len(sys.argv):
                batch_size = int(sys.argv[batch_size_index + 1])
                if batch_size <= 0:
                    batch_size = 5000  # 如果值无效，使用默认值
                    print("警告：--batch-size参数值无效，使用默认值5000")
        except (ValueError, IndexError):
            print("警告：--batch-size参数值无效，使用默认值5000")
    
    # 解析是否启用分批写入
    enable_batch_write = '--batch-write' in sys.argv
    if enable_batch_write:
        print("启用分批写入模式 - 处理过程中会定期保存中间结果")
    
    print(f"开始处理:")
    print(f"TSV文件: {tsv_file}")
    print(f"总序列文件: {total_seq_file}")
    print(f"输出文件: {output_file}")
    print(f"目标长度: 128")
    print(f"最大序列处理数量: {'无限制（加载所有序列）' if max_sequences <= 0 else max_sequences}")
    print(f"FASTQ批次大小: {batch_size}")
    
    # 执行扩充和填充
    expand_and_pad_rna_sequence(tsv_file, total_seq_file, output_file, 
                              target_length=128, padding_char='N', 
                              replace_n_mode=replace_n_mode, 
                              use_multiprocessing=True, 
                              max_sequences=max_sequences,
                              batch_size=batch_size,
                              enable_batch_write=enable_batch_write)

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("用法: python expand_rna.py <输入TSV文件> <总序列文件> [选项]")
        print("  总序列文件可以是 .txt 或 .fastq/.fq 格式")
        print("  对于fastq文件：将优先使用TSV序列末尾的20个碱基进行匹配")
        print("选项:")
        print("  --replace-n: 替换模式，用于处理已生成的expand文件中的N")
        print("  --max-seq <数量>: 最大处理的序列数量，默认100000，用于控制内存使用")
        print("                  设置为0表示无限制，加载所有序列")
        print("  --batch-size <数量>: 每批次处理的FASTQ序列数量，默认5000，用于控制内存使用")
        print("  --batch-write: 启用分批写入模式，处理过程中定期保存中间结果")
        print("  [输出文件名]: 可选，指定输出文件名")
        print("示例:")
        print("  python expand_rna.py input.tsv total_sequences.txt")
        print("  python expand_rna.py input.tsv data.fastq")
        print("  python expand_rna.py expanded.tsv total_sequences.txt --replace-n")
        print("  python expand_rna.py input.tsv large.fastq --max-seq 50000")
        print("  python expand_rna.py input.tsv large.fastq --batch-size 3000")
        print("  python expand_rna.py input.tsv large.fastq --max-seq 0 --batch-size 2000")
        print("  python expand_rna.py input.tsv large.fastq --batch-write")
        print("  python expand_rna.py input.tsv large.fastq --batch-write --max-seq 50000")
        sys.exit(1)
    
    tsv_file = sys.argv[1]
    total_seq_file = sys.argv[2]
    replace_n_mode = '--replace-n' in sys.argv
    
    # 解析最大序列数量参数
    max_sequences = 100000  # 默认值
    if '--max-seq' in sys.argv:
        try:
            max_seq_index = sys.argv.index('--max-seq')
            if max_seq_index + 1 < len(sys.argv):
                max_sequences = int(sys.argv[max_seq_index + 1])
                if max_sequences <= 0:
                    max_sequences = 0  # 0表示无限制
                    print("注意：设置为无限制模式，将加载所有序列")
            else:
                print("警告：--max-seq 参数需要指定数量，使用默认值 100000")
        except (ValueError, IndexError):
            print("警告：--max-seq 参数格式错误，使用默认值 100000")
    
    # 解析批次大小参数（用于FASTQ文件的分批次处理）
    batch_size = 5000  # 默认批次大小
    if '--batch-size' in sys.argv:
        try:
            batch_size_index = sys.argv.index('--batch-size')
            if batch_size_index + 1 < len(sys.argv):
                batch_size = int(sys.argv[batch_size_index + 1])
                if batch_size <= 0:
                    batch_size = 5000  # 如果值无效，使用默认值
                    print("警告：--batch-size参数值无效，使用默认值5000")
        except (ValueError, IndexError):
            print("警告：--batch-size参数值无效，使用默认值5000")
    
    # 检测文件格式
    is_fastq_format = total_seq_file.lower().endswith('.fastq') or total_seq_file.lower().endswith('.fq')
    
    if replace_n_mode:
        print(f"替换N模式：处理文件 {tsv_file}")
    else:
        print(f"正常扩充模式：处理文件 {tsv_file}")
    
    if is_fastq_format:
        print(f"检测到fastq格式文件：{total_seq_file}")
        print("将使用分批次处理，每批次处理部分序列以避免内存不足")
    
    if max_sequences <= 0:
        print("最大序列处理数量: 无限制（加载所有序列）")
    else:
        print(f"最大序列处理数量: {max_sequences}")
    
    print(f"FASTQ批次大小: {batch_size}")
    
    expand_and_pad_rna_sequence(tsv_file, total_seq_file, replace_n_mode=replace_n_mode, max_sequences=max_sequences, batch_size=batch_size)