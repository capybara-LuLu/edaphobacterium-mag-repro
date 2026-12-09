import pandas as pd
import os


def rename_genomes():
    # ================= 配置部分 =================
    # 输入文件名
    metadata_file = 's_change_cleaned_metadata.csv'
    fastani_file = 'fastani_result.txt'
    aai_file = 'aai_all_vs_all.txt'

    # 输出文件名
    fastani_output = 'fastani_result_renamed.txt'
    aai_output = 'aai_all_vs_all_renamed.txt'
    # ===========================================

    print("正在读取元数据映射文件...")
    try:
        # 读取 CSV，获取 accession 到 s 的映射关系
        # 注意：根据文件内容，accession是原始ID，s是新名字
        meta_df = pd.read_csv(metadata_file)

        # 检查列名是否存在，防止报错
        if 'accession' not in meta_df.columns or 's' not in meta_df.columns:
            print(f"错误：在 {metadata_file} 中未找到 'accession' 或 's' 列。")
            print(f"现有列名: {meta_df.columns.tolist()}")
            return

        # 创建映射字典：Key=GCA_xxx, Value=新名字
        # dropna() 防止空值报错
        mapping_dict = dict(zip(meta_df['accession'].dropna(), meta_df['s'].dropna()))

        print(f"映射关系构建完成，共包含 {len(mapping_dict)} 个基因组 ID。")

    except Exception as e:
        print(f"读取元数据文件失败: {e}")
        return

    # 定义一个替换函数
    def replace_id_in_path(path_str):
        """
        在路径字符串中查找 GCA 编号并替换为新名字。
        如果找到映射中的 key，则返回对应的新名字（用于可视化更简洁）；
        如果没找到，则保留原始路径。
        """
        if not isinstance(path_str, str):
            return path_str

        # 遍历字典查找（简单匹配）
        # 逻辑：只要路径中包含了 GCA_xxx，就认为匹配成功
        for acc_id, new_name in mapping_dict.items():
            if acc_id in path_str:
                return new_name

        return path_str

    # ---------------- 处理 FastANI 文件 ----------------
    print(f"正在处理 {fastani_file} ...")
    try:
        # FastANI 结果通常没有表头，前两列是路径
        fastani_df = pd.read_csv(fastani_file, sep='\t', header=None)

        # 替换第 0 列和第 1 列 (Python索引从0开始)
        fastani_df[0] = fastani_df[0].apply(replace_id_in_path)
        fastani_df[1] = fastani_df[1].apply(replace_id_in_path)

        # 保存结果
        fastani_df.to_csv(fastani_output, sep='\t', index=False, header=False)
        print(f"成功生成: {fastani_output}")

    except Exception as e:
        print(f"处理 FastANI 文件失败: {e}")

    # ---------------- 处理 AAI 文件 ----------------
    print(f"正在处理 {aai_file} ...")
    try:
        # AAI 结果通常有表头
        aai_df = pd.read_csv(aai_file, sep='\t')

        # 根据你的文件内容，名字在 'Label 1' 和 'Label 2' 列
        if 'Label 1' in aai_df.columns and 'Label 2' in aai_df.columns:
            aai_df['Label 1'] = aai_df['Label 1'].apply(replace_id_in_path)
            aai_df['Label 2'] = aai_df['Label 2'].apply(replace_id_in_path)

            # 保存结果
            aai_df.to_csv(aai_output, sep='\t', index=False)
            print(f"成功生成: {aai_output}")
        else:
            print(f"错误：在 {aai_file} 中未找到 'Label 1' 或 'Label 2' 列。")

    except Exception as e:
        print(f"处理 AAI 文件失败: {e}")


if __name__ == '__main__':
    rename_genomes()