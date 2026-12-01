# coding=utf-8
# pzw
# 20241227
# 更精确的mane select转录本bed文件制作
# 风险点：只选择mane select转录本，会遗漏其他转录本的信息

import os
import requests
from urllib import request
from bs4 import BeautifulSoup
import gzip
from collections import Counter, defaultdict
import csv
import pandas as pd
import argparse
from itertools import groupby
from operator import itemgetter
from pathlib import Path
from tempfile import NamedTemporaryFile

# 检索网站获取最新的转录本
# https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release
# https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/gencode.v47.annotation.gff3.gz
# https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/GRCh37_mapping/gencode.v47lift37.annotation.gff3.gz
def get_gencode_version():
    url = "https://www.gencodegenes.org/human/"
    response = requests.get(url)
    if response.status_code == 200:
        soup = BeautifulSoup(response.text, 'html.parser')
        title = soup.title.string  # 获取标题内容
        # 从标题中提取版本号
        version = title.split(" - Human Release ")[-1]  # 假设版本号在最后
        return version.strip()
    return None

# ncbi版本
def get_ncbi_version():
    url = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/"
    response = requests.get(url)
    if response.status_code == 200:
        soup = BeautifulSoup(response.text, 'html.parser')
        # 找到MANE.GRCh38.v{version}.refseq_genomic.gff.gz文件的链接
        version_link = soup.find('a', href=lambda x: x and 'MANE.GRCh38.v' in x and 'refseq_genomic.gff.gz' in x)
        if version_link:
            # 从链接中提取版本号
            version = version_link['href'].split('MANE.GRCh38.v')[1].split('.refseq_genomic')[0]
            return version
    return None

# 下载器
def download_gencode_file(version, ncbi_version):
    path = 'database'
    version_change = False
    current_version = os.getenv('CURRENT_VERSION', 'none')
    
    if current_version != version:
        # 下载文件
        hg19_url = f'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/GRCh37_mapping/gencode.v{version}lift37.annotation.gff3.gz'
        hg38_url = f'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/gencode.v{version}.annotation.gff3.gz'
        transcript_match_file = f'https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v{ncbi_version}.refseq_genomic.gff.gz'

        if not os.path.exists(path):
            os.makedirs(path)

        # 使用 urllib.request 下载文件
        request.urlretrieve(hg19_url, os.path.join(path, 'gencode.GRCh37.annotation.gff3.gz'))
        request.urlretrieve(hg38_url, os.path.join(path, 'gencode.GRCh38.annotation.gff3.gz'))
        request.urlretrieve(transcript_match_file, os.path.join(path, 'ncbi.GRCh38.gff.gz'))

        # 下载完成后，改写release文件
        with open("release.txt", 'w') as f:
            f.write(version)
        version_change = True
    return version_change

# 从NCBI获得转录本对照表
def mane_select_match_refseq_ensembl(ncbi_gtf, output_txt):
    transcript_dict = {}
    
    with gzip.open(ncbi_gtf, 'rt') as f:
        for line in f:
            if line.startswith("#"):
                continue
            
            lines = line.rstrip().split("\t")
            if lines[2] == "mRNA" and "tag=MANE Select" in line:
                infos = lines[8].split(";")
                info_dict = {k: v for k, v in (info.split("=") for info in infos if "=" in info)}
                
                ensembl = next((ens.replace("Ensembl:", "") for ens in info_dict.get('Dbxref', 'Ensembl:.').split(",") if ens.startswith("Ensembl:")), ".")
                refseq = info_dict.get("Name", ".")
                gene_name = info_dict.get("gene", ".")
                
                if gene_name != "." and ensembl != "." and refseq != ".":
                    transcript_dict[gene_name] = {"ensembl": ensembl, "refseq": refseq}

    # 输出
    with open(output_txt, "w", encoding="utf-8") as o:
        o.write("#gene\trefseq\tensembl\n")
        for gene, info in transcript_dict.items():
            o.write(f"{gene}\t{info['refseq']}\t{info['ensembl']}\n")
    
    print("[Transcript] Done!")

# 结果bed文件排序
def sort_bed_and_filter(input_bed, output_bed):
    # 读取 BED 文件
    df = pd.read_csv(input_bed, sep="\t", header=0, low_memory=False)
    print(df.head())

    # 过滤染色体，只保留 chr1-chr22, chrX, chrY
    valid_chromosomes = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    df = df[df["#chrom"].isin(valid_chromosomes)]

    # 自定义排序规则
    def chromosome_key(chrom):
        if chrom == "chrX":
            return 23
        elif chrom == "chrY":
            return 24
        else:
            return int(chrom[3:])  # 提取 chr 后面的数字

    # 按染色体和起始位置排序
    df["chromosome_order"] = df["#chrom"].apply(chromosome_key)
    df = df.sort_values(by=["chromosome_order", "start"])

    # 删除临时列
    df = df.drop(columns=["chromosome_order"])

    # 保存结果
    df.to_csv(output_bed, sep="\t", index=False, header=True)

# 解析gencode gtf
def gencode_gtf_extract(gencode_gtf, transcript, exon_output, cds_output, utr5_output, utr3_output):
    # 读取转录本信息
    transcript_dict = {}
    with open(transcript, "r") as t:
        for line in t:
            if not line.startswith("#"):
                lines = line.rstrip("\n").split("\t")
                # 不要求版本精确匹配
                transcript_dict[lines[2].split(".")[0]] = lines[1]
    
    # 打开输出文件
    with open(exon_output, "w", encoding="utf-8") as exon_output_open, \
         open(cds_output, "w", encoding="utf-8") as cds_output_open, \
         open(utr5_output, "w", encoding="utf-8") as utr5_output_open, \
         open(utr3_output, "w", encoding="utf-8") as utr3_output_open:

        # 标题抬头
        header = "#chrom\tstart\tend\tlocation\tsymbol\trefseq\tensembl\tstrand\n"
        outputs = {
            "exon": exon_output_open,
            "CDS": cds_output_open,
            "five_prime_UTR": utr5_output_open,
            "three_prime_UTR": utr3_output_open,
        }
        for output in outputs.values():
            output.write(header)

        # 遍历 GTF 文件
        with gzip.open(gencode_gtf, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                lines = line.rstrip("\n").split("\t", 8)
                output = outputs.get(lines[2])
                if output is None:
                    continue

                # 先筛选 Parent，避免为非 MANE 转录本解析全部属性。
                attributes = lines[8]
                _, delimiter, parent = attributes.rpartition(";Parent=")
                if not delimiter:
                    if not attributes.startswith("Parent="):
                        continue
                    parent = attributes[len("Parent="):]
                ensembl = parent.split(";", 1)[0]
                refseq = transcript_dict.get(ensembl.split(".", 1)[0])
                if refseq in (None, "."):
                    continue

                info_dict = dict(info.split("=", 1) for info in attributes.split(";") if "=" in info)
                gene_name = info_dict.get("gene_name", ".")
                exon_location = info_dict.get("exon_number", ".")
                if gene_name == ".":
                    continue

                chrom, _, _, start, end, _, strand, _, _ = lines
                output_line = "\t".join([chrom, start, end, exon_location, gene_name, refseq, ensembl, strand]) + "\n"
                output.write(output_line)

# 内含子bed生成
def create_intron_bed(exon_bed_file, intron_bed_file):
    # 读取外显子信息并按染色体和基因分组
    exon_dict = defaultdict(list)

    with open(exon_bed_file, "r") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)  # 跳过标题行
        for row in reader:
            chrom, start, end, location, symbol, refseq, ensembl, strand = row
            exon_dict[(chrom, ensembl, strand)].append((int(start), int(end), int(location), symbol, refseq))

    # 构造内含子
    intron_list = []
    for (chrom, ensembl, strand), exons in exon_dict.items():
        # 跳过仅有一个外显子的基因
        if len(exons) < 2:
            continue

        # 按起始位置升序排列外显子
        exons_sorted = sorted(exons, key=lambda x: x[0])

        # 找到所有内含子
        introns = []
        for i in range(1, len(exons_sorted)):
            prev_exon_end = exons_sorted[i - 1][1]
            curr_exon_start = exons_sorted[i][0]
            # 确保外显子之间有空隙（即存在内含子）
            if curr_exon_start > prev_exon_end:
                intron_start = prev_exon_end + 1  # 前一个外显子的 end + 1
                intron_end = curr_exon_start - 1  # 后一个外显子的 start - 1
                introns.append((intron_start, intron_end))

        # 根据链的方向为内含子编号
        if strand == "+":
            for idx, (intron_start, intron_end) in enumerate(introns, start=1):
                intron_location = idx  # 小编号到大编号
                intron_list.append((chrom, intron_start, intron_end, intron_location, exons_sorted[0][3], exons_sorted[0][4], ensembl, strand))
        elif strand == "-":
            for idx, (intron_start, intron_end) in enumerate(introns, start=1):
                intron_location = len(introns) - idx + 1  # 大编号到小编号
                intron_list.append((chrom, intron_start, intron_end, intron_location, exons_sorted[0][3], exons_sorted[0][4], ensembl, strand))

    # 输出内含子 BED 文件
    with open(intron_bed_file, "w", encoding="utf-8") as f:
        f.write("#chrom\tstart\tend\tlocation\tsymbol\trefseq\tensembl\tstrand\n")
        for intron in intron_list:
            # 不正确的不写入
            if list(intron)[1] >= list(intron)[2]:
                continue
            f.write("\t".join(map(str, intron)) + "\n")

# 所有bed
def all_bed_create(input_gtf, transcript, output_dir, basename):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    gencode_gtf_extract(input_gtf, transcript,
                        os.path.join(output_dir, "Gencode." + basename + ".exon.bed"),
                        os.path.join(output_dir, "Gencode." + basename + ".cds.bed"),
                        os.path.join(output_dir, "Gencode." + basename + ".utr5.bed"),
                        os.path.join(output_dir, "Gencode." + basename + ".utr3.bed"))
    for bed in os.listdir(output_dir):
        if ".exon.bed" in bed or ".cds.bed" in bed or ".utr5.bed" in bed or ".utr3.bed" in bed:
            unsorted_bed = os.path.join(output_dir, bed)
            print("[Dealing]", unsorted_bed)
            sort_bed_and_filter(unsorted_bed, unsorted_bed)
    create_intron_bed(os.path.join(output_dir, "Gencode." + basename + ".exon.bed"), os.path.join(output_dir, "Gencode." + basename + ".intron.bed"))


# 读取BED文件
def read_bed(file_path):
    return pd.read_csv(file_path, sep='\t', header=0)

# 寻找存在交集的行
def find_overlapping_rows(bed_df):
    chroms = bed_df['#chrom'].to_numpy()
    starts = bed_df['start'].to_numpy()
    ends = bed_df['end'].to_numpy()
    overlaps = (chroms[:-1] == chroms[1:]) & (ends[:-1] >= starts[1:])
    return [(i, i + 1) for i in overlaps.nonzero()[0].tolist()]

# bed文件修正，如果chrom、start、end完全一致，此时保留refseq转录本编号值靠前的
def deduplicate_bed(df):
    """
    对BED文件进行去重，按照#chrom, start, end去重，保留refseq列中转录本编号最小的行。
    并返回去重后的DataFrame以及被去除的转录本列表。

    参数:
    df (pd.DataFrame): 输入的BED文件DataFrame，包含#chrom, start, end, refseq等列。

    返回:
    pd.DataFrame: 去重后的DataFrame。
    list: 被去除的转录本列表。
    """
    # 定义一个函数来提取转录本编号的数值部分
    def extract_transcript_number(refseq):
        if refseq.startswith('NM_'):
            return float(refseq[3:])
        return float('inf')  # 如果不是NM_开头的，返回无穷大，确保它们排在后面

    # 添加临时列，用于排序
    df['transcript_number'] = df['refseq'].apply(extract_transcript_number)

    # 添加一列，记录在原始文件中的行号
    df["origin_num"] = df.index + 1

    # 按照#chrom, start, end进行分组，并在每组中保留转录本编号最小的行
    # 同时记录被去除的行的refseq
    deduplicated_df = df.sort_values(by=['#chrom', 'start', 'end', 'transcript_number'])\
                        .drop_duplicates(subset=['#chrom', 'start', 'end'], keep='first')
    
    # 找出被去除的行
    removed_df = df[~df.index.isin(deduplicated_df.index)]
    removed_transcripts = removed_df['refseq'].tolist()

    # 从整个DataFrame中去除被去除的转录本
    final_df = df[~df['refseq'].isin(removed_transcripts)]
    final_df = final_df.drop(columns=['transcript_number'])
    final_df.reset_index(drop=True, inplace=True)
    return final_df

# cds校正，当cds bed中存在相同的外显子编号，用cds的记录代替exon记录
def correct_start_end(df, cds_df):
    """
    根据cds_df校正df中的start和end列。
    当symbol列和location列相同时，使用cds_df的start和end替换df中的start和end。

    参数:
    df (pd.DataFrame): 原始的BED文件DataFrame。
    cds_df (pd.DataFrame): 用于校正的CDS文件DataFrame。

    返回:
    pd.DataFrame: 校正后的DataFrame。
    """
    keys = ['symbol', 'location']
    coordinates = ['start', 'end']
    cds_coordinates = cds_df.set_index(keys, verify_integrity=True)[coordinates]
    exon_keys = pd.MultiIndex.from_frame(df[keys])
    matches = cds_coordinates.index.get_indexer(exon_keys)
    matched = (matches >= 0) & df[keys].notna().all(axis=1).to_numpy()
    corrected_df = df.copy()
    corrected_df.loc[matched, coordinates] = cds_coordinates.to_numpy()[matches[matched]]
    
    # 自定义排序规则
    def chromosome_key(chrom):
        if chrom == "chrX":
            return 23
        elif chrom == "chrY":
            return 24
        else:
            return int(chrom[3:])  # 提取 chr 后面的数字

    # 按染色体和��始位置排序
    corrected_df["chromosome_order"] = corrected_df["#chrom"].apply(chromosome_key)
    corrected_df = corrected_df.sort_values(by=["chromosome_order", "start"])

    # 删除临时列
    corrected_df = corrected_df.drop(columns=["chromosome_order"])
    return corrected_df

# 最后的UTR修正
# 采用一刀切方案，在上面的位点的end坐标改变为下面start坐标-1
# 如果修正后，小于等于自己的start，就删除这个记录
def hard_filter(df, overlap):
    """
    根据overlap列表调整df的end列，并删除无效的行。

    参数:
    df (pd.DataFrame): 输入的DataFrame。
    overlap (list): 包含索引对的列表，例如 [(i1, j1), (i2, j2), ...]。

    返回:
    pd.DataFrame: 调整后的DataFrame。
    """
    # 记录需要删除的行索引
    to_drop = set()

    for pair in overlap:
        i, j = pair
        # 调整end列
        df.loc[i, 'end'] = df.loc[j, 'start'] - 1
        # 如果end <= start，标记为需要删除
        if df.loc[i, 'end'] <= df.loc[i, 'start']:
            to_drop.add(i)

    # 删除标记的行
    df.drop(index=to_drop, inplace=True)
    # 重置索引
    df.reset_index(drop=True, inplace=True)
    return df

# 生成CNVkit target BED文件
# CNVkit target BED格式: chrom, start, end, name
# name格式: symbol|refseq|ensembl|exonnum|strand
def create_cnvkit_target_bed(exon_bed_file, cnvkit_target_bed_file):
    """
    从exon BED文件生成CNVkit target BED文件。

    参数:
    exon_bed_file (str): 输入的exon BED文件路径。
    cnvkit_target_bed_file (str): 输出的CNVkit target BED文件路径。
    """
    cnvkit_list = []

    with open(exon_bed_file, "r") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)  # 跳过标题行
        for row in reader:
            chrom, start, end, location, symbol, refseq, ensembl, strand = row
            # 构建name: symbol|refseq|ensembl|exonnum|strand
            name = f"{symbol}|{refseq}|{ensembl}|{location}|{strand}"
            cnvkit_list.append((chrom, start, end, name))

    # 输出CNVkit target BED文件（无标题）
    with open(cnvkit_target_bed_file, "w", encoding="utf-8") as f:
        for item in cnvkit_list:
            f.write("\t".join(item) + "\n")

    print(f"[CNVkit Target] Created: {cnvkit_target_bed_file}")

# 校正脚本
def correct_pipe(exon_bed, cds_bed, output_bed):
    input_df = read_bed(exon_bed)
    input_df_dedup = deduplicate_bed(input_df)
    cds_df = read_bed(cds_bed)
    cds_df_dedup = deduplicate_bed(cds_df)
    correct_df = correct_start_end(input_df_dedup, cds_df_dedup)

    n = 1
    while True:
        overlapping_pairs = find_overlapping_rows(correct_df)
        if len(overlapping_pairs) == 0:
            break
        print("[Hard Filter Run]", n)
        correct_df = hard_filter(correct_df, overlapping_pairs)
        n += 1

    # 结果输出
    correct_df = correct_df.drop(columns=["origin_num"])
    correct_df.to_csv(output_bed, sep="\t", header=True, index=False)


def read_legacy_intervals(path):
    with open(path, encoding='utf-8', newline='') as bed_file:
        reader = csv.reader(bed_file, delimiter='\t')
        next(reader)
        for chrom, start, end, location, symbol, refseq, ensembl, strand in reader:
            # The source tables use 1-based closed coordinates from GFF3.
            start, end = int(start) - 1, int(end)
            if not 0 <= start < end:
                raise ValueError(f'{path}:{reader.line_num}: invalid interval {chrom}:{start}-{end}')
            yield chrom, start, end, location, symbol, refseq, ensembl, strand


def overlap_exons(exon_path):
    for chrom, start, end, location, symbol, refseq, ensembl, strand in read_legacy_intervals(exon_path):
        yield chrom, start, end, '|'.join((symbol, refseq, ensembl, location)), 0, strand


def overlap_cds_targets(cds_path):
    # Generated source tables group all records for a chromosome together.
    seen_chromosomes = set()
    for chrom, intervals in groupby(read_legacy_intervals(cds_path), key=itemgetter(0)):
        if chrom in seen_chromosomes:
            raise ValueError(f'{cds_path}: non-contiguous records for {chrom}')
        seen_chromosomes.add(chrom)
        events = []
        for _, start, end, _, symbol, *_ in intervals:
            events.extend(((start, symbol, 1), (end, symbol, -1)))
        events.sort(key=itemgetter(0))

        active = Counter()
        previous = events[0][0]
        pending = None
        for position, changes in groupby(events, key=itemgetter(0)):
            if active:
                genes = ','.join(sorted(active))
                if pending and pending[2] == previous and pending[3] == genes:
                    pending = (chrom, pending[1], position, genes)
                else:
                    if pending:
                        yield pending
                    pending = (chrom, previous, position, genes)

            # Apply changes together so touching intervals never create false overlaps.
            for _, symbol, delta in changes:
                active[symbol] += delta
                if active[symbol] == 0:
                    del active[symbol]
            previous = position
        if pending:
            yield pending


def write_bed_rows(path, rows):
    bed_file = NamedTemporaryFile(mode='w', encoding='utf-8', newline='', dir=path.parent, delete=False)
    temporary_path = Path(bed_file.name)
    try:
        with bed_file:
            csv.writer(bed_file, delimiter='\t', lineterminator='\n').writerows(rows)
        temporary_path.replace(path)
    finally:
        temporary_path.unlink(missing_ok=True)


def generate_derived_beds(assembly):
    output_dir = Path(assembly)
    basename = f'Gencode.{assembly}'
    exons = output_dir / f'{basename}.exon.bed'
    cds = output_dir / f'{basename}.cds.bed'
    corrected = output_dir / f'{basename}.exon.cor.bed'
    correct_pipe(exons, cds, corrected)
    create_cnvkit_target_bed(corrected, output_dir / f'{basename}.cnvkit.target.bed')
    write_bed_rows(output_dir / f'{basename}.exon.overlap.bed', overlap_exons(exons))
    write_bed_rows(output_dir / f'{basename}.cnvkit.overlap.target.bed', overlap_cds_targets(cds))


# 全流程
def main():
    # 解析命令行参数
    parser = argparse.ArgumentParser(description='生成MANE Select转录本BED文件')
    parser.add_argument('--force', action='store_true', help='强制运行，忽略版本检查')
    parser.add_argument('--from-bed', action='store_true', help='直接读取本地 exon/CDS 文件，跳过下载和版本检查')
    args = parser.parse_args()

    assemblies = ('GRCh37', 'GRCh38')
    if args.from_bed:
        if args.force:
            parser.error('--from-bed 不能和 --force 一起使用')
        for assembly in assemblies:
            generate_derived_beds(assembly)
        return

    # 检查当前版本
    gencode_version = get_gencode_version()
    ncbi_version = get_ncbi_version()

    print("[Gencode Version]", gencode_version)
    print("[NCBI Version]", ncbi_version)

    # 确定是否需要更新
    version_update = False
    if gencode_version and ncbi_version:
        version_update = download_gencode_file(gencode_version, ncbi_version)
        print("[Database] Download Done!")

    # 开始制作新的bed（版本更新或强制运行时执行）
    if version_update or args.force:
        if args.force and not version_update:
            print("[Force Mode] 强制运行，忽略版本检查")
            # 强制模式下仍需下载数据库文件
            if gencode_version and ncbi_version:
                import os
                path = 'database'
                if not os.path.exists(path):
                    os.makedirs(path)
                # 检查数据库文件是否存在，不存在则下载
                hg19_file = os.path.join(path, 'gencode.GRCh37.annotation.gff3.gz')
                hg38_file = os.path.join(path, 'gencode.GRCh38.annotation.gff3.gz')
                ncbi_file = os.path.join(path, 'ncbi.GRCh38.gff.gz')
                if not (os.path.exists(hg19_file) and os.path.exists(hg38_file) and os.path.exists(ncbi_file)):
                    print("[Database] 下载数据库文件...")
                    hg19_url = f'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/GRCh37_mapping/gencode.v{gencode_version}lift37.annotation.gff3.gz'
                    hg38_url = f'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/gencode.v{gencode_version}.annotation.gff3.gz'
                    transcript_match_file = f'https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v{ncbi_version}.refseq_genomic.gff.gz'
                    request.urlretrieve(hg19_url, hg19_file)
                    request.urlretrieve(hg38_url, hg38_file)
                    request.urlretrieve(transcript_match_file, ncbi_file)
                    print("[Database] Download Done!")

        # 制作新的转录本对照表
        mane_select_match_refseq_ensembl("database/ncbi.GRCh38.gff.gz", "transcript.txt")

        for assembly in assemblies:
            all_bed_create(f'database/gencode.{assembly}.annotation.gff3.gz', 'transcript.txt', assembly, assembly)
            generate_derived_beds(assembly)
    elif any(
        not Path(assembly, f'Gencode.{assembly}.{kind}.bed').is_file()
        for assembly in assemblies
        for kind in ('exon.cor', 'cnvkit.target', 'exon.overlap', 'cnvkit.overlap.target')
    ):
        print('[Info] 使用本地 exon/CDS 文件补齐派生 BED')
        for assembly in assemblies:
            generate_derived_beds(assembly)
    else:
        print("[Info] 无新版本，跳过生成。使用 --force 参数强制运行。")

if __name__ == "__main__":
    main()
