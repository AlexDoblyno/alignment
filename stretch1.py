from pathlib import Path
from alignment import align


def solve_mystery():
    # 1. 尝试找到 lct_exon8.txt 文件 (请根据你的实际路径调整)
    file_path = Path("test_files/lct_exon8.txt")
    if not file_path.exists():
        file_path = Path("lct_exon8.txt")  # 如果没在 test_files 文件夹里，尝试当前目录

    sequences = {}
    current_species = ""

    # 2. 解析 FASTA 文件
    with open(file_path, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                # 提取物种名称，例如把 ">uc002tuuc.1_hg38_8_17" 切割出 "hg38"
                current_species = line.split("_")[1]
                sequences[current_species] = ""
            else:
                sequences[current_species] += line

    unknown_seq = sequences["unknown"]

    # 3. 将 unknown 与所有嫌疑动物进行无限制比对
    print("Matching\n")
    scores = {}
    for species, seq in sequences.items():
        if species == "unknown":
            continue

        # 调用你写好的无限制比对算法
        score, _, _ = align(unknown_seq, seq)
        scores[species] = score
        print(f"Unknown vs {species:10}: Score = {score}")

    # 4. 找出真凶（因为算的是 Cost，所以分数最低的那个最相似）
    culprit = min(scores, key=scores.get)
    print(f"Suspect: {culprit} ")


if __name__ == "__main__":
    solve_mystery()