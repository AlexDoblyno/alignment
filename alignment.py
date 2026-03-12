import math


def align(
        seq1: str,
        seq2: str,
        match_award=-3,
        indel_penalty=5,
        sub_penalty=1,
        banded_width=-1,
        gap="-",
) -> tuple[float, str | None, str | None]:
    if not seq1 and not seq2:
        return 0.0, "", ""

    # len1 作为行数 (i), len2 作为列数 (j)
    len1, len2 = len(seq1), len(seq2)

    # ==================== Core Tier: 带状比对 (Banded) ====================
    if banded_width != -1:
        if abs(len1 - len2) > banded_width:
            return math.inf, None, None

        k = 2 * banded_width + 1
        # 行数是 len1 + 1 (因为 seq1 在左侧垂直轴)
        matrix = [[(math.inf, "")] * k for _ in range(len1 + 1)]

        matrix[0][banded_width] = (0.0, "")

        # 初始化第一行 (i=0, 横向移动, 消耗 seq2)
        for j in range(1, min(len2, banded_width) + 1):
            matrix[0][j + banded_width] = (j * indel_penalty, "L")

        # 初始化第一列 (j=0, 纵向移动, 消耗 seq1)
        for i in range(1, min(len1, banded_width) + 1):
            matrix[i][banded_width - i] = (i * indel_penalty, "T")

        # i 对应 seq1
        for i in range(1, len1 + 1):
            min_j = max(1, i - banded_width)
            max_j = min(len2, i + banded_width)

            # j 对应 seq2
            for j in range(min_j, max_j + 1):
                j_mapped = j - i + banded_width

                if seq1[i - 1] == seq2[j - 1]:
                    cost_diag = matrix[i - 1][j_mapped][0] + match_award
                else:
                    cost_diag = matrix[i - 1][j_mapped][0] + sub_penalty

                if j_mapped - 1 >= 0:
                    cost_left = matrix[i][j_mapped - 1][0] + indel_penalty
                else:
                    cost_left = math.inf

                if j_mapped + 1 < k:
                    cost_top = matrix[i - 1][j_mapped + 1][0] + indel_penalty
                else:
                    cost_top = math.inf

                min_cost = cost_diag
                pointer = "D"

                if cost_left < min_cost:
                    min_cost = cost_left
                    pointer = "L"

                if cost_top < min_cost:
                    min_cost = cost_top
                    pointer = "T"

                matrix[i][j_mapped] = (min_cost, pointer)

        align1, align2 = "", ""
        i, j = len1, len2
        final_j_mapped = len2 - len1 + banded_width
        final_score = matrix[len1][final_j_mapped][0]

        while i > 0 or j > 0:
            j_mapped = j - i + banded_width
            pointer = matrix[i][j_mapped][1]

            if pointer == "D":
                align1 = seq1[i - 1] + align1
                align2 = seq2[j - 1] + align2
                i -= 1
                j -= 1
            elif pointer == "L":
                # 左移：横向走 j，消耗 seq2，seq1 加空格
                align1 = gap + align1
                align2 = seq2[j - 1] + align2
                j -= 1
            elif pointer == "T":
                # 上移：纵向走 i，消耗 seq1，seq2 加空格
                align1 = seq1[i - 1] + align1
                align2 = gap + align2
                i -= 1

        return final_score, align1, align2

    # ==================== Baseline: 无限制比对 (Unrestricted) ====================
    else:
        # 行数为 len1+1，列数为 len2+1
        matrix = [[(0.0, "")] * (len2 + 1) for _ in range(len1 + 1)]

        matrix[0][0] = (0.0, "")
        for j in range(1, len2 + 1):
            matrix[0][j] = (j * indel_penalty, "L")
        for i in range(1, len1 + 1):
            matrix[i][0] = (i * indel_penalty, "T")

        for i in range(1, len1 + 1):
            for j in range(1, len2 + 1):
                if seq1[i - 1] == seq2[j - 1]:
                    cost_diag = matrix[i - 1][j - 1][0] + match_award
                else:
                    cost_diag = matrix[i - 1][j - 1][0] + sub_penalty

                cost_left = matrix[i][j - 1][0] + indel_penalty
                cost_top = matrix[i - 1][j][0] + indel_penalty

                min_cost = cost_diag
                pointer = "D"

                if cost_left < min_cost:
                    min_cost = cost_left
                    pointer = "L"

                if cost_top < min_cost:
                    min_cost = cost_top
                    pointer = "T"

                matrix[i][j] = (min_cost, pointer)

        align1, align2 = "", ""
        i, j = len1, len2

        while i > 0 or j > 0:
            pointer = matrix[i][j][1]

            if pointer == "D":
                align1 = seq1[i - 1] + align1
                align2 = seq2[j - 1] + align2
                i -= 1
                j -= 1
            elif pointer == "L":
                align1 = gap + align1
                align2 = seq2[j - 1] + align2
                j -= 1
            elif pointer == "T":
                align1 = seq1[i - 1] + align1
                align2 = gap + align2
                i -= 1

        final_score = matrix[len1][len2][0]
        return final_score, align1, align2


def local_align(
        seq1: str,
        seq2: str,
        match_award=-3,
        indel_penalty=5,
        sub_penalty=3,  # 注意：局部比对对错配的惩罚更严格，默认改成了 3
        banded_width=-1,
        gap="-",
) -> tuple[float, str | None, str | None]:
    if not seq1 or not seq2:
        return 0.0, "", ""

    len1, len2 = len(seq1), len(seq2)
    # 矩阵初始化为 0 (无需像全局比对那样初始化第一行和第一列的边界惩罚)
    matrix = [[(0.0, "")] * (len1 + 1) for _ in range(len2 + 1)]

    min_overall_cost = 0.0
    start_i, start_j = 0, 0

    # 1. 遍历填表
    for i in range(1, len2 + 1):
        for j in range(1, len1 + 1):

            # 计算三个方向的代价
            if seq1[j - 1] == seq2[i - 1]:
                cost_diag = matrix[i - 1][j - 1][0] + match_award
            else:
                cost_diag = matrix[i - 1][j - 1][0] + sub_penalty

            cost_left = matrix[i][j - 1][0] + indel_penalty
            cost_top = matrix[i - 1][j][0] + indel_penalty

            min_cost = cost_diag
            pointer = "D"

            if cost_left < min_cost:
                min_cost = cost_left
                pointer = "L"

            if cost_top < min_cost:
                min_cost = cost_top
                pointer = "T"

            # 【局部比对核心机制】：如果代价大于0，强行归零，及时止损！
            if min_cost > 0:
                min_cost = 0.0
                pointer = "Z"  # 用 Z 代表 Zero/停止符

            matrix[i][j] = (min_cost, pointer)

            # 记录整个矩阵中出现的最小代价值 (即最匹配的片段终点)
            if min_cost < min_overall_cost:
                min_overall_cost = min_cost
                start_i, start_j = i, j

    # 2. 回溯
    align1, align2 = "", ""
    # 【回溯起点】：矩阵中分值最小的格子
    i, j = start_i, start_j

    # 【回溯终点】：一旦遇到分数为 0，说明这个相似子串到头了，立刻停止
    while i > 0 and j > 0 and matrix[i][j][0] < 0:
        pointer = matrix[i][j][1]

        if pointer == "D":
            align1 = seq1[j - 1] + align1
            align2 = seq2[i - 1] + align2
            i -= 1
            j -= 1
        elif pointer == "L":
            align1 = seq1[j - 1] + align1
            align2 = gap + align2
            j -= 1
        elif pointer == "T":
            align1 = gap + align1
            align2 = seq2[i - 1] + align2
            i -= 1
        else:
            # 遇到 "Z" 也会跳出循环
            break

    return min_overall_cost, align1, align2