# Project Report - Alignment

## Baseline

### Design Experience

I discussed the core mechanics of the Needleman-Wunsch algorithm with Caleb. Specifically, we clarified that since our parameters represent costs.  I managed to draw a DP matrix to successfully trace the optimal alignment for two short sequences. To explain how the value of each cell is calculated by taking the minimum of three adjacent cells plus their respective transition costs.

### Theoretical Analysis - Unrestricted Alignment

    # def align(seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap):
    # ... [Initialization steps omitted for brevity] ...

    # OUTER LOOP: Iterates over the length of seq2. 
    # Let m = len(seq2). This loop runs m times.
    for i in range(1, len2 + 1):
        
        # INNER LOOP: Iterates over the length of seq1.
        # Let n = len(seq1). This loop runs n times for every iteration of the outer loop.
        for j in range(1, len1 + 1):
            
            # CONSTANT TIME OPERATIONS: The operations inside the inner loop 
            # (array lookups, basic arithmetic, and conditional comparisons) 
            # take O(1) time.
            if seq1[j - 1] == seq2[i - 1]:
                cost_diag = matrix[i - 1][j - 1][0] + match_award
            else:
                cost_diag = matrix[i - 1][j - 1][0] + sub_penalty
                
            cost_left = matrix[i][j - 1][0] + indel_penalty
            cost_top = matrix[i - 1][j][0] + indel_penalty
            
            # Finding the minimum of three values is O(1)
            min_cost = cost_diag
            pointer = "D"
            if cost_left < min_cost:
                min_cost = cost_left
                pointer = "L"
            if cost_top < min_cost:
                min_cost = cost_top
                pointer = "T"
                
            matrix[i][j] = (min_cost, pointer)


    #

#### Time 
The algorithm initializes the first row and column in $O(n)$ and $O(m)$ time. 
The backtracking loop runs n + m times, which is O(n + m).
Inside the inner loop, all operations execute in constant $O(1)$ time. Thus, filling the matrix takes $O(nm)$ time. The backtracking step takes at most $O(n + m)$ time. Since $O(nm)$ strictly dominates $O(n + m)$, the overall time complexity is  $O(n + m)$.

#### Space

Additional variables for backtracking (align1, align2 strings) require at most $O(n + m)$ space, which is dominated by the matrix space.

### Empirical Data - Unrestricted Alignment

| Size | Time (sec) |
| ---- | ---------- |
| 500  | 0.151      |
| 1000 | 0.744      |
| 1500 | 1.431      |
| 2000 | 2.489      |
| 2500 | 4.014      |
| 3000 | 5.737      |


### Comparison of Theoretical and Empirical Results - Unrestricted Alignment

- Theoretical order of growth: O(nm)
- Empirical order of growth (if different from theoretical):  $O(N^2)$ same with O(nm)


![.jpg](unbanded.png)

The empirical and theoretical growth rates match perfectly. As the input size $N$ doubles, the runtime increases by roughly a factor of 4, and as it quadruples, the runtime increases by a factor of 16. This observed quadratic growth ($O(N^2)$) strongly confirms the theoretical $O(nm)$ time complexity of the unrestricted alignment algorithm.

## Core

### Design Experience

Instead of an $n \times m$ matrix, I chose to implement a skewed 2D list with dimensions (len2 + 1) x k, where $k = 2 \times banded\_width + 1$. By using a formula (j_mapped = j - i + banded_width) to translate the actual sequence indices into this compact matrix. To avoid duplicating significant logic between the unrestricted and banded algorithms, I implemented both within the same align function using an if banded_width != -1: branch. While the array dimensions and loop boundaries min_j and max_j change, the core scoring logic is seamlessly reused.


### Theoretical Analysis - Banded Alignment

#### Time 
# Let n = len(seq2) and k = 2 * banded_width + 1.
    
    # OUTER LOOP: Iterates n times.
    for i in range(1, len2 + 1):
        # INNER LOOP: The range of j is strictly constrained by the banded_width.
        # iterates at most k times for any given row i.
        min_j = max(1, i - banded_width)
        max_j = min(len1, i + banded_width)
        
        for j in range(min_j, max_j + 1):
            
            # CONSTANT TIME OPERATIONS: 
            # Calculating the mapped index, array lookups, and finding the minimum 
            # among cost_diag, cost_left, and cost_top all execute in O(1) time.
            j_mapped = j - i + banded_width
            # ... [cost calculations and tie-breaking omitted for brevity] ...
            matrix[i][j_mapped] = (min_cost, pointer)
Assume $n$ is the length of seq2 and $k$ is the band width ($2d + 1$). The outer loop iterates $n$ times. The inner loop is strictly bounded by the band width, so it iterates at most $k$ times per row. All operations inside the inner loop take $O(1)$ constant time. Therefore, the total time complexity is $n \times k$.

#### Space
# SPACE ALLOCATION:
    # Let n = len(seq2) and k = 2 * banded_width + 1.
    k = 2 * banded_width + 1
    
    # We allocate a skewed 2D array instead of a full n x m matrix.
    # The number of rows is n + 1.
    # The number of columns is strictly fixed to k.
    # Each cell stores a tuple (cost, pointer) which takes O(1) space.
    matrix = [[(math.inf, "")] * k for _ in range(len2 + 1)]
Assume $n$ is the length of seq2 and $k$ is the band width ($k = 2d + 1$). To strictly meet the memory constraints, we do not allocate an $n \times m$ matrix. Instead, we use a coordinate mapping strategy to allocate a skewed 2D array. The matrix has $n + 1$ rows, but its columns are strictly capped at $k$. Each cell stores a primitive tuple taking $O(1)$ space. Thus, the total memory scales linearly with $n \times k$.

### Empirical Data - Banded Alignment

|  Size  | Time (sec) |
| ------ | ---------- |
| 100    | 0.0        |
| 1000   | 0.005      |
| 5000   | 0.031      |
| 10000  | 0.06       |
| 15000  | 0.104      |
| 20000  | 0.144      |
| 25000  | 0.18       |
| 30000  | 0.291      |


### Comparison of Theoretical and Empirical Results - Banded Alignment

- Theoretical order of growth: $O(N)$
- Empirical order of growth (if different from theoretical): 


![banded.jpg](banded.png)

The empirical growth is linear $O(n)$ and mostly matches the theoretical curve, but shows a slight upward deviation and increased variance at very large input sizes (n > 20000). The overall trend strongly confirms the $O(n)$ theoretical time complexity. However, at extremely large sequence lengths, the observed runtimes slightly exceed the theoretical prediction and show more variance. This is likely due to system-level overhead in Python, such as garbage collection, memory allocation for the matrix rows, and specifically the string concatenation during the backtracking phase. While array lookups are $O(1)$ theoretically, massive arrays can lead to CPU cache misses, adding small hidden constants to the runtime that become visible at this massive scale.

### Relative Performance Of Unrestricted Alignment versus Banded Alignment

The performance difference between the unrestricted and banded alignment algorithms is massive. The unrestricted algorithm operates in $O(N^2)$ time and space, taking nearly 6 seconds just to align sequences of length 3,000. It would run out of memory or take an impractically long time for anything significantly larger. In stark contrast, the banded algorithm restricts the search space to a constant width $k$, reducing the time and space complexity to $O(N)$. It effortlessly aligns massive sequences of length 30,000 in just about 0.3 seconds. For highly similar sequences, the banded algorithm offers an overwhelming advantage in both speed and memory efficiency.


## Stretch 1

### Design Experience

I talked with Caleb and the other classmate about how to extract and parse the fasta-formatted DNA data from lct_exon8.txt.Since the Needleman-Wunsch algorithm minimizes cost, the suspect whose DNA sequence yields the lowest alignment score when compared to the 'unknown' sequence is our culprit.

### Code

```python
from pathlib import Path
from alignment import align

def solve_mystery():
    # 1. Locate the FASTA file containing the DNA sequences
    file_path = Path("test_files/lct_exon8.txt")
    if not file_path.exists():
        # Fallback to the current directory if not found in test_files
        file_path = Path("lct_exon8.txt")  

    sequences = {}
    current_species = ""

    # 2. Parse the FASTA file format
    with open(file_path, "r") as f:
        for line in f:
            line = line.strip()
            # Header lines in FASTA files start with '>'
            if line.startswith(">"):
                # Extract the species short name (e.g., 'hg38' from '>uc002tuuc.1_hg38_8_17')
                current_species = line.split("_")[1]
                sequences[current_species] = ""
            else:
                # Append the DNA sequence string to the corresponding species
                sequences[current_species] += line

    unknown_seq = sequences["unknown"]

    # 3. Align the 'unknown' sequence against all suspect sequences
    print("Matching\n")
    scores = {}
    for species, seq in sequences.items():
        if species == "unknown":
            continue

        # Use the unrestricted global alignment algorithm to calculate the cost
        score, _, _ = align(unknown_seq, seq)
        scores[species] = score
        print(f"Unknown vs {species:10}: Score = {score}")

    # 4. Identify the culprit
    # Since our algorithm minimizes cost (matches give -3, penalties add positive values),
    # the sequence with the lowest numerical score is the most similar.
    culprit = min(scores, key=scores.get)
    print(f"\nSuspect: {culprit}")

if __name__ == "__main__":
    solve_mystery()
```

### Alignment Scores
Unknown vs hg38      : Score = -3113.0
Unknown vs panTro4   : Score = -3097.0
Unknown vs rheMac3   : Score = -3162.0
Unknown vs canFam3   : Score = -3111.0
Unknown vs rn5       : Score = -4343.0
Unknown vs mm10      : Score = -3835.0
The sequence with the lowest alignment score is rn5
## Stretch 2

### Design Experience

The key differences between the Needleman-Wunsch (global) and Smith-Waterman (local) algorithms，is for local alignment, any matrix cell that exceeds a cost of 0 is reset to 0 to ignore highly dissimilar regions. Also, the traceback starts at the minimum value in the entire matrix and ends when a score of 0 is reached, extracting only the most similar substring.

### Alignment Outcome Comparisons

##### Sequences and Alignments

----I have even from the beginning declared it to thee; before it came to pass I shewed ----it----------------- the-------e-: lest thou shouldest say, Mine idol hath done them, and my graven image, and my molten image, hath commanded them.

And I have even from the beginning declared--- to thee; before it came to pass I showed them thee; and I showed them for fear lest thou should-st say-—Mine idol hath done them, and my graven image, and my molten image- hath commanded them.


, I am the light of the world

, I am the light of the world


 dogs and all birds of -prey, and the plan of Zeus was fulfilled-----— from the 
 
dogs and all kinds of birds; and the plan of Zeus was fulfilled. Sing from the 


Wrath, goddess, ---sing-- of Achilles- Peleus’s son’s calamitous wrath, which ----hit the Achaians with countless -ills— many the valiant -souls it saw of-f down --to Hades, souls of heroes, their selves left as carrion for dogs and all birds of -prey, and the plan of Zeus was fulfilled-----— from the fi-rst moment those two men -parted in fur--y, Atreus’s son, king of men, and the godlike Achilles.

-Sing, goddess, the anger of Achilles, Peleus’- son, the accursed anger which brought the Achaeans----- countless agonies and hurled many mighty shades of heroes into Hades, cau-s--------ing the-m to become t-he --pr-ey -of dogs and all kinds of birds; and the plan of Zeus was fulfilled. Sing from the time the two men were first divided in strife— Atreus’- son, lord of men, and ---glorious Achilles.


##### Chosen Parameters and Better Alignments Discussion
Local alignment performed vastly better because these are two different English translations of the same epic poem. The translators chose very different words and sentence structures at the beginning and end, but both translated the phrase about "dogs and birds" and "the plan of Zeus" very similarly. Global alignment tried to force the entire paragraphs to match, creating a chaotic output riddled with gaps (like ---sing--). Local alignment perfectly ignored the wildly different beginnings and ends by resetting the cost to 0, cleanly extracting only the most conserved middle phrase.

## Project Review

This project was a  dive into dynamic programming and algorithm optimization. The unrestricted alignment was relatively straightforward to implement, but the banded alignment proved to be exceptionally challenging.



The hardest part of the project was undoubtedly achieving the $O(kn)$ space complexity for the banded algorithm. Initially, it was tempting to just create an $O(n^2)$ matrix and only iterate through the diagonal. However, to prevent memory limits from being exceeded on the 30,000-length massive sequences, I had to implement a skewed matrix using coordinate mapping. Translating the indices and meticulously handling array bounds (like preventing negative Python indices from wrapping around) required intense focus.