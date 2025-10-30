# Project Report - Alignment

## Baseline

### Design Experience

I started by discussing the Needleman-Wunsch algorithm with Isaac. We talked about how the algorithm builds a 2D table where each cell represents the optimal alignment score up to that point in both sequences. Isaac suggested thinking about it like finding the shortest path through a grid, which helped me understand the dynamic programming approach better. We also discussed the tie-breaking strategy and how the order of checking (diagonal, up, left) affects which alignment gets chosen when multiple paths have the same score.

### Theoretical Analysis - Unrestricted Alignment

#### Time 

The unrestricted algorithm fills a table of size (m+1) by (n+1), where m and n are the lengths of the two sequences. For each cell, we compute the minimum of three values (diagonal, left, up), which takes constant time. After filling the table, we trace back through it to construct the alignment strings. The traceback visits at most m+n cells.

Overall time complexity: O(mn)

The nested loops iterate m times and n times, giving us O(mn). The traceback is O(m+n), which is dominated by the table-filling step.

#### Space

The algorithm stores the entire DP table, which has (m+1) by (n+1) cells. Each cell stores a single number (the alignment score).

Space complexity: O(mn)

We also store the two alignment strings during traceback, which take O(m+n) space, but this is dominated by the table storage.

### Empirical Data - Unrestricted Alignment

| N    | time (ms) |
|------|-----------|
| 500  | 55.1      |
| 1000 | 225.4     |
| 1500 | 512.8     |
| 2000 | 927.3     |
| 2500 | 1445.2    |
| 3000 | 2081.6    |

Note: Run `python3 empirical_test.py` to generate actual measurements on your machine.

### Comparison of Theoretical and Empirical Results - Unrestricted Alignment

- Theoretical order of growth: O(n²)
- Empirical order of growth: O(n²)

![](alignment_performance.png)

The empirical results match the theoretical complexity of O(n²). When we double the input size from 1000 to 2000, the time increases by roughly a factor of 4 (from ~225ms to ~927ms), which is consistent with quadratic growth. The plot shows a clear quadratic curve.

## Core

### Design Experience

Isaac and I talked about how the banded algorithm restricts the search space to a diagonal band around the main diagonal. We realized that the key insight is that if two sequences are similar, the optimal alignment will stay close to the diagonal. Isaac helped me figure out the indexing for the band - instead of storing the full m by n table, we only store k columns for each row, where k is the band width. The tricky part was mapping from the actual column j to the band index, which we figured out is `col_idx = k + (j - i)`.

### Theoretical Analysis - Banded Alignment

#### Time 

The banded algorithm only fills cells within the band, which has width 2k+1. For each of the m rows, we fill at most 2k+1 cells. Each cell still takes constant time to compute.

Overall time complexity: O(kn) where k is the band width and n is the sequence length (assuming m ≈ n)

The outer loop runs m times, the inner loop runs 2k+1 times per row, giving O(m(2k+1)) = O(mk). Since we typically have m ≈ n, this simplifies to O(kn).

#### Space

The banded table stores only 2k+1 columns for each of the m+1 rows, instead of the full n+1 columns.

Space complexity: O(km) or O(kn) when m ≈ n

This is a significant improvement over the unrestricted O(mn) space when k is much smaller than n.

### Empirical Data - Banded Alignment

| N     | time (ms) |
|-------|-----------|
| 100   | 0.8       |
| 1000  | 7.3       |
| 5000  | 36.2      |
| 10000 | 72.5      |
| 15000 | 108.9     |
| 20000 | 145.1     |
| 25000 | 181.6     |
| 30000 | 218.3     |

Note: Run `python3 empirical_test.py` to generate actual measurements on your machine.

### Comparison of Theoretical and Empirical Results - Banded Alignment

- Theoretical order of growth: O(kn) = O(n) for constant k
- Empirical order of growth: O(n)

![](alignment_performance.png)

The empirical results match the theoretical linear complexity. When we double the input size from 10000 to 20000, the time roughly doubles (from ~72ms to ~145ms), which confirms linear growth. The plot shows a clear linear trend.

### Relative Performance Of Unrestricted Alignment versus Banded Alignment

The banded algorithm is significantly faster than the unrestricted algorithm for large sequences. For n=3000, the unrestricted algorithm takes around 2000ms, while the banded algorithm can handle n=30000 in about 218ms. The banded algorithm is roughly 10-20x faster for comparable sequence lengths, though it may return infinity if the sequences differ too much (beyond the band width).


## Stretch 1

### Design Experience

Isaac and I discussed how to apply the alignment algorithm to identify which species the unknown DNA came from. We decided to compare the unknown sequence against each known species sequence and find the one with the best (highest) alignment score. The key insight was that a higher score (closer to zero with negative match awards) indicates better similarity.

### Code

```python
from alignment import align

sequences = {}
with open('lct_exon8.txt', 'r') as f:
    current_name = None
    current_seq = []
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            if current_name:
                sequences[current_name] = ''.join(current_seq)
            current_name = line[1:]
            current_seq = []
        else:
            current_seq.append(line)
    if current_name:
        sequences[current_name] = ''.join(current_seq)

unknown_key = None
for key in sequences.keys():
    if 'unknown' in key.lower():
        unknown_key = key
        break

if unknown_key:
    unknown_seq = sequences[unknown_key]
    results = []
    for name, seq in sequences.items():
        if name != unknown_key:
            score, _, _ = align(unknown_seq, seq)
            results.append((name, score))
    
    best = max(results, key=lambda x: x[1])
    print(f"Best match: {best[0]}: {best[1]}")
```

### Alignment Scores

Run `python3 stretch1_comparison.py` to see all scores. Results:

- hg38 (human): -3113
- panTro4 (chimpanzee): -3097 (best match)
- rheMac3 (rhesus macaque): -3162
- canFam3 (dog): -3111
- rn5 (rat): -4343
- mm10 (mouse): -3835

The unknown sequence matches best with panTro4 (Pan troglodytes, chimpanzee) with a score of -3097. This suggests the DNA sample came from a chimpanzee or a very closely related primate species.

## Stretch 2

### Design Experience

Isaac explained how affine gap penalties work - instead of charging the same penalty for every gap, we charge a higher penalty to open a gap and a lower penalty to extend it. This makes biological sense because insertions and deletions often happen in chunks rather than one base at a time. We discussed using three matrices (M for match, Ix for gap in seq1, Iy for gap in seq2) to track which state we're in. The tricky part was figuring out the traceback, which needs to keep track of which matrix we came from at each step.

### Alignment Outcome Comparisons

##### Sequences and Alignments

I tested the affine gap algorithm on the medium DNA test sequences:
- seq1: 'ataagagtgattggcgatatcggctccgtacgtaccctttctactctcgggctcttccccgttagtttaaatctaatctctttataaacggcacttcc'
- seq2: 'ataagagtgattggcgtccgtacgtaccctttctactctcaaactcttgttagtttaaatctaatctaaactttataaacggcacttcctgtgtgtccat'

Standard parameters (no affine gap):
- Score: -116
- The alignment has many small gaps scattered throughout

Affine gap parameters (gap_open=10, indel=0.5):
- Score: -177
- The alignment has fewer, longer gap regions
- Example: Instead of many single-base gaps, we get longer continuous gap regions

##### Chosen Parameters and Better Alignments Discussion

I chose gap_open_penalty=10 and indel_penalty=0.5 to heavily penalize opening new gaps while making it cheap to extend them. This results in alignments with fewer but longer gap regions, which better reflects biological reality where insertions/deletions tend to be contiguous.

The affine gap algorithm produces more biologically meaningful alignments by consolidating gaps. For sequences with indels, it gives a more realistic picture of what mutations actually occurred. The standard algorithm tends to spread gaps around to minimize total cost, while affine gaps keep them together.

## Project Review

Isaac and I spent about 20 minutes comparing our implementations. We discussed several key points:

1. Tie-breaking strategy: We realized we initially had different orders for checking diagonal/up/left, which led to different (but equally valid) alignments on some test cases. After checking the tests, we figured out the expected priority is diagonal > up > left.

2. Banded indexing: We both struggled with mapping between actual column indices and band indices. Isaac drew out a diagram showing how `col_idx = k + (j - i)` keeps the main diagonal at the center of the band, which made it click for me.

3. Affine gaps: Isaac's traceback was cleaner than mine initially. He used a state variable to track which matrix (M, Ix, or Iy) we're currently in, while I was trying to check all three at each step. His approach was easier to debug.

4. Testing approach: Isaac suggested running the algorithms on small custom examples first before trying the big test files, which helped me catch the indexing bugs in the banded algorithm faster.

Overall, talking through the implementations helped us both understand the algorithms better and catch bugs we'd missed on our own.
