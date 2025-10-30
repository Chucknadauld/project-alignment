from typing import Optional, Tuple

def align(
        seq1: str,
        seq2: str,
        match_award=-3,
        indel_penalty=5,
        sub_penalty=1,
        banded_width=-1,
        gap_open_penalty=0,
        gap='-',
) -> Tuple[float, Optional[str], Optional[str]]:
    """
        Align seq1 against seq2 using Needleman-Wunsch
        Put seq1 on left (j) and seq2 on top (i)
        => matrix[i][j]
        :param seq1: the first sequence to align; should be on the "left" of the matrix
        :param seq2: the second sequence to align; should be on the "top" of the matrix
        :param match_award: how many points to award a match
        :param indel_penalty: how many points to award a gap in either sequence
        :param sub_penalty: how many points to award a substitution
        :param banded_width: banded_width * 2 + 1 is the width of the banded alignment; -1 indicates full alignment
        :param gap_open_penalty: how much it costs to open a gap. If 0, there is no gap_open penalty
        :param gap: the character to use to represent gaps in the alignment strings
    """
    
    if gap_open_penalty > 0:
        return align_affine_gap(seq1, seq2, match_award, indel_penalty, sub_penalty, gap_open_penalty, gap)
    elif banded_width > 0:
        return align_banded(seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap)
    else:
        return align_unrestricted(seq1, seq2, match_award, indel_penalty, sub_penalty, gap)


def align_unrestricted(seq1, seq2, match_award, indel_penalty, sub_penalty, gap):
    n = len(seq1)
    m = len(seq2)
    
    if n == 0 and m == 0:
        return 0, "", ""
    if n == 0:
        return m * indel_penalty, gap * m, seq2
    if m == 0:
        return n * indel_penalty, seq1, gap * n
    
    table = [[0] * (n + 1) for _ in range(m + 1)]
    
    for j in range(1, n + 1):
        table[0][j] = table[0][j-1] + indel_penalty
    for i in range(1, m + 1):
        table[i][0] = table[i-1][0] + indel_penalty
    
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[j-1] == seq2[i-1]:
                diag = table[i-1][j-1] + match_award
            else:
                diag = table[i-1][j-1] + sub_penalty
            
            left = table[i][j-1] + indel_penalty
            up = table[i-1][j] + indel_penalty
            
            table[i][j] = min(diag, left, up)
    
    align1 = ""
    align2 = ""
    i = m
    j = n
    
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if seq1[j-1] == seq2[i-1]:
                diag_score = table[i-1][j-1] + match_award
            else:
                diag_score = table[i-1][j-1] + sub_penalty
            
            if table[i][j] == diag_score:
                align1 = seq1[j-1] + align1
                align2 = seq2[i-1] + align2
                i -= 1
                j -= 1
            elif table[i][j] == table[i-1][j] + indel_penalty:
                align1 = gap + align1
                align2 = seq2[i-1] + align2
                i -= 1
            else:
                align1 = seq1[j-1] + align1
                align2 = gap + align2
                j -= 1
        elif j > 0:
            align1 = seq1[j-1] + align1
            align2 = gap + align2
            j -= 1
        else:
            align1 = gap + align1
            align2 = seq2[i-1] + align2
            i -= 1
    
    return table[m][n], align1, align2


def align_banded(seq1, seq2, match_award, indel_penalty, sub_penalty, banded_width, gap):
    n = len(seq1)
    m = len(seq2)
    
    if abs(n - m) > banded_width:
        return float('inf'), None, None
    
    if n == 0 and m == 0:
        return 0, "", ""
    
    k = banded_width
    band = 2 * k + 1
    
    table = [[float('inf')] * band for _ in range(m + 1)]
    
    table[0][k] = 0
    
    for j in range(1, min(k + 1, n + 1)):
        table[0][k + j] = table[0][k + j - 1] + indel_penalty
    
    for i in range(1, m + 1):
        for col_idx in range(band):
            j = i + col_idx - k
            
            if j < 0 or j > n:
                continue
            
            if j == 0:
                if col_idx < band - 1:
                    table[i][col_idx] = table[i-1][col_idx + 1] + indel_penalty
                else:
                    table[i][col_idx] = float('inf')
                continue
            
            diag_val = float('inf')
            if i > 0 and j > 0:
                if seq1[j-1] == seq2[i-1]:
                    diag_val = table[i-1][col_idx] + match_award
                else:
                    diag_val = table[i-1][col_idx] + sub_penalty
            
            left_val = float('inf')
            if col_idx > 0:
                left_val = table[i][col_idx - 1] + indel_penalty
            
            up_val = float('inf')
            if col_idx < band - 1:
                up_val = table[i-1][col_idx + 1] + indel_penalty
            
            table[i][col_idx] = min(diag_val, left_val, up_val)
    
    final_col = k + (n - m)
    if final_col < 0 or final_col >= band:
        return float('inf'), None, None
    
    align1 = ""
    align2 = ""
    i = m
    j = n
    
    while i > 0 or j > 0:
        col_idx = k + (j - i)
        
        if col_idx < 0 or col_idx >= band:
            return float('inf'), None, None
        
        if i > 0 and j > 0:
            if seq1[j-1] == seq2[i-1]:
                diag_score = table[i-1][col_idx] + match_award
            else:
                diag_score = table[i-1][col_idx] + sub_penalty
            
            if abs(table[i][col_idx] - diag_score) < 1e-9:
                align1 = seq1[j-1] + align1
                align2 = seq2[i-1] + align2
                i -= 1
                j -= 1
            elif col_idx < band - 1 and abs(table[i][col_idx] - (table[i-1][col_idx + 1] + indel_penalty)) < 1e-9:
                align1 = gap + align1
                align2 = seq2[i-1] + align2
                i -= 1
            elif col_idx > 0 and abs(table[i][col_idx] - (table[i][col_idx - 1] + indel_penalty)) < 1e-9:
                align1 = seq1[j-1] + align1
                align2 = gap + align2
                j -= 1
            else:
                return float('inf'), None, None
        elif j > 0:
            align1 = seq1[j-1] + align1
            align2 = gap + align2
            j -= 1
        elif i > 0:
            align1 = gap + align1
            align2 = seq2[i-1] + align2
            i -= 1
        else:
            break
    
    return table[m][final_col], align1, align2


def align_affine_gap(seq1, seq2, match_award, indel_penalty, sub_penalty, gap_open_penalty, gap):
    n = len(seq1)
    m = len(seq2)
    
    if n == 0 and m == 0:
        return 0, "", ""
    if n == 0:
        return gap_open_penalty + (m - 1) * indel_penalty, gap * m, seq2
    if m == 0:
        return gap_open_penalty + (n - 1) * indel_penalty, seq1, gap * n
    
    INF = float('inf')
    
    M = [[INF] * (n + 1) for _ in range(m + 1)]
    Ix = [[INF] * (n + 1) for _ in range(m + 1)]
    Iy = [[INF] * (n + 1) for _ in range(m + 1)]
    
    M[0][0] = 0
    Ix[0][0] = INF
    Iy[0][0] = INF
    
    for j in range(1, n + 1):
        M[0][j] = INF
        Ix[0][j] = gap_open_penalty + (j - 1) * indel_penalty
        Iy[0][j] = INF
    
    for i in range(1, m + 1):
        M[i][0] = INF
        Ix[i][0] = INF
        Iy[i][0] = gap_open_penalty + (i - 1) * indel_penalty
    
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[j-1] == seq2[i-1]:
                match_score = match_award
            else:
                match_score = sub_penalty
            
            M[i][j] = match_score + min(M[i-1][j-1], Ix[i-1][j-1], Iy[i-1][j-1])
            
            Ix[i][j] = min(M[i][j-1] + gap_open_penalty, 
                          Ix[i][j-1] + indel_penalty)
            
            Iy[i][j] = min(M[i-1][j] + gap_open_penalty, 
                          Iy[i-1][j] + indel_penalty)
    
    final_score = min(M[m][n], Ix[m][n], Iy[m][n])
    
    align1 = ""
    align2 = ""
    i = m
    j = n
    
    if M[m][n] <= Ix[m][n] and M[m][n] <= Iy[m][n]:
        state = 'M'
    elif Ix[m][n] <= Iy[m][n]:
        state = 'Ix'
    else:
        state = 'Iy'
    
    while i > 0 or j > 0:
        if state == 'M':
            if i == 0 or j == 0:
                break
            
            if seq1[j-1] == seq2[i-1]:
                match_score = match_award
            else:
                match_score = sub_penalty
            
            align1 = seq1[j-1] + align1
            align2 = seq2[i-1] + align2
            
            if M[i][j] == match_score + M[i-1][j-1]:
                state = 'M'
            elif M[i][j] == match_score + Ix[i-1][j-1]:
                state = 'Ix'
            else:
                state = 'Iy'
            
            i -= 1
            j -= 1
        
        elif state == 'Ix':
            align1 = seq1[j-1] + align1
            align2 = gap + align2
            
            if Ix[i][j] == M[i][j-1] + gap_open_penalty:
                state = 'M'
            else:
                state = 'Ix'
            
            j -= 1
        
        elif state == 'Iy':
            align1 = gap + align1
            align2 = seq2[i-1] + align2
            
            if Iy[i][j] == M[i-1][j] + gap_open_penalty:
                state = 'M'
            else:
                state = 'Iy'
            
            i -= 1
    
    while j > 0:
        align1 = seq1[j-1] + align1
        align2 = gap + align2
        j -= 1
    
    while i > 0:
        align1 = gap + align1
        align2 = seq2[i-1] + align2
        i -= 1
    
    return final_score, align1, align2