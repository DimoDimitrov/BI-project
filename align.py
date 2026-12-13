"""
Needleman-Wunsch (global) and Smith-Waterman (local) alignment
with a simple scoring scheme: match +1, mismatch -1, linear gap penalty 2.
"""

# 20 standard amino acids + IUPAC ambiguity codes: B = D or N, Z = E or Q, X = unknown
ALPHABET = "ACDEFGHIKLMNPQRSTVWYBZX"

MATCH = 1        # score for two identical letters
MISMATCH = -1    # score for two different letters
DEFAULT_GAP = 2  # linear gap penalty: every gap position costs 2 points


def letter_score(letter_a, letter_b):
    """Score for aligning two letters: MATCH if they are the same, MISMATCH otherwise."""
    if letter_a == letter_b:
        return MATCH
    return MISMATCH


def validate(text):
    """Turn user input into a clean protein sequence, or raise ValueError with the reason.

    Accepts FASTA (lines starting with '>' are headers and are skipped), any upper/lower case,
    and spaces or line breaks inside the sequence.
    """
    letters = ""
    for line in text.splitlines():
        if line.startswith(">"):
            continue
        for char in line:
            if not char.isspace():
                letters += char.upper()

    if letters == "":
        raise ValueError("the sequence is empty")

    for position in range(len(letters)):
        if letters[position] not in ALPHABET:
            raise ValueError(f"'{letters[position]}' at position {position + 1} is not an amino acid letter")

    return letters


def fill_matrix(a, b, gap, local):
    """Dynamic programming matrix F of size (len(a)+1) x (len(b)+1).

    Row i stands for letter i of a, column j for letter j of b; row 0 and column 0 are the empty start.
    F[i][j] = best score for aligning the first i letters of a with the first j letters of b:

        F[i][j] = max( F[i-1][j-1] + s(a_i, b_j),   diagonal: align the two letters (s = +1 or -1)
                       F[i-1][j]   - gap,           up:       letter of a against a gap
                       F[i][j-1]   - gap )          left:     letter of b against a gap

    Global (Needleman-Wunsch): the first row and column are -gap * position (leading gaps cost).
    Local (Smith-Waterman): a negative value becomes 0, so a bad region is dropped and a new one can start.
    """
    rows = len(a) + 1
    cols = len(b) + 1

    # Start with a matrix full of zeros: a list of rows, each row a list of numbers
    F = []
    for i in range(rows):
        F.append([0] * cols)

    # Global: the first column is letters of a against gaps, the first row is letters of b against gaps
    if not local:
        for i in range(rows):
            F[i][0] = -gap * i
        for j in range(cols):
            F[0][j] = -gap * j

    for i in range(1, rows):
        for j in range(1, cols):
            letter_a = a[i - 1]  # strings start at 0, the matrix rows for letters start at 1
            letter_b = b[j - 1]
            pair_score = letter_score(letter_a, letter_b)

            diagonal = F[i - 1][j - 1] + pair_score  # letter_a aligned with letter_b
            up = F[i - 1][j] - gap                   # letter_a against a gap
            left = F[i][j - 1] - gap                 # letter_b against a gap

            best = max(diagonal, up, left)
            if local and best < 0:
                best = 0
            F[i][j] = best
    return F


def find_best_cell(F):
    """Local alignment ends in the cell with the highest score (the first such cell if there are several)."""
    best_i = 0
    best_j = 0
    for i in range(len(F)):
        for j in range(len(F[0])):
            if F[i][j] > F[best_i][best_j]:
                best_i = i
                best_j = j
    return best_i, best_j


def traceback(a, b, F, gap, local, end_i, end_j):
    """Walk back through F from the end cell to recover the alignment.

    In each cell we check which of the three moves produced its value and step back that way
    (checked in the order diagonal, up, left). We walk backwards, so each letter is put in FRONT
    of the strings built so far.
    Global: walk until the top-left corner. Local: stop at the first cell with score 0.
    """
    aligned_a = ""
    aligned_b = ""
    i = end_i
    j = end_j
    path = [(i, j)]  # the visited cells, marked with '*' when the matrix is printed

    while i > 0 or j > 0:
        if local and F[i][j] == 0:
            break

        from_diagonal = False
        if i > 0 and j > 0:
            pair_score = letter_score(a[i - 1], b[j - 1])
            from_diagonal = F[i][j] == F[i - 1][j - 1] + pair_score
        from_up = i > 0 and F[i][j] == F[i - 1][j] - gap

        if from_diagonal:      # two letters aligned
            aligned_a = a[i - 1] + aligned_a
            aligned_b = b[j - 1] + aligned_b
            i = i - 1
            j = j - 1
        elif from_up:          # letter of a against a gap
            aligned_a = a[i - 1] + aligned_a
            aligned_b = "-" + aligned_b
            i = i - 1
        else:                  # letter of b against a gap
            aligned_a = "-" + aligned_a
            aligned_b = b[j - 1] + aligned_b
            j = j - 1
        path.append((i, j))

    return {"aligned_a": aligned_a, "aligned_b": aligned_b, "start_i": i, "start_j": j, "path": path}


def align(a, b, gap=DEFAULT_GAP, local=False):
    """Align a and b. Returns a dictionary with the score, the alignment, the matrix and simple statistics."""
    # 1. Fill the matrix
    F = fill_matrix(a, b, gap, local)

    # 2. Where the alignment ends: the bottom-right corner (global) or the best cell (local)
    if local:
        end_i, end_j = find_best_cell(F)
    else:
        end_i = len(a)
        end_j = len(b)

    # 3. Walk back from the end to get the aligned strings
    walk = traceback(a, b, F, gap, local, end_i, end_j)
    aligned_a = walk["aligned_a"]
    aligned_b = walk["aligned_b"]

    # 4. Compare the alignment column by column
    #    match line: '|' identical letters, ' ' different letters or a gap
    match_line = ""
    identities = 0
    gaps = 0
    for k in range(len(aligned_a)):
        x = aligned_a[k]
        y = aligned_b[k]
        if x == "-" or y == "-":
            match_line += " "
            gaps += 1
        elif x == y:
            match_line += "|"
            identities += 1
        else:
            match_line += " "

    # 5. % identity = identical positions / alignment length (gaps included)
    length = len(aligned_a)
    if length == 0:
        identity = 0.0
    else:
        identity = 100 * identities / length

    return {
        "score": F[end_i][end_j],
        "aligned_a": aligned_a,
        "aligned_b": aligned_b,
        "match_line": match_line,
        "length": length,
        "identities": identities,
        "gaps": gaps,
        "identity": identity,
        # positions of the aligned region in each sequence, counted from 1
        "start_a": walk["start_i"] + 1,
        "end_a": end_i,
        "start_b": walk["start_j"] + 1,
        "end_b": end_j,
        "matrix": F,
        "path": walk["path"],
    }


def differences(aligned_reference, aligned_other):
    """Compare a sequence with the reference in a global alignment, column by column.

    Positions are counted on the reference, skipping its gaps:
      substitution: reference letter E at position 7 is V in the other sequence -> written E7V
      deletion:     reference letter against '-' (the letter is missing in the other sequence)
      insertion:    '-' in the reference against a letter (an extra letter in the other sequence)
    Returns (list of substitutions, number of deletions, number of insertions).
    """
    substitutions = []
    deletions = 0
    insertions = 0
    position = 0
    for k in range(len(aligned_reference)):
        x = aligned_reference[k]
        y = aligned_other[k]
        if x == "-":
            insertions += 1
        elif y == "-":
            position += 1
            deletions += 1
        else:
            position += 1
            if x != y:
                substitutions.append(f"{x}{position}{y}")
    return substitutions, deletions, insertions
