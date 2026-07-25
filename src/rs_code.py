# Reed-Solomon Code Construction

#This module builds the [7, 3, 5] Reed-Solomon code over GF(8),binary-expands it to the [21, 9, 6] code over GF(2), and 
# computes all the matrices needed for the quantum circuit.
 
#The pipeline:
#    1. Gsym  (3x7 over GF(8))   -- symbol-level generator
#    2. Gbin  (9x21 over GF(2))  -- binary expansion
#    3. Gs    (9x21 over GF(2))  -- systematic form [I9 | P]
#    4. H     (12x21 over GF(2)) -- parity-check matrix [P^T | I12]
#    5. Verify minimum distance = 6
 
#Reference: Paper Sections 3.1-3.3 and Appendix B

import numpy as np
from gf8 import gf8_multiply, gf8_add, power, POWER_TABLE

#STEP 1: Construct the symbol-level generator matrix Gsym (3x7 over GF(8))

def build_Gsym() -> np.ndarray:
    ks = 3 # number of message symbols (k)
    ns = 7 # number of code symbols AKA number of evaluation points (n)
    Gsym = np.zeros((ks, ns), dtype=int)
    for i in range(ks):
        for j in range(ns):
            Gsym[i][j] = power(i*j)  # alpha^(i*j): the j-th evaluation point raised to power i
    return Gsym
            

# From equation (6) of the paper:
    # Gsym[i][j] = alpha^(i * j)    for i = 0,1,2 and j = 0,...,6
 
    #The RS code encodes a message (m0, m1, m2) by evaluating the polynomial m(y) = m0 + m1*y + m2*y^2 at the 7 
    # evaluation points alpha^0, alpha^1, ..., alpha^6 = (1, 2, 4, 3, 6, 7, 5).
    # Row i of Gsym contains the j-th evaluation point raised to the
    # i-th power: (alpha^(i*0), alpha^(i*1), ..., alpha^(i*6)).
    # Returns:
    # 3x7 numpy array with GF(8) elements (integers 0-7)


# Step 2: Binary-expand Gsym into Gbin (9x21 over GF(2))

def gf8_element_to_binary_matrix(a: int) -> np.ndarray:
    basis = [1, 2, 4]  # the three basis elements of GF(2^3)
    matrix = np.zeros((3, 3), dtype=int)  # initialize a 3x3 binary matrix
    for j, e_j in enumerate(basis):
        product = gf8_multiply(a, e_j)
# Extract the 3 bits of the product into column j
        matrix[0][j] = (product >> 0) & 1 # least significant bit b0
        matrix[1][j] = (product >> 1) & 1 #  b1
        matrix[2][j] = (product >> 2) & 1 # most significant bit b2
    return matrix

    # Convert a GF(8) element (0-7) to a 3x3 binary matrix representation 
    # The operation "multiply by a" is a LINEAR MAP over GF(2)^3.
    # That means we can represent it as a 3x3 binary matrix.

    # To build this matrix: compute a * e_j for each basis vector e_j,where the basis vectors are:
    #     e0 = 1 (binary 001) = the constant polynomial 1
    #     e1 = 2 (binary 010) = x
    #     e2 = 4 (binary 100) = x^2

    # The product a * e_j gives a 3-bit result; those 3 bits become column j of the matrix.
    # Inputs:
    #     a: A GF(8) element (integer 0-7)
    # Returns:
    #     3x3 numpy array over GF(2) (entries are 0 or 1)

def build_Gbin(Gsym: np.ndarray) -> np.ndarray:
    ks,ns = Gsym.shape #3x7 over GF(8)
    Gbin = np.zeros((3*ks, 3*ns), dtype=int)

    for i in range(ks):
        for j in range(ns):
            block = gf8_element_to_binary_matrix(Gsym[i][j])  # get the 3x3 binary block for this GF(8) element
            Gbin[3*i:3*i+3, 3*j:3*j+3] = block # place the 3x3 binary block into the correct position in Gbin

    return Gbin


#Binary-expand the symbol generator matrix Gsym into Gbin.
 
    #Each GF(8) entry in Gsym is replaced by a 3x3 binary block (its multiplication matrix over GF(2)). So the 3x7 Gsym 
    # becomes a 9x21 binary matrix.

    #The layout: Gsym[i][j] occupies rows 3*i to 3*i+2 and columns 3*j to 3*j+2 in Gbin.
 
    #This is necessary because quantum hardware operates on individual bits (qubits), not on GF(8) symbols. 
    # We need to express everything at the binary level.
 
    #Inputs:
    #    Gsym: 3x7 matrix of GF(8) elements
    #Outputs:
    #    9x21 numpy array over GF(2)

# Step 3: Gaussian elimination to get systematic form

def gaussian_elimination_gf2(Gbin: np.ndarray):
    k,n = Gbin.shape
    M = Gbin.copy() % 2 # make a copy of G so we don't modify the original matrix
    col_perm = list(range(n))  # Track column permutations: col_perm[new_pos] = original_pos

    for row in range(k):
        # Find the pivot in the current row
        # Logic: Look for a 1 in row 'row', starting from column 'row'.
        # If there's no 1 in column 'row', we swap columns to get one.
        pivot_found = False

        for r in range(row, k):
            if M[r][row] == 1: # look for a 1 in the current column
                if r != row: # swap rows to bring the pivot to the diagonal position
                    M[[row, r]] = M[[r, row]]  # Swap rows to bring the pivot into position
                pivot_found = True
                break

        if not pivot_found:
            # # No pivot in column 'row', search remaining columns.
            for c in range(row + 1, n):
                for r in range (row, k):
                    if M[r][c] == 1:
                        M[:, [row, c]] = M[:, [c, row]] # Swap columns row and c to bring the pivot into position
                        col_perm[row], col_perm[c] = col_perm[c], col_perm[row]

                        if r != row: 
                            M[[row, r]] = M[[r, row]] # swap rows to bring the pivot to the diagonal position 
                        pivot_found = True
                        break
                    # End of inner loop over rows
                if pivot_found:
                    break

        if not pivot_found:
            raise ValueError(f"Matrix is not at full rank! Stuck at row {row}")
        # End of loop over rows

        # --- Eliminate all other 1s in this column ---
        # XOR row 'row' into every other row that has a 1 in column 'row'.
        # This is the GF(2) version of "subtract to eliminate".
        for r in range(k):
            if r != row and M[r][row] == 1:
                M[r] = (M[r] + M[row]) % 2  # XOR the rows

    return M, col_perm

def build_systematic_form(Gbin: np.ndarray):
    #Convert Gbin to systematic form Gs = [I_9 | P].
 
    # The systematic form has a very concrete meaning:
    # - The first 9 columns correspond to the "message qubits"
    # - The last 12 columns correspond to the "parity qubits"
    # - To encode, you just need to set the parity qubits based on
    #   the message qubits using the matrix P
 
    # Returns:
    #     Gs: 9x21 binary matrix in form [I_9 | P]
    #     P:  9x12 binary parity matrix
    #     col_perm: column permutation (maps new -> original indices)

    Gs, col_perm = gaussian_elimination_gf2(Gbin)
    k = Gs.shape[0]  # number of message bits (rows of Gs) AKA 9 
    # Verify it's actually in systematic form: left block should be I_9
    left_block = Gs[:, :k]
    assert np.array_equal(left_block, np.eye(k, dtype=int)), \
        "Gaussian elimination failed to produce systematic form!"
 
    # Extract the parity matrix P (the right block)
    P = Gs[:, k:]
 
    return Gs, P, col_perm


#Row-reduce a binary matrix to systematic form [I | P] using Gaussian elimination over GF(2). 
# In GF(2), the only operations are:
    # - Swap two rows
    # - XOR one row into another (this is "add" in GF(2))
 
    #We also allow column permutations to move pivots into position.
    #We track these permutations so we know which physical qubit corresponds to which column.
 
    #The goal: rearrange G into [I_k | P] where I_k is the k×k identity matrix. The first k columns become 
    # "message" positions and the remaining n-k columns become "parity" positions.
 
    #Inputs:
    #    G: k×n binary matrix (numpy array with entries 0 or 1)
    #Returns:
    #    Gs: k×n matrix in systematic form [I_k | P]
    #    col_perm: list mapping new column index -> original column index

# Step 4: Compute parity-check matrix H

#Build the parity-check matrix H = [P^T | I_12].
 
    #H is a 12x21 binary matrix. Each of its 12 rows defines one Z-type stabilizer for the quantum code. 
    # The relationship H * Gs^T = 0 (mod 2) guarantees that codewords always have zero syndrome.
 
    #The structure [P^T | I_12] means:
    #- The left 9 columns (P^T) connect parity checks to message qubits
    #- The right 12 columns (I_12) each link to one parity qubit
 
    #This directly tells us the stabilizer circuit:
    #- Row r of H has 1s in certain columns
    #- Those columns are the qubits that participate in stabilizer r
    #- The stabilizer is a product of Z operators on those qubits
 
    #Inputs:
    #    P: 9x12 binary parity matrix
     #Returns:
    #    12x21 binary matrix H

     #Reference: Paper equation (8) and Figure 1

def build_H(P: np.ndarray) -> np.ndarray:
    n_parity = P.shape[1]  # number of parity qubits (columns of P) AKA 12
    # P^T is 12x9, I_12 is 12x12, concatenate horizontally 
    H = np.hstack((P.T, np.eye(n_parity, dtype=int)))
    return H

#Verify the fundamental relationship H * Gs^T = 0 (mod 2).
 
   # This MUST hold. It means every codeword has zero syndrome, which is the defining property of a parity-check matrix.
    # If this fails, something went wrong in the construction.
 
    # Inputs:
    #     H: 12x21 parity-check matrix
    #     Gs: 9x21 systematic generator matrix

    # Returns:
    #     True if the relationship holds

def verify_H(H: np.ndarray, Gs: np.ndarray) -> bool:
    product = (H @ Gs.T) % 2
    is_zero = np.all(product == 0)

    if not is_zero:
        print("ERROR: H * Gs^T != 0 (mod 2)")
        print(product)

    return is_zero


# Step 5: Verify minimum distance = 6

    # Find the minimum Hamming distance by brute force.
 
    # The minimum distance is the smallest Hamming weight (number of 1s) among all nonzero codewords. 
    # We enumerate all 2^9 - 1 = 511 nonzero messages, encode each one, and track the minimum weight.
 
    # This is feasible because the code is small. For larger codes, you'd need algebraic methods.
 
    # The result should be 6, confirming the code is [21, 9, 6].
    # This means:
    # - It can DETECT up to 5 bit errors
    # - It can CORRECT up to 2 bit errors (floor((6-1)/2) = 2)
 
    # Inputs:
    #     Gs: 9x21 systematic generator matrix
    # Returns:
    #     The minimum distance (should be 6)

# Reference: Paper Section 3.3

def compute_minimum_distance(Gs: np.ndarray) -> int:
    k = Gs.shape[0]  # number of message bits (rows of Gs) AKA 9
    min_weight = float('inf')
    min_codeword = None

    for msg_int in range(1, 2**k):  # Iterate over all 2^k - 1 nonzero messages
        # Convert the integer to a binary message vector
        message = np.array(
            [(msg_int >> bit) & 1 for bit in range(k)],
            dtype=int
        )

        # Encode: codeword = message * Gs (mod 2)
        codeword = (message @ Gs) % 2
        weight = int(np.sum(codeword)) # Hamming weight = number of 1s in the codeword

        if weight < min_weight:
            min_weight = weight
            min_codeword = codeword

    return min_weight

# Step 6: Build complete pipeline 

#Build the complete [21, 9, 6] binary code from scratch.
 #This runs the full pipeline and returns all the matrices you need for the quantum circuit.
 
    #Should return:
        #dict with keys:
        #    'Gsym': 3x7 GF(8) generator
        #    'Gbin': 9x21 binary generator
        #    'Gs':   9x21 systematic generator [I9 | P]
        #    'P':    9x12 parity matrix
        #    'H':    12x21 parity-check matrix
        #    'col_perm': column permutation from Gaussian elimination
        #    'min_distance': should be 6

def build_code():

    print("Step 1: Building Gsym (3x7 over GF(8))...")
    Gsym = build_Gsym()
    print(f"  Gsym =\n{Gsym}\n")

    print("Step 2: Binary-expanding to Gbin (9x21 over GF(2))...")
    Gbin = build_Gbin(Gsym)
    print(f"  Gbin shape: {Gbin.shape}")
    print(f"  Gbin has {np.sum(Gbin)} nonzero entries\n")

    print("Step 3: Gaussian elimination to systematic form...")
    Gs, P, col_perm = build_systematic_form(Gbin)
    print(f"  Gs = [I9 | P], P shape: {P.shape}")
    print(f"  Column permutation: {col_perm}\n")

    print("Step 4: Building parity-check matrix H...")
    H = build_H(P)
    print(f"  H shape: {H.shape}")
    valid = verify_H(H, Gs)
    print(f"  H * Gs^T = 0 (mod 2): {valid}\n")

    print("Step 5: Computing minimum distance (checking all 511 codewords)...")
    d = compute_minimum_distance(Gs)
    print(f"  Minimum distance = {d}")
    print(f"  Code parameters: [n=21, k=9, d={d}]")
    print(f"  Quantum parameters: [[21, 9, dX={d}, dZ=1]]")
    print(f"  Can correct up to t = {(d-1)//2} bit errors\n")

    # Cross-check P against equation (16) from the paper to ensure consistency.
    P_paper = np.array([
        [1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0],
        [0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1],
        [1, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1],
        [1, 0, 1, 1, 0, 1, 1, 0, 0, 0, 0, 1],
        [1, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0],
        [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1],
        [1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 1],
        [1, 0, 1, 1, 1, 1, 0, 1, 0, 1, 1, 1],
        [1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 1],
    ], dtype=int)

    # Note: This P might differ from the paper's P because Gaussian elimination can produce different (but equally valid) systematic
    # forms depending on the pivot order and column permutations. Both are correct as long as they generate the same code.

    if np.array_equal(P, P_paper):
        print("P matches equation (16) exactly!")
    else:
        print("P differs from equation (16) -- this is OK if the code")
        print("parameters (n=21, k=9, d=6) are correct. Different pivot")
        print("choices in Gaussian elimination can produce different but")
        print("equally valid systematic forms.")
 
    return {
        'Gsym': Gsym,
        'Gbin': Gbin,
        'Gs': Gs,
        'P': P,
        'H': H,
        'col_perm': col_perm,
        'min_distance': d,
    }

if __name__ == "__main__":
    result = build_code()

    print("\n" + "="*60)
    print("FINAL PARITY MATRIX P (9x12):")
    print("="*60)
    print(result['P'])
 
    print("\n" + "="*60)
    print("FINAL PARITY-CHECK MATRIX H (12x21):")
    print("="*60)
    print(result['H'])
 
