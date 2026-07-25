# Tests for the Reed-Solomon code construction.
 
# These tests verify every step of the pipeline from Gsym through to the minimum distance check. 
# Each test references a specific equation or claim from the paper --> will label as much as I can hehe


import itertools
import pytest
import numpy as np
from src.gf8 import power
from src.rs_code import (
    build_Gsym,
    gf8_element_to_binary_matrix,
    build_Gbin,
    build_systematic_form,
    build_H,
    verify_H,
    compute_minimum_distance,

)

# Tests for the symbol generator matrix (equation 6)
class TestGsym:

    def test_Gsym_shape(self): # Gsym should be 3 rows (ks=3) by 7 columns (ns=7)
        Gsym = build_Gsym()
        assert Gsym.shape == (3,7)

    def test_Gsym_row0_all_ones(self): # Row 0 is alpha^(0*j) = 1 for all j
        Gsym = build_Gsym()
        np.testing.assert_array_equal(Gsym[0],[1, 1, 1, 1, 1, 1, 1])

    def test_Gsym_row1_is_evaluation_points(self): # Row 1 is alpha^j = (1, 2, 4, 3, 6, 7, 5) -- the evaluation points
        Gsym = build_Gsym()
        np.testing.assert_array_equal(Gsym[1],[1, 2, 4, 3, 6, 7, 5])

    def test_Gsym_row2(self): # Row 2 is alpha^(2j) = (1, 4, 6, 5, 2, 3, 7)
        Gsym = build_Gsym()
        expected = [power(2*j) for j in range(7)]
        np.testing.assert_array_equal(Gsym[2],expected)

    def test_Gsym_matches_paper(self): # full verification against equation (6)
        Gsym = build_Gsym()
        expected = np.array([
            [1, 1, 1, 1, 1, 1, 1],
            [1, 2, 4, 3, 6, 7, 5],
            [1, 4, 6, 5, 2, 3, 7],
        ])
        np.testing.assert_array_equal(Gsym, expected)
    
    def test_Gsym_values(self): # All values should be valid powers of alpha in GF(8)
        Gsym = build_Gsym()
        valid_values = {0, 1, 2, 3, 4, 5, 6, 7}
        for i in range(Gsym.shape[0]):
            for j in range(Gsym.shape[1]):
                assert Gsym[i, j] in valid_values

    def test_Gsym_nonzero(self): # All rows of Gsym should have at least one nonzero element
        Gsym = build_Gsym()
        for i in range(Gsym.shape[0]):
            assert np.any(Gsym[i] != 0)

    def test_Gsym_no_duplicate_rows(self): # All rows of Gsym should be unique
        Gsym = build_Gsym()
        rows = [tuple(Gsym[i]) for i in range(Gsym.shape[0])]
        assert len(rows) == len(set(rows))

    def test_Gsym_no_duplicate_columns(self): # All columns of Gsym should be unique
        Gsym = build_Gsym()
        cols = [tuple(Gsym[:, j]) for j in range(Gsym.shape[1])]
        assert len(cols) == len(set(cols))


# Tests for the GF(8) -> GF(2) binary expansion

class TestBinaryExpansion:

    def test_identity_element(self): # Multiplying by 1 should give the 3x3 identity matrix
        M = gf8_element_to_binary_matrix(1)
        np.testing.assert_array_equal(M, np.eye(3, dtype=int))

    def test_zero_element(self): # The zero element should map to the 3x3 zero matrix
        M = gf8_element_to_binary_matrix(0)
        np.testing.assert_array_equal(M, np.zeros((3, 3), dtype=int))

    def test_binary_matrix_shape(self): # every binary matrix should be 3x3
        for a in range(8):
            M = gf8_element_to_binary_matrix(a)
            assert M.shape == (3, 3)

    def test_Gbin_shape(self): # Gbin should be 9x21 (3 symbol rows * 3 bits, 7 symbol cols * 3 bits)
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        assert Gbin.shape == (9, 21)

    def test_Gbin_is_binary(self): # All entries should be 0 or 1
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        assert np.all((Gbin == 0) | (Gbin == 1)) 

    def test_Gbin_rank(self): # Gbin should have full rank 9 (k=9 independent rows)
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        # Compute rank over GF(2) by row reduction
        M = Gbin.copy()
        rank = 0
        rows, cols = M.shape
        for col in range(cols): # iterate over each column to find a pivot for row reduction
            pivot = None
            for row in range(rank, rows): # search for a pivot in the current column starting from the current rank row
                if M[row, col] == 1:
                    pivot = row
                    break
            if pivot is None:
                continue
            M[[rank, pivot]] = M[[pivot, rank]]
            for row in range(rows): # eliminate the current column entry in all other rows
                if row != rank and M[row, col] == 1:
                    M[row] = (M[row] + M[rank]) % 2
            rank += 1
        assert rank == 9 # Gbin should have full rank 9

# Tests for Gaussian elimination and systematic form
class TestSystematicForm:

    def test_systematic_form_left_block_is_identity(self): # Gs[:, :9] should be I_9
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        np.testing.assert_array_equal(Gs[:, :9], np.eye(9, dtype=int)) # Left block should be the 9x9 identity matrix

    def test_systematic_form_right_block_is_P(self): # Gs[:, 9:] should equal P
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        np.testing.assert_array_equal(Gs[:, 9:], P) # Right block should equal P
 
    def test_P_shape(self): # P should be 9x12 (k=9 rows, n-k=12 columns) as expected for the systematic form
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        _, P, _ = build_systematic_form(Gbin)
        assert P.shape == (9, 12)
 
    def test_P_is_binary(self): # All entries of P should be 0 or 1, ensuring it's a valid binary matrix
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        _, P, _ = build_systematic_form(Gbin)
        assert np.all((P == 0) | (P == 1))

    def test_Gs_generates_same_code(self): # Gs and Gbin should generate the same set of codewords.
        # The column permutation just reorders bits within each codeword.
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, _, col_perm = build_systematic_form(Gbin) # Get the systematic form and the column permutation

        # Generate all codewords from both and compare as sets
        codewords_gs = set()
        codewords_gbin = set()

        for msg_int in range(2**9):
            msg = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int) # Convert integer to 9-bit binary message

            cw_gs = tuple((msg @ Gs) % 2) # Compute the codeword using the systematic generator matrix
            codewords_gs.add(cw_gs) # Add the codeword to the set of codewords generated by Gs

            cw_gbin = tuple((msg @ Gbin) % 2) # Compute the codeword using the original binary generator matrix
            # Apply column permutation to match Gs ordering
            cw_gbin_perm = tuple(cw_gbin[col_perm[i]] for i in range(21)) # Permute the codeword columns according to col_perm
            codewords_gbin.add(cw_gbin_perm) # Add the permuted codeword to the set of codewords generated by Gbin

        assert codewords_gs == codewords_gbin # The sets of codewords generated by Gs and Gbin should be identical
    

#Tests for the parity-check matrix H

class TestParityCheckMatrix:

    def test_H_shape(self): # H should be 12x21
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        _, P, _ = build_systematic_form(Gbin)
        H = build_H(P)
        assert H.shape == (12, 21)
 
    def test_H_structure(self): # H should be [P^T | I_12]
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        _, P, _ = build_systematic_form(Gbin)
        H = build_H(P)
 
        # Left block should be P^T
        np.testing.assert_array_equal(H[:, :9], P.T)
        # Right block should be I_12
        np.testing.assert_array_equal(H[:, 9:], np.eye(12, dtype=int)) # Right block should be the 12x12 identity matrix
 
    def test_H_times_Gs_transpose_is_zero(self): # The fundamental property: H * Gs^T = 0 mod 2
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        H = build_H(P)
        assert verify_H(H, Gs)
 
    def test_H_is_binary(self): # All entries should be 0 or 1
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        _, P, _ = build_systematic_form(Gbin)
        H = build_H(P)
        assert np.all((H == 0) | (H == 1))

    def test_syndrome_of_codeword_is_zero(self): # every codeword should produce a codeword of 0!!
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        H = build_H(P)

        #test with 20 random messages
        rng = np.random.default_rng(42)
        for _ in range(20):
            msg = rng.integers(0, 2, size=9)
            codeword = (msg @ Gs) % 2
            syndrome = (H @ codeword) % 2 # Compute the syndrome for the codeword
            assert np.all(syndrome == 0), f"Nonzero syndrome for message {msg}" # The syndrome should be all zeros for a valid codeword

    def test_syndrome_of_single_error_is_nonzero(self): # A single bit flip should produce a nonzero syndrome
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        H = build_H(P)
 
        # Encode the zero message
        codeword = np.zeros(21, dtype=int)
 
        for i in range(21):
            error = codeword.copy()
            error[i] ^= 1  # flip bit i
            syndrome = (H @ error) % 2 # Compute the syndrome for the codeword with a single error
            assert np.any(syndrome != 0), f"Zero syndrome for error at bit {i}"
    
    def test_H_correctable_errors(self): # H should detect up to t=2 errors
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        H = build_H(P)

        t = 2 # Number of correctable errors
        # Test all combinations of up to t errors
        for num_errors in range(1, t + 1):
            for error_positions in itertools.combinations(range(21), num_errors):
                error = np.zeros(21, dtype=int)
                for pos in error_positions:
                    error[pos] = 1
                syndrome = (H @ error) % 2 # Compute the syndrome for the error pattern
                assert np.any(syndrome != 0), f"Zero syndrome for error positions {error_positions}" # The syndrome should be nonzero for detectable errors

    def test_correctable_errors_have_unique_syndromes(self): # Syndromes for all correctable errors should be unique
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
        H = build_H(P)

        syndromes = set()
        for num_errors in range(1, 3):  # weight 1 and 2
            for error_positions in itertools.combinations(range(21), num_errors): # Generate all error patterns of the given weight
                error = np.zeros(21, dtype=int)
                for pos in error_positions:
                    error[pos] = 1
                syndrome = tuple((H @ error) % 2) # Convert the syndrome to a tuple for checking uniqueness
                assert syndrome not in syndromes, f"Duplicate syndrome for {error_positions}" 
                syndromes.add(syndrome)

# Tests for the minimum distance computation

class TestMinimumDistance:

    def test_minimum_distance_is_6(self): 
        # The paper claims d=6 for the binary-expanded RS code. 
        #Section 3.3: 'A brute-force minimum-weight search over all 2^9 - 1 nonzero codewords gives a binary minimum distance of 6
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, _, _ = build_systematic_form(Gbin)
        d = compute_minimum_distance(Gs)
        assert d == 6
    
    def test_code_parameters(self): # verify [n, k, d] = [21, 9, 6]
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, P, _ = build_systematic_form(Gbin)
 
        n = Gs.shape[1] # 21
        k = Gs.shape[0] # 9
        d = compute_minimum_distance(Gs) # 6
 
        assert n == 21, f"n should be 21, got {n}"
        assert k == 9, f"k should be 9, got {k}"
        assert d == 6, f"d should be 6, got {d}"
 
    def test_correctable_errors(self): # t = floor((d-1)/2) = 2: should correct any 2 errors
        Gsym = build_Gsym()
        Gbin = build_Gbin(Gsym)
        Gs, _, _ = build_systematic_form(Gbin)
        d = compute_minimum_distance(Gs)
        t = (d - 1) // 2 # Compute the number of correctable errors
        assert t == 2 # The code should be able to correct any 2 errors
    

if __name__ == "__main__":
    pytest.main([__file__, "-v"])



