
# I AM PUTTING MY NOTES FOR THE CODE ON OUR DOC BECAUSE I HAVE A LOT :))

#FINALLY Clifford-Only Quantum Reed-Solomon Code & Tornado Concatenation
#Reproducing the circuit and error model from arXiv:2607.13105
 
#Code parameters:
#  - RS code:       [[21, 9, dX=6,  dZ=1]]
#  - Tornado code:  [[63, 9, dX=18, dZ=1]]
#  - Repetition:    [[3,  1, dX=3,  dZ=1]]
 
#Error model (code-capacity / single-shot memory):
#  1. Prepare logical |0_L> via CNOT encoder
#  2. Each data qubit hit by independent X with probability p
#  3. Noiseless syndrome extraction
#  4. Decode and check logical observables

import numpy as np
import time
import sys

from src.gf8 import (
    gf8_add, gf8_multiply, power as gf8_power, build_power_table, 
    POWER_TABLE, PRIMITIVE_POLY,
)

from src.rs_code import (
    build_Gsym, build_Gbin, build_systematic_form, build_H, verify_H, 
    compute_minimum_distance, verify_stabilizers_commute, build_code,
)

from src.decoder import (
    syndrome as compute_syndrome, generate_syndrome_table, decode as decode_rs,
    majority_vote, inner_decoder as inner_decode, tornado_decode,
)

from src.tornado_circuit import expand_bits, apply_noise

# ENCODER --> EQUATION 10 on paper

def rs_encode (message_9: np.ndarray, P: np.ndarray) -> np.ndarray: # Classical-equivalent RS encoder.
    parity_12 = (message_9 @ P) % 2 # In the quantum circuit this is CNOT(message_i → parity_{9+j}) for each P[i][j]==1.
    # Classical equivalent: codeword = [message | message @ P mod 2].
    return np.concatenate([message_9, parity_12])

def rs_syndrome_extract(codeword_21: np.ndarray, H: np.ndarray) -> np.ndarray: # Noiseless syndrome extraction: syndrome = H @ codeword mod 2.
    return (H @ codeword_21) % 2

def encode_repetition(codeword_21: np.ndarray) -> np.ndarray: # Inner encoder: replicate each of 21 RS bits 3 times → 63 physical qubits.
    return np.repeat(codeword_21, 3)

def apply_x_errors(bits: np.ndarray, p: float, rng: np.random.Generator = None) -> np.ndarray: # Apply independent X errors with probability p (vectorized).
    if rng is None:
        rng = np.random.default_rng()
    flips = rng.random(len(bits)) < p
    return (bits + flips.astype(int)) % 2

# MONTE CARLO SIMULATION (Table 1)

def mc_repetition_exact(p: float) -> float: # Exact logical error rate for [[3,1,3]] repetition code (paper eq. 14).
    return 3 * p**2 - 2 * p**3

def mc_repetition(p:float, n_shots: int, rng: np.random.Generator) -> float: # Monte Carlo logical error rate for [[3, 1, 3]] repetition code.
    failures = 0 
    for _ in range(n_shots):
        block = np.zeros(3, dtype = int)
        noisy = apply_x_errors(block, p, rng)
        if majority_vote(noisy) != 0:
            failures += 1
    return failures/ n_shots

def mc_reed_solomon(p: float, n_shots: int, H: np.ndarray, lookup: dict, P: np.ndarray,
                    rng: np.random.Generator ) -> float: # Monte Carlo logical error rate for [[21, 9, 6]] RS code.
    failures = 0 
    message_0 = np.zeros(9, dtype=int)
    codeword = rs_encode(message_0, P)

    for _ in range(n_shots):
        noisy = apply_x_errors(codeword.copy(), p, rng)
        corrected = decode_rs(noisy, H, lookup)
        if corrected is None or not np.array_equal(corrected[:9], message_0):
            failures += 1
    return failures / n_shots

def mc_tornado(p: float, n_shots: int, H: np.ndarray, lookup: dict,
               P: np.ndarray, rng: np.random.Generator) -> float: # Monte Carlo logical error rate for [[63, 9, 18]] Tornado code.
    failures = 0 
    message_0 = np.zeros(9, dtype=int)
    codeword_21 = rs_encode(message_0, P)
    codeword_63 = encode_repetition(codeword_21)

    for _ in range(n_shots):
        noisy_63 = apply_x_errors(codeword_63.copy(), p, rng)
        decoded = tornado_decode(noisy_63, H, lookup)
        if decoded is None or not np.array_equal(decoded, message_0):
            failures += 1
    return failures / n_shots

# TESTS

def run_tests(code_data: dict, lookup: dict): # Run all verification tests. Returns True if all pass.

    from itertools import combinations

    H = code_data['H']
    Gs = code_data['Gs']
    P = code_data['P']
    all_passed = True

    print("=" * 70)
    print("  VERIFICATION TESTS")
    print("=" * 70)

    # test 1: GF(8) power table 
    expected_powers = [1, 2, 4, 3, 6, 7, 5]
    t1 = POWER_TABLE == expected_powers
    print(f"\n[TEST 1] GF(8) power table:  {'PASS' if t1 else 'FAIL'}")
    print(f"  Got:      {POWER_TABLE}")
    print(f"  Expected: {expected_powers}")
    all_passed &= t1

    #test 2: GF(8) arithmetic 
    t2a = gf8_add(5, 3) == 6 
    t2b = gf8_add(3, 3) == 0
    t2c = gf8_multiply(6, 6) == 2
    t2d = gf8_power(7) == 1
    t2 = t2a and t2b and t2c and t2d
    print(f"\n[TEST 2] GF(8) arithmetic:   {'PASS' if t2 else 'FAIL'}")
    print(f"  5 + 3 = {gf8_add(5, 3)} (exp 6), 3 + 3 = {gf8_add(3, 3)} (exp 0), "
          f"6 * 6 = {gf8_multiply(6, 6)} (exp 2), α^7 = {gf8_power(7)} (exp 1)")
    all_passed &= t2

    #test 3: Gsym matches paper eq 6
    Gsym_paper = np.array([
        [1, 1, 1, 1, 1, 1, 1],
        [1, 2, 4, 3, 6, 7, 5],
        [1, 4, 6, 5, 2, 3, 7],
    ])
    t3 = np.array_equal(code_data['Gsym'], Gsym_paper)
    print(f"\n[TEST 3] Gsym matches eq.6:  {'PASS' if t3 else 'FAIL'}")
    all_passed &= t3

    # test 4: code dimensions
    t4a = code_data['Gbin'].shape == (9, 21)
    t4b = Gs.shape == (9, 21)
    t4c = P.shape == (9, 12)
    t4d = H.shape == (12, 21)
    t4 = t4a and t4b and t4c and t4d
    print(f"\n[TEST 4] Matrix dimensions:  {'PASS' if t4 else 'FAIL'}")
    print(f"  Gbin: {code_data['Gbin'].shape}, Gs: {Gs.shape}, P: {P.shape}, H: {H.shape}")
    all_passed &= t4

    # test 5: systematic form
    t5 = np.array_equal(Gs[:, :9], np.eye(9, dtype=int))
    print(f"\n[TEST 5] Gs has [I_9 | P]:   {'PASS' if t5 else 'FAIL'}")
    all_passed &= t5

    #test 6: identity for parity check matrix H 
    t6 = verify_H(H, Gs)
    print(f"\n[TEST 6] H·Gs^T = 0 mod 2:  {'PASS' if t6 else 'FAIL'}")
    all_passed &= t6

    #test 7: minimum distance of 6 
    d = code_data['min_distance']
    t7 = (d == 6)
    print(f"\n[TEST 7] Min distance = 6:   {'PASS' if t7 else 'FAIL'}  (d = {d})")
    print(f"  Code: [n=21, k=9, d={d}]  →  [[21, 9, dX={d}, dZ=1]]")
    print(f"  Corrects t = {(d-1)//2} bit errors")
    all_passed &= t7

    #test 8: confiming stabilizer commutativity
    t8 = verify_stabilizers_commute(H)
    print(f"\n[TEST 8] Stabilizers commute: {'PASS' if t8 else 'FAIL'}")
    print(f"  (All Z-type → trivially commute)")
    all_passed &= t8

    #test 9: syndrome table sizing 
    t9 = (len(lookup) == 1359)
    print(f"\n[TEST 9] Lookup table size:  {'PASS' if t9 else 'FAIL'}  ({len(lookup)} entries)")
    print(f"  Expected: 1359 distinct syndromes")
    all_passed &= t9

    #test 10: encoded |0_L> has zero syndrome
    msg = np.zeros(9, dtype=int)
    cw = rs_encode(msg, P)
    syn = rs_syndrome_extract(cw, H)
    t10 = np.all(syn == 0)
    print(f"\n[TEST 10] |0_L> has zero syndrome: {'PASS' if t10 else 'FAIL'}")
    all_passed &= t10

    #test 11: all codewords has to have zero syndrome uuuhhhh so many testststs :((
    t11 = True
    for msg_int in range(2**9):
        m = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int)
        cw = rs_encode(m, P)
        s = compute_syndrome(cw, H)
        if any(s):
            t11 = False
            break
    print(f"\n[TEST 11] All 512 codewords zero-syndrome: {'PASS' if t11 else 'FAIL'}")
    all_passed &= t11

    #test 12: single error correction
    t12 = True
    cw = rs_encode(np.zeros(9, dtype=int), P)
    for i in range(21):
        err = cw.copy()
        err[i] ^= 1
        corrected = decode_rs(err, H, lookup)
        if corrected is None or not np.array_equal(corrected, cw):
            t12 = False
            break
    print(f"\n[TEST 12] All weight-1 errors corrected: {'PASS' if t12 else 'FAIL'}")
    all_passed &= t12

    #test 13: double-error correction
    t13 = True
    for i, j in combinations(range(21), 2):
        err = cw.copy()
        err[i] ^= 1
        err[j] ^= 1
        corrected = decode_rs(err, H, lookup)
        if corrected is None or not np.array_equal(corrected, cw):
            t13 = False
            break
    print(f"\n[TEST 13] All weight-2 errors corrected: {'PASS' if t13 else 'FAIL'}")
    all_passed &= t13

    #test 14: noise injection rate (nooo noise why does noise exist...)
    rng = np.random.default_rng(42)
    p_test = 0.05
    n_test = 10000
    cw0 = rs_encode(np.zeros(9, dtype=int), P)
    flipped_counts = []
    for _ in range(n_test):
        noisy = apply_x_errors(cw0.copy(), p_test, rng)
        flipped_counts.append(int(np.sum(noisy != cw0)))
    mean_flips = np.mean(flipped_counts)
    expected_flips = 21 * p_test
    t14 = abs(mean_flips - expected_flips) < 0.2
    print(f"\n[TEST 14] Noise injection rate: {'PASS' if t14 else 'FAIL'}")
    print(f"  Mean bit flips at p={p_test}: {mean_flips:.3f} (expected ~{expected_flips:.2f})")
    all_passed &= t14

    # test 15: tornado round-trip with no noise
    cw21 = rs_encode(np.zeros(9, dtype=int), P)
    cw63 = encode_repetition(cw21)
    t15a = len(cw63) == 63
    decoded = tornado_decode(cw63, H, lookup)
    t15b = decoded is not None and np.array_equal(decoded, np.zeros(9, dtype=int))
    t15 = t15a and t15b
    print(f"\n[TEST 15] Tornado round-trip (no noise): {'PASS' if t15 else 'FAIL'}")
    all_passed &= t15

    #test 16: P matches papers eq 16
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
    t16 = np.array_equal(P, P_paper)
    note = "" if t16 else " (different but valid systematic form — OK if d=6)"
    print(f"\n[TEST 16] P matches paper eq.16: {'EXACT MATCH' if t16 else 'DIFFERS'}{note}")

    #test 17: repetition the formula
    p_check = 0.1
    exact = mc_repetition_exact(p_check)
    t17 = abs(exact - 0.028) < 0.001
    print(f"\n[TEST 17] Repetition exact at p=0.1: {'PASS' if t17 else 'FAIL'}")
    print(f"  3p² - 2p³ = {exact:.4f} (expected ~0.028)")
    all_passed &= t17
 
    print("\n" + "=" * 70)
    print(f"  {'ALL TESTS PASSED' if all_passed else 'SOME TESTS FAILED'}")
    print("=" * 70)
 
    return all_passed


# FIGURE 3 and TABLE 1 REPRODUCTION (pg 5-6)


