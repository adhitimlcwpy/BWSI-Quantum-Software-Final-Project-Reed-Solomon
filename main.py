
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
    return (bits + flips.astype(int)) % 2 #  Adds the flips to the original bits modulo 2 (XOR) to execute the bit-flips.

# MONTE CARLO SIMULATION (Table 1)

def mc_repetition_exact(p: float) -> float: # Exact logical error rate for [[3,1,3]] repetition code (paper eq. 14).
    return 3 * p**2 - 2 * p**3

def mc_repetition(p:float, n_shots: int, rng: np.random.Generator) -> float: # Monte Carlo logical error rate for [[3, 1, 3]] repetition code.
    failures = 0 
    for _ in range(n_shots): # Loops through the total number of simulated test shots.
        block = np.zeros(3, dtype = int)
        noisy = apply_x_errors(block, p, rng)
        if majority_vote(noisy) != 0: 
            failures += 1 # Checks if the majority vote decoder yields a non-zero value, logging a failure if true.
    return failures/ n_shots

def mc_reed_solomon(p: float, n_shots: int, H: np.ndarray, lookup: dict, P: np.ndarray,
                    rng: np.random.Generator ) -> float: # Monte Carlo logical error rate for [[21, 9, 6]] RS code.
    failures = 0 
    message_0 = np.zeros(9, dtype=int)
    codeword = rs_encode(message_0, P)

    for _ in range(n_shots):
        noisy = apply_x_errors(codeword.copy(), p, rng) # Applies random channel bit-flip errors onto a duplicate copy of the clean codeword.
        corrected = decode_rs(noisy, H, lookup)
        if corrected is None or not np.array_equal(corrected[:9], message_0):
            failures += 1
    return failures / n_shots

def mc_tornado(p: float, n_shots: int, H: np.ndarray, lookup: dict,
               P: np.ndarray, rng: np.random.Generator) -> float: # Monte Carlo logical error rate for [[63, 9, 18]] Tornado code.
    failures = 0 
    message_0 = np.zeros(9, dtype=int)
    codeword_21 = rs_encode(message_0, P) # Passes the message to the RS encoder to generate a 21-bit block.
    codeword_63 = encode_repetition(codeword_21) # Concatenates the 21 bits through the 3x repetition encoder to build a 63-bit composite block.

    for _ in range(n_shots):
        noisy_63 = apply_x_errors(codeword_63.copy(), p, rng)
        decoded = tornado_decode(noisy_63, H, lookup) # triggers the custom multi-tier Tornado decoding pipeline algorithm.
        if decoded is None or not np.array_equal(decoded, message_0): # Validates if decoding failed or broke the baseline message payload, logging a failure if so.
            failures += 1
    return failures / n_shots # total calculated nested logical error rate.

# TESTS

def run_tests(code_data: dict, lookup: dict): # Run all verification tests. Returns True if all pass.

    from itertools import combinations

    # Unpacks matrices H, Gs, and P from the core initialization dictionary data.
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
    all_passed &= t1 # Compares the globally computed runtime POWER_TABLE array directly with the static baseline.

    #test 2: GF(8) arithmetic 
    t2a = gf8_add(5, 3) == 6 
    t2b = gf8_add(3, 3) == 0
    t2c = gf8_multiply(6, 6) == 2
    t2d = gf8_power(7) == 1
    t2 = t2a and t2b and t2c and t2d # Joins all four primitive sub-tests together using logical and operators.
    print(f"\n[TEST 2] GF(8) arithmetic:   {'PASS' if t2 else 'FAIL'}")
    print(f"  5 + 3 = {gf8_add(5, 3)} (exp 6), 3 + 3 = {gf8_add(3, 3)} (exp 0), "
          f"6 * 6 = {gf8_multiply(6, 6)} (exp 2), α^7 = {gf8_power(7)} (exp 1)")
    all_passed &= t2 # Integrates the outcome into the tracking flag.

    #test 3: Gsym matches paper eq 6
    Gsym_paper = np.array([
        [1, 1, 1, 1, 1, 1, 1],
        [1, 2, 4, 3, 6, 7, 5],
        [1, 4, 6, 5, 2, 3, 7],
    ]) # Hardcodes the expected 3 × 7 RS generator matrix structure from the paper's equation 6.
    t3 = np.array_equal(code_data['Gsym'], Gsym_paper)
    print(f"\n[TEST 3] Gsym matches eq.6:  {'PASS' if t3 else 'FAIL'}")
    all_passed &= t3 # Evaluates whether the generated matrix Gsym matches the baseline matrix exactly.

    # test 4: code dimensions
    t4a = code_data['Gbin'].shape == (9, 21)
    t4b = Gs.shape == (9, 21)
    t4c = P.shape == (9, 12)
    t4d = H.shape == (12, 21)
    t4 = t4a and t4b and t4c and t4d # Combines all structural array dimension checks together.
    print(f"\n[TEST 4] Matrix dimensions:  {'PASS' if t4 else 'FAIL'}") # 
    print(f"  Gbin: {code_data['Gbin'].shape}, Gs: {Gs.shape}, P: {P.shape}, H: {H.shape}")
    all_passed &= t4 # Formats and prints matrix shape status information.

    # test 5: systematic form
    t5 = np.array_equal(Gs[:, :9], np.eye(9, dtype=int))
    print(f"\n[TEST 5] Gs has [I_9 | P]:   {'PASS' if t5 else 'FAIL'}") # Slices the first 9 columns of systematic matrix (G_{s}) 
    # and verifies that they form a perfect 9 × 9 Identity block (np.eye).
    all_passed &= t5

    #test 6: identity for parity check matrix H 
    t6 = verify_H(H, Gs) 
    print(f"\n[TEST 6] H·Gs^T = 0 mod 2:  {'PASS' if t6 else 'FAIL'}") # Combines the verification evaluation status into the tracking variable.

    all_passed &= t6

    #test 7: minimum distance of 6 
    d = code_data['min_distance']
    t7 = (d == 6)
    print(f"\n[TEST 7] Min distance = 6:   {'PASS' if t7 else 'FAIL'}  (d = {d})")
    print(f"  Code: [n=21, k=9, d={d}]  →  [[21, 9, dX={d}, dZ=1]]") 
    print(f"  Corrects t = {(d-1)//2} bit errors")
    all_passed &= t7 # Validates if the code's computed minimum distance parameter equals 6.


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
    syn = rs_syndrome_extract(cw, H) # Extracts the error syndrome vector from the generated codeword.
    t10 = np.all(syn == 0)
    print(f"\n[TEST 10] |0_L> has zero syndrome: {'PASS' if t10 else 'FAIL'}")
    all_passed &= t10

    #test 11: all codewords has to have zero syndrome uuuhhhh so many testststs :((
    t11 = True # Validates that all 512 possible valid codewords possess a zero-syndrome signature. pre-allocates a local check variable t11 = True.
    for msg_int in range(2**9): # Iterates across all integers from 0 to 511 (2⁹).
        m = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int) # Decodes each loop index value into a 9-bit binary message array.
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
        err[i] ^= 1 # Injects a single bit-flip error at index i via an XOR bitwise operation (^= 1).
        corrected = decode_rs(err, H, lookup)
        if corrected is None or not np.array_equal(corrected, cw): # Breaks the evaluation if decoding fails or fails to recover the exact clean codeword.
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
    t14 = abs(mean_flips - expected_flips) < 0.2 # Verifies that the absolute delta between the empirical mean and the mathematical expected mean is safely below a 0.2 tolerance ceiling.
    print(f"\n[TEST 14] Noise injection rate: {'PASS' if t14 else 'FAIL'}")
    print(f"  Mean bit flips at p={p_test}: {mean_flips:.3f} (expected ~{expected_flips:.2f})") # Prints out the explicit empirical mean vs. expected mean values for console verification.

    all_passed &= t14

    # test 15: tornado round-trip with no noise
    cw21 = rs_encode(np.zeros(9, dtype=int), P)
    cw63 = encode_repetition(cw21)
    t15a = len(cw63) == 63
    decoded = tornado_decode(cw63, H, lookup)
    t15b = decoded is not None and np.array_equal(decoded, np.zeros(9, dtype=int)) # Joins the length validation and value validation parameters using a logical AND statement.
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
    ], dtype=int) # Prints the formal matrix comparison results to the terminal window.
    t16 = np.array_equal(P, P_paper)
    note = "" if t16 else " (different but valid systematic form — OK if d=6)"
    print(f"\n[TEST 16] P matches paper eq.16: {'EXACT MATCH' if t16 else 'DIFFERS'}{note}")

    #test 17: repetition the formula
    p_check = 0.1
    exact = mc_repetition_exact(p_check) # Validates if the absolute difference between the returned result and the known value (0.028) is less than 0.001.
    t17 = abs(exact - 0.028) < 0.001
    print(f"\n[TEST 17] Repetition exact at p=0.1: {'PASS' if t17 else 'FAIL'}")
    print(f"  3p² - 2p³ = {exact:.4f} (expected ~0.028)")
    all_passed &= t17
 
    print("\n" + "=" * 70)
    print(f"  {'ALL TESTS PASSED' if all_passed else 'SOME TESTS FAILED'}")
    print("=" * 70)
 
    return all_passed


# FIGURE 3 and TABLE 1 REPRODUCTION (pg 5-6)

def poisson_error_bar(n_failures: int, n_shots: int) -> float: # 1(sigma) Poisson error bar on the logical error rate equation described by paper 
    p_L = n_failures / n_shots
    if n_failures == 0:
        return 0.0
    return np.sqrt(p_L * (1.0 - p_L)/ n_shots)

def mc_reed_solomon_with_counts(p, n_shots, H, lookup, P, rng): # MC for RS code, returning (failures, n_shots) for error bar computation.
    failures = 0
    message_0 = np.zeros(9, dtype=int)
    codeword = rs_encode(message_0, P)
    for _ in range(n_shots):
        noisy = apply_x_errors(codeword.copy(), p, rng)
        corrected = decode_rs(noisy, H, lookup)
        if corrected is None or not np.array_equal(corrected[:9], message_0):
            failures += 1 
    return failures, n_shots

def mc_tornado_with_counts(p, n_shots, H, lookup, P, rng): # MC for Tornado code, returning (failures, n_shots) for error bar computation.
    failures = 0 
    message_0 = np.zeros(9, dtype=int)
    codeword_21 = rs_encode(message_0, P)
    codeword_63 = encode_repetition(codeword_21)
    for _ in range(n_shots):
        noisy_63 = apply_x_errors(codeword_63.copy(), p, rng)
        decoded = tornado_decode(noisy_63, H, lookup)
        if decoded is None or not np.array_equal(decoded, message_0):
            failures += 1
    return failures, n_shots

def find_crossover(p_values, rs_rates, rep_rates): # Find the RS-vs-repetition crossover point (paper: p ≈ 0.013).
    #  Linear interpolation on log-log scale where RS and repetition curves cross.
    for i in range(len(p_values) - 1):
        if rs_rates[i] > 0 and rs_rates[i+1] > 0:
            diff_i = rs_rates[i] - rep_rates[i]
            diff_j = rs_rates[i+1] - rep_rates[i+1]
            if diff_i * diff_j < 0:  # sign change = crossing
                # Linear interpolation
                t = abs(diff_i) / (abs(diff_i) + abs(diff_j))
                p_cross = p_values[i] * (1 - t) + p_values[i+1] * t
                return p_cross
    return None

def fit_slope (p_values, rates, p_lo, p_hi): # Least-squares fit of log(p_L) = a * log(p) + b over [p_lo, p_hi] --> complicated ahh
    #  returns the slope (paper: should be ~6.3 for Tornado over [0.03, 0.06]).
    mask = [(p_lo <= p <= p_hi and r > 0) for p, r in zip(p_values, rates)]
    ps = np.array([p_values[i] for i in range(len(mask)) if mask[i]])
    rs = np.array([rates[i] for i in range(len(mask)) if mask[i]])
    if len(ps) < 2:
        return None, None
    log_p = np.log10(ps)
    log_r = np.log10(rs)
    # Least-squares: log_r = slope * log_p + intercept
    A = np.vstack([log_p, np.ones_like(log_p)]).T
    result = np.linalg.lstsq(A, log_r, rcond=None)
    slope, intercept = result[0]
    return slope, intercept # slope intercept type hehe

# FULL SIMULATION FINALLLYYYYYYYY OMMGGGGG

#Run Monte Carlo for all three codes and reproduce Figure 3, Table 1, Table 2.
 
#    Follows the paper's methodology:
#      - p values: logspaced from 10^-3 to 10^-1 PLUS exact Table 1 values
#      - Repetition: exact formula 3p^2 - 2p^3 (paper §5)
#      - RS and Tornado: Monte Carlo with 1σ Poisson error bars (paper Fig. 3)
#      - Slope fit over p belongs to [0.03, 0.06] to verify exponent (paper 6)
#      - Crossover point RS vs repetition (paper §5: p ≈ 0.013)


def run_full_simulation(code_data: dict, lookup: dict, n_shots: int = 100_000, seed: int = 2000):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    H = code_data['H']
    P = code_data['P']
    rng = np.random.default_rng(seed) # Instantiates a random number generator seeded with the specified simulation seed to ensure reproducible runs.

    # p values ->> 15 logspaced points cause the paper said 10-15 points plus the 
    # exact values in table uno so we dont report the nearest neighbors but like the actual exact points
    p_logspace = np.logspace(-3, -1, 15)
    p_table1 = np.array([0.036, 0.06, 0.1])
    p_all = np.unique(np.sort(np.concatenate([p_logspace, p_table1])))

# pre allocates emptyinf tracking lists 
    rep_rates = []
    rs_rates = []
    tor_rates = []
    rs_error_bars = []
    tor_error_bars = []
    rs_failures = []
    tor_failures = []

    print("\n" + "=" * 70)
    print("  MONTE CARLO SIMULATION  (Paper §5 methodology)")
    print(f"  Shots per point: {n_shots:,}")
    print(f"  p range: [{p_all[0]:.1e}, {p_all[-1]:.1e}], {len(p_all)} points")
    print("=" * 70)
    print(f"  {'p':>10s}  {'Repetition':>12s}  {'RS [[21,9,6]]':>14s}  {'±1σ':>8s}"
          f"  {'Tornado':>14s}  {'±1σ':>8s}")
    print("-" * 76)

    for p in p_all:
        t0 = time.time()

        # repetition formula paper uses directly not the monte carlo
        r_rep = mc_repetition_exact(p)

        #rs: monte carlo
        rs_fail, rs_n = mc_reed_solomon_with_counts(p, n_shots, H, lookup, P, rng)
        r_rs = rs_fail / rs_n
        rs_err = poisson_error_bar(rs_fail, rs_n)
 
        # tornado: monte carlo
        tor_fail, tor_n = mc_tornado_with_counts(p, n_shots, H, lookup, P, rng)
        r_tor = tor_fail / tor_n
        tor_err = poisson_error_bar(tor_fail, tor_n)

        #nicknames
        rep_rates.append(r_rep)
        rs_rates.append(r_rs)
        tor_rates.append(r_tor)
        rs_error_bars.append(rs_err)
        tor_error_bars.append(tor_err)
        rs_failures.append(rs_fail)
        tor_failures.append(tor_fail)

        dt = time.time() - t0  # Formats the Tornado failure rate string output, defaulting to an inverse-shot layout format if zero errors were recorded.
        rs_str = f"{r_rs:14.6e}" if r_rs > 0 else f"{'< '+str(1/n_shots):>14s}"
        tor_str = f"{r_tor:14.6e}" if r_tor > 0 else f"{'< '+str(1/n_shots):>14s}"
        print(f"  {p:10.6f}  {r_rep:12.6e}  {rs_str}  {rs_err:8.1e}"
              f"  {tor_str}  {tor_err:8.1e}  ({dt:.1f}s)")

    p_all = list(p_all)

# TABLE 1 PLOTTING using the p values in the paper

    print("\n" + "=" * 70)
    print("  TABLE 1: Logical error rate at three physical error rates")
    print("  (Paper Table 1, Monte Carlo estimates)")
    print("=" * 70)
    print(f"  {'':>28s}  {'p=0.036':>12s}  {'p=0.06':>12s}  {'p=0.1':>12s}")
    print("-" * 70)
  
    for target_p in [0.036, 0.06, 0.1]: # Loops through target probability values to find their closest matching index positions in p_all.
        idx = p_all.index(target_p) if target_p in p_all else \
              int(np.argmin([abs(p - target_p) for p in p_all]))
 
    # Collect values at Table 1 p-values
    t1_indices = {}
    for target_p in [0.036, 0.06, 0.1]:
        if target_p in p_all:
            t1_indices[target_p] = p_all.index(target_p)
        else:
            t1_indices[target_p] = int(np.argmin([abs(p - target_p) for p in p_all]))
 # extracts specfic index mapping 
    i036 = t1_indices[0.036]
    i06 = t1_indices[0.06]
    i1 = t1_indices[0.1]
 
    print(f"  Repetition [[3,1,3]]       {rep_rates[i036]:12.2e}  {rep_rates[i06]:12.2e}  {rep_rates[i1]:12.2e}")
    print(f"  Reed-Solomon [[21,9,6]]    {rs_rates[i036]:12.2e}  {rs_rates[i06]:12.2e}  {rs_rates[i1]:12.2e}")
    print(f"  Tornado [[63,9,18]]        {tor_rates[i036]:12.2e}  {tor_rates[i06]:12.2e}  {tor_rates[i1]:12.2e}")
    print()
 
    for label, num, denom_label in [
        ("gain vs repetition", [rep_rates[i] for i in [i036, i06, i1]], "Tornado"),
        ("gain vs RS",         [rs_rates[i] for i in [i036, i06, i1]], "Tornado"),
    ]:
        gains = [] 
        for j, idx in enumerate([i036, i06, i1]): # Grabs the corresponding comparison baseline rate (repetition or Reed-Solomon) depending on the active iteration loop label.
            t = tor_rates[idx]
            n = [rep_rates, rs_rates][0 if "rep" in label else 1][idx]
            gains.append(f"{n/t:12.0f}×" if t > 0 else f"{'∞':>12s}")
        print(f"  {label:<28s}  {'  '.join(gains)}")
 
    # Paper EXPECTED values for comparison
    print("\n  Paper expected values:")
    print(f"  {'':>28s}  {'p=0.036':>12s}  {'p=0.06':>12s}  {'p=0.1':>12s}")
    print(f"  Repetition (paper)         {'3.8e-03':>12s}  {'1.0e-02':>12s}  {'2.8e-02':>12s}")
    print(f"  Reed-Solomon (paper)       {'1.1e-02':>12s}  {'4.8e-02':>12s}  {'1.8e-01':>12s}")
    print(f"  Tornado (paper)            {'1.1e-05':>12s}  {'2.7e-04':>12s}  {'5.3e-03':>12s}")


# TABLE 2 PLOTTING using the resource comparsion in the paper

    print("\n" + "=" * 70)
    print("  TABLE 2: Resource comparison")
    print("=" * 70)
    print(f"  {'Code':<28s}  {'[[n,k,dX]]':>12s}  {'rate k/n':>8s}  {'overhead':>8s}  {'pL ∝':>6s}")
    print("-" * 70)
    print(f"  {'Repetition':<28s}  {'[[3,1,3]]':>12s}  {'0.33':>8s}  {'3':>8s}  {'p²':>6s}")
    print(f"  {'Reed-Solomon':<28s}  {'[[21,9,6]]':>12s}  {'0.43':>8s}  {'2.3':>8s}  {'p³':>6s}")
    print(f"  {'Tornado':<28s}  {'[[63,9,18]]':>12s}  {'0.14':>8s}  {'7':>8s}  {'p⁶':>6s}")

# ASYMPTOTIC SCALING ANALYSIS --> verifying that the MC data actually follows the power-law slopes that our paper predicts

    print("\n" + "=" * 70)
    print("  ASYMPTOTIC SCALING ANALYSIS  (Paper §6)")
    print("=" * 70)
 
    # Slope fits on log-log scale
    # Paper: "least-squares fit to the simulated Tornado data over p ∈ [0.03, 0.06]
    # gives a local slope of 6.3"
    for name, rates, p_lo, p_hi, expected_slope in [
        ("RS [[21,9,6]]",      rs_rates,  0.01, 0.06, 3),
        ("Tornado [[63,9,18]]", tor_rates, 0.03, 0.06, 6),
    ]:
        slope, intercept = fit_slope(p_all, rates, p_lo, p_hi)
        if slope is not None:
            print(f"\n  {name}:")
            print(f"    Fit range: p ∈ [{p_lo}, {p_hi}]")
            print(f"    Measured slope:  {slope:.2f}  (expected ≈ {expected_slope})")
            print(f"    Prefactor: 10^({intercept:.1f}) = {10**intercept:.1e}")
        else:
            print(f"\n  {name}: insufficient data points in [{p_lo}, {p_hi}] for fit")
 
    # Crossover point
    p_cross = find_crossover(p_all, rs_rates, rep_rates)
    if p_cross:
        print(f"\n  RS-vs-Repetition crossover: p ≈ {p_cross:.4f}  (paper: p ≈ 0.013)")
    else:
        print(f"\n  RS-vs-Repetition crossover: not resolved in sampled range")
 
    # Theoretical Tornado prefactor check (paper eq. 15)
    from math import comb
    print(f"\n  Theoretical Tornado prefactor (eq. 15):")
    print(f"    C(21,3) × 3³ = {comb(21,3)} × 27 = {comb(21,3)*27}"
          f"  → p_L ∝ {comb(21,3)*27} × p⁶ = 3.6×10⁴ p⁶")

# FIGURE 3 --> Logical error rate pL versus physical bit-flip rate p for the three codes, on log–log axes. 

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
 
    p_arr = np.array(p_all)
 
    # Repetition (exact, no error bars needed)
    ax.loglog(p_arr, rep_rates, 's-', color='#1f77b4', markersize=6,
              label='Repetition [[3, 1, 3]]')
 
    # RS with 1(sigma) Poisson error bars
    rs_plot = np.array(rs_rates)
    rs_eb = np.array(rs_error_bars)
    rs_mask = rs_plot > 0
    if np.any(rs_mask):
        ax.errorbar(p_arr[rs_mask], rs_plot[rs_mask],
                    yerr=rs_eb[rs_mask], fmt='o-', color='#ff7f0e',
                    markersize=6, capsize=2, label='Reed–Solomon [[21, 9, 6]]')
 
    # Tornado with 1(sigma) Poisson error bars
    tor_plot = np.array(tor_rates)
    tor_eb = np.array(tor_error_bars)
    tor_mask = tor_plot > 0
    if np.any(tor_mask):
        ax.errorbar(p_arr[tor_mask], tor_plot[tor_mask],
                    yerr=tor_eb[tor_mask], fmt='^-', color='#2ca02c',
                    markersize=7, capsize=2, label='Tornado [[63, 9, 18]]')
 
    # Slope guides (dashed)
    p_guide = np.logspace(-3, -1, 50)
    ax.loglog(p_guide, 3 * p_guide**2, '--', color='#1f77b4', alpha=0.4,
              linewidth=1, label=r'$\propto p^2$')
 
    # Fit RS slope for guide normalization
    rs_slope, rs_int = fit_slope(p_all, rs_rates, 0.01, 0.06)
    A3 = 10**rs_int if rs_int is not None else 1e4
    ax.loglog(p_guide, A3 * p_guide**3, '--', color='#ff7f0e', alpha=0.4,
              linewidth=1, label=r'$\propto p^3$')
 
    # Paper eq. 15: prefactor = C(21,3) * 3^3 = 36450 ≈ 3.6×10^4
    ax.loglog(p_guide, 3.6e4 * p_guide**6, '--', color='#2ca02c', alpha=0.4,
              linewidth=1, label=r'$\propto p^6$')
 
    # Break-even line p_L = p
    ax.loglog(p_guide, p_guide, ':', color='gray', alpha=0.5, label=r'$p_L = p$ (break-even)')
 
    ax.set_xlabel('Physical bit-flip error rate $p$', fontsize=12)
    ax.set_ylabel('Logical error rate $p_L$', fontsize=12)
    ax.set_title('Fig. 3: Logical Error Rate vs Physical Error Rate\n'
                 '(arXiv:2607.13105 reproduction)', fontsize=13)
    ax.legend(fontsize=9, loc='lower right')
    ax.set_xlim(1e-3, 1e-1)
    ax.set_ylim(1e-8, 1)
    ax.grid(True, which='both', alpha=0.3)
 
    plt.tight_layout()
    plt.savefig('figure3.png', dpi=200)
    print(f"\n  Figure saved: figure3.png (with 1σ Poisson error bars)")
 
    return p_all, rep_rates, rs_rates, tor_rates

# MAIN RUNNING THE FILE TIME HOLY THIS IS CRAZY

if __name__ == "__main__":
    print("=" * 70)
    print("  CLIFFORD-ONLY QUANTUM REED-SOLOMON CODE")
    print("  Tornado Concatenation for Biased-Noise Cat Qubits")
    print("  Reproducing arXiv:2607.13105")
    print("=" * 70)
 
    # ── Build the code ──
    print("\n>>> Building [21, 9, 6] RS code...")
    t0 = time.time()
    code_data = build_code()
    print(f"    Code built in {time.time()-t0:.2f}s")
 
    # ── Build lookup table ──
    print("\n>>> Building syndrome lookup table...")
    t0 = time.time()
    lookup = generate_syndrome_table(code_data['H'])
    print(f"    {len(lookup)} syndromes in {time.time()-t0:.2f}s")
 
    # ── Run tests ──
    print()
    all_ok = run_tests(code_data, lookup)
 
    # ── Run simulation ──
    if all_ok:
        n_shots = 100_000
        if len(sys.argv) > 1:
            n_shots = int(sys.argv[1])
        run_full_simulation(code_data, lookup, n_shots=n_shots)
    else:
        print("\n  Skipping simulation due to test failures.")
        sys.exit(1)
 
    print("\n  Done.")
