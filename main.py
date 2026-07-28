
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
