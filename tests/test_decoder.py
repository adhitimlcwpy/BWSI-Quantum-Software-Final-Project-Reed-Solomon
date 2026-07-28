
"""Tests for the two-stage Tornado decoder"""
import numpy as np
from src.rs_code import build_code
from src.decoder import (generate_syndrome_table,
    decode,
    majority_vote,
    inner_decoder,
    tornado_decode)

# Test 1: majority vote
def test_majority_vote():
    # noerror
    assert majority_vote(np.array([0,0,0])) == 0

    # 1error
    assert majority_vote(np.array([1,0,0])) == 0

    # 2error
    assert majority_vote(np.array([1,1,0])) == 1

# Test 2: inner decoder
def test_inner_decoder():
    # 63 physical quabits
    received = np.zeros(63, dtype=int)

    # First repetition block: orignal 000, error 100
    # majority vote should recover 0
    received[0] = 1

    # Second repetition block: original 111, error 110
    # majority vote should recover 1
    received[3:6] = [1,1,0]

    decoded = inner_decoder(received)
    # output should be 21 RS bits

    assert len(decoded) == 21

    assert decoded[0] == 0

    assert decoded[1] == 1

# Test 3: RS decoder corrects one error
def test_rs_single_error():
    code = build_code()
    H = code["H"]
    lookup_table = generate_syndrome_table(H)

    # valid codeword: 000000000000000000000
    codeword = np.zeros(21, dtype=int)

    # add one X error
    received = codeword.copy()
    received[5] = 1

    decoded = decode(received, H, lookup_table)
    assert np.array_equal(decoded, codeword)

# Test 4: RS decoder corrects two errors
def test_rs_double_error():
    code = build_code()
    H = code["H"]
    lookup_table = generate_syndrome_table(H)

    # valid codeword: 000000000000000000000
    codeword = np.zeros(21, dtype=int)

    # add two X errors
    received = codeword.copy()
    received[2] = 1
    received[15] = 1

    decoded = decode(received, H, lookup_table)
    assert np.array_equal(decoded, codeword)

#  Test 5: Full Tornado decoder
def test_tornado_decoder():
    code = build_code()
    H = code["H"]
    lookup_table = generate_syndrome_table(H)

    # 63 physical quabits
    received = np.zeros(63, dtype=int)

    # Put 1 physical X error
    received[4] = 1

    logical = tornado_decode(received, H, lookup_table)
    assert len(logical) == 9

    assert np.array_equal(logical, np.zeros(9, dtype=int))

