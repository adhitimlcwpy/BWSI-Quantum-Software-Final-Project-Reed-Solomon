import numpy as np 
from itertools import combinations
import pytest
from qiskit import QuantumCircuit


from src.gf8 import (
    gf8_add, gf8_multiply, power as gf8_power,
    build_power_table, POWER_TABLE, PRIMITIVE_POLY,
)
from src.rs_code import (
    build_Gsym, gf8_element_to_binary_matrix, build_Gbin,
    build_systematic_form, build_H, verify_H,
    compute_minimum_distance, verify_stabilizers_commute,
    build_code,
)
from src.decoder import (
    syndrome as compute_syndrome,
    generate_syndrome_table, decode as decode_rs,
    majority_vote, inner_decoder as inner_decode,
    tornado_decode,
)
from src.tornado_circuit import expand_bits, apply_noise

from src.rs_circuit import (
    build_codeWord, apply_errors, syndrome_measurement,
    message_measurement, build_circuit, get_measurements,
)
 
from main import (
    rs_encode, rs_syndrome_extract, encode_repetition, apply_x_errors,
    mc_repetition, mc_repetition_exact, mc_reed_solomon, mc_tornado,
)


@pytest.fixture(scope="session")
def code_data():
    return build_code()

@pytest.fixture(scope="session")
def H(code_data):
    return code_data['H']

@pytest.fixture(scope="session")
def P(code_data):
    return code_data['P']

@pytest.fixture(scope="session")
def Gs(code_data):
    return code_data['Gs']

@pytest.fixture(scope="session")
def lookup(H):
    return generate_syndrome_table(H)


# GF(8) FINITE FIELD ENGINE

# making sure our field arithmetic is correct — if this is wrong then every matrix we build downstream will be lwk be useless

class TestGF8: # Tests for GF(8) = GF(2^3) with primitive polynomial x^3 + x + 1.

    def test_primitive_poly(self):
        assert PRIMITIVE_POLY == 0b1011
 
    def test_power_table(self):
        """Paper eq. (4): (α^0, ..., α^6) = (1, 2, 4, 3, 6, 7, 5)."""
        assert POWER_TABLE == [1, 2, 4, 3, 6, 7, 5]
 
    def test_power_table_rebuild(self):
        assert build_power_table() == [1, 2, 4, 3, 6, 7, 5]
 
    def test_addition_is_xor(self):
        assert gf8_add(5, 3) == 6
        assert gf8_add(3, 3) == 0
        assert gf8_add(0, 7) == 7
        assert gf8_add(7, 0) == 7
 
    def test_addition_commutative(self):
        for a in range(8):
            for b in range(8):
                assert gf8_add(a, b) == gf8_add(b, a)
 
    def test_addition_self_inverse(self):
        for a in range(8):
            assert gf8_add(a, a) == 0
 
    def test_multiply_appendix_c(self):
        assert gf8_multiply(6, 6) == 2
 
    def test_multiply_identity(self):
        for a in range(8):
            assert gf8_multiply(a, 1) == a
            assert gf8_multiply(1, a) == a
 
    def test_multiply_zero(self):
        for a in range(8):
            assert gf8_multiply(a, 0) == 0
            assert gf8_multiply(0, a) == 0
 
    def test_multiply_commutative(self):
        for a in range(8):
            for b in range(8):
                assert gf8_multiply(a, b) == gf8_multiply(b, a)
 
    def test_multiply_associative(self):
        for a in range(1, 8):
            for b in range(1, 8):
                for c in range(1, 8):
                    assert gf8_multiply(gf8_multiply(a, b), c) == \
                           gf8_multiply(a, gf8_multiply(b, c))
 
    def test_distributive(self):
        for a in range(8):
            for b in range(8):
                for c in range(8):
                    assert gf8_multiply(a, gf8_add(b, c)) == \
                           gf8_add(gf8_multiply(a, b), gf8_multiply(a, c))
 
    def test_multiplicative_inverses_exist(self):
        for a in range(1, 8):
            found = any(gf8_multiply(a, b) == 1 for b in range(1, 8))
            assert found, f"No inverse for {a}"
 
    def test_power_cyclic(self):
        assert gf8_power(7) == 1
        assert gf8_power(0) == 1
 
    def test_power_wraps(self):
        for n in range(50):
            if n % 7 != 0:
                assert gf8_power(n) == gf8_power(n % 7)
 
    def test_all_nonzero_generated(self):
        assert set(POWER_TABLE) == {1, 2, 3, 4, 5, 6, 7}
 
    def test_products_stay_in_field(self):
        for a in range(8):
            for b in range(8):
                assert 0 <= gf8_multiply(a, b) <= 7


# RS CODE CONSTRUCTION
# testing the whole pipeline: Gsym -> Gbin -> systematic form -> H and verifying result to be [21, 9, 6] at the end

class TestRSConstruction:
 
    def test_Gsym_shape(self, code_data):
        assert code_data['Gsym'].shape == (3, 7)
 
    def test_Gsym_values(self, code_data):
        expected = np.array([
            [1, 1, 1, 1, 1, 1, 1],
            [1, 2, 4, 3, 6, 7, 5],
            [1, 4, 6, 5, 2, 3, 7],
        ])
        assert np.array_equal(code_data['Gsym'], expected)
 
    def test_Gsym_row0_all_ones(self, code_data):
        assert np.all(code_data['Gsym'][0] == 1)
 
    def test_Gsym_row1_is_eval_points(self, code_data):
        assert list(code_data['Gsym'][1]) == [1, 2, 4, 3, 6, 7, 5]
 
    def test_Gbin_shape(self, code_data):
        assert code_data['Gbin'].shape == (9, 21)
 
    def test_Gbin_binary(self, code_data):
        assert np.all((code_data['Gbin'] == 0) | (code_data['Gbin'] == 1))
 
    def test_binary_matrix_identity(self):
        assert np.array_equal(gf8_element_to_binary_matrix(1), np.eye(3, dtype=int))
 
    def test_binary_matrix_zero(self):
        assert np.all(gf8_element_to_binary_matrix(0) == 0)
 
    def test_Gs_shape(self, Gs):
        assert Gs.shape == (9, 21)
 
    def test_Gs_systematic_form(self, Gs):
        assert np.array_equal(Gs[:, :9], np.eye(9, dtype=int))
 
    def test_P_shape(self, P):
        assert P.shape == (9, 12)
 
    def test_P_binary(self, P):
        assert np.all((P == 0) | (P == 1))
 
    def test_H_shape(self, H):
        assert H.shape == (12, 21)
 
    def test_H_binary(self, H):
        assert np.all((H == 0) | (H == 1))
 
    def test_H_right_block_identity(self, H):
        assert np.array_equal(H[:, 9:], np.eye(12, dtype=int))
 
    def test_H_Gs_orthogonal(self, H, Gs):
        assert verify_H(H, Gs)
 
    def test_H_nonzero_entries(self, H):
        n_ones_total = int(np.sum(H))
        assert n_ones_total == int(np.sum(H[:, :9])) + 12
 
    def test_minimum_distance(self, code_data):
        assert code_data['min_distance'] == 6
 
    def test_corrects_two_errors(self, code_data):
        assert (code_data['min_distance'] - 1) // 2 == 2
 
    def test_stabilizers_commute(self, H):
        assert verify_stabilizers_commute(H)
 
    def test_P_matches_paper_or_valid(self, P, code_data):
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
        if not np.array_equal(P, P_paper):
            assert code_data['min_distance'] == 6


# SYNDROME LOOKUP DECODER
# testing the syndrome table and decode function bascially shows how we figure out which qubits got flipped and fix them

class TestDecoder:
 
    def test_lookup_table_size(self, lookup):
        assert len(lookup) == 1359
 
    def test_zero_syndrome_maps_to_zero_error(self, lookup):
        zero_syn = tuple([0] * 12)
        assert zero_syn in lookup
        assert np.all(lookup[zero_syn] == 0)
 
    def test_all_weight1_syndromes_unique(self, H):
        syndromes = set()
        for i in range(21):
            col = tuple(H[:, i])
            assert col not in syndromes, f"Column {i} duplicates"
            syndromes.add(col)
 
    def test_decode_no_error(self, H, P, lookup):
        cw = rs_encode(np.zeros(9, dtype=int), P)
        corrected = decode_rs(cw, H, lookup)
        assert corrected is not None
        assert np.array_equal(corrected, cw)
 
    def test_decode_all_weight1(self, H, P, lookup):
        cw = rs_encode(np.zeros(9, dtype=int), P)
        for i in range(21):
            noisy = cw.copy()
            noisy[i] ^= 1
            corrected = decode_rs(noisy, H, lookup)
            assert corrected is not None and np.array_equal(corrected, cw), \
                f"Weight-1 error at bit {i} failed"
 
    def test_decode_all_weight2(self, H, P, lookup):
        cw = rs_encode(np.zeros(9, dtype=int), P)
        for i, j in combinations(range(21), 2):
            noisy = cw.copy()
            noisy[i] ^= 1
            noisy[j] ^= 1
            corrected = decode_rs(noisy, H, lookup)
            assert corrected is not None and np.array_equal(corrected, cw), \
                f"Weight-2 error at ({i},{j}) failed"
 
    def test_some_weight3_correctable(self, H, P, lookup):
        cw = rs_encode(np.zeros(9, dtype=int), P)
        corrected_count = 0
        for positions in combinations(range(21), 3):
            noisy = cw.copy()
            for pos in positions:
                noisy[pos] ^= 1
            corrected = decode_rs(noisy, H, lookup)
            if corrected is not None and np.array_equal(corrected, cw):
                corrected_count += 1
            if corrected_count >= 10:
                break
        assert corrected_count > 0
 
    def test_decode_nonzero_message(self, H, P, lookup):
        msg = np.array([1, 0, 1, 1, 0, 0, 1, 0, 1], dtype=int)
        cw = rs_encode(msg, P)
        noisy = cw.copy()
        noisy[5] ^= 1
        corrected = decode_rs(noisy, H, lookup)
        assert corrected is not None
        assert np.array_equal(corrected[:9], msg)
 
    def test_syndrome_linearity(self, H):
        rng = np.random.default_rng(123)
        for _ in range(50):
            e1 = rng.integers(0, 2, size=21)
            e2 = rng.integers(0, 2, size=21)
            s1 = np.array(compute_syndrome(e1, H))
            s2 = np.array(compute_syndrome(e2, H))
            s12 = np.array(compute_syndrome((e1 + e2) % 2, H))
            assert np.array_equal(s12, (s1 + s2) % 2)

# ENCODER CIRCUIT
# testing the encoding step which in the quantum circuit this is the CNOT network, but classically its just matrix multiplication

class TestEncoder:
 
    def test_encode_zero_message(self, P):
        cw = rs_encode(np.zeros(9, dtype=int), P)
        assert len(cw) == 21
        assert np.all(cw == 0)
 
    def test_encode_preserves_message(self, P):
        msg = np.array([1, 0, 1, 0, 1, 0, 1, 0, 1], dtype=int)
        cw = rs_encode(msg, P)
        assert np.array_equal(cw[:9], msg)
 
    def test_encode_all_ones(self, P):
        msg = np.ones(9, dtype=int)
        cw = rs_encode(msg, P)
        assert len(cw) == 21
        assert np.array_equal(cw[:9], msg)
 
    def test_all_codewords_zero_syndrome(self, H, P):
        for msg_int in range(2**9):
            m = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int)
            cw = rs_encode(m, P)
            syn = rs_syndrome_extract(cw, H)
            assert np.all(syn == 0), f"Message {msg_int} has nonzero syndrome"
 
    def test_codeword_binary(self, P):
        for msg_int in range(2**9):
            m = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int)
            cw = rs_encode(m, P)
            assert np.all((cw == 0) | (cw == 1))
 
    def test_different_messages_different_codewords(self, P):
        codewords = set()
        for msg_int in range(2**9):
            m = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int)
            cw = rs_encode(m, P)
            codewords.add(tuple(cw))
        assert len(codewords) == 512


# TORNADO ARCHITECTURE
# testing the [[63, 9, 18]] concatenated code —> inner repetition code (distance 3) wrapping the outer RS code (distance 6)

class TestTornado:
 
    def test_repetition_encoding_length(self):
        assert len(encode_repetition(np.zeros(21, dtype=int))) == 63
 
    def test_repetition_encoding_structure(self):
        cw21 = np.array([1, 0, 1] + [0]*18, dtype=int)
        cw63 = encode_repetition(cw21)
        assert list(cw63[:9]) == [1, 1, 1, 0, 0, 0, 1, 1, 1]
 
    def test_expand_bits_from_tornado_circuit(self):
        """Test the src/tornado_circuit.expand_bits function."""
        out = expand_bits([1, 0, 1])
        assert out == [1, 1, 1, 0, 0, 0, 1, 1, 1]
 
    def test_majority_vote_cases(self):
        assert majority_vote(np.array([0, 0, 0])) == 0
        assert majority_vote(np.array([0, 0, 1])) == 0
        assert majority_vote(np.array([0, 1, 0])) == 0
        assert majority_vote(np.array([1, 0, 0])) == 0
        assert majority_vote(np.array([1, 1, 0])) == 1
        assert majority_vote(np.array([1, 0, 1])) == 1
        assert majority_vote(np.array([0, 1, 1])) == 1
        assert majority_vote(np.array([1, 1, 1])) == 1
 
    def test_inner_decode_clean(self):
        decoded = inner_decode(np.zeros(63, dtype=int))
        assert len(decoded) == 21
        assert np.all(decoded == 0)
 
    def test_inner_decode_single_flip_per_block(self):
        cw63 = np.zeros(63, dtype=int)
        cw63[1] = 1
        cw63[6] = 1
        decoded = inner_decode(cw63)
        assert np.all(decoded == 0)
 
    def test_inner_decode_two_flips_in_block_fails(self):
        cw63 = np.zeros(63, dtype=int)
        cw63[0] = 1
        cw63[1] = 1
        decoded = inner_decode(cw63)
        assert decoded[0] == 1  # wrong — majority vote fails
 
    def test_tornado_roundtrip_no_noise(self, H, P, lookup):
        msg = np.zeros(9, dtype=int)
        cw63 = encode_repetition(rs_encode(msg, P))
        decoded = tornado_decode(cw63, H, lookup)
        assert decoded is not None and np.array_equal(decoded, msg)
 
    def test_tornado_roundtrip_nonzero_message(self, H, P, lookup):
        msg = np.array([1, 1, 0, 1, 0, 0, 1, 1, 0], dtype=int)
        cw63 = encode_repetition(rs_encode(msg, P))
        decoded = tornado_decode(cw63, H, lookup)
        assert decoded is not None and np.array_equal(decoded, msg)
 
    def test_tornado_corrects_single_physical_flip(self, H, P, lookup):
        msg = np.zeros(9, dtype=int)
        cw63 = encode_repetition(rs_encode(msg, P))
        for i in range(63):
            noisy = cw63.copy()
            noisy[i] ^= 1
            decoded = tornado_decode(noisy, H, lookup)
            assert decoded is not None and np.array_equal(decoded, msg), \
                f"Single flip at qubit {i} failed"
 
    def test_tornado_distance_18(self, P):
        min_wt = float('inf')
        for msg_int in range(1, 2**9):
            m = np.array([(msg_int >> b) & 1 for b in range(9)], dtype=int)
            cw63 = encode_repetition(rs_encode(m, P))
            w = int(np.sum(cw63))
            if w < min_wt:
                min_wt = w
        assert min_wt == 18
 

# NOISE INJECTION
# omg evil noise nooo
# making sure our noise model actually flips bits at the right rate
 
class TestNoise:
 
    def test_no_noise(self):
        bits = np.zeros(21, dtype=int)
        noisy = apply_x_errors(bits, 0.0, np.random.default_rng(0))
        assert np.array_equal(noisy, bits)
 
    def test_full_noise(self):
        bits = np.zeros(21, dtype=int)
        noisy = apply_x_errors(bits, 1.0, np.random.default_rng(0))
        assert np.all(noisy == 1)
 
    def test_noise_rate_statistical(self):
        rng = np.random.default_rng(42)
        p = 0.1
        n_trials = 50000
        total_flips = 0
        for _ in range(n_trials):
            noisy = apply_x_errors(np.zeros(21, dtype=int), p, rng)
            total_flips += np.sum(noisy)
        mean_rate = total_flips / (n_trials * 21)
        assert abs(mean_rate - p) < 0.005
 
    def test_noise_preserves_length(self):
        for n in [3, 21, 63]:
            noisy = apply_x_errors(np.zeros(n, dtype=int), 0.5, np.random.default_rng(0))
            assert len(noisy) == n
 
    def test_noise_output_binary(self):
        rng = np.random.default_rng(99)
        for _ in range(100):
            noisy = apply_x_errors(np.zeros(63, dtype=int), 0.3, rng)
            assert np.all((noisy == 0) | (noisy == 1))
 
    def test_tornado_circuit_apply_noise(self):
        """Test the src/tornado_circuit.apply_noise function."""
        bits = [0] * 63
        noisy = apply_noise(bits, 0.0)
        assert noisy == [0] * 63
        noisy = apply_noise(bits, 1.0)
        assert all(b == 1 for b in noisy)
 
 
#  MONTE CARLO SIMULATION
# testing the MC sampling that produces Figure 3 data
 
class TestMonteCarlo:
 
    def test_repetition_exact_formula(self):
        assert abs(mc_repetition_exact(0.0)) < 1e-12
        assert abs(mc_repetition_exact(0.1) - 0.028) < 1e-6
        assert abs(mc_repetition_exact(0.5) - 0.5) < 1e-6
        assert abs(mc_repetition_exact(1.0) - 1.0) < 1e-6
 
    def test_repetition_mc_matches_exact(self):
        rng = np.random.default_rng(42)
        mc_rate = mc_repetition(0.1, 100_000, rng)
        assert abs(mc_rate - 0.028) < 0.003
 
    def test_rs_at_zero_noise(self, H, P, lookup):
        rng = np.random.default_rng(42)
        assert mc_reed_solomon(0.0, 1000, H, lookup, P, rng) == 0.0
 
    def test_tornado_at_zero_noise(self, H, P, lookup):
        rng = np.random.default_rng(42)
        assert mc_tornado(0.0, 1000, H, lookup, P, rng) == 0.0
 
    def test_rs_worse_than_repetition_at_high_p(self, H, P, lookup):
        rng = np.random.default_rng(42)
        rs_rate = mc_reed_solomon(0.1, 50_000, H, lookup, P, rng)
        assert rs_rate > mc_repetition_exact(0.1)
 
    def test_tornado_best_at_moderate_p(self, H, P, lookup):
        rng = np.random.default_rng(42)
        p, n = 0.1, 50_000
        tor_rate = mc_tornado(p, n, H, lookup, P, rng)
        rs_rate = mc_reed_solomon(p, n, H, lookup, P, rng)
        assert tor_rate < mc_repetition_exact(p)
        assert tor_rate < rs_rate
 
    def test_tornado_p01_value(self, H, P, lookup):
        rng = np.random.default_rng(2026)
        rate = mc_tornado(0.1, 100_000, H, lookup, P, rng)
        assert 1e-3 < rate < 1.5e-2, f"Got {rate:.4e}, expected ~5.3e-3"
 
    def test_error_rate_monotonic(self, H, P, lookup):
        rng = np.random.default_rng(42)
        p_vals = [0.01, 0.05, 0.1]
        n = 20_000
        rep = [mc_repetition_exact(p) for p in p_vals]
        rs = [mc_reed_solomon(p, n, H, lookup, P, rng) for p in p_vals]
        tor = [mc_tornado(p, n, H, lookup, P, rng) for p in p_vals]
        for name, rates in [("rep", rep), ("RS", rs), ("tor", tor)]:
            for i in range(len(rates) - 1):
                assert rates[i] <= rates[i+1] + 0.005
 
 
# INTEGRATION / END-TO-END
# full pipeline tests — encode, inject errors, decode, check
 
class TestEndToEnd:
 
    def test_build_code_returns_all_keys(self, code_data):
        required = {'Gsym', 'Gbin', 'Gs', 'P', 'H', 'col_perm', 'min_distance'}
        assert required.issubset(set(code_data.keys()))
 
    def test_full_pipeline_rs(self, H, P, lookup):
        msg = np.array([1, 0, 1, 0, 1, 0, 1, 0, 1], dtype=int)
        cw = rs_encode(msg, P)
        noisy = cw.copy()
        noisy[3] ^= 1
        noisy[17] ^= 1
        corrected = decode_rs(noisy, H, lookup)
        assert corrected is not None
        assert np.array_equal(corrected[:9], msg)
 
    def test_full_pipeline_tornado(self, H, P, lookup):
        msg = np.array([0, 1, 0, 1, 0, 1, 0, 1, 0], dtype=int)
        cw63 = encode_repetition(rs_encode(msg, P))
        noisy = cw63.copy()
        for block in [0, 5, 10, 15, 20]:
            noisy[block * 3 + 1] ^= 1
        decoded = tornado_decode(noisy, H, lookup)
        assert decoded is not None
        assert np.array_equal(decoded, msg)
 
    def test_code_parameters(self, code_data):
        assert code_data['Gs'].shape == (9, 21)
        assert code_data['min_distance'] == 6
 
 

#  PAPER METHODOLOGY (§5–6: slope fits, crossover, error bars, Table 2)
# these tests verify we're doing the same analysis the paper does but not just for the right numbers but for the right methodology

 
class TestPaperMethodology:
    """Tests that verify we follow the paper's analysis methodology."""
 
    def test_poisson_error_bar_basic(self):
        from main import poisson_error_bar
        # 100 failures out of 10000 shots → p_L = 0.01
        eb = poisson_error_bar(100, 10000)
        expected = np.sqrt(0.01 * 0.99 / 10000)
        assert abs(eb - expected) < 1e-8
 
    def test_poisson_error_bar_zero_failures(self):
        from main import poisson_error_bar
        assert poisson_error_bar(0, 10000) == 0.0
 
    def test_poisson_error_bar_decreases_with_shots(self):
        from main import poisson_error_bar
        eb_small = poisson_error_bar(100, 1000)
        eb_large = poisson_error_bar(1000, 10000)
        # Same rate (0.1) but more shots → smaller bar
        assert eb_large < eb_small
 
    def test_fit_slope_on_known_data(self):
        """Fit slope of exact p^3 data to verify the fitter works."""
        from main import fit_slope
        ps = list(np.logspace(-3, -1, 20))
        rates = [200 * p**3 for p in ps]
        slope, intercept = fit_slope(ps, rates, 1e-3, 1e-1)
        assert abs(slope - 3.0) < 0.01, f"Slope {slope} should be ~3.0"
 
    def test_fit_slope_p6(self):
        """Fit slope of exact p^6 data."""
        from main import fit_slope
        ps = list(np.logspace(-2, -1, 15))
        rates = [3.6e4 * p**6 for p in ps]
        slope, _ = fit_slope(ps, rates, 0.01, 0.1)
        assert abs(slope - 6.0) < 0.01, f"Slope {slope} should be ~6.0"
 
    def test_find_crossover(self):
        """Verify crossover finder on synthetic data."""
        from main import find_crossover
        ps = [0.005, 0.01, 0.015, 0.02, 0.03]
        # RS better at low p, worse at high p
        rs = [1e-5, 1e-4, 5e-4, 2e-3, 8e-3]
        rep = [7.5e-5, 3e-4, 6.7e-4, 1.2e-3, 2.7e-3]
        p_cross = find_crossover(ps, rs, rep)
        assert p_cross is not None
        assert 0.01 < p_cross < 0.02
 
    def test_rs_slope_approximately_3(self, H, P, lookup):
        """Paper §6: RS slope should be ~3 (first fails at weight 3)."""
        from main import fit_slope
        rng = np.random.default_rng(42)
        ps = list(np.logspace(-2, np.log10(0.06), 8))
        rates = []
        for p in ps:
            r = mc_reed_solomon(p, 50_000, H, lookup, P, rng)
            rates.append(r)
        slope, _ = fit_slope(ps, rates, 0.01, 0.06)
        if slope is not None:
            assert 2.5 < slope < 4.0, f"RS slope {slope:.2f} should be ~3"
 
    def test_repetition_exact_is_slope_2(self):
        """Paper §6: repetition slope = 2."""
        from main import fit_slope
        ps = list(np.logspace(-3, -1, 20))
        rates = [mc_repetition_exact(p) for p in ps]
        slope, _ = fit_slope(ps, rates, 1e-3, 0.05)
        assert abs(slope - 2.0) < 0.1, f"Repetition slope {slope:.2f} should be ~2"
 
    def test_table2_code_parameters(self):
        """Verify Table 2 resource comparison values."""
        # Repetition: [[3, 1, 3]], rate=1/3, overhead=3
        assert 3 / 1 == 3        # overhead = n/k
        assert 1 / 3 == pytest.approx(0.333, abs=0.01) if pytest else abs(1/3 - 0.333) < 0.01
        # RS: [[21, 9, 6]], rate=9/21, overhead=21/9
        assert abs(9/21 - 0.4286) < 0.01
        assert abs(21/9 - 2.333) < 0.01
        # Tornado: [[63, 9, 18]], rate=9/63, overhead=63/9
        assert abs(9/63 - 1/7) < 0.001
        assert 63 / 9 == 7
 
    def test_tornado_prefactor_eq15(self):
        """Paper eq. 15: prefactor = C(21,3) × (3)^3 = 1330 × 27 = 35910 ≈ 3.6×10⁴."""
        from math import comb
        assert comb(21, 3) == 1330
        prefactor = comb(21, 3) * (3**3)
        assert prefactor == 35910
        assert abs(prefactor - 3.6e4) < 1e3
 
    def test_mc_with_counts_returns_failures(self, H, P, lookup):
        """Verify the _with_counts functions return (failures, n_shots)."""
        from main import mc_reed_solomon_with_counts, mc_tornado_with_counts
        rng = np.random.default_rng(42)
        f_rs, n_rs = mc_reed_solomon_with_counts(0.1, 1000, H, lookup, P, rng)
        f_tor, n_tor = mc_tornado_with_counts(0.1, 1000, H, lookup, P, rng)
        assert n_rs == 1000
        assert n_tor == 1000
        assert isinstance(f_rs, int)
        assert isinstance(f_tor, int)
        assert 0 <= f_rs <= 1000
        assert 0 <= f_tor <= 1000


#  QUANTUM CIRCUIT --> Philip pointed out inaccuracy cause we forgot integration of the quantum parts oops but hopefullt this fixed it 
#  Uses the original rs_circuit.py — requires Qiskit
 
class TestCircuit: # testing the actual Qiskit quantum circuit from rs_circuit.py —>> the CNOT encoder, ancilla syndrome extraction, 
# and X noise layer. this is what would run on real hardware, not just the classical simulation anymore
 
    # ── encoder circuit ──
 
    def test_build_codeword_returns_circuit(self):
        # build_codeWord should return a QuantumCircuit with 21 qubits
        qc = build_codeWord([0]*9)
        assert isinstance(qc, QuantumCircuit)
        assert qc.num_qubits == 21
 
    def test_build_codeword_zero_message(self):
        # encoding all-zero message: no X gates on message qubits,
        # but still applies CNOTs from P (which do nothing since controls are 0)
        qc = build_codeWord([0]*9)
        # should have only CX gates (no X gates since message is all zeros)
        x_count = sum(1 for inst in qc.data if inst.operation.name == 'x')
        assert x_count == 0
 
    def test_build_codeword_sets_message_qubits(self):
        # if message[i]==1, there should be an X gate on qubit i
        msg = [1, 0, 1, 0, 0, 0, 0, 0, 0]
        qc = build_codeWord(msg)
        x_gates = [inst for inst in qc.data if inst.operation.name == 'x']
        x_qubits = [inst.qubits[0]._index for inst in x_gates]
        assert 0 in x_qubits  # message[0] = 1
        assert 2 in x_qubits  # message[2] = 1
 
    def test_encoder_has_cnots_from_P(self, P):
        # the encoder should have one CX gate for each nonzero entry in P
        qc = build_codeWord([0]*9)
        cx_count = sum(1 for inst in qc.data if inst.operation.name == 'cx')
        assert cx_count == int(np.sum(P))
 
    # ── noise ──
 
    def test_apply_errors_p0_no_flips(self):
        # p=0 should add no X gates
        qc = build_codeWord([0]*9)
        gates_before = len(qc.data)
        apply_errors(qc, 0.0)
        gates_after = len(qc.data)
        # no new gates should be added
        assert gates_after == gates_before
 
    def test_apply_errors_p1_all_flip(self):
        # p=1 should add 21 X gates (one per qubit)
        qc = build_codeWord([0]*9)
        gates_before = len(qc.data)
        apply_errors(qc, 1.0)
        new_gates = len(qc.data) - gates_before
        assert new_gates == 21
 
    # ── syndrome measurement ──
 
    def test_syndrome_measurement_adds_ancilla(self):
        # should add 1 ancilla qubit and 12 classical bits
        qc = build_codeWord([0]*9)
        syndrome_measurement(qc)
        # ancilla register added
        assert qc.num_qubits == 22  # 21 data + 1 ancilla
 
    def test_syndrome_measurement_has_12_measures(self):
        # one measurement per stabilizer row of H
        qc = build_codeWord([0]*9)
        syndrome_measurement(qc)
        measure_count = sum(1 for inst in qc.data if inst.operation.name == 'measure')
        assert measure_count == 12
 
    def test_syndrome_measurement_has_resets(self):
        # ancilla gets reset after each stabilizer measurement
        qc = build_codeWord([0]*9)
        syndrome_measurement(qc)
        reset_count = sum(1 for inst in qc.data if inst.operation.name == 'reset')
        assert reset_count == 12
 
    # message readout
 
    def test_message_measurement_adds_9_bits(self):
        qc = build_codeWord([0]*9)
        syndrome_measurement(qc)
        message_measurement(qc)
        # should have 12 syndrome bits + 9 message bits = 21 classical bits
        assert qc.num_clbits == 21
 
    #  full pipeline
 
    def test_build_circuit_runs(self):
        # the full pipeline should build without error
        qc = build_circuit([0]*9, 0.0)
        assert isinstance(qc, QuantumCircuit)
 
    def test_get_measurements_zero_message(self):
        # all-zero message with no noise should give all-zero syndrome and message
        qc = build_circuit([0]*9, 0.0)
        meas = get_measurements(qc)
        assert len(meas['syndrome']) == 12
        assert len(meas['message']) == 9
        assert all(s == 0 for s in meas['syndrome'])
        assert all(m == 0 for m in meas['message'])
 
    def test_get_measurements_nonzero_message(self):
        # encode a known message with no noise, should read it back
        msg = [1, 0, 1, 0, 1, 0, 1, 0, 1]
        qc = build_circuit(msg, 0.0)
        meas = get_measurements(qc)
        assert all(s == 0 for s in meas['syndrome']), "Clean codeword should have zero syndrome"
        assert meas['message'] == msg, f"Got {meas['message']}, expected {msg}"
 
    def test_circuit_syndrome_matches_matrix(self, P, H, lookup):
        # the Qiskit circuit syndrome should match H @ error for known errors
        # we manually inject a single error by building with p=0 then adding X
        msg = [0]*9
        for error_pos in range(21):
            # build clean circuit, manually add one X error
            qc = build_codeWord(msg)
            qc.x(error_pos)  # inject error at position error_pos
            syndrome_measurement(qc)
            message_measurement(qc)
            meas = get_measurements(qc)
            # what the matrix says the syndrome should be
            error_vec = np.zeros(21, dtype=int)
            error_vec[error_pos] = 1
            expected_syn = list((H @ error_vec) % 2)
            assert meas['syndrome'] == expected_syn, \
                f"Circuit syndrome at error pos {error_pos}: {meas['syndrome']} != {expected_syn}"