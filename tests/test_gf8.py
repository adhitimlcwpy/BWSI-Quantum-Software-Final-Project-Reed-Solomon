# Tests based on given numbers in paper (Section 3.1 or Appendix C) if these fail then rs_code implementation 
# would fail too so these tests are crucial for verifying the correctness of the implementation

import pytest
from src.gf8 import gf8_add, gf8_multiply, build_power_table, power, POWER_TABLE

class TestAddition:
    # addition --> XOR tests
    def test_add_5_plus_3(self):
        assert gf8_add(5, 3) == 6

    def test_add_self_is_zero(self): # every element is its own additive inverse
        for a in range(8):
            assert gf8_add(a, a) == 0

    def test_add_zero_identity(self): # adding zero should not change the element (a+0 = a)
        for a in range(8):
            assert gf8_add(a, 0) == a

    def test_add_commutative(self): # addition should be commutative (a+b = b+a)
        for a in range(8):
            for b in range(8):
                assert gf8_add(a, b) == gf8_add(b, a)

    def test_add_associative(self): # addition should be associative ((a+b)+c = a+(b+c))
        for a in range(8):
            for b in range(8):
                for c in range(8):
                    assert gf8_add(gf8_add(a, b), c) == gf8_add(a, gf8_add(b, c))   

class TestMultiplication:

    def test_multiply_polynomial_steps(self):
        #Step-by-step polynomial multiplications showing how reduction mod x^3 + x + 1 works:
        #x * x = x^2                           (no reduction needed)
        #x * (x+1) = x^2 + x                   (no reduction needed)
        #x^2 * x = x^3 = x + 1                 (reduction! x^3 -> x+1)
        #(x^2+x+1) * x = x^3+x^2+x = x^2+1    (x^3 -> x+1, then x+1+x^2+x = x^2+1)

        assert gf8_multiply(2, 2) == 4 # x*x = x^2
        assert gf8_multiply(2, 3) == 6 # x * (x + 1) = x^2 + x
        assert gf8_multiply(4, 2) == 3 # x^2 * x = x^3 = x + 1 (reduction happens!) 
        assert gf8_multiply(7, 2) == 5 # (x^2 + x + 1) * x = x^3 + x^2 + x = (x+1) + x^2 + x = x^2 + 1
        assert gf8_multiply(6, 6) == 2 # Appendix C: 6 * 6 = (x^2+x)^2 = x^4+x^2 = x = 2

    def test_multiply_by_zero(self): # 0 * a = 0 for all a
        for a in range(8):
            assert gf8_multiply(a, 0) == 0
            assert gf8_multiply(0, a) == 0

    def test_multiply_by_one(self): # 1 * a = a for all a
        for a in range(8):
            assert gf8_multiply(a, 1) == a
            assert gf8_multiply(1, a) == a

    def test_multiply_commutative(self): # multiplication should be commutative (a*b = b*a)
        for a in range(8):
            for b in range(8):
                assert gf8_multiply(a, b) == gf8_multiply(b, a)

    def test_multiply_associative(self): # multiplication should be associative ((a*b)*c = a*(b*c))
        for a in range(8):
            for b in range(8):
                for c in range(8):
                    assert gf8_multiply(gf8_multiply(a, b), c) == gf8_multiply(a, gf8_multiply(b, c))

    def test_distributive(self): # multiplication should distribute over addition (a*(b+c) = a*b + a*c)
        for a in range(8):
            for b in range(8):
                for c in range(8):
                    assert gf8_multiply(a, gf8_add(b, c)) == gf8_add(gf8_multiply(a, b), gf8_multiply(a, c))

    def test_multiply_by_inverse(self): # a * a^-1 = 1 for all non-zero a
        for a in range(1, 8):
            found_inverse = False
            for b in range(1, 8):
                if gf8_multiply(a, b) == 1:
                    found_inverse = True
                    break
            assert found_inverse, f"No inverse found for element {a}"

    def test_multiply_by_inverse_of_inverse(self): # (a^-1)^-1 = a for all non-zero a
        for a in range(1, 8):
            inverse = None
            for b in range(1, 8):
                if gf8_multiply(a, b) == 1:
                    inverse = b
                    break
            assert inverse is not None, f"No inverse found for element {a}"
            double_inverse = None
            for c in range(1, 8):
                if gf8_multiply(inverse, c) == 1:
                    double_inverse = c
                    break
            assert double_inverse == a, f"Double inverse of element {a} is not itself"

    def test_multiply_by_inverse_of_product(self): # (a*b)^-1 = b^-1 * a^-1 for all non-zero a, b
        for a in range(1, 8):
            for b in range(1, 8):
                product = gf8_multiply(a, b)
                inverse_product = None
                for c in range(1, 8):
                    if gf8_multiply(product, c) == 1:
                        inverse_product = c
                        break
                assert inverse_product is not None, f"No inverse found for product of elements {a} and {b}"
                inverse_a = None
                for c in range(1, 8):
                    if gf8_multiply(a, c) == 1:
                        inverse_a = c
                        break
                assert inverse_a is not None, f"No inverse found for element {a}"
                inverse_b = None
                for c in range(1, 8):
                    if gf8_multiply(b, c) == 1:
                        inverse_b = c
                        break
                assert inverse_b is not None, f"No inverse found for element {b}"
                assert inverse_product == gf8_multiply(inverse_b, inverse_a), f"Inverse of product of elements {a} and {b} is not equal to product of their inverses"

    def test_multiply_alpha_chain(self): # α^i * α^j = α^(i+j) for all i, j (mod 7) should cycle through the power table
        for i in range(7):
            for j in range(7):
                expected = POWER_TABLE[(i + j) % 7]
                assert gf8_multiply(POWER_TABLE[i], POWER_TABLE[j]) == expected

class TestPowerTable: # the power table from equation (4) of the paper

    def test_power_table_values(self):
        expected_power_table = [1, 2, 4, 3, 6, 7, 5] # equation (4): (alpha^0,...,alpha^6) = (1, 2, 4, 3, 6, 7, 5)
        assert POWER_TABLE == expected_power_table

    def test_power_table_length(self):
        assert len(POWER_TABLE) == 7 # are exactly 7 nonzero elements in GF(8)

    def test_power_table_all_elements_unique(self):
        assert len(set(POWER_TABLE)) == 7 # alpha is primitive so all 7 powers must be distinct

    def test_power_table_contains_all_nonzero_elements(self): # must include all non-zero elements of GF(8)
        assert set(POWER_TABLE) == {1, 2, 3, 4, 5, 6, 7}

    def test_alpha_cycles_back_to_one(self): # alpha^7 = 1 (the multiplicative group has order 7)
        assert power(7) == 1 

    def test_power_function_consistency(self): # power(i) should match POWER_TABLE[i] for i=0..6
        for i in range(7):
            assert power(i) == POWER_TABLE[i]

    def test_power_function_wraps(self): # power(i) = power(i mod 7) due to cyclic group
        for i in range (20):
            assert power(i) == power( i % 7) 

if __name__ == "__main__":
    pytest.main([__file__, "-v"])