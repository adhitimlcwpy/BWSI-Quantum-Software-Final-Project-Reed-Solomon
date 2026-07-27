 # Need to implement Galois Field (GF(8)) arithmetic functions for Reed-Solomon coding:
 # This includes addition, multiplication, and finding multiplicative inverses within GF(8).

 # GF(8) can be represented using the irreducible (primitive) polynomial x^3 + x + 1 over GF(2).
 # Elements of GF(8) can be represented as 3-bit binary numbers corresponding to the coefficients of the polynomial.
 # For example, the element x^2 + x + 1 would be represented as 111 in binary.
 # The element x^2 would be represented as 100, x as 010, and 1 as 001.
 
 # The addition in GF(8) is performed using bitwise XOR.
 # The multiplication can be done using the Russian peasant algorithm with modulo reduction by the irreducible polynomial x^3 + x + 1.
 # The multiplicative inverse can be found using the extended Euclidean algorithm or by precomputing a lookup table.
 # Implementing these functions will allow us to perform arithmetic operations in GF(8) for Reed-Solomon coding.
 # Reference: Paper Section 3.1 and Appendix C

PRIMITIVE_POLY = 0b1011  # x^3 + x + 1

def gf8_add(a:int, b:int) -> int:
    return a ^ b  # Is bitwise XOR because each bit is essentially a coefficient of the polynomial

    # Examples (from Appendix C of the paper):
    #     add(5, 3) = 101 XOR 011 = 110 = 6
    #     In polynomial form: (x^2 + 1) + (x + 1) = x^2 + x = 6 --> the two 1's cancel because 1+1=0 in GF(2).
 
    #     add(3, 3) = 011 XOR 011 = 000 = 0 --> every element is its own additive inverse (a + a = 0).


# in GF(8), essentially just polynomial multiplication modulo the primitive polynomial
# x^3 + x + 1. The algorithm is like a shift and reduce
 
# Start with result = 0
# For each bit of 'b' (from lowest to highest):
#  - If that bit is 1, XOR 'a' into the result
#  - Shift 'a' left by 1 (multiply a by x)
#  - If 'a' now has degree >= 3 (bit 3 is set), reduce by XORing with the primitive polynomial. This replaces x^3 with x + 1 
#    (because x^3 + x + 1 = 0 means x^3 = x + 1 in our field).
# Return the result

def gf8_multiply(a:int, b:int) -> int: 
    result = 0
    for _ in range(3):  # we process each bit of b, from least significant to most significant cause little endian yay i remembered!!
        if b & 1: # checks whether the least significant bit of b is odd or 1 in this case
            result ^= a # adds the current value of a into the running total
        a <<= 1 # left-shift a by one bit cause same as multiplying by x in the polynomial representation
        if a & 0b1000:  # Checks if bit 3 (the x³ bit) is set to a degree of 3 or higher
            a ^= PRIMITIVE_POLY # if it has grown to degree 3 or higher, reduce it modulo the primitive polynomial
        b >>= 1 # keeps moving to the next bit of b
    return result # = the final product of a and b in GF(8) finally we be done :))

# builds the table of powers of the primitive element alpha = 2.

# In GF(8), the element alpha = 2 (which represents the polynomial x) is "primitive", meaning its powers generate all nonzero elements:
 
        #alpha^0 = 1
        #alpha^1 = 2
        #alpha^2 = 4
        #alpha^3 = 3   (because x^3 = x + 1)
        #alpha^4 = 6   (because x^4 = x^2 + x)
        #alpha^5 = 7   (because x^5 = x^2 + x + 1)
        #alpha^6 = 5   (because x^6 = x^2 + 1)
        #alpha^7 = 1   (cycles back -- the multiplicative group has order 7)
 
    # These 7 nonzero elements are the EVALUATION POINTS of the Reed-Solomon
    # code (paper equation (4) and Section 3.1). Without this table, we
    # can't build the generator matrix Gsym.
 
    # Returns: List of 7 elements [alpha^0, alpha^1, ..., alpha^6]

def build_power_table() -> list:
    ALPHA = 2 # represents polynomial x

    table = []
    power = 1  # Start at alpha^0 = 1

    for i in range(7):  # GF(8) has 7 non-zero elements
        table.append(power)
        power = gf8_multiply(power, ALPHA) 
    return table

POWER_TABLE = build_power_table() # builds the power table once at import time so other modules can use it

ALPHA_POW = {i: POWER_TABLE[i % 7] for i in range(50)}  # build a complete exponent lookup: ALPHA_POW[i] = alpha^i and is useful when computing alpha^(i*j) for the generator matrix.
# Maps exponent i to α^i in GF(8)


# Compute alpha^exponent in GF(8).
# Uses the cyclic property: alpha^7 = 1, so alpha^n = alpha^(n mod 7).
    # For exponent 0: alpha^0 = 1.
 
# Input: The exponent (any non-negative integer)
# Returns: alpha^exponent as a GF(8) element

def power(exponent: int) -> int:
    if exponent == 0:
        return 1
    return ALPHA_POW[exponent % 7]  # The % 7 wraps any exponent back into the range 0–6 where we already have the answer stored.


if __name__ == "__main__":

# Sanity checks for GF(8) arithmetic functions
    print("GF(8) Power Table:")
    print(f"  (alpha^0, ..., alpha^6) = {POWER_TABLE}")
    print(f"  Expected:                 [1, 2, 4, 3, 6, 7, 5]")
    print()

# from Appendix C 
    print("Arithmetic checks:")
    print(f"  5 + 3 = {gf8_add(5, 3)}  (expected 6)")
    print(f"  3 + 3 = {gf8_add(3, 3)}  (expected 0)")
    print(f"  6 * 6 = {gf8_multiply(6, 6)}  (expected 2)")
    print(f"  alpha^7 = {power(7)}  (expected 1, cycles back)")
    