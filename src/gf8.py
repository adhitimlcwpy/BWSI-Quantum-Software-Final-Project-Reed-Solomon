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

