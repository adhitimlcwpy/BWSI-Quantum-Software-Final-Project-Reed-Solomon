"""This file implements the syndrome lookup decoder for the binary-expanded Reed-Solomon quantum code
Code parameters are: [n, k, d] = [21, 9, 6] 
which means that there are 21 qubits in total, 9 logical bits, with a minimum distance of 6.
Because the code only protects against X (bit-flip) errors, as assumed in the paper, the quantum decoding problem
becomes identical to the classical decoding problem for the binary code decoding. 
The decode uses: syndrome = H * e^T, where H is the parity check matrix of the code, and e^T is the transpose of 
the error pattern (21 bits). The syndrome is a 12-bit vector, which is used to look up the error pattern in a 
precomputed syndrome table. For more details, see Section 3.5 of the paper."""

# Numpy is necessary for the matrix operations, and is used to compute the syndrome
# from the error pattern.
import numpy as np 
# We import combinations to generate all possible error locations with a given weight.
# For example, combinations(range(5),2) gives [(0,1), (0,2), (0,3), (0,4), (1,2), (1,3), (1,4), (2,3), (2,4), (3,4)]
# which represents "which 2 qubits out of 5 are in error". This is used to generate all possible error patterns of a given weight.
from itertools import combinations 

def syndrome(error, H):
    """Calculates the syndrome of a given error pattern using the parity check matrix H.
        Mathematical formula:
        sigma = H * e^T
        In binary arithmetic, multiplication is modulo 2.
        
        Parameters: 
            error: numpy array of shape (n,), a 21-bit error vector,  
            representing the error pattern (1 for error, 0 for no error), e.g. [0, 1, 0, 0, 1...]
            H: numpy array of shape (12, 21), the parity check matrix of the code
            
        Returns:
            tuple: The syndrome as a tuple of 12 bits, e.g. (0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1)
            
            Note: Why tuple? Cuz python dictionary requires hashable keys, and numpy arrays 
            are not hashable. Tuples are hashable, so we convert the syndrome to a tuple for 
            use as a key in the syndrome table."""

    # Matrix multiplication in binary is done using modulo 2 arithmetic.
    # H @ error gives a 12-element vector.
    # %2 performs G(2) arithmetic, which is equivalent to XOR for binary values.
    # e.g. 1*1 + 0*0 + 1*1 = 2, and 2 % 2 = 0, which is the same as XOR(1,0,1) = 0.

    syndrome_vector = (H @ error) % 2

    # Convert the syndrome vector to a tuple for use as a key in the syndrome table.
    return tuple(syndrome_vector)

def generate_syndrome_table(H):
    """Generates the syndrome lookup table.
        The table stores the mapping: syndrome -> most likely error pattern.
        e.g. (0, 0, 0, 1...) -> [0, 0, 1, 0, 0...]
        The decoder assumes that the most likely error is the one with the minimum Hamming weight
        (i.e., the fewest number of qubits in error).
        Therefore, we can search for error in the order of increasing Hamming weight:
            1. Weight 0: No error (all zeros) 
            2. Weight 1: Single qubit errors (21 possibilities)
            3. Weight 2: Double qubit errors (210 possibilities)
            4. Weight 3: Triple qubit errors (1330 possibilities)
            ...
        This follows the paper's: "Iterating over error patterns of increasing weight..."
        Parameters:
            H: numpy array of shape (12, 21), the parity check matrix of the code
        Returns:
            dictionary: 
                syndrome -> correction vector
    """    

    # Number of physical bits (qubits) in the code
    # H has shaoe: 12 x 21, so number of columns = 21

    n = H.shape[1]  # number of physical bits (qubits)

    # Create empty lookup table. (a dictionary that maps syndrome to error pattern)
    table = {}

    # Step 1: Store the zero-error case (weight 0) in the table.
    # The syndrome of the zero-error case is all zeros.
    # No error: e = 000000000000000000000

    zero = np.zeros(n, dtype=int)  # 21 zeros

    # Syndrome of the zero-error case is: H * 0 = 0.
    # Therefore: 000000000000 maps to 000000000000000000000

    table[syndrome(zero, H)] = zero

    # Step 2: Iterate over error patterns of increasing weight (1, 2, 3, ...)
    # note: weight represents the number of qubits in error (flipped)
    # e.g. 100000... -> weight 1, 110000... -> weight 2, 100110... -> weight 3, etc.

    for weight in range(1, 4):
        # Here, we choose which qubits are in error (flipped) using combinations.
        # e.g. for weight=2, combinations(range(21), 2) gives every possible pair of error locations.
    
        for positions in combinations(range(n), weight):
            # We start with no error

            error = np.zeros(n, dtype=int)  # 21 zeros

            # Put X errors at selected positions.
            # e.g. positions = (2, 5) means qubits 2 and 5 are in error, so we set those positions to 1.
            # thus the bit string becomes: 001001000000000000000

            for pos in positions:
                error[pos] = 1  # flip the qubit at position pos

            # Calculate the syndrome for this error pattern

            s = syndrome(error, H)

            # Important Note:
            #
            # Many different error patterns can produce the same syndrome, because we search from
            # lowest weight to highest weight, we will always store the lowest-weight error pattern:
            # first one found is minimum weight, and we don't overwrite it with higher-weight patterns.
            #
            # This is the maximum-likelihood decoding assumption that was used in the paper:
            # the most likely error is the one with the fewest qubits in error.

            if s not in table:
                table[s] = error  # store the error pattern for this syndrome


    return table

def decode(received, H, lookup):
    """ This functions decodes a received noisy codeword using the syndrome lookup table.
        
        The process is basically like: received bits --> calculate syndrome --> lookup error pattern
        --> remove error

        Parameters:
            received: numpy array of shape (n,), the received codeword (21 bits)
            H: numpy array of shape (12, 21), the parity check matrix of the code
            lookup: dictionary, the syndrome lookup table generated by generate_syndrome_table(H)
        
        Returns:
            numpy array of shape (n,), the corrected codeword (21 bits)
            returns none if the syndrome is not found in the lookup table (i.e., uncorrectable error)
    """
    # Calculate the syndrome of the received codeword
    # If received is a valid codeword (no error), the syndrome will be all zeros.
    # If error occurred, the syndrome will be non-zero, and we can use it to look up the error pattern.

    s = syndrome(received, H)

    # Check whether this syndrome is in the lookup table. If it is, we can correct the error.

    if s not in lookup:
        return None  # syndrome not found or uncorrectable error

    # Retrieve the estimated error.
    # e.g. lookup[(010101)] returns 001000.... ***Check this out***

    correction = lookup[s]

    # Remove the error 
    # In GF(2), substratcion = addition, cuz 1 xor 1 = 0
    # Therefore, corrected = received xor correction

    corrected = (received + correction) % 2

    return corrected

def majority_vote(block):
    """This function decodes one distance-3 repetition code block (3 bits) using majority voting.
        Each logical RS bit is encoded as 3 physical bits, and the repetition code can correct a single bit-flip error.
        e.g. [0, 0, 1] -> [0, 0, 0] (corrected to 0)
             [1, 1, 0] -> [1, 1, 1] (corrected to 1)
             [1, 0, 1] -> [1, 1, 1] (corrected to 1)
             [0, 1, 0] -> [0, 0, 0] (corrected to 0)
        The majority value is chosen as the corrected value for the block."""

    if np.sum(block) >= 2:  # if 2 or more bits are 1, majority is 1
        return 1
    else:
        return 0

def inner_decoder(received):
    """Decode the inner distance-3 repetition code for the 21-bit received codeword.
        Input: received: 63 physical bits
        Output: 21 effective bits (after majority voting on each block of 3 bits)
        
        Tornado architecture: 63 qubits --> devided into 21 groups of 3 --> majority vote
        --> 21 RS bits"""
    decoded = []

    # Every three physical qubits represent one RS bit.

    for i in range(0,63,3):
        block = received[i:i+3]  # take 3 bits
        decoded.append(majority_vote(block))  # append the majority vote result
    return np.array(decoded)  # return as numpy array of shape (21,)

def tornado_decode(received63, H, lookup):
    """This function decodes the received 63 physical bits using the Tornado architecture.
        The Tornado architecture consists of an inner distance-3 repetition code and an outer Reed-Solomon code.
        The inner decoder corrects single bit-flip errors in each block of 3 bits, producing 21 effective bits.
        The outer decoder uses the syndrome lookup table to correct errors in the 21 effective bits.
        
        Input: received 63: 63 physical bits after X noise
        Steps: 1: Inner repetition code decoding (majority vote) --> 21 effective bits
               2: Outer Reed-Solomon code decoding (syndrome lookup) --> corrected 21 bits
               3: Extract 9 logical bits from the corrected 21 bits (the first 9 bits are the logical bits)
    """
    # Inner layer: 
    # Repetition majority vote decoding to correct single bit-flip errors in each block of 3 bits.

    rs_received = inner_decoder(received63)  # 21 effective bits

    # Outer:
    # RS decoder

    corrected = decode(rs_received, H, lookup)  # 21 bits

    if corrected is None:
        return None

    logical_bits = corrected[:9]  # extract the first 9 bits as the logical bits
    return logical_bits  # return the 9 logical bits as a numpy array of shape (9,)