import random

def expand_bits(input_bits):
    output = [] # creates an empty list to store the scaled bits
    for item in input_bits:
        output.extend([item] * 3) # this scales 21 bits to 63
    return output # tested this function to confirm it expands 21 bits to 63

def apply_noise(bits, p):
    output = []
    for item in bits:
        if random.random() < p:  # random p % of the time, flip the bit
            new_item = 1 - item
        else:
            new_item = item
        output.append(new_item)
    return output

def run_one_shot_code(codeword_21, p):
    expanded = expand_bits(codeword_21)
    noisy = apply_noise(expanded, p)
    return noisy


