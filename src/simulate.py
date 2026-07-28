import numpy as np
from src.tornado_circuit import run_one_shot_code
from src.decoder import tornado_decode, generate_syndrome_table
from src.rs_code import build_code
from src.rs_code import build_code, verify_stabilizers_commute

code = build_code()
H = code['H']
lookup = generate_syndrome_table(H)

print("All stabilizers Z-type (commute):", verify_stabilizers_commute(H))

def run_monte_carlo(p, H, lookup, N):
    failed = 0 # set number of failures to 0, then add 1 for each iteration that fails
    codeword_21 = [0] * 21
    original_nine_bits = [0] * 9
    
    for index in range(N):
        noisy_63 = run_one_shot_code(codeword_21, p)  #defining these and calling back to code in decoder
        decoded = tornado_decode(noisy_63, H, lookup)

        if decoded is None:
            failed += 1 #adds one to the fail count if the decoding is None
        else:
            if not np.array_equal(decoded, original_nine_bits):
                failed += 1
    true_prob = failed/N
    return true_prob

p_values = np.logspace(-3, -1, 10) # logarithmically spaced p-values
N = 100000 #set number of trials

results = []  

for p in p_values:
    rate = run_monte_carlo(p, H, lookup, N)
    results.append((p, rate))

print(results)

