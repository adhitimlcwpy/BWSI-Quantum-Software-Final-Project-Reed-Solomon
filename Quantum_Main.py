import numpy as numpy
import stim
from src.decoder import inner_decoder, decode, generate_syndrome_table
from src.rs_circuit import build_circuit
from src.rs_code import build_code

info = build_code()
H = info['H']
lookup = generate_syndrome_table(H)

message = [0,0,0,0,0,0,0,0,0]


def simulator(p,shots):
    codeword = build_circuit(message,p)
    codeword.append("M", range(63))
    sampler = codeword.compile_sampler()
    results = sampler.sample(shots = shots)
    failures = 0
    for results in results:
        effective = inner_decoder(numpy.array(results, dtype=int))
        corrected = decode(effective, H, lookup)
        if corrected is None or not numpy.array_equal(corrected[:9], numpy.array(message)):
            failures += 1
    return failures / shots

if __name__ == "__main__":
    for p in [0.036, 0.06, 0.1]:
        rates = simulator(p, shots=100000)
        print(f"p={p}: quantum pL = {rates:.6f}")
        



