from src.rs_decoder import weight1_syndrome, weight2_syndrome, weight3_syndrome, fix_errors
from src.rs_circuit import build_circuit, get_measurements


message = [0,1,1,0,0,1,0,0,1]   # changed: list instead of tuple (tuples can't be edited)
test_codeword = build_circuit(message,0.1)
result = get_measurements(test_codeword)
syndrome = result['syndrome']
received_message = result['message']   # added: use the actually-received message

fix_errors(weight1_syndrome(syndrome), received_message)
fix_errors(weight2_syndrome(syndrome), received_message)
fix_errors(weight3_syndrome(syndrome), received_message)

print(received_message)


