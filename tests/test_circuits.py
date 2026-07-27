from src.rs_circuit import build_codeWord, apply_errors, syndrome_measurement, message_measurement, build_circuit, get_measurements
from src.rs_code import build_code


message = (0,1,1,0,0,1,0,0,1) #random message
test_codeword = build_codeWord(message) #test to see if the parity encoder works

apply_errors(test_codeword,1) #apply bitflip errors
syndrome_measurement(test_codeword) #testing to see if syndrome works



newtest_message = (0,1,0,1,1,0,0,1,0) # testing build circuit and get measurement

test_codeword = build_circuit(newtest_message,0.3)
print(get_measurements(test_codeword))
