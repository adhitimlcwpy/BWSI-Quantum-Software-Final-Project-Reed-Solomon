from src.rs_code import build_code
import numpy as np

information = build_code()
H = information['H']
H = np.array(H) #turns these arrays into numpy 

def weight1_syndrome(syndrome): #find syndrome if it is weight 1
    array = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0] #21 bit array of your qubits and parity
    for i in range(21):
        array[i] += 1
        test_syndrome = (H @ array)%2
        if np.array_equal(test_syndrome, syndrome):
            return i #this tells you where the error was
        array = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]

def weight2_syndrome(syndrome): #find syndrome if it is weight 2
    array = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0] #21 bit array of your qubits and parity
    for i in range(21):
        for j in range(i+1,21): #apply the errors
            array[i] += 1 
            array[j] += 1
            test_syndrome = (H @ array)%2 # multiply H with the errored bits
            if np.array_equal(test_syndrome, syndrome):
                return [i,j] #this tells you where the errors were If there were any
            array = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]

def weight3_syndrome(syndrome): #find syndrome if it is weight 3
    array = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0] #21 bit array of your qubits and parity
    for i in range(21):
        for j in range(i+1,21): #apply the errors
            for k in range (j+1,21):
                array[i] += 1 
                array[j] += 1
                array[k] += 1
                test_syndrome = (H @ array) %2 # multiply H with the errored bits
                if np.array_equal(test_syndrome, syndrome):
                    return [i,j,k] #this tells you where the errors were If there were any
                array = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
            
def fix_errors(array, message): 
    if array is None:          #skip when no match found at this weight
        return
    if isinstance(array, int): #weight1 error
        array = [array]
    for index in array:
        if index < 9:           #skip parity positions (9-20)
            message[index] = (message[index]+1) %2
    
        
