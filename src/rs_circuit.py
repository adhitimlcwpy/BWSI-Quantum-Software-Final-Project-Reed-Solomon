from src.rs_code import build_code;
import stim
import random


#1 create the codeword given the message
#2 apply errors to the codeword at random



information = build_code()
P = information['P']
H = information['H']

#creating the codeword
def build_codeWord(message):
    codeword = stim.Circuit()
    codeword.append("R",range(63))
    
    for i in range(9):
        if message[i] == 1:
            codeword.append("X",[3*i+0]) 
            codeword.append("X",[3*i+1])
            codeword.append("X",[3*i+2]) #sets first 9 qubits in codeword equal to the message
    for j in range(12):
        for i in range(9): 
            if P[i][j] == 1: #iterating through the P array
                codeword.append("CX", [3*i,3*(j+9)])
                codeword.append("CX", [3*i,3*(j+9)+1])
                codeword.append("CX", [3*i,3*(j+9)+2]) #if the P value is 1, CNOT(message, parity)

    return codeword


def apply_errors(codeword,p):   #randomly flips bits based on decimal p
    for i in range(63):
            codeword.append("X_ERROR",[i], p)

def build_circuit(message,p):
     codeword = build_codeWord(message)
     apply_errors(codeword,p)
     return codeword






    


                

    

           

    
     




