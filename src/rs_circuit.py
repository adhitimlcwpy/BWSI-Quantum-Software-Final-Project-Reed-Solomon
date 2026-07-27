from src.rs_code import build_code;
from qiskit import QuantumCircuit, ClassicalRegister, QuantumRegister
import random
from qiskit.providers.basic_provider import BasicSimulator

#1 create the codeword given the message
#2 apply errors to the codeword at random



information = build_code()
P = information['P']
H = information['H']

#creating the codeword
def build_codeWord(message):
    codeword = QuantumCircuit(21) #9 message qubits, 12 parity qubits, 
    for i in range(9):
        if message[i] == 1:
            codeword.x(i)  #sets first 9 qubits in codeword equal to the message
    for j in range(12):
        for i in range(9): 
            if P[i][j] == 1: #iterating through the P array
                codeword.cx(i,9+j) #if the P value is 1, CNOT(message, parity)

    return codeword


def apply_errors(codeword,p):   #randomly flips bits based on decimal p
    for i in range(21):
        number = random.random() #generates random number, if less than p, bitflip
        if number < p:
            codeword.x(i)

def syndrome_measurement(codeword): #generates a 12 int (0 or 1) array of the syndrome 
    ancilla = QuantumRegister(1) #creates ancillas used to measure each syndrome value
    syndrome = ClassicalRegister(12) #creates bits used to hold syndrome value.
    codeword.add_register(ancilla)
    codeword.add_register(syndrome)
    value = 0  
    for i in range(12): #iterates through the rows of H
        for j in range(21): #iterates through the columns of H 
            if H[i][j] == 1: 
                codeword.cx(j,ancilla[0]) #cnots the qubit onto the ancilla 
        codeword.measure(ancilla[0],syndrome[i]) #measures each qubit and puts that value into the bit.
        codeword.reset(ancilla[0])

def message_measurement(codeword):
    measured_message = ClassicalRegister(9)
    codeword.add_register(measured_message)
    for i in range(9):
        codeword.measure(i,measured_message[i])
    return codeword

#builds the whole circuit given a mesasge and probability
def build_circuit(message,p):
    codeword = build_codeWord(message)
    apply_errors(codeword,p)
    syndrome_measurement(codeword)
    message_measurement(codeword)
    return codeword

def get_measurements(codeword): #returns the measurements of the message and syndrome.
    simulator = BasicSimulator()  #runs the simulation to get measurement values
    job = simulator.run(codeword, shots = 1) #runs the simulation once on codeword
    count = job.result().get_counts() #
    bitstring = list(count.keys())[0]
    bitstring = bitstring.replace(' ', '')
    bitstring = [int(bits) for bits in bitstring[::-1]]

    return {
        'syndrome' : bitstring[:12],
        'message'  : bitstring[12:21]
    }

    


    


                

    

           

    
     




