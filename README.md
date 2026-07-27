<<<<<<< HEAD
# reed_solomon
Git setup test by William
=======
# Biased-Noise Quantum Reed–Solomon Codes and a Tornado Concatenation for Cat Qubits

## Notes
### Log your tests on the images folder once they pass to ensure all components of the circuit are working if having issues with debugging also paste screenshots here so the TAs or teammates can help out or Discord whatever is convienent !!

## Schedule 
### 7.23 Thursday 
#### Understand the paper, break down the implementation into tasks, assign tasks, and determine inputs + outputs for each task 

### 7.24 Friday
#### Start coding and figure out what things we need to familiarize ourselves with in order to build the different components finish at least ⅕ of the tasks

### 7.25 - 7.26 Weekend
#### Can call on Saturday to work, finish up a decent chunk of the implementation should be done with ⅘ of the tasks by Monday 

### 7.27 Monday
#### Finish up the last of the tasks if there were any major issues with the code and testing we noted ask TAs for that and fix them. Should be done with all the tasks here, and start on using the built-in resource estimator and recording results do we want to testing with the real quantum computers??

### 7.28 Tuesday
#### Start doing final checks and testing/simulations run and finish up using  the built-in resource estimator to obtain precise metrics for the computational resources required by your program, and/or run your program on a real quantum computer and capture the results.

### 7.29 Wednesday
#### Work on the script for video, include TAs for fun, record your parts, edit together 

### 7.30 Thursday (Code Due)
#### Submit code and continue working on video presentation. 

### 7.31 Friday (Video Due)
#### Submit video presentation and CELEBRATE YAY!!!

## Tasks (mark once your done)

### 1. define finite field engine (GF(8)) (Adhiti) --> Finished + ran tests sucessfully
#### implement GF(8) addition
#### implement GF(8) multiplication
#### build a power table ( gives you the evaluation points of the Reed-Solomon code, and without those you can't build Gsym.)

### 2. Reed-Solomon mechanism - finish by Saturday afternoon (Adhiti)
#### construct symbol generator matrix 
#### apply binary expansion to G(sym) to get G(bin) (AKA binary generator matrix)
#### apply Gaussian elimination and column permutation to get systematic form 
#### compute a parity-check matrix H 
#### verify that minimum distance = 6  and that [n,k,d] = [21, 9, 6]

### 3. build the RS encoder circuit (Philip)
#### create the quantum register
#### build the encoder subcircuit
#### each data qubit independently gets hit by an X error with probability p (in qiskit known as noise models??)
#### build the syndrome measurement subcircuit
#### measure the 9 message qubits
#### run unit tests and decode 

### 4. build lookup decoder (Philip)
#### build syndrome lookup table
#### write the decode function

### 5. build tornado architecture (Sarah Kate)
#### build inner distance-three repetition code
#### apply X errors with probability p to each of the 63 physical qubits again same as 4c

### 6. two-stage decoder (William. Li)
#### inner decoding (majority vote)
#### outer decoding (RS syndrome-lookup table)
#### record  failure - compare the 9 decoded bits to the expected all-zero message. any disagreement is a logical failure.

### 7. monte-carlo sampling (Sarah Kate)
#### choosing p → choose p values logarithmically spaced from 10⁻³ to 10⁻¹ (e.g., 10–15 points). for each p, run at least 10⁵ shots (10⁶ or more at low p where failures are rare).
#### compute logical error rates
#### verify stabilizer commutativity (since they all Z-type they should)

### These steps work but decoder and implementing biased noise model comes last...






>>>>>>> origin/main
