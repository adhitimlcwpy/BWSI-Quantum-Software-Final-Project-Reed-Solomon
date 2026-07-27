from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator


# 3 qubits
# 3 classical bits
qc = QuantumCircuit(3,3)


# ----------------------------
# Step 1: Prepare |ψ>
# ----------------------------

qc.h(0)



# ----------------------------
# Step 2: Create Bell pair
# q1-q2
# ----------------------------

qc.h(1)
qc.cx(1,2)



# ----------------------------
# Step 3: Bell measurement
# ----------------------------

qc.cx(0,1)

qc.h(0)


# Measure Alice's qubits

qc.measure(0,0)
qc.measure(1,1)



# ----------------------------
# Step 4: Bob correction
# ----------------------------

# If c1 = 1:
# X correction

with qc.if_test((qc.clbits[1], True)):
    qc.x(2)


# If c0 = 1:
# Z correction

with qc.if_test((qc.clbits[0], True)):
    qc.z(2)



# ----------------------------
# Step 5: Measure Bob
# ----------------------------

qc.measure(2,2)



print(qc.draw())


sim = AerSimulator()


result = sim.run(
    qc,
    shots=1000
).result()


print(result.get_counts())