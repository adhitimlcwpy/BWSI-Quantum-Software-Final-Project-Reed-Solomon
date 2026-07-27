from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
qc = QuantumCircuit(2)
qc.h(0)
qc.measure_all()
print(qc.draw())
sim = AerSimulator()
result = sim.run(qc,shots=1000).result()
counts = result.get_counts()
print(counts)