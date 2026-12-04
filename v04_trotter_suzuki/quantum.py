"""Translate the same chronological product formula into elementary gates."""
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator
from main import evolution_schedule, validate_terms, exact_evolution, operator_error, EXAMPLES


def append_pauli_rotation(qc, label, angle):
    # Qiskit basis ordering: rightmost Pauli corresponds to qubit 0.
    active = [(q,p) for q,p in enumerate(reversed(label)) if p != 'I']
    if angle == 0:
        return
    if not active:
        qc.global_phase -= angle
        return
    for q,p in active:
        if p == 'X':
            qc.h(q)
        elif p == 'Y':
            qc.sdg(q); qc.h(q)
    target = active[-1][0]
    controls = [q for q,p in active[:-1]]
    for q in controls:
        qc.cx(q,target)
    qc.rz(2*angle,target)
    for q in reversed(controls):
        qc.cx(q,target)
    for q,p in active:
        if p == 'X':
            qc.h(q)
        elif p == 'Y':
            qc.h(q); qc.s(q)


def trotter_circuit(terms,t,reps,order=1):
    qc = QuantumCircuit(validate_terms(terms))
    for label,angle in evolution_schedule(terms,t,reps,order):
        append_pauli_rotation(qc,label,angle)
    return qc


def main():
    terms=EXAMPLES['two_qubit']
    for order in (1,2,4):
        qc=trotter_circuit(terms,1.0,4,order)
        print(f'Order {order}: error={operator_error(Operator(qc).data,exact_evolution(terms,1.0)):.6e}')
        print('Raw gate counts:',qc.count_ops(),'depth:',qc.depth())
    print(trotter_circuit(EXAMPLES['single_qubit'],1.,1,2).draw())


if __name__=='__main__':
    main()
