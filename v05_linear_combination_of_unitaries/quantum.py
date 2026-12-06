"""Qiskit circuit reference; dense gate synthesis is educational only."""
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import UnitaryGate
from main import normalize_terms, prepare


def lcu_circuit(terms):
    alpha, weights, unitaries = normalize_terms(terms)
    d = unitaries[0].shape[0]
    if d < 2 or d & (d-1):
        raise ValueError('System dimension must be a power of two >= 2')
    n = d.bit_length()-1
    a = len(weights).bit_length()-1
    system = list(range(n))
    ancilla = list(range(n, n+a))
    qc = QuantumCircuit(n+a)
    if not a:
        qc.append(UnitaryGate(unitaries[0], label='U0'), system)
        return alpha, qc
    p = UnitaryGate(prepare(weights), label='PREPARE')
    qc.append(p, ancilla)
    for j, (weight, u) in enumerate(zip(weights, unitaries)):
        if weight == 0:
            continue
        # Open controls via explicit X masks; little-endian bit j.
        zeros = [q for k, q in enumerate(ancilla) if not ((j >> k) & 1)]
        for q in zeros:
            qc.x(q)
        qc.append(UnitaryGate(u, label=f'U{j}').control(a), ancilla + system)
        for q in zeros:
            qc.x(q)
    qc.append(p.inverse(), ancilla)
    return alpha, qc


def two_term_xz(c_x=0.7, c_z=0.3):
    """Explicit 2-qubit elementary circuit for strictly positive X,Z weights."""
    if not np.isfinite(c_x+c_z) or c_x <= 0 or c_z <= 0:
        raise ValueError('Expected positive finite coefficients')
    alpha = c_x+c_z
    theta = 2*np.arctan2(np.sqrt(c_z), np.sqrt(c_x))
    qc = QuantumCircuit(2)
    qc.ry(theta, 1)
    qc.x(1)
    qc.cx(1, 0)
    qc.x(1)
    qc.cz(1, 0)
    qc.ry(-theta, 1)
    return alpha, qc


if __name__ == '__main__':
    from qiskit.quantum_info import Operator
    a, qc = two_term_xz()
    print(qc.draw())
    print('alpha times encoded block:\n', a*Operator(qc).data[:2, :2])
