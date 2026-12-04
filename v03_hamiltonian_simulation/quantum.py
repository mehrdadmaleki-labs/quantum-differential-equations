"""V03: exact circuits for Pauli terms and commuting sums, using Qiskit."""
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, Statevector
from main import commute, exact_evolution, pauli_string, X, Z


def pauli_rotation(label, coefficient, t):
    """Implement exp(-i coefficient t P) using basis changes and parity."""
    if not label or any(p not in 'IXYZ' for p in label):
        raise ValueError('Expected a nonempty Pauli string over IXYZ')
    qc = QuantumCircuit(len(label))
    active = [(q,p) for q,p in enumerate(reversed(label)) if p != 'I']
    angle = 2*coefficient*t
    if not active:
        qc.global_phase = -coefficient*t
        return qc
    # Transform X and Y eigenbases to the Z basis.
    for q,p in active:
        if p == 'X':
            qc.h(q)
        elif p == 'Y':
            qc.sdg(q)
            qc.h(q)
    target = active[-1][0]
    controls = [q for q,_ in active[:-1]]
    # Compute parity onto target, apply phase, uncompute parity.
    for q in controls:
        qc.cx(q, target)
    qc.rz(angle, target)
    for q in reversed(controls):
        qc.cx(q, target)
    # Inverse basis changes.
    for q,p in active:
        if p == 'X':
            qc.h(q)
        elif p == 'Y':
            qc.h(q)
            qc.s(q)
    return qc


def commuting_circuit(terms, t):
    if not terms:
        raise ValueError('Provide at least one Pauli term')
    labels = list(terms)
    for i,a in enumerate(labels):
        for b in labels[i:]:
            if not commute(a,b):
                raise ValueError('Noncommuting terms require a different method')
    qc = QuantumCircuit(len(labels[0]))
    for label, coefficient in terms.items():
        qc.compose(pauli_rotation(label, coefficient, t), inplace=True)
    return qc


def xz_circuit(ax, az, t):
    """Exact one-qubit simulation for H = ax X + az Z, even though X,Z do not commute."""
    r = np.hypot(ax, az)
    qc = QuantumCircuit(1)
    if r == 0:
        return qc
    beta = np.arctan2(ax, az)
    qc.ry(-beta, 0)
    qc.rz(2*r*t, 0)
    qc.ry(beta, 0)
    return qc


def main():
    t = 0.8
    qc = xz_circuit(0.7,0.4,t)
    print(qc.draw(output='text'))
    print('Single-qubit operator error:', np.linalg.norm(
        Operator(qc).data-exact_evolution(0.7*X+0.4*Z,t), 2))
    qc = pauli_rotation('XX', 1.0, np.pi/4)
    print(qc.draw(output='text'))
    print('Statevector:', Statevector.from_instruction(qc).data)
    terms = {'XX':1.0, 'ZZ':0.3}
    qc = commuting_circuit(terms,t)
    H = sum(c*pauli_string(p) for p,c in terms.items())
    print('Commuting circuit error:', np.linalg.norm(
        Operator(qc).data-exact_evolution(H,t),2))
    print('Circuit gate counts (before transpilation):', qc.count_ops())


if __name__ == '__main__':
    main()
