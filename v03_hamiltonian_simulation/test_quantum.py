"""Optional SDK tests: skipped explicitly if Qiskit is unavailable."""
import numpy as np
import pytest
pytest.importorskip('qiskit')
from qiskit.quantum_info import Operator, Statevector
from quantum import pauli_rotation, commuting_circuit, xz_circuit
from main import exact_evolution, pauli_string, X, Z


@pytest.mark.parametrize('label',['I','X','Y','Z','XX','YZ','IX','XI','IZX','III'])
def test_pauli_circuit(label):
    qc = pauli_rotation(label,-0.6,0.8)
    assert np.allclose(Operator(qc).data,exact_evolution(-0.6*pauli_string(label),0.8))


def test_commuting_circuit():
    terms = {'XX':1,'ZZ':0.3,'II':0.2}
    H = sum(c*pauli_string(p) for p,c in terms.items())
    assert np.allclose(Operator(commuting_circuit(terms,0.8)).data,exact_evolution(H,0.8))


@pytest.mark.parametrize('ax,az',[(0.7,0.4),(-0.7,0.4),(0,-1),(0,0)])
def test_xz_circuit(ax,az):
    assert np.allclose(Operator(xz_circuit(ax,az,0.8)).data,exact_evolution(ax*X+az*Z,0.8))


def test_entangled_state():
    assert np.allclose(Statevector.from_instruction(pauli_rotation('XX',1,np.pi/4)).data,
                       np.array([1,0,0,-1j])/np.sqrt(2))
