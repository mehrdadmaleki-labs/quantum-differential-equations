import numpy as np
import pytest
pytest.importorskip('qiskit')
from qiskit.quantum_info import Operator
from quantum import lcu_circuit, two_term_xz
from main import X,Y,Z,I,pauli_terms,target_matrix

@pytest.mark.parametrize('terms', [[(.7,X),(.3,Z)], [(1j,X),(-.2,Z),(.5,Y)], [(2,I)], [(1,X),(-1,X)], pauli_terms([(.8,'XX'),(.6,'ZI'),(-.3,'IZ')])])
def test_circuit_block(terms):
    alpha,qc = lcu_circuit(terms)
    d = terms[0][1].shape[0]
    w = Operator(qc).data
    np.testing.assert_allclose(alpha*w[:d,:d],target_matrix(terms),atol=1e-8)
    np.testing.assert_allclose(w.conj().T@w,np.eye(len(w)),atol=1e-8)


def test_elementary_circuit():
    alpha,qc = two_term_xz()
    np.testing.assert_allclose(alpha*Operator(qc).data[:2,:2],.7*X+.3*Z,atol=1e-10)
