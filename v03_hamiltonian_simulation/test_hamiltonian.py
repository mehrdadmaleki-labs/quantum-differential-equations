import numpy as np
import pytest
from main import (I,X,Y,Z,pauli_string,pauli_decomposition,exact_evolution,
                  spectral_evolution,pauli_evolution,commute,commuting_evolution,
                  single_qubit_evolution,expectation)


def test_pauli_basis_orthogonality():
    for a in 'IXYZ':
        for b in 'IXYZ':
            assert np.isclose(np.vdot(pauli_string(a),pauli_string(b)),2*(a==b))


def test_decomposition():
    H = 0.2*pauli_string('II') + 0.7*pauli_string('XY') - 0.4*pauli_string('ZI')
    terms = pauli_decomposition(H)
    assert terms == pytest.approx({'II':0.2,'XY':0.7,'ZI':-0.4})
    assert np.allclose(sum(c*pauli_string(p) for p,c in terms.items()),H)


def test_invalid_hamiltonian():
    with pytest.raises(ValueError):
        exact_evolution([[0,1],[0,0]],1)


def test_spectral_evolution():
    H = X+0.2*Y+0.3*Z
    assert np.allclose(spectral_evolution(H,0.8),exact_evolution(H,0.8))


def test_unitarity():
    U = exact_evolution(X+Z,0.8)
    assert np.allclose(U.conj().T@U,I)


@pytest.mark.parametrize('label',['I','Y','XX','XY','IZX'])
def test_pauli_exponential(label):
    assert np.allclose(pauli_evolution(label,-0.6,0.8),exact_evolution(-0.6*pauli_string(label),0.8))


def test_commutation():
    assert commute('XX','ZZ')
    assert not commute('XI','ZI')
    assert not commute('X','Z')


def test_commuting_product():
    terms = {'XX':1.0,'ZZ':0.3}
    H = sum(c*pauli_string(p) for p,c in terms.items())
    assert np.allclose(commuting_evolution(terms,0.8),exact_evolution(H,0.8))


def test_noncommuting_rejected():
    with pytest.raises(ValueError):
        commuting_evolution({'X':1,'Z':1},0.8)


def test_single_qubit_closed_form():
    assert np.allclose(single_qubit_evolution(0.7,-0.2,0.4,0.8),exact_evolution(0.7*X-0.2*Y+0.4*Z,0.8))
    assert np.allclose(single_qubit_evolution(0,0,0,1),I)


def test_entangled_evolution():
    psi = pauli_evolution('XX',1,np.pi/4) @ np.array([1,0,0,0])
    assert np.allclose(psi,np.array([1,0,0,-1j])/np.sqrt(2))
    assert np.isclose(expectation(psi,pauli_string('ZZ')),1)
    assert np.linalg.matrix_rank(psi.reshape(2,2)) == 2
