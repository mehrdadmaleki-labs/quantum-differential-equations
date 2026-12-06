import numpy as np
import pytest
from scipy.linalg import expm
from main import (I, X, Y, Z, pauli, pauli_terms, normalize_terms, prepare,
                  lcu_unitary, target_matrix, postselect, taylor_terms,
                  taylor_error_bound, oblivious_step)


@pytest.mark.parametrize('terms', [[(.7,X),(.3,Z)], [(1j,X),(-.2,Z),(.5,Y)], [(2,I)], [(0,X),(1,Y)], [(1,X),(-1,X)], pauli_terms([(.8,'XX'),(.6,'ZI'),(-.3,'IZ')])])
def test_encoded_block(terms):
    alpha, w = lcu_unitary(terms)
    d = terms[0][1].shape[0]
    np.testing.assert_allclose(w.conj().T@w, np.eye(len(w)), atol=1e-12)
    np.testing.assert_allclose(alpha*w[:d,:d], target_matrix(terms), atol=1e-12)


@pytest.mark.parametrize('weights', [[.7,.3], [1,0,0,0], [1,1e-16], [1,2,3,0], [0,1]])
def test_prepare(weights):
    p = prepare(weights)
    np.testing.assert_allclose(p.T@p, np.eye(len(weights)), atol=1e-12)
    np.testing.assert_allclose(p[:,0], np.sqrt(np.array(weights)/sum(weights)), atol=1e-12)


def test_postselection():
    p, out, state = postselect([(.7,X),(.3,Z)], [1,0])
    assert p == pytest.approx(.58)
    np.testing.assert_allclose(out, [.3/np.sqrt(.58),.7/np.sqrt(.58)])
    assert np.linalg.norm(state) == pytest.approx(1)


def test_zero_success():
    p, out, _ = postselect([(1,X),(-1,X)], [1,0])
    assert p < 1e-25 and out is None


@pytest.mark.parametrize('t', [-.2,0,.2])
@pytest.mark.parametrize('k', range(5))
def test_taylor(t,k):
    terms = [(.7,X),(.4,Z)]
    h = target_matrix(terms)
    from math import factorial
    expected = sum(np.linalg.matrix_power(-1j*t*h,j)/factorial(j) for j in range(k+1))
    expanded = taylor_terms(terms,t,k)
    approx = target_matrix(expanded)
    np.testing.assert_allclose(approx, expected, atol=1e-12)
    assert np.linalg.norm(approx-expm(-1j*t*h),2) <= taylor_error_bound(terms,t,k)+1e-12


def test_taylor_block():
    terms = taylor_terms([(.7,X),(.4,Z)], .2, 2)
    alpha,w = lcu_unitary(terms)
    np.testing.assert_allclose(alpha*w[:2,:2], target_matrix(terms), atol=1e-12)


def test_oblivious_amplification():
    # alpha=2, target=I: cancellation pair contributes no target.
    alpha,w = lcu_unitary([(1,I),(.5,X),(-.5,X)])
    assert alpha == 2
    np.testing.assert_allclose(oblivious_step(w,2)[:2,:2], I, atol=1e-12)


@pytest.mark.parametrize('terms', [[], [(0,X)], [(1,2*X)], [(1,X),(1,np.eye(4))], [(np.nan,X)]])
def test_invalid(terms):
    with pytest.raises(ValueError):
        normalize_terms(terms)


def test_limit():
    with pytest.raises(ValueError):
        taylor_terms([(1,X),(1,Z)], 1, 20)
