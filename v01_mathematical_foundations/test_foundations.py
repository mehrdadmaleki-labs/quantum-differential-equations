import numpy as np
import pytest

from main import (
    I, X, Y, Z,
    H_GATE,
    ket_0, ket_1,
    inner_product,
    normalize,
    adjoint,
    is_hermitian,
    is_unitary,
    commutator,
    spectral_decomposition,
    tensor_product,
    time_evolution,
    evolve_state,
    measurement_probabilities
)


def test_inner_product():
    u = np.array([1, 1j])
    v = np.array([2, 3])

    assert np.isclose(
        inner_product(u, v),
        2 - 3j
    )


def test_normalization():
    v = np.array([1, 1j])

    assert np.isclose(
        np.linalg.norm(normalize(v)), 1
    )


def test_zero_vector():
    with pytest.raises(ValueError):
        normalize(np.zeros(2))


def test_pauli_hermitian():
    for A in [X, Y, Z]:
        assert is_hermitian(A)


def test_pauli_unitary():
    for A in [X, Y, Z]:
        assert is_unitary(A)


def test_pauli_squared():
    for A in [X, Y, Z]:
        assert np.allclose(A @ A, I)


def test_commutator():
    assert np.allclose(
        commutator(X, Y),
        2j * Z
    )


def test_spectral_decomposition():
    eigenvalues, Q = spectral_decomposition(X)

    reconstructed = (
        Q @ np.diag(eigenvalues) @ adjoint(Q)
    )

    assert np.allclose(reconstructed, X)


def test_hadamard():
    psi = H_GATE @ ket_0

    assert np.allclose(
        psi,
        np.array([1, 1]) / np.sqrt(2)
    )


def test_tensor_product():
    result = tensor_product(ket_0, ket_1)

    assert np.allclose(
        result,
        np.array([0, 1, 0, 0])
    )


def test_unitary_evolution():
    U = time_evolution(X, np.pi / 4)

    assert is_unitary(U)


def test_analytical_exponential():
    t = np.pi / 4

    numerical = time_evolution(X, t)

    analytical = (
        np.cos(t) * I
        - 1j * np.sin(t) * X
    )

    assert np.allclose(numerical, analytical)


def test_evolution_preserves_norm():
    psi = evolve_state(X, ket_0, np.pi / 4)

    assert np.isclose(np.linalg.norm(psi), 1)


def test_measurement_probabilities():
    psi = evolve_state(X, ket_0, np.pi / 4)

    probabilities = measurement_probabilities(psi)

    assert np.allclose(probabilities, [0.5, 0.5])
    assert np.isclose(np.sum(probabilities), 1)


def test_evolution_group_property():
    t1 = 0.3
    t2 = 0.7

    U1 = time_evolution(X, t1)
    U2 = time_evolution(X, t2)
    U12 = time_evolution(X, t1 + t2)

    assert np.allclose(U1 @ U2, U12)