import numpy as np
from scipy.linalg import expm


# ==========================================
# 1. Inner product and normalisation
# ==========================================

def inner_product(u, v):
    return np.vdot(u, v)


def normalize(v):
    norm = np.linalg.norm(v)

    if norm == 0:
        raise ValueError("Cannot normalize a zero vector")

    return v / norm


# ==========================================
# 2. Linear operators
# ==========================================

def adjoint(A):
    return A.conj().T


def is_hermitian(A):
    return np.allclose(adjoint(A), A)


def is_unitary(U):
    identity = np.eye(U.shape[0])

    return np.allclose(adjoint(U) @ U, identity)


def commutator(A, B):
    return A @ B - B @ A


# ==========================================
# 3. Quantum states
# ==========================================

ket_0 = np.array([1, 0], dtype=complex)
ket_1 = np.array([0, 1], dtype=complex)


# ==========================================
# 4. Pauli operators
# ==========================================

I = np.eye(2, dtype=complex)

X = np.array([
    [0, 1],
    [1, 0]
], dtype=complex)

Y = np.array([
    [0, -1j],
    [1j, 0]
], dtype=complex)

Z = np.array([
    [1, 0],
    [0, -1]
], dtype=complex)


# ==========================================
# 5. Hadamard operator
# ==========================================

H_GATE = np.array([
    [1, 1],
    [1, -1]
], dtype=complex) / np.sqrt(2)


# ==========================================
# 6. Spectral decomposition
# ==========================================

def spectral_decomposition(H):
    if not is_hermitian(H):
        raise ValueError("Operator must be Hermitian")

    eigenvalues, eigenvectors = np.linalg.eigh(H)

    return eigenvalues, eigenvectors


# ==========================================
# 7. Tensor product
# ==========================================

def tensor_product(u, v):
    return np.kron(u, v)


# ==========================================
# 8. Hamiltonian evolution
# ==========================================

def time_evolution(H, t):
    if not is_hermitian(H):
        raise ValueError("Hamiltonian must be Hermitian")

    return expm(-1j * H * t)


def evolve_state(H, psi, t):
    U = time_evolution(H, t)

    return U @ psi


def measurement_probabilities(psi):
    return np.abs(psi) ** 2


# ==========================================
# 9. Numerical experiments
# ==========================================

def main():

    # Inner product
    u = np.array([1, 1j])
    v = np.array([2, 3])

    print("Inner product:", inner_product(u, v))

    # Normalisation
    psi = normalize(u)

    print("\nNormalized state:", psi)
    print("Norm:", np.linalg.norm(psi))

    # Pauli operators
    print("\nX is Hermitian:", is_hermitian(X))
    print("X is unitary:", is_unitary(X))

    print("\nCommutator [X, Y]:")
    print(commutator(X, Y))

    # Spectral decomposition
    eigenvalues, Q = spectral_decomposition(X)

    print("\nEigenvalues:", eigenvalues)
    print("Eigenvectors:\n", Q)

    # Hadamard transformation
    plus = H_GATE @ ket_0

    print("\nHadamard state:", plus)
    print("Probabilities:",
          measurement_probabilities(plus))

    # Tensor product
    ket_01 = tensor_product(ket_0, ket_1)

    print("\nTensor product |01>:", ket_01)

    # Entangled state
    bell = (
        tensor_product(ket_0, ket_0)
        + tensor_product(ket_1, ket_1)
    ) / np.sqrt(2)

    print("\nBell state:", bell)

    # Hamiltonian evolution
    t = np.pi / 4

    U = time_evolution(X, t)
    final_state = evolve_state(X, ket_0, t)

    print("\nEvolution operator:\n", U)
    print("Evolution is unitary:", is_unitary(U))
    print("Final state:", final_state)
    print("Probabilities:",
          measurement_probabilities(final_state))


if __name__ == "__main__":
    main()