"""V03: exact small-system Hamiltonian simulation, without a quantum SDK."""
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
PAULIS = dict(I=I, X=X, Y=Y, Z=Z)


def pauli_string(label):
    """Leftmost letter acts on the most significant qubit (Qiskit convention)."""
    if not label or any(p not in PAULIS for p in label):
        raise ValueError("Expected a nonempty string over IXYZ")
    result = np.ones((1, 1), dtype=complex)
    for p in label:
        result = np.kron(result, PAULIS[p])
    return result


def validate_hamiltonian(H):
    H = np.asarray(H, dtype=complex)
    if (H.ndim != 2 or H.shape[0] != H.shape[1]
            or H.shape[0] == 0 or not np.isfinite(H).all()
            or not np.allclose(H, H.conj().T, atol=1e-12, rtol=0)):
        raise ValueError("Hamiltonian must be a finite Hermitian square matrix")
    return H


def pauli_decomposition(H, tol=1e-12):
    """Educational dense decomposition; small coefficients may be dropped."""
    H = validate_hamiltonian(H)
    n = H.shape[0].bit_length() - 1
    if n < 1 or 2**n != H.shape[0]:
        raise ValueError("Hamiltonian dimension must be 2**n, n >= 1")
    terms = {}
    for letters in product("IXYZ", repeat=n):
        label = "".join(letters)
        coefficient = np.vdot(pauli_string(label), H).real / 2**n
        if abs(coefficient) > tol:
            terms[label] = float(coefficient)
    return terms


def exact_evolution(H, t):
    """Dense classical reference, not a scalable quantum algorithm."""
    H = validate_hamiltonian(H)
    return expm(-1j * t * H)


def spectral_evolution(H, t):
    H = validate_hamiltonian(H)
    values, Q = np.linalg.eigh(H)
    return (Q * np.exp(-1j * t * values)) @ Q.conj().T


def pauli_evolution(label, coefficient, t):
    P = pauli_string(label)
    angle = coefficient * t
    return np.cos(angle) * np.eye(P.shape[0]) - 1j * np.sin(angle) * P


def commute(label_a, label_b):
    """Pauli strings commute iff the number of local anticommutations is even."""
    if (not label_a or len(label_a) != len(label_b)
            or any(p not in PAULIS for p in label_a + label_b)):
        raise ValueError("Expected valid equal-length Pauli strings")
    count = sum(a != b and a != 'I' and b != 'I'
                for a, b in zip(label_a, label_b))
    return count % 2 == 0


def commuting_evolution(terms, t):
    """Exact for pairwise commuting terms, up to floating-point error."""
    if not terms:
        raise ValueError("Provide at least one Pauli term")
    labels = list(terms)
    for i, a in enumerate(labels):
        for b in labels[i:]:
            if not commute(a, b):
                raise ValueError("Noncommuting terms: see V04")
    U = np.eye(2**len(labels[0]), dtype=complex)
    for label, coefficient in terms.items():
        U = pauli_evolution(label, coefficient, t) @ U
    return U


def single_qubit_evolution(ax, ay, az, t):
    """Closed form for H = ax X + ay Y + az Z."""
    H = ax*X + ay*Y + az*Z
    r = np.linalg.norm([ax, ay, az])
    if r == 0:
        return I.copy()
    return np.cos(r*t)*I - 1j*np.sin(r*t)*H/r


def expectation(psi, observable):
    return float(np.vdot(psi, observable @ psi).real)


def main():
    H = 0.7*X + 0.4*Z
    t = 0.8
    print("H =\n", H)
    print("Pauli decomposition:", pauli_decomposition(H))
    print("Closed-form vs expm error:", np.linalg.norm(
        single_qubit_evolution(0.7, 0, 0.4, t)-exact_evolution(H,t), 2))
    terms = {'XX': 1.0, 'ZZ': 0.3}
    H2 = sum(c*pauli_string(p) for p,c in terms.items())
    print("XX and ZZ commute:", commute('XX', 'ZZ'))
    print("Commuting product vs expm error:", np.linalg.norm(
        commuting_evolution(terms, t)-exact_evolution(H2,t), 2))
    psi00 = np.array([1,0,0,0], dtype=complex)
    psi = pauli_evolution('XX', 1, np.pi/4) @ psi00
    print("XX evolution at pi/4:", psi)
    print("Probabilities:", np.abs(psi)**2)
    print("<ZZ>:", expectation(psi, pauli_string('ZZ')))

    # The figures use analytical probabilities, not quantum hardware samples.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = Path(__file__).resolve().parent / 'results'
    out.mkdir(exist_ok=True)
    ts = np.linspace(0, 2*np.pi, 400)
    r = np.hypot(0.7,0.4)
    p1 = (0.7/r)**2*np.sin(r*ts)**2
    plt.figure(figsize=(7,4))
    plt.plot(ts, 1-p1, label='P(0)')
    plt.plot(ts, p1, label='P(1)')
    plt.xlabel('Time t'); plt.ylabel('Probability'); plt.ylim(-.03,1.03)
    plt.title('Single-qubit evolution: H = 0.7X + 0.4Z')
    plt.legend(); plt.grid(alpha=.2); plt.tight_layout()
    plt.savefig(out/'single_qubit.png', dpi=160); plt.close()
    plt.figure(figsize=(7,4))
    plt.plot(ts, np.cos(ts)**2, label='P(00)')
    plt.plot(ts, np.sin(ts)**2, label='P(11)')
    plt.axvline(np.pi/4, linestyle='--', label='Equal probabilities at π/4')
    plt.xlabel('Time t'); plt.ylabel('Probability'); plt.ylim(-.03,1.03)
    plt.title('Two-qubit interaction: H = X⊗X, initial |00⟩')
    plt.legend(); plt.grid(alpha=.2); plt.tight_layout()
    plt.savefig(out/'two_qubit.png', dpi=160); plt.close()


if __name__ == '__main__':
    main()
