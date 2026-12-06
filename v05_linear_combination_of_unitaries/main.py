"""Small dense reference implementation of LCU; not a scalable simulator.
Tensor convention: ancilla is the left (most significant) factor.
"""
from itertools import product
from math import factorial
import numpy as np
from scipy.linalg import expm

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
PAULIS = dict(I=I, X=X, Y=Y, Z=Z)


def pauli(label):
    if not label or any(p not in PAULIS for p in label):
        raise ValueError('Expected a nonempty Pauli string')
    result = np.ones((1, 1), dtype=complex)
    for p in label:
        result = np.kron(result, PAULIS[p])
    return result


def pauli_terms(terms):
    return [(c, pauli(label)) for c, label in terms]


def normalize_terms(terms):
    """Absorb coefficient phases into unitaries; pad with identity."""
    terms = list(terms)
    if not terms:
        raise ValueError('At least one term required')
    weights, unitaries = [], []
    d = None
    for c, u in terms:
        c, u = complex(c), np.asarray(u, dtype=complex)
        if u.ndim != 2 or u.shape[0] != u.shape[1] or not u.shape[0]:
            raise ValueError('Expected square matrices')
        d = u.shape[0] if d is None else d
        if u.shape != (d, d) or not np.all(np.isfinite(u)) or not np.allclose(u.conj().T @ u, np.eye(d), atol=1e-10, rtol=0):
            raise ValueError('Matrices must be same-sized and unitary')
        if not np.isfinite(c):
            raise ValueError('Nonfinite coefficient')
        if abs(c) > 0:
            weights.append(abs(c))
            unitaries.append((c / abs(c)) * u)
    alpha = sum(weights)
    if not np.isfinite(alpha) or alpha == 0:
        raise ValueError('Coefficient 1-norm must be positive and finite')
    size = 1 << (len(weights)-1).bit_length()
    weights += [0.] * (size-len(weights))
    unitaries += [np.eye(d, dtype=complex)] * (size-len(unitaries))
    return alpha, np.array(weights), unitaries


def prepare(weights):
    """Householder reflection mapping |0> to sqrt(weights/sum(weights))."""
    w = np.asarray(weights, dtype=float)
    if w.ndim != 1 or not w.size or np.any(w < 0) or not np.all(np.isfinite(w)) or not np.isfinite(w.sum()) or w.sum() <= 0:
        raise ValueError('Expected nonnegative finite weights with positive sum')
    p = np.sqrt(w / w.sum())
    e0 = np.zeros_like(p)
    e0[0] = 1
    v = e0 - p
    # Stable first component, avoiding cancellation when p[0] ~ 1.
    v[0] = np.dot(p[1:], p[1:]) / (1 + p[0])
    norm = np.linalg.norm(v)
    if norm == 0:
        return np.eye(len(w))
    v /= norm
    return np.eye(len(w)) - 2*np.outer(v, v)


def select(unitaries):
    """Block diagonal SELECT, in ancilla-major basis order."""
    from scipy.linalg import block_diag
    return block_diag(*unitaries)


def lcu_unitary(terms):
    alpha, weights, unitaries = normalize_terms(terms)
    p = prepare(weights)
    pi = np.kron(p, np.eye(unitaries[0].shape[0]))
    return alpha, pi.conj().T @ select(unitaries) @ pi


def target_matrix(terms):
    terms = list(terms)
    return sum(c*np.asarray(u, dtype=complex) for c, u in terms)


def postselect(terms, psi):
    """Return probability, normalized output (None if zero), full state."""
    terms = list(terms)
    alpha, w = lcu_unitary(terms)
    psi = np.asarray(psi, dtype=complex)
    d = np.asarray(terms[0][1]).shape[0]
    if psi.shape != (d,) or not np.isclose(np.linalg.norm(psi), 1, atol=1e-12, rtol=0):
        raise ValueError('Expected normalized system state')
    initial = np.zeros(w.shape[0], dtype=complex)
    initial[:d] = psi
    state = w @ initial
    good = state[:d]
    probability = float(np.vdot(good, good).real)
    return probability, good / np.sqrt(probability) if probability > 1e-28 else None, state


def taylor_terms(terms, t, order, max_terms=20000):
    """Expand truncated exp(-it H) as an LCU of ordered unitary products."""
    terms = list(terms)
    if not terms or not isinstance(order, int) or order < 0 or not np.isfinite(t):
        raise ValueError('Expected nonempty terms, finite time and nonnegative integer order')
    normalize_terms(terms)
    m = len(terms)
    if sum(m**k for k in range(order+1)) > max_terms:
        raise ValueError('Taylor expansion too large for this teaching implementation')
    d = np.asarray(terms[0][1]).shape[0]
    result = [(1., np.eye(d, dtype=complex))]
    for k in range(1, order+1):
        for indices in product(range(m), repeat=k):
            c = (-1j*t)**k / factorial(k)
            u = np.eye(d, dtype=complex)
            for j in indices:
                coeff, op = terms[j]
                c *= coeff
                u = u @ op
            result.append((c, u))
    return result


def taylor_error_bound(terms, t, order):
    if not isinstance(order, int) or order < 0:
        raise ValueError('Invalid order')
    a = abs(t) * sum(abs(c) for c, _ in terms)
    return np.exp(a)*a**(order+1)/factorial(order+1)


def oblivious_step(w, d):
    """One OAA step applied to W: -W R W† R W; R=I-2Π."""
    w = np.asarray(w, dtype=complex)
    r = np.eye(w.shape[0], dtype=complex)
    r[:d, :d] *= -1
    return -w @ r @ w.conj().T @ r @ w


if __name__ == '__main__':
    terms = [(0.7, X), (0.3, Z)]
    alpha, w = lcu_unitary(terms)
    p, out, _ = postselect(terms, np.array([1., 0.]))
    print('alpha:', alpha, '\nencoded block:\n', w[:2, :2])
    print('success probability:', p, '\nconditional state:', out)
    terms = [(0.7, X), (0.4, Z)]
    exact = expm(-0.2j*target_matrix(terms))
    for k in range(1, 5):
        approx = target_matrix(taylor_terms(terms, 0.2, k))
        print(f'K={k}: error={np.linalg.norm(approx-exact, 2):.6g}, bound={taylor_error_bound(terms, 0.2, k):.6g}')
