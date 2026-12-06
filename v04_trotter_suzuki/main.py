"""V04: product formulas for time-independent Pauli Hamiltonians."""
from pathlib import Path
import csv
from itertools import product
import numpy as np
from scipy.linalg import expm

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
PAULI = dict(I=I, X=X, Y=Y, Z=Z)


def pauli_string(label):
    if not label or any(p not in PAULI for p in label):
        raise ValueError('Expected a nonempty string over IXYZ')
    result = np.ones((1, 1), dtype=complex)
    for p in label:
        result = np.kron(result, PAULI[p])
    return result


def validate_terms(terms):
    if not terms:
        raise ValueError('Provide at least one Pauli term')
    n = len(next(iter(terms)))
    for label, coefficient in terms.items():
        if not n or len(label) != n or any(p not in PAULI for p in label):
            raise ValueError('Pauli strings must have equal positive length')
        if not np.isreal(coefficient) or not np.isfinite(coefficient):
            raise ValueError('Coefficients must be finite and real')
    return n


def hamiltonian(terms):
    validate_terms(terms)
    return sum(float(np.real(c)) * pauli_string(p) for p, c in terms.items())


def commutator(A, B):
    return A @ B - B @ A


def exact_evolution(terms, t):
    return expm(-1j * t * hamiltonian(terms))


def pauli_evolution(label, angle):
    """Return exp(-i angle P), with angle = coefficient * time."""
    P = pauli_string(label)
    return np.cos(angle) * np.eye(len(P)) - 1j * np.sin(angle) * P


def step_schedule(terms, dt, order=1):
    """Chronological list of (Pauli label, coefficient * duration)."""
    validate_terms(terms)
    items = [(p, float(np.real(c))) for p, c in terms.items()]
    if order == 1:
        return [(p, c*dt) for p, c in items]
    if order == 2:
        half = [(p, c*dt/2) for p, c in items[:-1]]
        p, c = items[-1]
        return half + [(p, c*dt)] + half[::-1]
    if isinstance(order, int) and order >= 4 and order % 2 == 0:
        s = 1/(4 - 4**(1/(order-1)))
        outer = step_schedule(terms, s*dt, order-2)
        center = step_schedule(terms, (1-4*s)*dt, order-2)
        return outer + outer + center + outer + outer
    raise ValueError('order must be 1 or a positive even integer')


def evolution_schedule(terms, t, reps, order=1):
    if not isinstance(reps, int) or isinstance(reps, bool) or reps < 1:
        raise ValueError('reps must be a positive integer')
    return step_schedule(terms, t/reps, order)*reps


def product_formula(terms, t, reps, order=1):
    # State evolves chronologically: later factors multiply on the left.
    schedule = evolution_schedule(terms, t, reps, order)
    n = len(schedule[0][0])
    U = np.eye(2**n, dtype=complex)
    for label, angle in schedule:
        U = pauli_evolution(label, angle) @ U
    return U


def operator_error(U, V):
    return float(np.linalg.norm(U-V, 2))


def first_order_bound(terms, t, reps):
    """Rigorous norm bound for Hermitian terms (unitary evolution)."""
    validate_terms(terms)
    if not isinstance(reps, int) or reps < 1:
        raise ValueError('reps must be positive')
    matrices = [float(np.real(c))*pauli_string(p) for p,c in terms.items()]
    total = sum(np.linalg.norm(commutator(A,B),2)
                for i,A in enumerate(matrices) for B in matrices[i+1:])
    return float(t*t*total/(2*reps))


def second_order_bound(terms, t, reps):
    """Rigorous Strang splitting error bound for ordered Hermitian Pauli terms.

    For two terms A, B, the bound is
        |t|^3 / reps^2 * (
            ||[A,[A,B]]||_2 / 24 + ||[B,[A,B]]||_2 / 12).

    For multiple terms, the schedule recursively splits A = H_j
    from B = sum of all subsequent terms. Each local error is added
    using unitarity, then accumulated over reps time slices.
    Dictionary insertion order must match the product formula schedule.
    """
    validate_terms(terms)
    if not isinstance(reps, int) or isinstance(reps, bool) or reps < 1:
        raise ValueError('reps must be a positive integer')

    matrices = [float(np.real(c)) * pauli_string(p)
                for p, c in terms.items()]

    # Start with the innermost Hamiltonian and work outwards.
    # The innermost single-term evolution is exact.
    B = matrices[-1].copy()
    constant = 0.0
    for A in reversed(matrices[:-1]):
        C = commutator(A, B)
        constant += (
            np.linalg.norm(commutator(A, C), 2) / 24
            + np.linalg.norm(commutator(B, C), 2) / 12
        )
        B = A + B

    return float(abs(t)**3 * constant / reps**2)


def gate_cost(schedule):
    """Unoptimised V03 parity circuits, all-to-all connectivity."""
    counts = dict(rotations=0, cx=0, basis_gates=0, global_phases=0)
    for p, angle in schedule:
        if angle == 0:
            continue
        w = sum(q != 'I' for q in p)
        if not w:
            counts['global_phases'] += 1
            continue
        counts['rotations'] += 1
        counts['cx'] += 2*(w-1)
        counts['basis_gates'] += 2*p.count('X') + 4*p.count('Y')
    return counts


EXAMPLES = {'single_qubit': {'X': 0.7, 'Z': 0.4},
            'two_qubit': {'XX': 0.8, 'ZI': 0.6, 'IZ': -0.3}}


def main():
    import matplotlib.pyplot as plt
    out = Path(__file__).parent/'results'
    out.mkdir(exist_ok=True)
    rows = []
    t = 1.0
    for name, terms in EXAMPLES.items():
        ref = exact_evolution(terms, t)
        print(f'\n{name}: H = {terms}, t={t}')
        for order in (1,2,4):
            for reps in (1,2,4,8,16,32,64):
                err = operator_error(product_formula(terms,t,reps,order),ref)
                cost = gate_cost(evolution_schedule(terms,t,reps,order))
                rows.append(dict(example=name,order=order,reps=reps,error=err,**cost))
                if reps in (1,8,32):
                    print(f'order={order}, reps={reps:2}: error={err:.6e}, rotations={cost["rotations"]}, CX={cost["cx"]}')
    with (out/'benchmark.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys()); writer.writeheader(); writer.writerows(rows)
    for name in EXAMPLES:
        fig, ax = plt.subplots(figsize=(7.4,4.6))
        for order, marker in [(1,'o'),(2,'s'),(4,'^')]:
            subset=[r for r in rows if r['example']==name and r['order']==order]
            ax.loglog([r['reps'] for r in subset],[r['error'] for r in subset],marker=marker,label=f'Order {order}')
        ax.set(xlabel='Number of time slices r',ylabel='Operator norm error',title=f'{name.replace("_"," ").title()}: convergence at t=1')
        ax.grid(True,which='both',alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/f'{name}_convergence.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.4,4.6))
    for order,marker in [(1,'o'),(2,'s'),(4,'^')]:
        subset=[r for r in rows if r['example']=='two_qubit' and r['order']==order]
        ax.loglog([r['rotations']+r['cx']+r['basis_gates'] for r in subset],[r['error'] for r in subset],marker=marker,label=f'Order {order}')
    ax.set(xlabel='Raw gate count (before optimisation)',ylabel='Operator norm error',title='Two-qubit accuracy versus circuit cost')
    ax.grid(True,which='both',alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/'accuracy_vs_cost.png',dpi=180); plt.close(fig)


if __name__ == '__main__':
    main()
