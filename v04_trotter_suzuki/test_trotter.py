import numpy as np
import pytest
from main import (X,Y,Z,I,commutator,hamiltonian,pauli_evolution,exact_evolution,
                  step_schedule,evolution_schedule,product_formula,operator_error,first_order_bound,second_order_bound,gate_cost,EXAMPLES)

T=EXAMPLES['single_qubit']


def test_commutator():
    assert np.allclose(commutator(X,Z),-2j*Y)


def test_ordering():
    a,b=T.values(); dt=.3
    assert np.allclose(product_formula(T,dt,1),pauli_evolution('Z',b*dt)@pauli_evolution('X',a*dt))


def test_leading_error():
    a,b=T.values(); dt=1e-4
    err=(product_formula(T,dt,1)-exact_evolution(T,dt))/dt**2
    assert np.allclose(err,commutator(a*X,b*Z)/2,atol=1e-4)


@pytest.mark.parametrize('order',[1,2,4])
def test_unitarity(order):
    U=product_formula(EXAMPLES['two_qubit'],1.2,3,order)
    assert np.allclose(U.conj().T@U,np.eye(4))


@pytest.mark.parametrize('order',[1,2,4])
def test_commuting_exact(order):
    terms={'XX':.7,'ZZ':.3,'II':.2}
    assert np.allclose(product_formula(terms,.8,3,order),exact_evolution(terms,.8))


@pytest.mark.parametrize('order',[1,2,4])
def test_convergence(order):
    ref=exact_evolution(T,1.)
    e1=operator_error(product_formula(T,1.,8,order),ref)
    e2=operator_error(product_formula(T,1.,16,order),ref)
    assert e1/e2==pytest.approx(2**order,rel=.08)


def test_first_order_bound():
    for terms in EXAMPLES.values():
        for r in (1,4,16):
            assert operator_error(product_formula(terms,1.,r),exact_evolution(terms,1.)) <= first_order_bound(terms,1.,r)+1e-12


@pytest.mark.parametrize('terms', [
    EXAMPLES['single_qubit'],
    EXAMPLES['two_qubit'],
    {'X': .7, 'Y': -.2, 'Z': .4},
    {'IZ': -.3, 'XX': .8, 'ZI': .6},  # Different splitting order
])
@pytest.mark.parametrize('t', [-1.0, 0.0, 0.4, 1.0, 2.0])
@pytest.mark.parametrize('reps', [1, 4, 16])
def test_second_order_bound(terms, t, reps):
    U = exact_evolution(terms, t)
    U2 = product_formula(terms, t, reps, order=2)
    error = operator_error(U2, U)
    bound = second_order_bound(terms, t, reps)
    assert error <= bound + 1e-12


def test_second_order_bound_known_constant():
    # The local Z fields commute, so the three-term bound reduces
    # to the two-term bound with A = 0.8 XX and B = 0.6 ZI - 0.3 IZ.
    terms = EXAMPLES['two_qubit']
    assert second_order_bound(terms, 1.0, 1) == pytest.approx(0.312)
    assert second_order_bound(terms, 1.0, 6) == pytest.approx(0.312 / 36)
    assert second_order_bound(terms, 1.0, 6) <= 0.01


@pytest.mark.parametrize('terms', [
    {'X': .7},
    {'XX': .7, 'ZZ': .3, 'II': .2},
])
def test_second_order_bound_exact_cases(terms):
    assert second_order_bound(terms, 1.0, 4) == pytest.approx(0.0)
    assert operator_error(product_formula(terms, 1.0, 4, order=2),
                          exact_evolution(terms, 1.0)) < 1e-12


@pytest.mark.parametrize('reps', [0, -1, 1.5, True])
def test_second_order_bound_invalid_reps(reps):
    with pytest.raises(ValueError):
        second_order_bound(T, 1.0, reps)


@pytest.mark.parametrize('order',[2,4,6])
def test_schedule_symmetry_and_time(order):
    s=step_schedule(T,.2,order)
    assert s==s[::-1]
    for p,c in T.items():
        assert sum(a for label,a in s if p==label)==pytest.approx(c*.2)


def test_fourth_order_negative_substep():
    assert any(angle<0 for p,angle in step_schedule(T,1.,4))


def test_gate_counts():
    counts=gate_cost(evolution_schedule({'XX':.8,'ZI':.6},1.,4,2))
    assert counts==dict(rotations=12,cx=16,basis_gates=32,global_phases=0)


@pytest.mark.parametrize('reps',[0,-1,1.5])
def test_invalid_reps(reps):
    with pytest.raises(ValueError):
        product_formula(T,1.,reps)


def test_invalid_order():
    with pytest.raises(ValueError):
        step_schedule(T,1.,3)
