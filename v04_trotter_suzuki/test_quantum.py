import numpy as np
import pytest
pytest.importorskip('qiskit')
from qiskit.quantum_info import Operator
from main import product_formula, exact_evolution, gate_cost, evolution_schedule
from quantum import trotter_circuit

@pytest.mark.parametrize('order',[1,2,4])
@pytest.mark.parametrize('terms',[{'X':.7,'Z':.4},{'XX':.8,'ZI':.6,'IZ':-.3},{'YI':.2,'IX':-.5,'II':.1},{'IY':.4,'XZ':.3}])
def test_circuit_matches_matrix(order,terms):
    qc=trotter_circuit(terms,.8,3,order)
    assert np.allclose(Operator(qc).data,product_formula(terms,.8,3,order))
    counts=gate_cost(evolution_schedule(terms,.8,3,order))
    ops=qc.count_ops()
    assert ops.get('cx',0)==counts['cx']
    assert ops.get('rz',0)==counts['rotations']


def test_commuting_circuit_exact():
    terms={'XX':.7,'ZZ':.4,'II':.1}
    assert np.allclose(Operator(trotter_circuit(terms,1.,3,1)).data,exact_evolution(terms,1.))
