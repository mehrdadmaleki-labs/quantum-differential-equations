import numpy as np
import pytest
from main import (linear_solution, integrate, nonlinear_rhs, nonlinear_exact,
                  heat_matrix, heat_grid, heat_exact, dissipative_part)


def test_linear_exact():
    assert np.allclose(linear_solution(np.diag([-1., -2.]), [1., 2.], 1),
                       [np.exp(-1), 2*np.exp(-2)])


def test_semigroup():
    A = np.array([[0, -1], [1, 0]])
    x = np.array([1., 2.])
    assert np.allclose(linear_solution(A, linear_solution(A, x, .3), .7),
                       linear_solution(A, x, 1))


def test_rotation_preserves_norm():
    A = np.array([[0, -1], [1, 0]])
    assert np.isclose(np.linalg.norm(linear_solution(A, [1., 0.], 2)), 1)


def test_damped_rotation():
    A = np.array([[-.5, -1], [1, -.5]])
    assert np.allclose(dissipative_part(A), -.5*np.eye(2))
    assert np.isclose(np.linalg.norm(linear_solution(A, [1., 0.], 2)), np.exp(-1))


@pytest.mark.parametrize("method,order", [("euler", 1), ("rk4", 4)])
def test_convergence_order(method, order):
    f = lambda t, x: -2*x
    def error(n):
        _, y = integrate(f, [1.], 1, n, method)
        return abs(y[-1,0] - np.exp(-2))
    rate = np.log2(error(40)/error(80))
    assert abs(rate - order) < .15


def test_nonlinear_exact():
    t, y = integrate(nonlinear_rhs, [.2], 3, 60)
    assert np.max(np.abs(y[:,0]-nonlinear_exact(t, .2))) < 1e-7


def test_euler_stiffness():
    A = np.diag([-1., -100.])
    f = lambda t, x: A @ x
    _, unstable = integrate(f, [1., 1.], .3, 10, "euler")
    _, stable = integrate(f, [1., 1.], .3, 30, "euler")
    assert abs(unstable[-1,1]) > 1
    assert abs(stable[-1,1]) < 1e-10


def test_heat_matrix():
    assert np.allclose(heat_matrix(3), 16*np.array([[-2,1,0],[1,-2,1],[0,1,-2]]))


def test_heat_negative_definite():
    A = heat_matrix(7)
    assert np.allclose(A, A.T)
    assert np.all(np.linalg.eigvalsh(A) < 0)


def test_heat_discrete_eigenmode():
    n = 15
    h = 1/(n+1)
    y0 = np.sin(np.pi*heat_grid(n))
    lam = -4/h**2 * np.sin(np.pi*h/2)**2
    assert np.allclose(heat_matrix(n) @ y0, lam*y0)
    assert np.allclose(linear_solution(heat_matrix(n), y0, .1), np.exp(.1*lam)*y0)


def test_heat_spatial_convergence():
    def error(n):
        x = heat_grid(n)
        return np.max(np.abs(linear_solution(heat_matrix(n), np.sin(np.pi*x), .1)
                             - heat_exact(x, .1)))
    assert 3.8 < error(15)/error(31) < 4.2


def test_invalid_method():
    with pytest.raises(ValueError):
        integrate(lambda t,x: x, [1.], 1, 10, "unknown")
