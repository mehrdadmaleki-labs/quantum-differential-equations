"""V02: Classical differential equations, using finite-dimensional examples."""
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp


def linear_solution(A, x0, t):
    """Solve x' = A x for constant A."""
    return expm(t * np.asarray(A)) @ np.asarray(x0)


def integrate(f, x0, t_end, steps, method="rk4"):
    """Fixed-step Euler or classical RK4; f(t, x) returns the derivative."""
    if steps <= 0 or t_end < 0:
        raise ValueError("Require positive steps and nonnegative final time")
    if method not in ("euler", "rk4"):
        raise ValueError("Unknown method")
    x0 = np.asarray(x0)
    x = x0.astype(np.result_type(x0.dtype, np.float64))
    h = t_end / steps
    times = np.linspace(0, t_end, steps + 1)
    states = [x.copy()]
    for t in times[:-1]:
        k1 = np.asarray(f(t, x))
        if method == "euler":
            x = x + h * k1
        else:
            k2 = np.asarray(f(t + h/2, x + h*k1/2))
            k3 = np.asarray(f(t + h/2, x + h*k2/2))
            k4 = np.asarray(f(t + h, x + h*k3))
            x = x + h*(k1 + 2*k2 + 2*k3 + k4)/6
        states.append(x.copy())
    return times, np.array(states)


def nonlinear_rhs(t, x):
    """Dissipative quadratic example for 0 < x(0) < 1."""
    return -x + x**2


def nonlinear_exact(t, x0):
    return x0 / (x0 + (1 - x0) * np.exp(t))


def heat_matrix(n, diffusivity=1.0, length=1.0):
    """Second-order finite differences on n interior points, zero boundaries."""
    if n < 1 or diffusivity <= 0 or length <= 0:
        raise ValueError("Require n >= 1, positive diffusivity and length")
    h = length / (n + 1)
    A = -2 * np.eye(n)
    if n > 1:
        A += np.eye(n, k=1) + np.eye(n, k=-1)
    return diffusivity / h**2 * A


def heat_grid(n, length=1.0):
    return np.linspace(0, length, n + 2)[1:-1]


def heat_exact(x, t, diffusivity=1.0, length=1.0):
    """Continuous PDE solution for u(x,0) = sin(pi*x/length)."""
    return np.exp(-diffusivity * (np.pi/length)**2 * t) * np.sin(np.pi*x/length)


def dissipative_part(A):
    A = np.asarray(A)
    return (A + A.conj().T) / 2


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = Path(__file__).resolve().parent / "results"
    out.mkdir(exist_ok=True)

    print("1. Scalar decay: x' = -2x, x(0) = 1")
    f = lambda t, x: -2*x
    for n in (10, 20, 40, 80):
        _, euler = integrate(f, [1.0], 1, n, "euler")
        _, rk4 = integrate(f, [1.0], 1, n, "rk4")
        print(f"steps={n:3d}  Euler error={abs(euler[-1,0]-np.exp(-2)):.3e}"
              f"  RK4 error={abs(rk4[-1,0]-np.exp(-2)):.3e}")

    print("\n2. Linear system: rotation versus dissipation")
    A = np.array([[0, -1], [1, 0]])
    B = A - 0.5*np.eye(2)
    x0 = np.array([1., 0.])
    print("Rotation norm at t=2:", np.linalg.norm(linear_solution(A, x0, 2)))
    print("Damped norm at t=2:", np.linalg.norm(linear_solution(B, x0, 2)))
    print("Damped symmetric part:\n", dissipative_part(B))

    print("\n3. Nonlinear decay: x' = -x + x^2")
    times, approx = integrate(nonlinear_rhs, [0.2], 3, 60)
    exact = nonlinear_exact(times, 0.2)
    reference = solve_ivp(nonlinear_rhs, (0, 3), [0.2], t_eval=times,
                          rtol=1e-10, atol=1e-12)
    if not reference.success:
        raise RuntimeError(reference.message)
    print("RK4 max error:", np.max(np.abs(approx[:, 0] - exact)))
    print("SciPy max error:", np.max(np.abs(reference.y[0] - exact)))

    print("\n4. Stiff system: A = diag(-1, -100)")
    stiff = np.diag([-1., -100.])
    for n in (10, 30):
        _, states = integrate(lambda t, x: stiff @ x, [1., 1.], .3, n, "euler")
        print(f"h={.3/n:.3f}: fast mode at t=0.3 = {states[-1,1]:.6g}")

    print("\n5. Heat equation: spatial discretisation")
    for n in (7, 15, 31):
        x = heat_grid(n)
        H = heat_matrix(n)
        y = linear_solution(H, np.sin(np.pi*x), .1)
        err = np.max(np.abs(y - heat_exact(x, .1)))
        print(f"interior points={n:2d}  spatial error={err:.3e}")

    t = np.linspace(0, 3, 200)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(t, nonlinear_exact(t, .2), label="Analytical solution")
    ax.plot(times, approx[:,0], "o", markevery=5, label="RK4")
    ax.set(xlabel="Time", ylabel="x(t)", title="Nonlinear dissipative dynamics")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "nonlinear_decay.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    n = 15
    x = heat_grid(n)
    grid = np.r_[0, x, 1]
    for t in (0, .02, .05, .1):
        y = linear_solution(heat_matrix(n), np.sin(np.pi*x), t)
        ax.plot(grid, np.r_[0, y, 0], label=f"t={t:g}")
    ax.set(xlabel="Position", ylabel="Temperature", title="Heat equation: finite differences")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "heat_equation.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
