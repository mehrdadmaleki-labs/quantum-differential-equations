# Quantum Algorithms for Differential Equations

**From Mathematical Foundations to Modern Quantum Algorithms**

A research and educational project exploring quantum algorithms
for solving classical differential equations from first principles.

The project connects dynamical systems, functional analysis,
numerical methods, computational complexity and quantum computing
through mathematical derivations and Python/Qiskit implementations.

---

## 1. Motivation

Differential equations are fundamental to mathematical modelling
in physics, engineering, finance and scientific computing.

A general dynamical system can be represented as


```math
\frac{d\mathbf{x}(t)}{dt}
= f(\mathbf{x}(t),t),
\qquad \mathbf{x}(0)=\mathbf{x}_0.
```


Solving such systems becomes computationally challenging when
they are high-dimensional, nonlinear, stiff or stochastic.

Quantum computing introduces alternative computational techniques
that may offer advantages under appropriate mathematical and
data-access assumptions.

The fundamental research question of this project is:

> How can we transform classical differential equations into
> problems that can be efficiently represented and solved
> using quantum computers?

---

## 2. The Fundamental Mathematical Problem

Consider a classical linear dynamical system:


```math
\frac{d\mathbf{x}(t)}{dt}=A\mathbf{x}(t).
```


For a time-independent matrix $A$, its analytical solution is


```math
\mathbf{x}(t)=e^{At}\mathbf{x}_0.
```


In contrast, a closed quantum system evolves according to the
Schrödinger equation (using units where $\hbar=1$):


```math
i\frac{d}{dt}|\psi(t)\rangle=H|\psi(t)\rangle.
```


For a time-independent Hermitian Hamiltonian $H$:


```math
|\psi(t)\rangle=e^{-iHt}|\psi(0)\rangle.
```


The fundamental difference is that quantum evolution is unitary:


```math
U(t)=e^{-iHt},
\qquad U^\dagger U=I.
```


However, classical evolution $e^{At}$ is generally not unitary.

Consequently, classical differential equations cannot generally
be implemented directly using unitary quantum gates.

Bridging this mathematical gap motivates techniques such as:

- Hamiltonian simulation
- Linear Combination of Unitaries (LCU)
- Block-encoding
- Quantum Signal Processing (QSP)
- Quantum Singular Value Transformation (QSVT)
- Linear Combination of Hamiltonian Simulation (LCHS)
- Quantum linear system algorithms
- Carleman and Koopman linearisation

---

## 3. Mathematical Roadmap

The project develops two complementary branches:

1. Classical dynamical systems and numerical mathematics.
2. Quantum algorithm design and operator transformations.

These branches are ultimately combined to construct quantum
algorithms for differential equations.

```mermaid
flowchart TD
    A["Mathematical Foundations"]

    A --> B["Classical Dynamics"]
    A --> C["Quantum Dynamics"]

    B --> D["ODEs and PDEs"]
    D --> E["Numerical Discretisation"]
    E --> F["Carleman and Koopman Linearisation"]
    F --> G["Linear Operator Equations"]

    C --> H["Hamiltonian Simulation"]
    H --> I["Trotter-Suzuki"]
    I --> J["LCU and Block-encoding"]
    J --> K["Qubitisation and QSP"]
    K --> L["QSVT"]

    J --> M["LCHS"]
    L --> N["Quantum Linear Solvers"]

    G --> O["Quantum Differential Equation Algorithms"]
    M --> O
    N --> O

    O --> P["Complexity and Error Analysis"]
    P --> Q["Fault-Tolerant Resource Estimation"]
    Q --> R["Quantum-Classical Benchmarking"]
```

---

## 4. Repository Structure

| Version | Topic | Mathematical Objective |
|---------|-------|------------------------|
| [V01](./v01_mathematical_foundations/) | Mathematical Foundations | Hilbert spaces, spectral theory, tensor products and operators |
| [V02](./v02_classical_differential_equations/) | Classical Differential Equations | ODEs, PDEs, stability and numerical methods |
| [V03](./v03_hamiltonian_simulation/) | Hamiltonian Simulation | Schrödinger equation, Hamiltonians and unitary evolution |
| [V04](./v04_trotter_suzuki/) | Trotter-Suzuki | Operator splitting, commutators and approximation errors |
| [V05](./v05_linear_combination_of_unitaries/) | LCU | Representing operators as linear combinations of unitaries |
| [V06](./v06_block_encoding/) | Block-encoding | Encoding general matrices within unitary operators |
| [V07](./v07_quantum_linear_solvers/) | Quantum Linear Solvers | Phase estimation, HHL and matrix inversion |
| [V08](./v08_qubitisation_and_qsp/) | Qubitisation and QSP | Quantum walks and polynomial transformations |
| [V09](./v09_qsvt/) | QSVT | Singular value transformations and matrix functions |
| [V10](./v10_lchs/) | LCHS | Nonunitary and dissipative dynamics |
| [V11](./v11_carleman_and_koopman/) | Carleman and Koopman | Linearisation of nonlinear dynamical systems |
| [V12](./v12_stochastic_dynamics/) | Stochastic Dynamics | SDEs, Kolmogorov operators and Fokker-Planck equations |
| [V13](./v13_quantum_pde_solvers/) | Quantum PDE Solvers | Discretised operators, boundary conditions and quantum oracles |
| [V14](./v14_fault_tolerant_resource_estimation/) | Fault-Tolerant Resource Estimation | Query complexity, gate complexity and logical resources |
| [V15](./v15_end_to_end_solver/) | End-to-End Solver | Integrated quantum-classical solution and benchmarking |

Supporting directories:

- `references/` — Research papers and mathematical resources.
- `benchmarks/` — Comparative experiments and performance analysis.
- `assets/` — Shared diagrams, figures and visualisations.

---

## 5. Learning and Research Methodology

Each version follows a consistent methodology:

```mermaid
flowchart LR
    A["Problem"] --> B["Mathematics"]
    B --> C["Algorithm"]
    C --> D["Implementation"]
    D --> E["Validation"]
    E --> F["Complexity"]
    F --> G["Limitations"]
    G --> H["Next Version"]
```

Each directory will contain, where applicable:

1. Motivation and problem formulation.
2. Mathematical definitions and foundations.
3. Theorems, proofs and step-by-step derivations.
4. Numerical toy examples.
5. Algorithmic and quantum circuit diagrams.
6. Classical Python implementations.
7. Quantum circuit implementations using Qiskit.
8. Computational complexity and error analysis.
9. Numerical experiments and validation.
10. Limitations and motivation for the next version.
11. Research references.

The objective is not merely to demonstrate how an algorithm works,
but to understand why it exists, how it is derived, and under
which assumptions it is computationally advantageous.

---

## 6. End-to-End Research Objective

Consider a nonlinear differential equation:


```math
\frac{d\mathbf{x}}{dt}=f(\mathbf{x}).
```


A possible quantum solution pipeline involves lifting the
nonlinear system into a higher-dimensional linear system,
where the mathematical structure permits such a transformation.


```math
\frac{d\mathbf{y}}{dt}=\mathcal{A}\mathbf{y}.
```


After suitable truncation and discretisation:


```math
\frac{d\mathbf{y}_N}{dt}=A_N\mathbf{y}_N.
```


The resulting finite-dimensional operator can then be encoded
within a larger unitary operator through block-encoding:


```math
(\langle 0^a|\otimes I)
U
(|0^a\rangle\otimes I)
=
\frac{A_N}{\alpha},
```


where $a$ is the number of ancillary qubits and $\alpha$ is
a normalisation factor.

An appropriate quantum algorithm can then be used to approximate
the desired evolution or extract relevant observables.

```mermaid
flowchart TD
    A["Nonlinear Differential Equation"]
    A --> B["Linearisation"]
    B --> C["Truncation and Discretisation"]
    C --> D["Matrix Representation"]
    D --> E["Oracle Construction"]
    E --> F["Quantum Operator Encoding"]
    F --> G["Quantum Evolution Algorithm"]
    G --> H["Measurement and Observable Estimation"]

    A --> I["Classical Numerical Solver"]

    H --> J["Accuracy and Complexity Comparison"]
    I --> J
```

The final investigation will address:

- Mathematical correctness
- Convergence and numerical stability
- Discretisation and truncation errors
- State preparation and data-access assumptions
- Query and gate complexity
- Measurement and readout costs
- Fault-tolerant resource requirements
- Potential quantum advantage

Quantum advantage is not assumed. It must be justified through
rigorous complexity analysis and fair classical comparisons.

---

## 7. Technology Stack

| Technology | Purpose |
|------------|---------|
| Python | Algorithm implementation |
| NumPy | Linear algebra and matrix operations |
| SciPy | Numerical differential equation solvers |
| SymPy | Symbolic mathematics |
| Qiskit | Quantum circuit construction |
| Qiskit Aer | Quantum circuit simulation |
| Matplotlib | Numerical visualisation |
| Pytest | Computational correctness testing |
| LaTeX | Mathematical documentation |
| Mermaid | Algorithmic diagrams |

---

## 8. Installation

Clone the repository:

```bash
git clone https://github.com/mehrdadmaleki-labs/quantum-differential-equations.git

cd quantum-differential-equations
```

Create a Python virtual environment:

```bash
python3 -m venv .venv

source .venv/bin/activate
```

Install the planned dependencies:

```bash
pip install numpy scipy sympy qiskit qiskit-aer matplotlib pytest
```

Once `requirements.txt` is populated, dependencies can also
be installed using:

```bash
pip install -r requirements.txt
```

---

## 9. Selected References

### Mathematical and Quantum Foundations

- Michael A. Nielsen and Isaac L. Chuang.
  *Quantum Computation and Quantum Information.*

- Lin Lin.
  [Lecture Notes on Quantum Algorithms for Scientific Computation](https://arxiv.org/abs/2201.08309).

### Quantum Algorithms

- Harrow, Hassidim and Lloyd.
  [Quantum Algorithm for Linear Systems of Equations](https://arxiv.org/abs/0811.3171).

- Low and Chuang.
  [Hamiltonian Simulation by Qubitization](https://arxiv.org/abs/1610.06546).

- Gilyén, Su, Low and Wiebe.
  [Quantum Singular Value Transformation and Beyond](https://arxiv.org/abs/1806.01838).

### Quantum Differential Equations

- Liu et al.
  [Efficient Quantum Algorithm for Dissipative Nonlinear Differential Equations](https://arxiv.org/abs/2011.03185).

- An, Liu and Lin.
  [Linear Combination of Hamiltonian Simulation for Nonunitary Dynamics](https://arxiv.org/abs/2303.01029).

---

## 10. Project Status

This is an ongoing independent research and educational project.

- [ ] V01 — Mathematical Foundations
- [ ] V02 — Classical Differential Equations
- [ ] V03 — Hamiltonian Simulation
- [ ] V04 — Trotter-Suzuki
- [ ] V05 — Linear Combination of Unitaries
- [ ] V06 — Block-encoding
- [ ] V07 — Quantum Linear Solvers
- [ ] V08 — Qubitisation and QSP
- [ ] V09 — QSVT
- [ ] V10 — LCHS
- [ ] V11 — Carleman and Koopman
- [ ] V12 — Stochastic Dynamics
- [ ] V13 — Quantum PDE Solvers
- [ ] V14 — Fault-Tolerant Resource Estimation
- [ ] V15 — End-to-End Solver

---

## 11. Author

**Dr Mehrdad Maleki**

- PhD in Theoretical Computer Science
- MSc in Mathematics
- Former Lead R&D Research Scientist in Quantum Computing, Mastercard
- Former Postdoctoral Research Fellow, Maynooth University
- Research interests: quantum algorithms, dynamical systems,
  differential calculus, computational complexity and scientific computing.

[GitHub](https://github.com/mehrdadmaleki-labs) |
[Google Scholar](https://scholar.google.com/citations?user=gKpnWH4AAAAJ)

---

## 12. License

The project license will be specified in the LICENSE file.