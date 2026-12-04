# V03 — Hamiltonian Simulation

[← V02: Classical Differential Equations](../v02_classical_differential_equations/) | [Project overview](../README.md) | [V04: Trotter–Suzuki →](../v04_trotter_suzuki/)

## 1. Motivation: from differential equations to quantum circuits

In V01 we established Hilbert spaces, Hermitian operators and matrix exponentiation. In V02 we solved classical differential equations. We now study the central primitive of many quantum algorithms: **Hamiltonian simulation**.

The problem is not merely computing a matrix exponential. It is implementing the action of that exponential using a quantum circuit, ideally without constructing a dense matrix of exponential size.

```mermaid
flowchart TD
    A[Physical or mathematical model] --> B[Hermitian Hamiltonian]
    B --> C[Pauli decomposition or structured access]
    C --> D{Do terms commute?}
    D -->|Yes| E[Exact product of Pauli rotations]
    D -->|No| F[Special exact cases or approximation]
    E --> G[Quantum circuit]
    F --> G
    G --> H[State evolution and observables]
    H --> I[Compare with classical reference]
    F --> J[V04: Trotter-Suzuki]
```

## 2. What is a Hamiltonian?

A classical Hamiltonian is an energy function on phase space. For a particle of mass $m$ in a potential $V(q)$, it may take the form

```math
\mathcal H(q,p)=\frac{p^2}{2m}+V(q).
```

Hamilton's equations specify the dynamics:

```math
\dot q=\frac{\partial\mathcal H}{\partial p},\qquad
\dot p=-\frac{\partial\mathcal H}{\partial q}.
```

For a closed quantum system, the Hamiltonian is a self-adjoint operator representing energy. In our finite-dimensional setting, this means a Hermitian matrix:

```math
H^\dagger=H,\qquad H\in\mathbb C^{N\times N}.
```

The eigenvalues are energy levels. For example, an idealised two-level system with energy gap $\omega$ (in units where $\hbar=1$) can be represented by $H=(\omega/2)Z$. A Hamiltonian is not itself necessarily a quantum gate: it generates gates through time evolution.

In general, self-adjointness and the domain of an unbounded operator require extra care in infinite-dimensional Hilbert spaces. This version restricts itself to finite-dimensional, time-independent Hamiltonians.

## 3. Schrödinger's equation and the evolution operator

For a closed system in a pure state, the Schrödinger equation is

```math
i\hbar\frac{d}{dt}|\psi(t)\rangle=H|\psi(t)\rangle.
```

We set $\hbar=1$ throughout the rest of the repository unless stated otherwise. The equation becomes a linear ODE:

```math
\frac{d}{dt}|\psi(t)\rangle=-iH|\psi(t)\rangle.
```

For a constant Hamiltonian the solution follows from V02:

```math
|\psi(t)\rangle=U(t)|\psi(0)\rangle,\qquad U(t)=e^{-iHt}.
```

The operator is unitary because

```math
U(t)^\dagger U(t)=e^{iHt}e^{-iHt}=I.
```

Alternatively, directly differentiating the norm gives

```math
\begin{aligned}
\frac{d}{dt}\langle\psi(t)|\psi(t)\rangle
&=i\langle\psi(t)|H^\dagger|\psi(t)\rangle
-i\langle\psi(t)|H|\psi(t)\rangle\\
&=0.
\end{aligned}
```

The evolution preserves probabilities and forms a one-parameter unitary group: $U(0)=I$, $U(t+s)=U(t)U(s)$ and $U(-t)=U(t)^\dagger$.

For a time-dependent Hamiltonian, the ordinary exponential of the integral is generally insufficient because Hamiltonians at different times may not commute. Time ordering is needed. We leave that case for later research.

## 4. What is the Hamiltonian simulation problem?

Given a description of a Hermitian matrix $H$, an evolution time $t$ and a target error $\epsilon$, construct a circuit with unitary $\widetilde U$ satisfying

```math
\lVert\widetilde U-e^{-iHt}\rVert_2\le\epsilon.
```

Here the norm is the induced Euclidean operator norm. This condition guarantees an error of at most $\epsilon$ on every normalised input state. Algorithms that use ancillas can instead approximate the desired action on the input subspace with an appropriate ancilla condition.

The inputs also require an access model: a list of Pauli terms, local interactions, sparse matrix oracles, or a block-encoding. An arbitrary dense matrix cannot be assumed to have an efficient description.

```mermaid
flowchart LR
    A[Hamiltonian description] --> D[Simulation algorithm]
    B[Evolution time] --> D
    C[Error tolerance] --> D
    D --> E[Quantum gates]
    F[Prepared state] --> E
    E --> G[Evolved state]
    G --> H[Measurement]
```

![Classical reference versus structured quantum circuit](diagrams/classical_vs_quantum.svg)

We simulate the state evolution, not necessarily every entry of the full operator. A useful output is often a probability or expectation value. Reading the entire state into classical memory is a different, generally expensive task.

## 5. Classical reference: spectral decomposition

By the finite-dimensional spectral theorem,

```math
H=Q\Lambda Q^\dagger,\qquad
\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_N).
```

Therefore

```math
e^{-iHt}=Q\operatorname{diag}(e^{-i\lambda_1t},\ldots,e^{-i\lambda_Nt})Q^\dagger.
```

An eigenstate evolves by a phase. A superposition evolves by accumulating different phases in its eigencomponents, producing interference when measured in another basis.

For small matrices we use `scipy.linalg.expm` and `numpy.linalg.eigh` as independent classical reference methods. Constructing their full matrices is not a scalable quantum algorithm. An abstract eigendecomposition also does not supply an efficient circuit for $Q$.

## 6. Pauli operators: representing a Hamiltonian

Recall the single-qubit Pauli matrices:

```math
I=\begin{pmatrix}1&0\\0&1\end{pmatrix},\quad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
Y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
```

They are Hermitian, unitary, and satisfy $P^2=I$. Distinct nonidentity single-qubit Pauli matrices anticommute. Their Hilbert–Schmidt inner products obey

```math
\operatorname{Tr}(P^\dagger Q)=2\delta_{P,Q}.
```

For $n$ qubits, Pauli strings are tensor products:

```math
P=P_{n-1}\otimes\cdots\otimes P_0,\qquad P_j\in\{I,X,Y,Z\}.
```

There are $4^n$ strings, exactly the complex dimension of the space of $2^n\times2^n$ matrices. Trace orthogonality follows from the trace of a tensor product:

```math
\operatorname{Tr}(P^\dagger Q)=2^n\delta_{P,Q}.
```

Thus they are an orthogonal basis. Every Hermitian Hamiltonian has a unique Pauli expansion with real coefficients:

```math
H=\sum_{P\in\{I,X,Y,Z\}^{\otimes n}} h_P P,
\qquad h_P=\frac{1}{2^n}\operatorname{Tr}(PH).
```

To derive the coefficient formula, multiply the expansion by a chosen Pauli string and take the trace. All other terms disappear by orthogonality. Reality follows from Hermiticity and cyclicity of trace.

### Toy example: one qubit

```math
H=\begin{pmatrix}0.4&0.7\\0.7&-0.4\end{pmatrix}=0.7X+0.4Z.
```

![Pauli decomposition into X and Z matrices](diagrams/pauli_decomposition.svg)

For example, the coefficient of $X$ is

```math
h_X=\frac12\operatorname{Tr}(XH)=\frac12(0.7+0.7)=0.7.
```

The code `pauli_decomposition` enumerates all strings to illustrate this formula. For a large local Hamiltonian one should usually start from its structured Pauli description rather than generate the full dense matrix.

## 7. Exact evolution of one Pauli term

Let $P$ be any Pauli string and $a$ a real coefficient. Since $P^2=I$, separate the exponential series into even and odd powers:

```math
\begin{aligned}
e^{-iatP}&=\sum_{k=0}^\infty\frac{(-iat)^kP^k}{k!}\\
&=I\sum_{k=0}^\infty\frac{(-1)^k(at)^{2k}}{(2k)!}
-iP\sum_{k=0}^\infty\frac{(-1)^k(at)^{2k+1}}{(2k+1)!}\\
&=I\cos(at)-iP\sin(at).
\end{aligned}
```

This is exact. A quantum rotation is conventionally defined by

```math
R_P(\theta)=e^{-i\theta P/2}.
```

Matching the exponents gives the important factor of two:

```math
\boxed{e^{-iatP}=R_P(2at).}
```

For example, $e^{-itX}=R_X(2t)$. In Qiskit, `qc.rx(2*t, 0)` implements this rotation on qubit 0.

![Single-qubit Hamiltonian rotation circuit](diagrams/single_pauli_rotation.svg)

### Toy example: initial state |0⟩

```math
e^{-itX}|0\rangle=\cos(t)|0\rangle-i\sin(t)|1\rangle.
```

At $t=\pi/4$, both outcomes have probability 1/2. At $t=\pi/2$, the result is $-i|1\rangle$. A global phase does not change ordinary measurement probabilities.

## 8. Exact single-qubit simulation for a general direction

Even when Pauli terms do not commute, some Hamiltonians have special exact solutions. Let

```math
H=a_x X+a_y Y+a_z Z,\qquad r=\sqrt{a_x^2+a_y^2+a_z^2}.
```

Since distinct Pauli matrices anticommute, cross terms in $H^2$ cancel:

```math
H^2=(a_x^2+a_y^2+a_z^2)I=r^2I.
```

For $r>0$, $H/r$ squares to identity, giving

```math
e^{-iHt}=I\cos(rt)-i\frac{H}{r}\sin(rt).
```

For $r=0$ the evolution is the identity. An identity term $a_0I$ can be included as a global phase $e^{-ia_0t}$.

For $H=a_xX+a_zZ$, choose $\beta=\operatorname{atan2}(a_x,a_z)$, so that

```math
H=rR_Y(\beta) Z R_Y(-\beta).
```

Exponentiating the similarity transform gives the circuit

```math
U(t)=R_Y(\beta)R_Z(2rt)R_Y(-\beta).
```

Matrix products act from right to left, while circuit diagrams show time flowing left to right:

![Exact XZ Hamiltonian circuit with three rotations](diagrams/xz_rotation.svg)

### Numerical experiment

Use $a_x=0.7$, $a_z=0.4$, so $r=\sqrt{0.65}$. Starting from $|0\rangle$,

```math
|\psi(t)\rangle=
\left(\cos(rt)-i\frac{0.4}{r}\sin(rt)\right)|0\rangle
-i\frac{0.7}{r}\sin(rt)|1\rangle.
```

Therefore

```math
P(1)=\frac{0.49}{0.65}\sin^2(rt),\qquad P(0)=1-P(1).
```

![Exact single-qubit probabilities](results/single_qubit.png)

Unlike evolution under $X$ alone, the probability of measuring 1 never exceeds $0.49/0.65\approx0.754$ for this initial state. The additional $Z$ component changes the rotation axis.

## 9. Two-qubit interactions and entanglement

Consider $H=X\otimes X$, abbreviated `XX`. It flips both bits:

```math
(X\otimes X)|00\rangle=|11\rangle.
```

Using the single-Pauli formula,

```math
e^{-it(X\otimes X)}|00\rangle
=\cos(t)|00\rangle-i\sin(t)|11\rangle.
```

At $t=\pi/4$ this is a maximally entangled state:

```math
|\psi\rangle=\frac{|00\rangle-i|11\rangle}{\sqrt2}.
```

It cannot factor into two single-qubit states: the matrix of its amplitudes has rank two, whereas a product state has rank one.

![Two-qubit interaction probabilities](results/two_qubit.png)

Measuring the observable $Z\otimes Z$ always yields +1 for this evolved state, since both populated basis states have even parity. This example introduces a distinction between simulating a state and estimating an observable:

```math
\langle O\rangle_t=\langle\psi(t)|O|\psi(t)\rangle.
```

Measuring only in the computational basis cannot distinguish this entangled state from a classical mixture with the same probabilities. Other measurement bases or correlation observables are needed to distinguish them.

## 10. Building a Pauli rotation circuit from scratch

A quantum circuit uses elementary gates rather than dense matrix exponentiation.

### Step A — Simulating ZZ

First consider the evolution under $Z\otimes Z$.

```math
(Z\otimes Z)|ab\rangle=(-1)^{a+b}|ab\rangle=(-1)^{a\oplus b}|ab\rangle.
```

A CNOT computes the parity onto its target: $|a,b\rangle\mapsto|a,a\oplus b\rangle$. Apply $R_Z(2at)$ to the target, then uncompute the parity with another CNOT. The resulting phase is $e^{-iat(-1)^{a\oplus b}}$, precisely the desired action.

![Step A: compute parity, rotate, and uncompute using two CNOT gates and Rz](diagrams/zz_rotation.svg)

For $X$ and $Y$, first change basis. Let $B$ be the basis change satisfying $BPB^\dagger=Z$:

| Pauli | Basis change $B$ (matrix order) | Gate order before parity |
|---|---|---|
| Z | $I$ | None |
| X | Hadamard | H |
| Y | $H_{\mathrm{gate}}S^\dagger$ | S†, then H |
| I | Not active | None |

Here $S=\operatorname{diag}(1,i)$ is the phase gate and $H_{\mathrm{gate}}$ is the Hadamard gate, not the Hamiltonian.

The general circuit first transforms all active qubits to the Z basis, computes parity onto one active target, applies the rotation, uncomputes and reverses the basis changes.

```mermaid
flowchart LR
    A[Input state] --> B[Local basis changes]
    B --> C[CNOT parity computation]
    C --> D[Rz rotation]
    D --> E[Undo CNOTs]
    E --> F[Inverse basis changes]
    F --> G[Evolved state]
```

### Step B — Simulating XX

The Hadamard gate obeys $H_{\mathrm{gate}} Z H_{\mathrm{gate}}=X$. By conjugating the ZZ evolution, we obtain

```math
e^{-iat(X\otimes X)}=(H_{\mathrm{gate}}\otimes H_{\mathrm{gate}})e^{-iat(Z\otimes Z)}(H_{\mathrm{gate}}\otimes H_{\mathrm{gate}}).
```

The circuit below shows the basis changes and the ZZ evolution in the middle.

![Step B: XX evolution using Hadamard gates, two CNOTs and Rz](diagrams/xx_rotation.svg)

For a string of Pauli weight $w$ (number of nonidentity factors), this construction uses $2(w-1)$ CNOTs, one Rz and $O(w)$ basis-change gates when $w\ge1$, assuming all-to-all connectivity. If the string is entirely identity, it contributes a global phase instead. Global phases must be tracked if the simulation will later be controlled, for example in phase estimation.

The implementation `quantum.py` builds these circuits explicitly. It uses Qiskit's convention in which the rightmost Pauli label acts on qubit 0: `XI` acts on qubit 1 of a two-qubit system. `Operator(qc).data` and `Statevector.from_instruction(qc)` are used only for small classical verification.

## 11. When can multiple Pauli terms be simulated exactly by a product?

Given $H=A+B$, a tempting identity is

```math
e^{-it(A+B)}\stackrel{?}{=}e^{-itA}e^{-itB}.
```

It holds for all times if $A$ and $B$ commute. The commutator is

```math
[A,B]=AB-BA.
```

For commuting operators, expand the exponentials as power series and apply the ordinary binomial theorem; the coefficients agree because the factors can be rearranged freely.

Two Pauli strings commute if the number of positions at which their nonidentity factors anticommute is even. For example, `XX` and `ZZ` commute despite $X$ and $Z$ individually anticommuting:

```math
(X\otimes X)(Z\otimes Z)
=(XZ)\otimes(XZ)
=(-ZX)\otimes(-ZX)
=(Z\otimes Z)(X\otimes X).
```

Consequently, for the two-qubit Hamiltonian

```math
H=X\otimes X+0.3Z\otimes Z,
```

we have an exact circuit decomposition:

```math
e^{-itH}=R_{XX}(2t)R_{ZZ}(0.6t).
```

Each factor is built using the parity construction in Section 10. The order does not matter here. More generally, pairwise commuting terms give

```math
e^{-it\sum_{j=1}^m h_jP_j}=\prod_{j=1}^m e^{-ith_jP_j}.
```

This is an exact algebraic result, subject in practice to finite-precision rotation synthesis and hardware errors.

## 12. The noncommuting problem: motivation for V04

For noncommuting terms the factorisation is generally false. To see the first discrepancy, use Taylor expansion at $t=0$:

```math
e^{-it(A+B)}=I-it(A+B)-\frac{t^2}{2}(A^2+AB+BA+B^2)+O(t^3).
```

On the other hand,

```math
e^{-itA}e^{-itB}=I-it(A+B)-\frac{t^2}{2}(A^2+2AB+B^2)+O(t^3).
```

Subtracting,

```math
e^{-itA}e^{-itB}-e^{-it(A+B)}=-\frac{t^2}{2}[A,B]+O(t^3).
```

The commutator controls the leading local error. This motivates splitting time into smaller steps, rather than assuming an exact factorisation. In V04 we derive product formulas, convergence and gate costs. Special noncommuting cases, such as Section 8, may have more efficient exact circuits and do not require a product formula.

## 13. Complexity and the data-access problem

Let $N=2^n$ be the Hilbert space dimension, $m$ the number of supplied Pauli terms, and $w_j$ the weight of term $j$.

| Method or resource | Cost or scaling |
|---|---|
| Classical state vector | $O(N)$ complex amplitudes |
| Dense Hamiltonian or unitary | $O(N^2)$ memory |
| Conventional dense eigendecomposition or matrix exponential | Typically $O(N^3)$ arithmetic |
| Naive enumeration of Pauli coefficients in this code | $4^n$ strings; each dense trace inner product costs $O(N^2)$ |
| Exact circuit for one Pauli term of weight w | $O(w)$ abstract gates with arbitrary rotations |
| Exact circuit for a commuting sum | $O(\sum_j w_j)$ abstract gates, plus global phases |

The Pauli expansion itself can have $4^n$ nonzero terms. A polynomial-size circuit does not follow for a generic dense Hamiltonian. For local models with polynomially many low-weight terms, the structured description may be compact.

These gate counts exclude state preparation, measurements, connectivity routing, finite-precision rotation synthesis and fault-tolerant overhead. They also do not establish end-to-end speedup. Sparse matrix access and block-encoding will be studied in V06, and more advanced simulation algorithms in V08–V10.

## 14. Implementation and reproducibility

From the repository root, activate the virtual environment and enter V03:

```bash
source .venv/bin/activate
cd v03_hamiltonian_simulation
python main.py
python -m pytest -v
```

Dependencies: `numpy`, `scipy`, `matplotlib`, `pytest`, and `qiskit` for the quantum circuit implementation. If needed, install them in the existing environment with `python -m pip install numpy scipy matplotlib pytest qiskit`.

Run the Qiskit demonstration independently:

```bash
python quantum.py
python -m pytest test_quantum.py -v
```

No IBM account or quantum hardware is necessary. The quantum circuits are verified locally using classical statevector and operator calculations.

| File | Purpose |
|---|---|
| `main.py` | Dense reference, Pauli decomposition, closed forms and plots |
| `quantum.py` | Explicit Pauli parity circuits and exact XZ circuit |
| `test_hamiltonian.py` | Numerical tests of mathematical identities |
| `test_quantum.py` | Tests comparing circuit matrices and states with classical references |
| `diagrams/` | Static SVG diagrams of circuit construction and operator representations |
| `results/` | Reproducible plots of analytical measurement probabilities |

Example classical output for $t=0.8$:

```text
Pauli decomposition: {'X': 0.7, 'Z': 0.4}
Closed-form vs expm error: 2.64e-16
XX and ZZ commute: True
Commuting product vs expm error: 1.29e-16
XX evolution at pi/4: [0.70710678+0.j, 0, 0, -0.70710678j]
Probabilities: [0.5, 0, 0, 0.5]
<ZZ>: 1.0
```

The two errors are operator norms of differences from SciPy's dense reference. They are at the scale of double-precision rounding for these small examples, not proof of algorithmic accuracy on arbitrary inputs.

Validation at creation: all 15 NumPy/SciPy tests passed. The Qiskit test module was skipped because Qiskit was not available in the execution environment. Run it locally after installing Qiskit to validate the 16 circuit cases. Plots are analytical/classical results, not hardware measurements. Live GitHub rendering has not been tested; equations use fenced `math` blocks.

## 15. Practice questions

1. What is a Hamiltonian, and why is it Hermitian in a closed quantum system?
2. Derive the Schrödinger evolution and prove unitarity.
3. What exactly is the input, output and error criterion of Hamiltonian simulation?
4. Why do Pauli strings form a matrix basis? Derive their coefficients.
5. Prove the exact exponential formula for a Pauli string.
6. Why does the gate rotation angle have a factor of two?
7. Derive the CNOT–Rz–CNOT construction, including basis changes for Y.
8. How does an XX interaction generate entanglement?
9. Why do XX and ZZ commute, but X and Z do not?
10. Derive the leading commutator error of the naive product formula.
11. Why is dense matrix exponentiation not a scalable quantum circuit algorithm?
12. Which costs must be included before claiming quantum advantage?

## 16. Summary and transition to V04

We have developed the first exact quantum circuits for structured Hamiltonians. The mathematical bridge is the Pauli expansion and the exact rotation of each Pauli string.

```mermaid
flowchart LR
    A[Hermitian H] --> B[Pauli terms]
    B --> C[Exact Pauli rotations]
    C --> D{Pairwise commuting?}
    D -->|Yes| E[Exact product]
    D -->|No in general| F[V04: Product formula approximations]
```

In [V04 — Trotter–Suzuki](../v04_trotter_suzuki/) we address the general noncommuting case: how can we approximate the evolution of a sum of operators using only evolutions of individual terms, and how does the error depend on the time step and commutators?

## References

- Lin Lin, [Lecture Notes on Quantum Algorithms for Scientific Computation](https://arxiv.org/abs/2201.08309).
- Nielsen and Chuang, *Quantum Computation and Quantum Information*.
- IBM Quantum Documentation, [PauliEvolutionGate](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.PauliEvolutionGate).
- IBM Quantum Documentation, [Bit ordering](https://quantum.cloud.ibm.com/docs/en/guides/bit-ordering).
- IBM Quantum Learning, [Bits, gates, and circuits](https://quantum.cloud.ibm.com/learning/en/courses/utility-scale-quantum-computing/bits-gates-and-circuits).
