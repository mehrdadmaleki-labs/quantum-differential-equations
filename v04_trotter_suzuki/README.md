# V04 — Trotter–Suzuki Product Formulas

**From noncommuting Hamiltonians to controllable quantum circuit approximations**

[Previous: V03 — Hamiltonian Simulation](../v03_hamiltonian_simulation/) | [Next: V05 — Linear Combination of Unitaries](../v05_linear_combination_of_unitaries/)

## 1. Motivation: why do we need Trotterisation?

In V03, we showed that a Pauli string $P$ satisfies $P^2=I$, so its evolution can be implemented exactly using a rotation and basis changes.

```math
e^{-i\theta P}=\cos(\theta)I-i\sin(\theta)P.
```

A general time-independent Hamiltonian is a sum of such terms:

```math
H=\sum_{j=1}^{m} H_j,\qquad H_j=h_j P_j,\qquad h_j\in\mathbb{R}.
```

We want to implement the full evolution without explicitly constructing its exponentially large matrix:

```math
U(t)=e^{-itH}.
```

If all terms commute, individual Pauli rotations can be composed exactly. If not, multiplying their exponentials generally introduces an error. Product formulas overcome this problem by dividing the evolution into small slices and composing elementary evolutions in a carefully chosen order.

![Exact versus approximate evolution](diagrams/splitting_problem.svg)

We use finite-dimensional, time-independent Hermitian Hamiltonians, exact elementary rotations and units with $\hbar=1$ throughout this version.

## 2. Commutators and the origin of the error

For operators $A$ and $B$, the commutator is

```math
[A,B]=AB-BA.
```

If $[A,B]=0$, then the power-series definition of the exponential and the binomial theorem imply

```math
e^{A+B}=e^Ae^B=e^Be^A.
```

For noncommuting operators this factorisation does not generally hold. Consider the Pauli matrices:

```math
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
Y=\begin{pmatrix}0&-i\\i&0\end{pmatrix}.
```

Multiplication gives

```math
XZ=\begin{pmatrix}0&-1\\1&0\end{pmatrix}=-iY,\qquad
ZX=\begin{pmatrix}0&1\\-1&0\end{pmatrix}=iY.
```

Hence

```math
[X,Z]=-2iY.
```

The order of operations changes the result. This is the algebraic source of Trotter error.

### 2.1 Derive the leading error from Taylor series

Let $H=A+B$, with $A$ and $B$ Hermitian, and let $\delta$ denote a small time interval. The exact solution has expansion

```math
e^{-i\delta(A+B)}=I-i\delta(A+B)-\frac{\delta^2}{2}(A^2+AB+BA+B^2)+O(\delta^3).
```

**Convention:** in this repository, we apply $A$ first and $B$ second, in chronological circuit order. Matrices therefore multiply from right to left:

```math
S_1(\delta)=e^{-i\delta B}e^{-i\delta A}.
```

Multiplying the two Taylor series,

```math
S_1(\delta)=I-i\delta(A+B)-\delta^2\left(\frac{A^2}{2}+BA+\frac{B^2}{2}\right)+O(\delta^3).
```

Subtract the exact expansion:

```math
\boxed{S_1(\delta)-e^{-i\delta(A+B)}=\frac{\delta^2}{2}[A,B]+O(\delta^3).}
```

Reversing the execution order reverses the sign of the leading term. The order of convergence remains the same.

## 3. Baker–Campbell–Hausdorff (BCH) formula

The BCH formula describes the logarithm of a product of exponentials (locally near the identity):

```math
\log(e^Me^N)=M+N+\frac{1}{2}[M,N]+\frac{1}{12}[M,[M,N]]+\frac{1}{12}[N,[N,M]]+\cdots.
```

Set $M=-i\delta B$ and $N=-i\delta A$. Then

```math
\log S_1(\delta)=-i\delta(A+B)+\frac{\delta^2}{2}[A,B]+O(\delta^3).
```

The product is itself unitary, but its effective generator differs from the intended Hamiltonian. This is an approximation error, not a violation of normalisation. BCH also explains how symmetric formulas cancel certain error terms.

## 4. First-order Lie–Trotter formula

### 4.1 Divide time into slices

Choose a positive integer $r$ and define

```math
\delta=\frac{t}{r}.
```

Apply the two elementary evolutions on each slice:

```math
U_1(t,r)=\left(e^{-i\delta B}e^{-i\delta A}\right)^r.
```

The Lie–Trotter product formula states that

```math
\boxed{e^{-it(A+B)}=\lim_{r\to\infty}\left(e^{-itB/r}e^{-itA/r}\right)^r.}
```

![First-order circuit: repeated time slices](diagrams/lie_trotter_circuit.svg)

Every elementary rotation uses the full slice duration for its own Hamiltonian term. This is an operator splitting, not physical free evolution for a duration $2\delta$ under $A+B$.

### 4.2 Why is the global error first order?

Let $V=e^{-i\delta(A+B)}$ and $W=S_1(\delta)$. The telescoping identity is

```math
W^r-V^r=\sum_{k=0}^{r-1}W^{r-1-k}(W-V)V^k.
```

Both matrices are unitary, so using the spectral operator norm and the triangle inequality,

```math
\|W^r-V^r\|_2\leq r\|W-V\|_2.
```

For Hermitian $A,B$, a rigorous local estimate (not merely a Taylor approximation) is

```math
\|S_1(\delta)-e^{-i\delta(A+B)}\|_2\leq\frac{\delta^2}{2}\|[A,B]\|_2.
```

To see why, for positive $s$ differentiate $W(s)=e^{-isB}e^{-isA}$:

```math
W'(s)=-i\left(B+e^{-isB}Ae^{isB}\right)W(s).
```

The generator differs from $A+B$ by $e^{-isB}Ae^{isB}-A$. Its norm is at most $s\|[A,B]\|_2$, by integrating the derivative of the conjugated operator. Variation of constants and unitarity give the integral of this bound over $[0,\delta]$, yielding the stated estimate. The same bound holds for negative $\delta$ by reversing time.

Therefore

```math
\boxed{\|U_1(t,r)-U(t)\|_2\leq\frac{t^2}{2r}\|[A,B]\|_2.}
```

For fixed $t$, the error is $O(r^{-1})$. To guarantee an operator error at most $\epsilon$, it is sufficient to choose

```math
r\geq\max\left(1,\left\lceil\frac{t^2\|[A,B]\|_2}{2\epsilon}\right\rceil\right).
```

For multiple terms the same argument, applied recursively to a sum of Hermitian operators, gives

```math
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{2r}
\sum_{j\lt k}\|[H_j,H_k]\|_2.
```

This explains why commuting groups and local interaction structure can improve simulation costs.

## 5. Numerical toy example: a single qubit

Reuse the Hamiltonian from V03:

```math
A=0.7X,\quad B=0.4Z,\quad H=A+B.
```

The commutator and its norm are

```math
[A,B]=-0.56iY,\qquad \|[A,B]\|_2=0.56.
```

Since $H^2=(0.7^2+0.4^2)I$, define $\omega=\sqrt{0.65}$. The exact evolution is

```math
U(t)=\cos(\omega t)I-i\frac{H}{\omega}\sin(\omega t).
```

For $t=1$ and one Trotter slice, the approximation is

```math
U_1(1,1)=R_Z(0.8)R_X(1.4).
```

Here $R_P(\theta)=e^{-i\theta P/2}$, so the gate angle is twice the coefficient multiplied by the substep duration.

For $r=4$, the circuit applies $R_X(0.35)$ followed by $R_Z(0.2)$, repeated four times. Its rigorous first-order error bound is $0.28/4=0.07$.

A simple probability measurement may not reveal all the errors in a circuit. We therefore compare the full unitaries using the spectral operator norm, which measures worst-case state-vector error:

```math
E(r)=\|U_{\mathrm{approx}}-U\|_2=\max_{\|\psi\|=1}\|(U_{\mathrm{approx}}-U)|\psi\rangle\|_2.
```

## 6. Second-order Suzuki / Strang splitting

The first-order approximation is asymmetric. Can we remove its leading error without simply increasing $r$?

Split the evolution under $A$ into two half steps, placing $B$ between them:

```math
\boxed{S_2(\delta)=e^{-i\delta A/2}e^{-i\delta B}e^{-i\delta A/2}.}
```

![Second-order symmetric quantum circuit](diagrams/strang_circuit.svg)

### 6.1 Why symmetry improves accuracy

Write $M=-i\delta A$ and $N=-i\delta B$. Expanding the first two factors,

```math
e^{M/2}e^N=I+M/2+N+M^2/8+MN/2+N^2/2+O(\delta^3).
```

Multiplying by the final $e^{M/2}$ yields

```math
e^{M/2}e^Ne^{M/2}=I+M+N+\frac{M^2+MN+NM+N^2}{2}+O(\delta^3).
```

These terms agree with $e^{M+N}$ up to second order. Thus the local error is $O(\delta^3)$.

A deeper explanation is time-reversal symmetry:

```math
S_2(-\delta)=S_2(\delta)^{-1}.
```

Near zero the logarithm is consequently an odd power series in $\delta$. There can be no quadratic term in that logarithm. Its leading corrections involve nested commutators such as $[A,[A,B]]$ and $[B,[A,B]]$.

### 6.2 Global error

Repeating $r$ symmetric steps gives

```math
U_2(t,r)=S_2(t/r)^r,\qquad
\|U_2(t,r)-U(t)\|_2=O(t^3/r^2).
```

The constant depends on the Hamiltonian; this is asymptotic scaling, not a numerical error certificate.

For $m$ terms, use half steps of terms $1$ through $m-1$, a full step of term $m$, then the half steps in reverse order. This palindromic schedule preserves the same symmetry.

### 6.3 Gate cancellation between slices

At adjacent symmetric slices, the two identical half rotations can be merged into one full rotation:

```math
e^{-i\delta A/2}e^{-i\delta A/2}=e^{-i\delta A}.
```

![Merging neighbouring half steps](diagrams/merge_half_steps.svg)

The provided code deliberately does not merge them, making the raw product formula and gate counts easy to inspect. Optimising the circuit can reduce the actual counts.

## 7. Fourth-order Suzuki formula

To obtain an even higher order, compose five second-order steps with carefully selected time coefficients:

```math
S_4(\delta)=S_2(p\delta)^2 S_2((1-4p)\delta) S_2(p\delta)^2.
```

Let the leading local logarithmic error of $S_2$ be $\delta^3 C_3$. The five substeps must satisfy two conditions:

```math
4p+(1-4p)=1,\qquad 4p^3+(1-4p)^3=0.
```

The first preserves the total simulated time; the second cancels the leading cubic error. Solving gives

```math
\boxed{p=\frac{1}{4-4^{1/3}}\approx0.41449077.}
```

The middle duration is negative:

```math
1-4p\approx-0.65796309.
```

![Fourth-order five-stage Suzuki composition](diagrams/suzuki_fourth_order.svg)

Negative time is implementable here because unitary gates are reversible: reverse the rotation angle. This argument does not automatically generalise to irreversible dissipative dynamics.

Symmetry eliminates even powers in the logarithm, so after cancelling the cubic term the leading local error is fifth order. Repeating slices gives

```math
\|U_4(t,r)-U(t)\|_2=O(t^5/r^4).
```

The recursive Suzuki construction extends this to order $2k$ for $k\geq2$:

```math
S_{2k}(\delta)=S_{2k-2}(p_k\delta)^2 S_{2k-2}((1-4p_k)\delta) S_{2k-2}(p_k\delta)^2,
\qquad p_k=\frac{1}{4-4^{1/(2k-1)}}.
```

Higher order is not always preferable: the number of elementary exponentials increases rapidly with the order.

## 8. Two-qubit example: interactions and local fields

Consider a two-site transverse-field-style Hamiltonian:

```math
H=0.8(X\otimes X)+0.6(Z\otimes I)-0.3(I\otimes Z).
```

The local $Z$ terms commute with each other, but each fails to commute with the $XX$ interaction. Unlike the commuting example in V03, multiplying one evolution per term does not yield the exact result in general.

In our Pauli label convention, the rightmost symbol acts on qubit 0, as in Qiskit. Thus `ZI` acts on qubit 1, and `IZ` on qubit 0.

![Elementary two-qubit first-order slice](diagrams/two_qubit_slice.svg)

The interaction rotation is implemented via Hadamard basis changes, a CNOT parity computation, a Z rotation and a second CNOT to uncompute parity. Local fields require only a single Z rotation. All are elementary gates from V03.

## 9. Python and Qiskit implementation

```mermaid
flowchart TD
    A[Ordered Pauli terms and simulation time] --> B[Choose order and number of slices]
    B --> C[Generate chronological rotation schedule]
    C --> D[NumPy product of Pauli exponentials]
    C --> E[Qiskit basis changes and parity rotations]
    A --> F[SciPy exact matrix exponential]
    D --> G[Operator norm error]
    F --> G
    E --> H[Compare circuit unitary and matrix product]
    H --> I[Gate counts and depth]
    G --> J[Accuracy versus cost]
    I --> J
```

`main.py` is the dense mathematical reference implementation. The key design is a shared schedule of `(Pauli label, coefficient * duration)` pairs, in chronological order. Each pair represents an exact elementary exponential. The circuit implementation in `quantum.py` consumes the same schedule, avoiding accidental reversal of the product order.

For example:

```python
from main import product_formula, exact_evolution, operator_error

terms = {'X': 0.7, 'Z': 0.4}
U = product_formula(terms, t=1.0, reps=8, order=2)
reference = exact_evolution(terms, t=1.0)
print(operator_error(U, reference))
```

The first-order circuit for a single slice can also be constructed directly:

```python
from qiskit import QuantumCircuit

dt = 0.25
qc = QuantumCircuit(1)
qc.rx(2 * 0.7 * dt, 0)  # A first
qc.rz(2 * 0.4 * dt, 0)  # B second
print(qc.draw())
```

The general implementation handles I, X, Y and Z strings, signed coefficients and identity-only terms (global phases). No call to a black-box Trotter synthesis algorithm is needed. Qiskit also provides `PauliEvolutionGate`, `LieTrotter` and `SuzukiTrotter` for production use; the explicit construction here is intentional for learning.

## 10. Experimental results

For the single-qubit Hamiltonian at $t=1$, the numerical operator errors are:

| Slices r | First order | Second order | Fourth order |
|---:|---:|---:|---:|
| 1 | 2.604133e-1 | 4.730505e-2 | 6.276602e-4 |
| 8 | 3.134867e-2 | 7.035204e-4 | 1.436681e-7 |
| 32 | 7.832715e-3 | 4.393693e-5 | 5.607048e-10 |

![Single-qubit convergence plot](results/single_qubit_convergence.png)

For a fixed Hamiltonian and time, doubling $r$ asymptotically reduces the errors by factors of 2, 4 and 16 for orders 1, 2 and 4 respectively. This is verified by tests in the intermediate convergence regime.

![Two-qubit convergence plot](results/two_qubit_convergence.png)

The two-qubit example also shows the trade-off between accuracy and raw gate count:

![Accuracy versus raw gate cost](results/accuracy_vs_cost.png)

The raw counts are calculated from our explicit parity construction; they are not transpiled hardware measurements. CSV data are available in [results/benchmark.csv](results/benchmark.csv). These are small classical simulations, not evidence of quantum advantage.

## 11. Computational complexity and circuit resources

Let $m$ denote the number of Pauli terms, $w$ the maximum Pauli weight and $r$ the number of slices. A nonidentity Pauli string of weight $w$ requires $2(w-1)$ CNOT gates, one Z rotation and up to $4w$ basis-change gates in this construction, assuming all-to-all connectivity.

| Formula | Raw exponentials per slice | Asymptotic global error (fixed H) |
|---|---:|---:|
| First order | m | O(t²/r) |
| Second order | 2m − 1 | O(t³/r²) |
| Fourth order | 5(2m − 1) | O(t⁵/r⁴) |
| Order 2k | 5^(k−1)(2m − 1) | O(t^(2k+1)/r^(2k)) |

These are schedule counts before eliminating zeros, identities, or merging rotations. For fixed order, gate count is at most $O(rmw)$; the order-dependent prefactor grows as indicated above. The number of slices required depends on commutator norms, evolution time and precision. For first order the explicit bound in Section 4 is sufficient; for higher orders one needs the relevant nested-commutator constants for a rigorous guarantee.

For two terms, the first-order error bound scales as $t^2/\epsilon$ in the number of slices. For a fixed Hamiltonian, the second-order asymptotic slice scaling is $O(t^{3/2}/\sqrt{\epsilon})$. These are upper-bound or asymptotic statements, not lower bounds or guarantees of optimality.

Dense classical simulation stores a $2^n\times2^n$ matrix and is only suitable for small examples. The Qiskit circuit does not construct this dense matrix until we explicitly request `Operator(qc)` for validation. A quantum device would apply gates directly. State preparation, measurement, hardware connectivity, gate synthesis and fault-tolerance are not included in the raw gate count.

### Error budget

Trotter error is only one part of a complete simulation error budget. With consistent norms and suitable error bounds, the triangle inequality allows us to allocate error across product approximation, gate synthesis and implementation. Hardware noise requires a channel-level analysis rather than treating every noisy process as a unitary.

## 12. How to run

From the repository root, activate the shared virtual environment and enter V04:

```bash
source .venv/bin/activate
cd v04_trotter_suzuki
python main.py
python -m pytest -v
python quantum.py
```

Dependencies: NumPy, SciPy, Matplotlib, pytest and Qiskit. No account or real quantum hardware is necessary.

The numerical tests verify the commutator sign, execution order, leading Taylor error, unitarity, exact commuting cases, convergence orders, rigorous first-order bounds, symmetric schedules and gate costs. The Qiskit tests compare circuit matrices with the shared numerical schedule, including Y terms and global phases.

**Validation status:** 22 numerical tests passed during preparation. Qiskit was not installed in that environment, so its test module was skipped; the 13 Qiskit cases require local verification.

## 13. Limitations and interview questions

Product formulas are most natural when elementary exponentials are cheap to implement and the Hamiltonian has favourable commutator structure. They can require many gates for long evolution times, high precision, or large noncommuting terms. They do not automatically provide an efficient construction for an arbitrary dense matrix or nonunitary evolution.

Questions to answer without notes:

1. Why does the exponential of a sum generally not equal the product of exponentials?
2. Derive the leading commutator error and explain its sign convention.
3. Why is the local first-order error quadratic but the global error linear in the step size?
4. Why does symmetric splitting cancel the quadratic term?
5. Derive the fourth-order Suzuki coefficient and explain the negative substep.
6. How do you trade gate count against approximation error?
7. Can a product formula be inaccurate even though each gate is perfectly unitary?
8. How does Hamiltonian structure change the commutator bounds and circuit costs?

## 14. Transition to V05 — Linear Combination of Unitaries (LCU)

We have learned to approximate the exponential of a sum using a **product** of elementary unitaries. We now ask a different question: how can we represent a **sum** of unitaries itself inside a quantum circuit?

```math
A=\sum_j a_j U_j.
```

Even when every $U_j$ is unitary, $A$ generally is not. LCU introduces an ancilla, coherent selection, state preparation and postselection to encode such an operator. This will lead to block-encoding, qubitisation, QSP/QSVT and eventually LCHS for nonunitary differential equations.

## References

- Lin Lin, [Lecture Notes on Quantum Algorithms for Scientific Computation](https://arxiv.org/abs/2201.08309).
- A. M. Childs, Y. Su, M. C. Tran, N. Wiebe, S. Zhu, [Theory of Trotter Error with Commutator Scaling](https://doi.org/10.1103/PhysRevX.11.011020), Physical Review X 11, 011020 (2021).
- IBM Quantum Documentation: [PauliEvolutionGate](https://qiskit.qotlabs.org/docs/api/qiskit/qiskit.circuit.library.PauliEvolutionGate), [SuzukiTrotter](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.synthesis.SuzukiTrotter).
