# V05 — Linear Combination of Unitaries (LCU)

## 1. From products to linear combinations

V04 approximated Hamiltonian evolution by **products** of elementary unitaries. Here we investigate a different primitive: a **weighted sum** of unitaries.

```math
A=\sum_{j=0}^{m-1} c_j U_j,\qquad U_j^\dagger U_j=I.
```

The sum need not be unitary. For example,

```math
A=\frac{I+Z}{2}=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
```

This is a projection, not a reversible operation. We cannot directly implement it as a deterministic unitary gate on the original system. Instead, we introduce an ancilla and encode the sum in a block of a larger unitary. Measurement can then recover the action of that block on a state.

LCU is useful for Hamiltonian simulation through truncated series (rather than product formulas), and for constructing block-encodings of operators used in quantum linear solvers and QSVT. It is not, on its own, a deterministic implementation of an arbitrary nonunitary map.

## 2. Mathematical formulation

Let the system Hilbert space be $\mathcal H=\mathbb C^d$. Assume $m$ nonzero coefficients; write

```math
c_j=w_j e^{i\phi_j},\qquad w_j=|c_j|,\qquad V_j=e^{i\phi_j}U_j.
```

Multiplication by a unit-modulus complex number preserves unitarity, so

```math
A=\sum_j w_j V_j,\qquad \alpha=\sum_j w_j\gt0.
```

The coefficient phase must be retained in SELECT: it becomes a **relative phase between branches**, not a disposable global phase of the entire circuit.

By the triangle inequality,

```math
\|A\|_2\leq \sum_j w_j\|V_j\|_2=\alpha.
```

Hence $A/\alpha$ is a contraction. This scaling matters because any subblock of a unitary has operator norm at most one.

Introduce $a=\lceil\log_2 m\rceil$ ancilla qubits and let $M=2^a$. Pad unused indices with zero weights and identity unitaries. The joint Hilbert space is

```math
\mathcal K=\mathbb C^M\otimes\mathcal H.
```

The first tensor factor is the ancilla. In Qiskit, the ancilla occupies the higher-index qubits, while the system occupies the lower-index qubits, so this matches its little-endian matrix convention.

## 3. PREPARE: encode the coefficients

Define a unitary $P$ whose first column is

```math
P|0^a\rangle=|p\rangle=\sum_{j=0}^{M-1}\sqrt{\frac{w_j}{\alpha}}|j\rangle.
```

The square roots are necessary: amplitudes, not probabilities, are encoded in a quantum state. The state is normalized because

```math
\langle p|p\rangle=\sum_j\frac{w_j}{\alpha}=1.
```

Any unit vector can be extended to an orthonormal basis; hence a unitary $P$ exists. Our dense reference implementation uses a Householder reflection. For real nonnegative $p$, set $v=e_0-p$. If $v\ne0$,

```math
P=I-2\frac{vv^T}{v^Tv}.
```

Since $v^Te_0=1-p_0$ and $v^Tv=2(1-p_0)$, we get $Pe_0=e_0-v=p$. Also $P^TP=I$. If $p=e_0$, take $P=I$.

This is a convenient classical construction, not a claim that arbitrary PREPARE is cheap on hardware.

## 4. SELECT: apply the selected unitary coherently

Define

```math
S=\operatorname{SELECT}(V)=\sum_{j=0}^{M-1}|j\rangle\langle j|\otimes V_j.
```

Its action is

```math
S(|j\rangle\otimes|\psi\rangle)=|j\rangle\otimes V_j|\psi\rangle.
```

No measurement occurs. All branches remain coherent. To prove unitarity, use $\langle j|k\rangle=\delta_{jk}$:

```math
\begin{aligned}
S^\dagger S
&=\sum_{j,k}|j\rangle\langle j|k\rangle\langle k|\otimes V_j^\dagger V_k\\
&=\sum_j |j\rangle\langle j|\otimes I\\
&=I_M\otimes I_d.
\end{aligned}
```

In the ancilla-major basis, SELECT is block diagonal, with $V_j$ on its diagonal.

## 5. UNPREPARE: derive the LCU identity

Define the full circuit operator

```math
W=(P^\dagger\otimes I)S(P\otimes I).
```

![LCU circuit](diagrams/lcu_circuit.svg)

Start with $|0^a\rangle|\psi\rangle$. PREPARE produces

```math
\sum_j\sqrt{w_j/\alpha}|j\rangle|\psi\rangle.
```

SELECT produces

```math
\sum_j\sqrt{w_j/\alpha}|j\rangle V_j|\psi\rangle.
```

Finally apply $P^\dagger$ to the ancilla. Projecting the result onto the ancilla-zero subspace gives

```math
\begin{aligned}
(\langle0^a|\otimes I)W(|0^a\rangle\otimes|\psi\rangle)
&=\sum_j\sqrt{w_j/\alpha}\langle0^a|P^\dagger|j\rangle V_j|\psi\rangle\\
&=\sum_j\frac{w_j}{\alpha}V_j|\psi\rangle\\
&=\frac{A}{\alpha}|\psi\rangle.
\end{aligned}
```

The second square-root coefficient comes from UNPREPARE, since $\langle0^a|P^\dagger=\langle p|$.

As this holds for every system vector, we obtain the operator identity

```math
\boxed{(\langle0^a|\otimes I)W(|0^a\rangle\otimes I)=A/\alpha.}
```

![Encoded block](diagrams/block_structure.svg)

This is an exact block-encoding of $A$ with normalization $\alpha$. V06 will formalize the general definition and arithmetic of block-encodings.

## 6. Measurement and success probability

The full output state can be decomposed as

```math
W|0^a\rangle|\psi\rangle=|0^a\rangle\frac{A|\psi\rangle}{\alpha}+|\mathrm{bad}\rangle,
```

where the bad component is orthogonal to the ancilla-zero subspace. By the Born rule, for normalized $\psi$,

```math
\boxed{p_{\mathrm{success}}=\frac{\|A\psi\|^2}{\alpha^2}.}
```

Conditioned on measuring zero, the system is in the state

```math
|\psi_{\mathrm{out}}\rangle=\frac{A|\psi\rangle}{\|A\psi\|},
```

provided $A\psi\ne0$. Otherwise success is impossible. The norm is lost upon normalization; the success probability carries information about it.

Unlike classical matrix addition, this procedure is probabilistic. Repeated independent trials have expected count $1/p_{\mathrm{success}}$ when $p_{\mathrm{success}}\gt0$.

### 6.1. Numerical example: two noncommuting Pauli operators

Let

```math
A=0.7X+0.3Z,\qquad \alpha=1,\qquad |\psi\rangle=|0\rangle.
```

Then

```math
A=\begin{pmatrix}0.3&0.7\\0.7&-0.3\end{pmatrix},\qquad A|0\rangle=0.3|0\rangle+0.7|1\rangle.
```

Use a single ancilla with

```math
P=R_Y(\theta),\qquad \theta=2\arctan\sqrt{0.3/0.7}.
```

The first column of $R_Y(\theta)$ is $(\sqrt{0.7},\sqrt{0.3})^T$. Then

```math
\begin{aligned}
|00\rangle &\xrightarrow{P\otimes I} \sqrt{0.7}|00\rangle+\sqrt{0.3}|10\rangle\\
&\xrightarrow{S}\sqrt{0.7}|01\rangle+\sqrt{0.3}|10\rangle\\
&\xrightarrow{P^\dagger\otimes I}|0\rangle(0.3|0\rangle+0.7|1\rangle)\\
&\quad+\sqrt{0.21}|1\rangle(|0\rangle-|1\rangle).
\end{aligned}
```

The probability of measuring zero is $0.3^2+0.7^2=0.58$, and the probability of measuring one is $0.42$. The conditional output is $(0.3,0.7)^T/\sqrt{0.58}$.

![State branches](diagrams/success_probability.svg)

For this particular example $A^2=0.58I$, so the success probability is 0.58 for **every** normalized system state, not just $|0\rangle$.

The circuit uses an open-controlled X on the zero branch and a controlled Z on the one branch:

```text
ancilla |0> ──Ry(θ)──X──●──X──●──Ry(-θ)── measure
                         │     │
system  |ψ> ────────────⊕─────Z──────────────────
```

The X gates on the ancilla convert the usual control-on-one into control-on-zero. The generic implementation uses a Householder PREPARE instead of $R_Y$; either choice gives the same encoded block, though other blocks may differ.

### 6.2. A nonunitary dissipative example

Consider $\dot x=-\gamma Z_0 x$ with $Z_0=(I-Z)/2$, a positive semidefinite projection, and $\gamma\geq0$. The exact evolution is

```math
T(t)=\begin{pmatrix}1&0\\0&e^{-\gamma t}\end{pmatrix}
=\frac{1+e^{-\gamma t}}{2}I+\frac{1-e^{-\gamma t}}{2}Z.
```

For $t\geq0$, both coefficients are nonnegative and sum to one. LCU therefore encodes $T(t)$ with $\alpha=1$, exactly, even though $T(t)$ is not unitary for positive $\gamma t$.

For $|\psi\rangle=|1\rangle$, success has probability $e^{-2\gamma t}$. This example exposes a central difficulty of quantum algorithms for dissipative dynamics: small output norms can make postselection expensive.

## 7. Application: truncated Taylor Hamiltonian simulation

Suppose

```math
H=\sum_{j=0}^{m-1}h_j U_j,\qquad H=H^\dagger.
```

Instead of V04's product approximations, truncate the exponential series at order $K$:

```math
T_K(t)=\sum_{k=0}^K\frac{(-it)^k}{k!}H^k.
```

Expand each power without changing the order of factors:

```math
H^k=\sum_{j_1,\ldots,j_k}h_{j_1}\cdots h_{j_k}U_{j_1}\cdots U_{j_k}.
```

A product of unitaries is unitary even when they do not commute. Thus each ordered tuple supplies one LCU term with coefficient $(-it)^k h_{j_1}\cdots h_{j_k}/k!$. The identity is the order-zero term.

For example, for $H=0.7X+0.4Z$,

```math
\begin{aligned}
T_2(t)={}&I-it(0.7X+0.4Z)\\
&-\frac{t^2}{2}(0.49XX+0.28XZ+0.28ZX+0.16ZZ).
\end{aligned}
```

Here $XX$ denotes matrix multiplication $X X$, **not** a two-qubit tensor product. Because $XZ+ZX=0$, the quadratic contribution reduces to $-0.65t^2 I/2$. The code retains ordered products before any simplification, demonstrating the general construction.

Let $\lambda=\sum_j|h_j|$ and $z=|t|\lambda$. Before combining identical products, the coefficient normalization is

```math
\alpha_K=\sum_{k=0}^K\frac{z^k}{k!}\leq e^z.
```

The error is bounded by the exponential tail:

```math
\begin{aligned}
\|e^{-itH}-T_K(t)\|_2
&\leq\sum_{k=K+1}^\infty\frac{z^k}{k!}\\
&\leq e^z\frac{z^{K+1}}{(K+1)!}.
\end{aligned}
```

For the last inequality, use $(K+1+\ell)!\geq(K+1)!\ell!$ and sum over $\ell\geq0$. This is a conservative numerical certificate, not an asymptotic equality.

![Taylor errors](diagrams/taylor_convergence.svg)

However, the LCU circuit only encodes $T_K(t)/\alpha_K$. It does not deterministically perform $e^{-itH}$. If $\alpha_K$ is large, success can be small even when the Taylor approximation is excellent. Practical algorithms divide time into segments, exploit structured PREPARE and SELECT, and use amplitude amplification with controlled approximation errors.

## 8. Oblivious amplitude amplification: a first look

Let $\Pi=|0^a\rangle\langle0^a|\otimes I$ and $R=I-2\Pi$. One oblivious amplitude amplification step yields

```math
W'=-WRW^\dagger RW.
```

Let $B$ denote the top-left block of $W$. Expanding both reflections and projecting onto the ancilla-zero subspace yields

```math
B'=3B-4BB^\dagger B.
```

Indeed, $W(I-2\Pi)W^\dagger=I-2W\Pi W^\dagger$; multiplying by $(I-2\Pi)W$ and compressing gives the displayed polynomial. If $B=U/2$ for a unitary $U$, then $B'=U$. The good block becomes exactly unitary and its success probability is one.

For general nonunitary $B$, amplification changes the singular values nonlinearly; it is **not** a generic way to obtain $A\psi/\|A\psi\|$ deterministically. Approximate-unitary amplification requires additional error analysis. The `oblivious_step` function illustrates the exact algebra only.

## 9. Resource costs and limitations

| Quantity | Cost / meaning |
|---|---|
| Label register | $\lceil\log_2 m\rceil$ ancilla qubits for $m$ nonzero terms |
| One LCU gadget | One PREPARE, one SELECT, one inverse PREPARE |
| Postselection | Expected $1/p$ independent trials, for $p\gt0$ |
| Direct Taylor enumeration | $1+m+\cdots+m^K$ terms before simplification |
| Dense classical matrix | $(2^a d)\times(2^a d)$ complex entries |

A single SELECT call is an oracle-level cost, not one elementary gate. Our generic Qiskit example explicitly synthesizes dense controlled unitaries and a dense PREPARE; this is deliberately small-scale. A scalable algorithm must exploit structure in the coefficients and operators. Ancilla count, state preparation, gate synthesis, success probability and amplification must all be included in resource estimates.

## 10. Run the code

From the repository root, activate the existing virtual environment, then enter this directory:

```bash
source .venv/bin/activate
cd v05_linear_combination_of_unitaries
python main.py
python -m pytest test_lcu.py -v
python quantum.py
python -m pytest test_quantum.py -v
```

Dependencies: NumPy, SciPy, pytest and Qiskit. Install missing packages into the existing environment with `python -m pip install numpy scipy pytest qiskit`.

```python
from main import X, Z, lcu_unitary, postselect

terms = [(0.7, X), (0.3, Z)]
alpha, W = lcu_unitary(terms)
p, state, full = postselect(terms, [1, 0])
print(alpha * W[:2, :2])
print(p, state)
```

| File | Purpose |
|---|---|
| `main.py` | Dense LCU, postselection, Taylor expansion, amplification |
| `quantum.py` | General Qiskit LCU and elementary two-term circuit |
| `test_lcu.py` | Block identity, unitarity, preparation, probability, Taylor and OAA tests |
| `test_quantum.py` | Circuit-to-matrix validation (requires Qiskit) |
| `diagrams/` | Static SVGs embedded in this README |

## 11. Where we go next

```mermaid
flowchart TD
  A[Pauli decomposition - V03] --> B[Product formulas - V04]
  A --> C[LCU - V05]
  C --> D[Block encoding - V06]
  D --> E[Quantum linear solvers - V07]
  D --> F[Qubitisation and QSP - V08]
  F --> G[QSVT - V09]
  C --> H[LCHS - V10]
```

The central LCU result is that interference makes a normalized sum of unitaries appear as a block of a larger unitary. The next step is to treat that block as an abstract primitive, independent of how it was constructed.

## References

- A. M. Childs and N. Wiebe, [Hamiltonian Simulation Using Linear Combinations of Unitary Operations](https://arxiv.org/abs/1202.5822), 2012.
- D. W. Berry et al., [Simulating Hamiltonian Dynamics with a Truncated Taylor Series](https://arxiv.org/abs/1412.4687), 2015.
- A. Gilyén, Y. Su, G. H. Low, N. Wiebe, [Quantum Singular Value Transformation and Beyond](https://arxiv.org/abs/1806.01838), 2019.
