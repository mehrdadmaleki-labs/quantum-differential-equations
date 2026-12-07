# V05 — Linear Combination of Unitaries (LCU)

**From first principles: matrix addition, quantum interference, nonunitary dynamics and Taylor-series simulation.**

In V03 we learned how to implement individual Hamiltonian evolutions. In V04 we composed them using the Lie–Trotter and Suzuki product formulas. Here we develop a different primitive: a circuit that encodes a **weighted sum** of unitary operators, rather than a product.

Throughout this chapter, the spectral norm is denoted by $\|\cdot\|_2$. We distinguish the target matrix $A$, which need not be unitary, from the larger unitary circuit $W$ that encodes it. We use ancilla-first tensor ordering in the mathematics, consistent with Qiskit when the ancilla occupies the higher-index qubits.

## Roadmap

| Stage | Question | Sections |
|---|---|---|
| I — Motivation | Why is ordinary matrix addition not a quantum gate? | 1 |
| II — Two-term construction | How do PREPARE, SELECT and UNPREPARE work? | 2–5 |
| III — General LCU | How do arbitrary coefficients and many terms work? | 6 |
| IV — Applications | How can we encode dissipative evolution and simulate Hamiltonians? | 7–8 |
| V — Amplification | Can a successful branch be made deterministic? | 9 |
| VI — Implementation | What do the code and tests actually compute? | 10–12 |

---

## 1. Why do we need LCU?

### 1.1. Products versus sums

Let $U_0$ and $U_1$ be unitary matrices. Recall that

```math
U_j^\dagger U_j=I.
```

A product of these matrices is also unitary:

```math
(U_1U_0)^\dagger(U_1U_0)
=U_0^\dagger U_1^\dagger U_1U_0=I.
```

This explains why the Trotter product in V04 can be implemented simply by applying gates in sequence. But suppose our target is

```math
A=c_0U_0+c_1U_1.
```

There is no general gate that adds $U_0$ and $U_1$ on the same register. Indeed,

```math
\begin{aligned}
A^\dagger A={}&(|c_0|^2+|c_1|^2)I\\
&+\overline{c_0}c_1U_0^\dagger U_1
+\overline{c_1}c_0U_1^\dagger U_0,
\end{aligned}
```

which need not equal $I$.

### 1.2. A concrete obstruction: a projection

Take

```math
A=\frac12(I+Z)=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
```

It maps $|0\rangle$ to $|0\rangle$ and $|1\rangle$ to the zero vector. It is not invertible and does not preserve norms. Therefore no unitary gate on this one-qubit space can equal $A$.

We must be careful about the objective: a general nonunitary linear map cannot act deterministically as a unitary on an unknown quantum state. Instead we will construct a larger unitary whose **conditional output** is proportional to $A|\psi\rangle$.

### 1.3. Why an extra qubit helps

Introduce an extra qubit (ancilla) alongside the system register. The ancilla labels which operation we want to apply, while the system contains the input vector.

```math
\mathcal K=\mathcal H_{\mathrm{anc}}\otimes\mathcal H_{\mathrm{sys}}.
```

For one ancilla and one system qubit, the total dimension is $2\cdot2=4$. A joint vector can be written as

```math
|0\rangle\otimes|u\rangle+|1\rangle\otimes|v\rangle
=\begin{pmatrix}u\\v\end{pmatrix},
```

where $u,v\in\mathbb C^2$. The vectors $u$ and $v$ do not need to be separately normalized; the whole vector is normalized if $\|u\|^2+\|v\|^2=1$.

A controlled unitary can operate differently on these two branches. A further ancilla rotation can make the branches interfere. This is the mechanism of LCU.

### 1.4. Discover the construction rather than assume it

Start with two arbitrary positive coefficients $c_0,c_1$. We seek a circuit whose successful branch is proportional to $(c_0U_0+c_1U_1)\psi$. Introduce an ancilla and an initially unknown normalized vector

```math
|\chi\rangle=p|0\rangle+q|1\rangle,\qquad |p|^2+|q|^2=1.
```

Conditionally applying the two unitaries produces

```math
|\Phi\rangle=p|0\rangle U_0|\psi\rangle+q|1\rangle U_1|\psi\rangle.
```

The labels prevent these two terms from adding on the system alone. How do we erase the labels coherently? Project the ancilla onto its original prepared direction $|\chi\rangle$. Since $\langle\chi|=\bar p\langle0|+\bar q\langle1|$, orthogonality gives

```math
\begin{aligned}
(\langle\chi|\otimes I)|\Phi\rangle
&=p\bar p U_0|\psi\rangle+q\bar q U_1|\psi\rangle\\
&=|p|^2U_0|\psi\rangle+|q|^2U_1|\psi\rangle.
\end{aligned}
```

Match coefficients to the target divided by an unknown positive constant $\alpha$:

```math
|p|^2=c_0/\alpha,\quad |q|^2=c_1/\alpha.
```

The normalization constraint forces $1=(c_0+c_1)/\alpha$. Hence

```math
\boxed{\alpha=c_0+c_1,\qquad p=\sqrt{c_0/\alpha},\qquad q=\sqrt{c_1/\alpha}.}
```

We choose real nonnegative amplitudes; other phases could be used, but cancel in this matched preparation/projection. This derivation explains why the coefficient sum and square roots occur. We did not assume either formula.

How do we project onto $|\chi\rangle$ using a computational-basis measurement? Choose a unitary $P$ with $P|0\rangle=|\chi\rangle$. Then $\langle\chi|=\langle0|P^\dagger$. Applying $P^\dagger$ before measuring the ancilla implements exactly the desired projection onto $|\chi\rangle$. Thus the entire circuit follows from the target equation:

```mermaid
flowchart TD
  A[Want a weighted sum of operations] --> B[Label each unitary with an orthogonal ancilla state]
  B --> C[Project the label onto its prepared direction]
  C --> D[Coefficients become squared amplitudes]
  D --> E[Normalization fixes alpha and square roots]
  E --> F[Implement projection with inverse preparation and measurement]
```

In Sections 2–5 we now turn this discovery into explicit matrices and a circuit.

---

## 2. Start with a two-term example

We will use the same example until the complete circuit has been derived:

```math
A=0.7X+0.3Z,
\qquad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},
\quad Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
```

Classically, matrix addition gives

```math
A=\begin{pmatrix}0.3&0.7\\0.7&-0.3\end{pmatrix}.
```

For $|\psi\rangle=|0\rangle$, our desired unnormalized output is

```math
A|0\rangle=0.3|0\rangle+0.7|1\rangle.
```

Its squared norm is $0.3^2+0.7^2=0.58$, so it is not itself a normalized quantum state. Notice also that

```math
A^\dagger A=A^2=(0.7^2+0.3^2)I=0.58I,
```

because $XZ+ZX=0$. Thus $A$ is not unitary, even though both $X$ and $Z$ are unitary.

Our objective is a two-qubit unitary $W$ such that

```math
W(|0\rangle\otimes|\psi\rangle)
=|0\rangle\otimes A|\psi\rangle
+|1\rangle\otimes|\eta\rangle.
```

Here $|\eta\rangle$ represents the other branch. It ensures the whole output remains normalized. If we measure the ancilla and obtain zero, we recover the normalized version of the desired output.

### 2.1. The three operations

![LCU circuit](diagrams/lcu_circuit.svg)

```mermaid
flowchart TD
  A[Ancilla zero and input system] --> B[PREPARE: encode weights as amplitudes]
  B --> C[SELECT: apply the operation associated with each label]
  C --> D[UNPREPARE: mix the label branches coherently]
  D --> E{Measure ancilla}
  E -->|Zero| F[Desired normalized output]
  E -->|Nonzero| G[Other branch]
```

We now construct each operation explicitly. Until the measurement step, all operations are unitary and no branch is measured.

---

## 3. PREPARE — encode coefficients in amplitudes

### 3.1. Why square roots rather than coefficients?

Let $p=\sqrt{0.7}$ and $q=\sqrt{0.3}$. Define

```math
|p_{\mathrm{anc}}\rangle=p|0\rangle+q|1\rangle.
```

The state is normalized because

```math
p^2+q^2=0.7+0.3=1.
```

If we used $0.7$ and $0.3$ directly, the squared norm would be $0.58$, not one. More importantly, UNPREPARE will introduce a second factor of each amplitude, giving the original coefficients $p^2$ and $q^2$.

### 3.2. Construct the preparation matrix

Recall from V03 that

```math
R_Y(\theta)=\begin{pmatrix}
\cos(\theta/2)&-\sin(\theta/2)\\
\sin(\theta/2)&\cos(\theta/2)
\end{pmatrix}.
```

Choose

```math
\cos(\theta/2)=p,\qquad \sin(\theta/2)=q,
\qquad \theta=2\arctan(q/p).
```

Therefore a suitable PREPARE operator is

```math
P=R_Y(\theta)=\begin{pmatrix}p&-q\\q&p\end{pmatrix},
\qquad
P^\dagger=\begin{pmatrix}p&q\\-q&p\end{pmatrix}.
```

We have $P^\dagger P=I$ since $p^2+q^2=1$. Numerically, $p\approx0.836660$, $q\approx0.547723$, and $\theta\approx1.159279$ radians.

### 3.2.1. Derive the rotation from orthogonality

The first column of $P$ must be $(p,q)^T$. Instead of assuming a rotation formula, write its second column as $(u,v)^T$. For a real orthogonal matrix we need

```math
pu+qv=0,\qquad u^2+v^2=1.
```

The vector $(-q,p)^T$ is perpendicular to $(p,q)^T$ and has unit norm. Choosing this direction gives determinant $p^2+q^2=1$, so $P$ is a rotation. To see why the rotation gate has a half angle, use $Y^2=I$ to separate the exponential series:

```math
\begin{aligned}
R_Y(\theta)&=e^{-i\theta Y/2}\\
&=I\cos(\theta/2)-iY\sin(\theta/2)\\
&=\begin{pmatrix}\cos(\theta/2)&-\sin(\theta/2)\\\sin(\theta/2)&\cos(\theta/2)\end{pmatrix}.
\end{aligned}
```

Matching the first column now gives $\theta=2\operatorname{atan2}(q,p)$, including the endpoint cases where one coefficient is zero.

### 3.3. Apply PREPARE only to the ancilla

The full two-qubit operator is $P\otimes I$, not $P$ alone:

```math
P\otimes I=\begin{pmatrix}pI&-qI\\qI&pI\end{pmatrix}.
```

Acting on the input vector,

```math
\begin{aligned}
(P\otimes I)(|0\rangle\otimes|\psi\rangle)
&=(P|0\rangle)\otimes|\psi\rangle\\
&=p|0\rangle|\psi\rangle+q|1\rangle|\psi\rangle.
\end{aligned}
```

Equivalently, in block-vector notation,

```math
\begin{pmatrix}pI&-qI\\qI&pI\end{pmatrix}
\begin{pmatrix}\psi\\0\end{pmatrix}
=\begin{pmatrix}p\psi\\q\psi\end{pmatrix}.
```

The system has not changed yet. Both branches carry the same input state, with different amplitudes. We have not made two independently accessible copies of the input; this is a single joint quantum state.

---

## 4. SELECT — conditional unitary operations

### 4.1. Define the desired controlled operation

We want to apply $X$ if the ancilla label is zero and $Z$ if it is one:

```math
S(|0\rangle|\psi\rangle)=|0\rangle X|\psi\rangle,
\qquad
S(|1\rangle|\psi\rangle)=|1\rangle Z|\psi\rangle.
```

Using the orthogonal projections

```math
E_0=|0\rangle\langle0|=\begin{pmatrix}1&0\\0&0\end{pmatrix},
\qquad E_1=|1\rangle\langle1|=\begin{pmatrix}0&0\\0&1\end{pmatrix},
```

we can express this operator as

```math
\boxed{S=E_0\otimes X+E_1\otimes Z.}
```

Although this expression itself is a sum, the projections restrict the terms to mutually orthogonal branches. Unlike the target $A$, this sum is unitary.

### 4.2. Derive the matrix representation and prove unitarity

Using the Kronecker product representation from V01,

```math
S=\begin{pmatrix}X&0\\0&Z\end{pmatrix}
=\begin{pmatrix}
0&1&0&0\\1&0&0&0\\0&0&1&0\\0&0&0&-1
\end{pmatrix}.
```

Since $E_0E_1=E_1E_0=0$ and $E_0+E_1=I$,

```math
S^\dagger S=E_0\otimes X^\dagger X+E_1\otimes Z^\dagger Z=I\otimes I.
```

In matrix language, each diagonal block is unitary, so the entire block diagonal matrix is unitary.

### 4.3. Act on the prepared state

By linearity,

```math
S\begin{pmatrix}p\psi\\q\psi\end{pmatrix}
=\begin{pmatrix}pX\psi\\qZ\psi\end{pmatrix}.
```

Equivalently,

```math
p|0\rangle X|\psi\rangle+q|1\rangle Z|\psi\rangle.
```

At this point we still have **labelled branches**, not the desired sum. The two labels are orthogonal. Measuring the label now would randomly choose $X$ or $Z$, and the result would be a classical mixture of outputs rather than a coherent linear combination.

### 4.4. How can SELECT be implemented with elementary gates?

A conventional controlled-X applies $X$ when the control is one. To make it act when the control is zero, flip the ancilla before and after the CNOT:

```math
C_0(X)=(X\otimes I)C_1(X)(X\otimes I).
```

For input label zero, the first flip changes it to one, so the CNOT acts; the final flip restores zero. For input label one, the CNOT does not act. A controlled-Z then implements the other branch. Thus

```math
S=C_1(Z)C_0(X).
```

The two controlled gates commute because they act on disjoint label subspaces. This is the elementary SELECT implemented by `two_term_xz()` in `quantum.py`.

---

## 5. UNPREPARE — make the branches interfere

### 5.1. Why apply the inverse preparation?

We have obtained

```math
\begin{pmatrix}pX\psi\\qZ\psi\end{pmatrix}.
```

We want the top block to become $0.7X\psi+0.3Z\psi$. The first row of $P^\dagger$ is $(p,q)$, so applying $P^\dagger\otimes I$ accomplishes exactly this:

```math
\begin{aligned}
(P^\dagger\otimes I)\begin{pmatrix}pX\psi\\qZ\psi\end{pmatrix}
&=\begin{pmatrix}pI&qI\\-qI&pI\end{pmatrix}
\begin{pmatrix}pX\psi\\qZ\psi\end{pmatrix}\\
&=\begin{pmatrix}(p^2X+q^2Z)\psi\\pq(Z-X)\psi\end{pmatrix}.
\end{aligned}
```

Since $p^2=0.7$ and $q^2=0.3$, the upper block is $A\psi$.

The lower block is essential: it is the complementary output of a unitary operation. UNPREPARE mixes the label branches; it does not in general return the ancilla deterministically to zero.

### 5.2. Derive the complete four-dimensional unitary

Define

```math
W=(P^\dagger\otimes I)S(P\otimes I).
```

First multiply the two rightmost factors:

```math
S(P\otimes I)=\begin{pmatrix}pX&-qX\\qZ&pZ\end{pmatrix}.
```

Then multiply by the remaining factor:

```math
\boxed{
W=\begin{pmatrix}
p^2X+q^2Z&pq(Z-X)\\
pq(Z-X)&q^2X+p^2Z
\end{pmatrix}.
}
```

For our example, write $b=\sqrt{0.21}$. The explicit matrix is

```math
W=\begin{pmatrix}
0.3&0.7&b&-b\\
0.7&-0.3&-b&-b\\
b&-b&0.7&0.3\\
-b&-b&0.3&-0.7
\end{pmatrix}.
```

Each factor of $W$ is unitary. Therefore $W$ is unitary, even though its upper-left block $A$ is not.

![Encoded block](diagrams/block_structure.svg)

This is the fundamental result: the target operator appears in a submatrix of a larger unitary. The other blocks are not part of the target, but they make the larger transformation reversible.

### 5.3. Follow every amplitude for the input |00>

Use the basis order $|00\rangle,|01\rangle,|10\rangle,|11\rangle$, with ancilla first. Starting with system state $|0\rangle$:

```math
\begin{aligned}
|00\rangle &\xrightarrow{P\otimes I}p|00\rangle+q|10\rangle\\
&\xrightarrow{S}p|01\rangle+q|10\rangle\\
&\xrightarrow{P^\dagger\otimes I}
q^2|00\rangle+p^2|01\rangle+pq|10\rangle-pq|11\rangle.
\end{aligned}
```

| Joint state | Initial | After PREPARE | After SELECT | After UNPREPARE |
|---|---:|---:|---:|---:|
| 00 | 1 | p | 0 | 0.3 |
| 01 | 0 | 0 | p | 0.7 |
| 10 | 0 | q | q | b |
| 11 | 0 | 0 | 0 | -b |

Here $p=\sqrt{0.7}$, $q=\sqrt{0.3}$ and $b=pq$. The output is still a unit vector:

```math
0.3^2+0.7^2+b^2+b^2=0.58+0.42=1.
```

![State branches](diagrams/success_probability.svg)

The following circuit realizes exactly this rotation-based choice of $P$:

```text
ancilla q1: |0> ──Ry(θ)──X──●──X──●──Ry(-θ)── M
                             │     │
system  q0: |ψ> ────────────⊕─────Z────────────
                 PREPARE     SELECT   UNPREPARE
```

### 5.4. Measurement: what exactly is postselection?

The output state can be written as

```math
|\Psi\rangle=|0\rangle|g\rangle+|1\rangle|b_{\mathrm{sys}}\rangle,
\qquad |g\rangle=A|\psi\rangle.
```

Measuring only the ancilla corresponds to the orthogonal projectors

```math
\Pi_0=|0\rangle\langle0|\otimes I,
\qquad \Pi_1=|1\rangle\langle1|\otimes I.
```

By the Born rule, the probability of ancilla zero is

```math
p_{\mathrm{success}}=\|\Pi_0|\Psi\rangle\|^2=\|A|\psi\rangle\|^2.
```

For the example it is $0.58$. Conditioned on zero, the joint state becomes

```math
|0\rangle\otimes\frac{0.3|0\rangle+0.7|1\rangle}{\sqrt{0.58}}.
```

The system amplitudes are approximately $(0.393919,0.919145)^T$. The input has been transformed in the desired direction but normalized by measurement.

Postselection means retaining the trials with the desired ancilla outcome. We cannot simply discard the ancilla without conditioning: doing so generally gives a mixed system state. If the probability is $p_{\mathrm{success}}$, repeated independent attempts with freshly prepared input states require $1/p_{\mathrm{success}}$ trials on average. For this example the average is approximately $1.724$.

### 5.5. Why a random choice of gates is not LCU

For the input $|0\rangle$, immediately after SELECT we have $p|01\rangle+q|10\rangle$. If we measured the label at this point, we would obtain $|1\rangle$ with probability $0.7$ or $|0\rangle$ with probability $0.3$. Ignoring the result produces the system density matrix

```math
\rho_{\mathrm{mix}}=0.7|1\rangle\langle1|+0.3|0\rangle\langle0|=\begin{pmatrix}0.3&0\\0&0.7\end{pmatrix}.
```

Instead, UNPREPARE followed by successful postselection gives the pure state

```math
|\phi\rangle=\frac{0.3|0\rangle+0.7|1\rangle}{\sqrt{0.58}}.
```

Its density matrix is

```math
\rho_{\mathrm{LCU}}=|\phi\rangle\langle\phi|=\frac1{0.58}\begin{pmatrix}0.09&0.21\\0.21&0.49\end{pmatrix}.
```

The off-diagonal entries are the coherence between the two output components. For instance, measuring $X$ gives expectation zero for the mixture, but $0.42/0.58$ for the LCU state (use $\operatorname{tr}(X\rho)$). The two procedures are experimentally distinguishable. This is why the label must remain coherent until UNPREPARE.

### 5.6. A second example where the input matters

The X/Z example has the special property $A^\dagger A=0.58I$. Do not infer that every LCU has state-independent success. Take $A=(I+Z)/2$ and $P$ equal to the Hadamard gate. Its SELECT is controlled-Z, since label zero selects $I$. Compute

```math
W=\frac12\begin{pmatrix}I&I\\I&-I\end{pmatrix}\begin{pmatrix}I&0\\0&Z\end{pmatrix}\begin{pmatrix}I&I\\I&-I\end{pmatrix}
=\frac12\begin{pmatrix}I+Z&I-Z\\I-Z&I+Z\end{pmatrix}.
```

For $\psi=u|0\rangle+v|1\rangle$, the output becomes $u|00\rangle+v|11\rangle$. Success probability is $|u|^2$; if $u\ne0$, the normalized output is $|0\rangle$ up to a global phase. If $u=0$, success is impossible. The circuit remains unitary on the joint space even though $A$ annihilates $|1\rangle$.

---
## 6. General LCU construction

We now extend the two-term example to arbitrary coefficients, dimensions and numbers of terms.

### 6.1. Complex coefficients and normalization

Let the target matrix be

```math
A=\sum_{j=0}^{m-1} c_jU_j,\qquad U_j^\dagger U_j=I_d,
```

where $U_j\in\mathbb C^{d\times d}$, and the coefficients $c_j$ may be complex. Discard zero coefficients and assume that at least one remains. Define

```math
w_j=|c_j|,\qquad V_j=\frac{c_j}{|c_j|}U_j,\qquad
\alpha=\sum_j w_j.
```

Because $|c_j/|c_j||=1$, each $V_j$ is unitary:

```math
V_j^\dagger V_j=\left|\frac{c_j}{|c_j|}\right|^2U_j^\dagger U_j=I_d.
```

Consequently, $A=\sum_j w_jV_j$, with nonnegative weights. For example,

```math
A=2X-3Z+iY=2X+3(-Z)+1(iY),\qquad \alpha=6.
```

The signs and complex phases must not be discarded. A phase multiplying an isolated unitary might be globally unobservable, but in SELECT it is a relative phase between different label branches and affects their interference.

Why introduce $\alpha$? First, $\sum_j w_j/\alpha=1$, allowing us to prepare a normalized state. Second,

```math
\|A\|_2\leq\sum_j w_j\|V_j\|_2=\alpha.
```

Thus $A/\alpha$ has norm at most one. A compression of a unitary cannot have norm greater than one: if $J|\psi\rangle=|0\rangle|\psi\rangle$ is an isometry, then

```math
\|J^\dagger WJ\|_2\leq \|J^\dagger\|_2\|W\|_2\|J\|_2=1.
```

Normalization is therefore a mathematical requirement for this construction, not merely a coding convention. It need not be the smallest possible normalization for the target matrix.

### 6.2. How many ancillas do we need?

A register of $a$ qubits has $2^a$ orthogonal basis states. To label $m$ operations, choose

```math
a=\lceil\log_2 m\rceil,\qquad M=2^a.
```

For example, three terms require two ancillas. The unused fourth label gets weight zero and an identity operator:

| Label | Weight | Selected unitary |
|---|---:|---|
| 00 | 2 | X |
| 01 | 3 | -Z |
| 10 | 1 | iY |
| 11 | 0 | I |

The joint dimension is $Md$. The zero-weight label does not contribute to the initial prepared state, but SELECT must still be defined on its subspace for the entire operator to be unitary. If there is only one nonzero term, no ancilla is necessary.

### 6.3. PREPARE for general weights

Define

```math
|p\rangle=\sum_{j=0}^{M-1}\sqrt{\frac{w_j}{\alpha}}|j\rangle.
```

It is normalized because the squared amplitudes sum to one. We need a unitary $P$ such that $P|0^a\rangle=|p\rangle$. In matrix language, its first column is fixed, while its remaining columns can be any orthonormal completion.

**Existence and explicit construction (Householder reflection).**

The implementation in `main.py` uses a Householder reflection rather than a sequence of state-preparation rotations. Let $e_0=(1,0,\ldots,0)^T$ and let $p$ be the real vector of nonnegative amplitudes. Define $v=e_0-p$. If $v=0$, simply choose $P=I$. Otherwise define

```math
Q=\frac{vv^T}{v^Tv},\qquad P=I-2Q.
```

Here $Q^2=Q$ and $Q^T=Q$, so

```math
P^TP=(I-2Q)^2=I-4Q+4Q^2=I.
```

Furthermore,

```math
v^Te_0=1-p_0,\qquad v^Tv=2(1-p_0).
```

It follows that

```math
Pe_0=e_0-2v\frac{1-p_0}{2(1-p_0)}=e_0-v=p.
```

Thus $P$ is unitary and prepares the desired state. Geometrically it reflects $e_0$ across a hyperplane perpendicular to $v$.

For the earlier two-term example, this construction gives

```math
P_{\mathrm{HH}}=\begin{pmatrix}\sqrt{0.7}&\sqrt{0.3}\\\sqrt{0.3}&-\sqrt{0.7}\end{pmatrix}.
```

Compare this with $R_Y(\theta)$ in Section 3: both have the same first column, but different second columns. Hence their complete LCU matrices can differ in the other blocks, while the desired upper-left block is identical. In particular, the bad-branch amplitudes in Section 5 have the opposite sign for this Householder choice. This is expected, not a bug.

### 6.3.1. Derive the Householder formula geometrically

Let $v=e_0-p$. Every real vector $x$ decomposes uniquely as $x=x_\parallel+x_\perp$, where $x_\parallel$ is parallel to $v$ and $v^Tx_\perp=0$. Writing $x_\parallel=\beta v$, the perpendicularity condition gives

```math
v^T(x-\beta v)=0\quad\Longrightarrow\quad\beta=\frac{v^Tx}{v^Tv}.
```

Reflection across the hyperplane perpendicular to $v$ reverses the parallel component and preserves the perpendicular one. Thus

```math
Px=x_\perp-x_\parallel=x-2x_\parallel=x-2v\frac{v^Tx}{v^Tv}.
```

Since this holds for every $x$, $P=I-2vv^T/(v^Tv)$. Why choose this particular $v$? The displacement between the two unit vectors is exactly along $v$, and their midpoint lies in the reflection hyperplane:

```math
v^T(e_0+p)=(e_0-p)^T(e_0+p)=1-\|p\|^2=0.
```

So the reflection exchanges $e_0$ and $p$. Also, the source computes $v_0$ as

```math
1-p_0=\frac{1-p_0^2}{1+p_0}=\frac{\sum_{j=1}^{M-1}p_j^2}{1+p_0}.
```

This is algebraically identical but avoids subtracting two nearly equal floating-point numbers when $p_0$ is near one. The remaining components of $v$ are $-p_j$.

### 6.4. SELECT for general labels

Define

```math
S=\sum_{j=0}^{M-1}|j\rangle\langle j|\otimes V_j.
```

For a generic joint vector, its action is

```math
S\left(\sum_j|j\rangle|\psi_j\rangle\right)
=\sum_j|j\rangle V_j|\psi_j\rangle.
```

It has the block representation

```math
S=\begin{pmatrix}
V_0&0&\cdots&0\\
0&V_1&\cdots&0\\
\vdots&\vdots&\ddots&\vdots\\
0&0&\cdots&V_{M-1}
\end{pmatrix}.
```

To prove unitarity, expand:

```math
\begin{aligned}
S^\dagger S
&=\sum_{j,k}|j\rangle\langle j|k\rangle\langle k|\otimes V_j^\dagger V_k\\
&=\sum_{j,k}\delta_{jk}|j\rangle\langle k|\otimes V_j^\dagger V_k\\
&=\sum_j |j\rangle\langle j|\otimes I_d\\
&=I_M\otimes I_d.
\end{aligned}
```

The Kronecker delta removes the cross terms. No commutation condition on $V_j,V_k$ is required.

### 6.5. The LCU theorem

**Theorem.** For the above coefficients and unitaries, the operator

```math
W=(P^\dagger\otimes I_d)S(P\otimes I_d)
```

is unitary and satisfies

```math
\boxed{(\langle0^a|\otimes I_d)W(|0^a\rangle\otimes I_d)=\frac{A}{\alpha}.}
```

**Proof.** Each factor is unitary, so their product is unitary. Let $|\psi\rangle$ be arbitrary. The first two operations give

```math
S(P\otimes I_d)(|0^a\rangle|\psi\rangle)
=\sum_j\sqrt{\frac{w_j}{\alpha}}|j\rangle V_j|\psi\rangle.
```

Apply UNPREPARE and extract the coefficient of ancilla zero:

```math
\begin{aligned}
&(\langle0^a|\otimes I_d)W(|0^a\rangle|\psi\rangle)\\
&=\sum_j\sqrt{\frac{w_j}{\alpha}}\langle0^a|P^\dagger|j\rangle V_j|\psi\rangle\\
&=\sum_j\sqrt{\frac{w_j}{\alpha}}\langle p|j\rangle V_j|\psi\rangle\\
&=\sum_j\frac{w_j}{\alpha} V_j|\psi\rangle\\
&=\frac{A}{\alpha}|\psi\rangle.
\end{aligned}
```

The second equality uses $\langle0^a|P^\dagger=(P|0^a\rangle)^\dagger=\langle p|$. The third follows because the coefficient amplitudes are real and nonnegative. As the equality holds for all system vectors, the operators are equal. $\square$

Equivalently, writing the isometry $J=|0^a\rangle\otimes I_d$, we have

```math
J^\dagger WJ=A/\alpha.
```

This is exactly the block-encoding relation we will formalize in V06.

### 6.5.1. Where does the encoded block come from?

In the ordered joint basis, $J$ is the rectangular matrix

```math
J=\begin{pmatrix}I_d\\0\\\vdots\\0\end{pmatrix}\in\mathbb C^{Md\times d},\qquad J^\dagger=\begin{pmatrix}I_d&0&\cdots&0\end{pmatrix}.
```

Hence $J^\dagger J=I_d$, but $JJ^\dagger$ is a projection, not the identity on the joint space unless $M=1$. For a block matrix $W=(W_{jk})_{j,k=0}^{M-1}$,

```math
WJ=\begin{pmatrix}W_{00}\\W_{10}\\\vdots\\W_{M-1,0}\end{pmatrix},\qquad J^\dagger WJ=W_{00}.
```

The right multiplication inserts an ancilla-zero input; the left multiplication selects its zero-ancilla output. This explains the block rather than merely naming it. In fact, for any pair of labels $\ell,k$, block multiplication gives

```math
W_{\ell k}=\sum_{j=0}^{M-1}\overline{P_{j\ell}}P_{jk}V_j.
```

Setting $\ell=k=0$ yields $W_{00}=\sum_j |P_{j0}|^2 V_j=A/\alpha$. The other blocks depend on the arbitrary orthonormal completion of $P$.

### 6.5.2. Work through three terms including complex coefficients

Return to $A=2X-3Z+iY$, with $\alpha=6$. Since $iY=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$, direct addition gives

```math
A=\begin{pmatrix}-3&3\\1&3\end{pmatrix}.
```

Prepare two label qubits with amplitudes $\sqrt{1/3},\sqrt{1/2},\sqrt{1/6},0$. For input $|0\rangle$, SELECT gives

```math
|\Phi\rangle=\sqrt{1/3}|00\rangle|1\rangle-\sqrt{1/2}|01\rangle|0\rangle-\sqrt{1/6}|10\rangle|1\rangle.
```

Project the label onto the prepared direction (equivalently apply UNPREPARE and extract zero):

```math
|g\rangle=\frac13|1\rangle-\frac12|0\rangle-\frac16|1\rangle=-\frac12|0\rangle+\frac16|1\rangle=\frac{A|0\rangle}{6}.
```

Its squared norm is $1/4+1/36=5/18$, and its normalized state is $(-3|0\rangle+|1\rangle)/\sqrt{10}$. The sign of $iY|0\rangle=-|1\rangle$ matters: it partially cancels the X contribution.

```python
import numpy as np
from main import X, Y, Z, lcu_unitary, postselect
terms = [(2, X), (-3, Z), (1j, Y)]
alpha, W = lcu_unitary(terms)
p, out, _ = postselect(terms, [1, 0])
np.testing.assert_allclose(alpha * W[:2, :2], [[-3, 3], [1, 3]], atol=1e-12)
np.testing.assert_allclose(p, 5/18)
np.testing.assert_allclose(out, np.array([-3, 1])/np.sqrt(10))
```

### 6.6. General success probability

The full output decomposes into orthogonal good and bad subspaces:

```math
W|0^a\rangle|\psi\rangle
=|0^a\rangle\frac{A|\psi\rangle}{\alpha}+|\mathrm{bad}\rangle.
```

The first component lies in the ancilla-zero subspace; the second has no component in it. For normalized $\psi$,

```math
\boxed{p_{\mathrm{success}}=\frac{\|A\psi\|^2}{\alpha^2}
=\frac{\langle\psi|A^\dagger A|\psi\rangle}{\alpha^2}.}
```

If success is possible, the conditional system state is

```math
|\psi_{\mathrm{out}}\rangle=\frac{A|\psi\rangle}{\|A\psi\|}.
```

If $A\psi=0$, there is no successful output state. Unlike the two-term X/Z example, success generally depends on the input. In particular, a small singular value of $A$ can cause very small success probability on the corresponding right singular vector. The normalization factor and success probability carry information about the norm lost when the state is normalized.

### 6.7. Derive the success probability from the singular values

Let $A=L\Sigma V^\dagger$ be an SVD and $v_j$ be the columns of $V$. Expand the normalized input as $\psi=\sum_j b_jv_j$, where $\sum_j |b_j|^2=1$. Since the left singular vectors $\ell_j$ are orthonormal,

```math
A\psi=\sum_j b_j\sigma_j\ell_j,\qquad \|A\psi\|^2=\sum_j |b_j|^2\sigma_j^2.
```

Consequently,

```math
p_{\mathrm{success}}=\sum_j |b_j|^2\frac{\sigma_j^2}{\alpha^2},\qquad
\frac{\sigma_{\min}^2}{\alpha^2}\leq p_{\mathrm{success}}\leq\frac{\sigma_{\max}^2}{\alpha^2}.
```

The extrema are attained on corresponding right singular vectors. A singular operator has a zero-success input, whereas an invertible matrix has a positive worst-case success probability. This is one reason conditioning matters for quantum linear solvers in V07.

---

## 7. Application to dissipative differential equations

Recall from V02 that a constant-coefficient linear ODE has solution $x(t)=e^{tG}x(0)$. When $G$ is dissipative, this evolution is generally not unitary.

Consider the simplest two-dimensional example:

```math
\dot x=Gx,\qquad G=-\gamma\frac{I-Z}{2}=\begin{pmatrix}0&0\\0&-\gamma\end{pmatrix},\qquad \gamma\geq0.
```

The two coordinates solve independent scalar equations:

```math
\dot x_0=0,\qquad \dot x_1=-\gamma x_1.
```

Hence

```math
x(t)=T(t)x(0),\qquad T(t)=\begin{pmatrix}1&0\\0&e^{-\gamma t}\end{pmatrix}.
```

To express $T(t)$ as an LCU, assume $T(t)=aI+bZ$. Equating diagonal entries gives

```math
a+b=1,\qquad a-b=e^{-\gamma t}.
```

Solving,

```math
\boxed{T(t)=\frac{1+e^{-\gamma t}}{2}I+\frac{1-e^{-\gamma t}}{2}Z.}
```

For nonnegative time, both weights are nonnegative and sum to one. Thus LCU gives an exact encoding with $\alpha=1$.

For an input $|\psi\rangle=u|0\rangle+v|1\rangle$,

```math
T(t)|\psi\rangle=u|0\rangle+ve^{-\gamma t}|1\rangle,
\qquad p_{\mathrm{success}}=|u|^2+|v|^2e^{-2\gamma t}.
```

For example, take $\gamma=1$, $t=\log 2$ and $|\psi\rangle=(|0\rangle+|1\rangle)/\sqrt2$. Then

```math
T(t)=\tfrac34 I+\tfrac14 Z,\qquad T(t)|\psi\rangle=\frac{|0\rangle+\tfrac12|1\rangle}{\sqrt2}.
```

The success probability is $5/8$, and the normalized conditional output is $(2|0\rangle+|1\rangle)/\sqrt5$.

| Input | Success probability at $t=\log 2$ |
|---|---:|
| $|0\rangle$ | 1 |
| $|1\rangle$ | 1/4 |
| $(|0\rangle+|1\rangle)/\sqrt2$ | 5/8 |

For the input $|1\rangle$, probability decays as $e^{-2\gamma t}$. Even an exact block-encoding can therefore be expensive to use. This example connects LCU to nonunitary dynamics without claiming an efficient general-purpose dissipative solver. In V10, LCHS will address representations of nonunitary evolution through Hamiltonian simulations.

---

## 8. Application to Hamiltonian simulation via the Taylor series

### 8.1. Why move beyond the product formula?

For a Hermitian Hamiltonian $H=\sum_j h_jU_j$, V04 approximates $e^{-itH}$ by products of elementary exponentials. LCU offers a different route: expand the matrix exponential as a weighted sum of unitary products.

Recall

```math
e^{-itH}=I-itH+\frac{(-itH)^2}{2!}+\cdots.
```

The degree-$K$ truncated Taylor operator is

```math
T_K(t)=\sum_{k=0}^K\frac{(-it)^k}{k!}H^k.
```

This is not generally unitary. We must first encode it, and then address the success probability and approximation errors.

### 8.2. Expand powers without assuming commutativity

For two terms $H=h_0U_0+h_1U_1$,

```math
H^2=h_0^2U_0^2+h_0h_1U_0U_1+h_1h_0U_1U_0+h_1^2U_1^2.
```

Both mixed products must be retained, because they may differ. More generally, repeated distributivity gives

```math
H^k=\sum_{j_1,\ldots,j_k}h_{j_1}\cdots h_{j_k}U_{j_1}\cdots U_{j_k}.
```

Every ordered product is unitary since products of unitary matrices are unitary. Substituting into the Taylor polynomial,

```math
T_K(t)=I+\sum_{k=1}^K\sum_{j_1,\ldots,j_k}
\underbrace{\frac{(-it)^k}{k!}h_{j_1}\cdots h_{j_k}}_{\text{coefficient}}
\underbrace{U_{j_1}\cdots U_{j_k}}_{\text{unitary}}.
```

This is precisely the general LCU form of Section 6. The coefficient phases are absorbed into the selected unitaries.

### 8.2.1. Prove the expansion for arbitrary powers

For $k=1$ the claimed expression is just the definition of $H$. Assume the expression holds for $k$. Multiply on the right by $H$ and distribute:

```math
\begin{aligned}
H^{k+1}&=H^kH\\
&=\left(\sum_{j_1,\ldots,j_k}h_{j_1}\cdots h_{j_k}U_{j_1}\cdots U_{j_k}\right)\left(\sum_{j_{k+1}}h_{j_{k+1}}U_{j_{k+1}}\right)\\
&=\sum_{j_1,\ldots,j_{k+1}}\left(\prod_{\ell=1}^{k+1}h_{j_\ell}\right)U_{j_1}\cdots U_{j_{k+1}}.
\end{aligned}
```

No matrices were reordered. This proves the formula by induction. With $m$ choices for each index there are $m^k$ ordered words, including repeated indices. In the source `product(range(m), repeat=k)` enumerates exactly these words. For the word $(0,1)$, the matrix product is $U_0U_1$, so the rightmost gate acts first in a circuit.

### 8.3. Work through all seven terms of a Taylor polynomial

Take $H=0.7X+0.4Z$, $t=0.2$ and $K=2$. This gives one constant term, two first-order terms and four second-order terms:

| Order | Unitary product | Coefficient |
|---|---|---:|
| 0 | I | 1 |
| 1 | X | -0.14i |
| 1 | Z | -0.08i |
| 2 | X X | -0.0098 |
| 2 | X Z | -0.0056 |
| 2 | Z X | -0.0056 |
| 2 | Z Z | -0.0032 |

The products in this table are ordinary matrix products, not tensor products. In particular, $XX=ZZ=I$ and $XZ+ZX=0$. After simplification,

```math
T_2(0.2)=0.987I-0.14iX-0.08iZ.
```

However, `taylor_terms()` retains all seven terms. This demonstrates the general ordered expansion before simplification, without exploiting special Pauli identities. Its LCU normalization is

```math
\alpha_2=1+0.14+0.08+0.0098+0.0056+0.0056+0.0032=1.2442.
```

It requires three label qubits, with the eighth index padded by a zero weight. For this one-qubit example, the joint unitary has dimension $8\cdot2=16$.

### 8.3.1. Complete the numerical example through postselection

For this Taylor polynomial the actual target matrix is

```math
T_2=\begin{pmatrix}0.987-0.08i&-0.14i\\-0.14i&0.987+0.08i\end{pmatrix}.
```

The LCU circuit encodes $T_2/1.2442$. To construct it, the first seven ancilla probabilities are the absolute coefficients divided by $1.2442$, and the selected unitaries are $I,-iX,-iZ,-XX,-XZ,-ZX,-ZZ$ in the table order. An eighth label is padded with weight zero. For input $|0\rangle$ the successful branch is

```math
|g\rangle=\frac{(0.987-0.08i)|0\rangle-0.14i|1\rangle}{1.2442}.
```

The success probability and conditional state are obtained by applying the Born rule, not by assuming that a Taylor polynomial is unitary:

```math
p=\frac{0.987^2+0.08^2+0.14^2}{1.2442^2},\qquad
|\phi\rangle=\frac{(0.987-0.08i)|0\rangle-0.14i|1\rangle}{\sqrt{0.987^2+0.08^2+0.14^2}}.
```

```python
import numpy as np
from main import X, Z, taylor_terms, postselect
expanded = taylor_terms([(0.7, X), (0.4, Z)], 0.2, 2)
p, out, _ = postselect(expanded, [1, 0])
expected = np.array([0.987-0.08j, -0.14j])
np.testing.assert_allclose(p, np.vdot(expected, expected).real / 1.2442**2)
np.testing.assert_allclose(out, expected / np.linalg.norm(expected))
print(p, out)
```

### 8.4. Derive the general normalization

Let $\lambda=\sum_j|h_j|$ and $z=|t|\lambda$. For any fixed order $k$, the sum of absolute coefficients is

```math
\begin{aligned}
\sum_{j_1,\ldots,j_k}\frac{|t|^k}{k!}|h_{j_1}|\cdots|h_{j_k}|
&=\frac{|t|^k}{k!}\left(\sum_j|h_j|\right)^k\\
&=\frac{z^k}{k!}.
\end{aligned}
```

Therefore, before combining identical products,

```math
\boxed{\alpha_K=\sum_{k=0}^K\frac{z^k}{k!}\leq e^z.}
```

Combining equivalent terms may reduce this normalization. In the numerical example, $z=0.22$ and $\alpha_2=1+0.22+0.22^2/2=1.2442$, as computed explicitly above.

### 8.5. Derive a rigorous Taylor error bound

The truncation error is the tail of the matrix exponential series:

```math
E_K=e^{-itH}-T_K(t)=\sum_{k=K+1}^\infty\frac{(-it)^k}{k!}H^k.
```

By the triangle inequality and submultiplicativity of the spectral norm,

```math
\|E_K\|_2\leq\sum_{k=K+1}^\infty\frac{|t|^k\|H\|_2^k}{k!}.
```

Since each $U_j$ is unitary, $\|H\|_2\leq\lambda$, and therefore

```math
\|E_K\|_2\leq\sum_{k=K+1}^\infty\frac{z^k}{k!}.
```

Write $k=K+1+\ell$. Then

```math
\begin{aligned}
\sum_{k=K+1}^\infty\frac{z^k}{k!}
&=\frac{z^{K+1}}{(K+1)!}\sum_{\ell=0}^\infty
\frac{(K+1)!}{(K+1+\ell)!}z^\ell\\
&\leq\frac{z^{K+1}}{(K+1)!}\sum_{\ell=0}^\infty\frac{z^\ell}{\ell!}.
\end{aligned}
```

The inequality uses $(K+1+\ell)!\geq(K+1)!\ell!$, obtained by multiplying the $\ell$ factors after $(K+1)!$. Thus

```math
\boxed{\|e^{-itH}-T_K(t)\|_2\leq e^z\frac{z^{K+1}}{(K+1)!}.}
```

This is an explicit error certificate, not just asymptotic notation. It is implemented by `taylor_error_bound()`.

![Taylor errors](diagrams/taylor_convergence.svg)

### 8.6. Why small Taylor error alone is insufficient

LCU encodes $B=T_K(t)/\alpha_K$, not $T_K(t)$ directly. Even if the Taylor polynomial closely approximates a unitary, the success probability is

```math
p=\frac{\|T_K(t)\psi\|^2}{\alpha_K^2}.
```

If $\|T_K(t)-U(t)\|_2\leq\epsilon\lt1$, then for normalized $\psi$,

```math
1-\epsilon\leq\|T_K(t)\psi\|\leq1+\epsilon.
```

Consequently, the success probability is close to $1/\alpha_K^2$ when the Taylor error is small. A large normalization can therefore make the circuit expensive despite an excellent polynomial approximation.

A practical approach divides time into $r$ segments of duration $\tau=t/r$, controlling both the local polynomial error and normalization. For example, choosing $|\tau|\lambda\leq\log2$ ensures $\alpha_K\leq2$. But the segment circuit still has to be implemented with suitably controlled error; postselecting every segment can be expensive. The next section explains the amplification primitive used in more advanced Taylor algorithms.

### 8.7. Derive a sufficient Taylor degree for each segment

Let $\lambda=\sum_j|h_j|$, assume $t\geq0$, and choose $r=\max(1,\lceil t\lambda/\log2\rceil)$ so that $z=t\lambda/r\leq\log2$. This gives the bound $\alpha_K\leq e^z\leq2$. With segment duration $\tau=t/r$, the Taylor bound from Section 8.5 guarantees a segment error at most

```math
\eta_K=e^z\frac{z^{K+1}}{(K+1)!}.
```

We cannot directly reuse the unitary telescoping bound for powers of $T_K$, because $T_K$ need not be unitary. If $\|T_K-U(\tau)\|\leq\eta_K$, then $\|T_K\|\leq1+\eta_K$. The same noncommutative telescoping identity as in V04 gives

```math
\|T_K^r-U(\tau)^r\|\leq\eta_K\sum_{j=0}^{r-1}(1+\eta_K)^j=(1+\eta_K)^r-1.
```

The inequality $(1+\eta_K)^r\leq e^{r\eta_K}$ follows from $1+x\leq e^x$. Therefore it suffices to select $K$ so that $\eta_K\leq\log(1+\epsilon)/r$ to make the unamplified polynomial product error at most $\epsilon$. This is a mathematical approximation guarantee, not a guarantee of efficient postselection. Section 9 explains how the actual unitary implementation can be amplified.

---
## 9. Oblivious amplitude amplification (OAA)

### 9.1. Motivation: can we remove postselection?

Suppose we want a unitary $U$, and LCU gives a unitary $W$ whose encoded block is $B=U/2$. For any normalized input,

```math
p=\|B\psi\|^2=1/4.
```

Can we increase this probability to one without measuring the input or preparing a reflection about the unknown system state? Oblivious amplitude amplification does exactly this in the special case $B=U/2$.

### 9.2. Define the reflection

Let $J=|0^a\rangle\otimes I_d$ be the embedding of the system space in the joint space. Define

```math
\Pi=JJ^\dagger=|0^a\rangle\langle0^a|\otimes I_d.
```

Since $\Pi^2=\Pi=\Pi^\dagger$, this is the orthogonal projection onto the good subspace. The operator

```math
R=I-2\Pi
```

changes the sign of the good subspace and leaves its orthogonal complement unchanged. It is unitary because $R^\dagger=R$ and $R^2=I$.

In block form,

```math
R=\begin{pmatrix}-I_d&0\\0&I_{(M-1)d}\end{pmatrix}.
```

The key is that this reflection depends only on the ancilla label, not on the unknown system input.

### 9.3. Derive the amplified operator

Define one OAA step by

```math
W'=-WRW^\dagger RW.
```

Its factors are all unitary. Starting with the input on the right, the execution order is:

```text
joint input ── W ── R ── W† ── R ── W ── global phase (-1)
```

The overall minus sign is an unobservable global phase for this isolated circuit, but is retained in the algebra. We will derive the upper-left block of $W'$ exactly.

First substitute $R=I-2\Pi$:

```math
W'=-W(I-2\Pi)W^\dagger(I-2\Pi)W.
```

Using $WW^\dagger=I$ and distributing the products gives

```math
\begin{aligned}
W'&=-(I-2W\Pi W^\dagger)(I-2\Pi)W\\
&=-W+2\Pi W+2W\Pi-4W\Pi W^\dagger\Pi W.
\end{aligned}
```

The original encoded block is $B=J^\dagger WJ$. Compress the new operator using the same $J$:

```math
\begin{aligned}
B'=J^\dagger W'J
&=-B+2B+2B-4J^\dagger WJJ^\dagger W^\dagger JJ^\dagger WJ\\
&=3B-4BB^\dagger B.
\end{aligned}
```

Therefore,

```math
\boxed{B'=3B-4BB^\dagger B.}
```

We have obtained a cubic transformation of the encoded matrix using only unitary operations and reflections about the ancilla-zero subspace.

### 9.4. Why does it become deterministic for B = U/2?

For unitary $U$,

```math
BB^\dagger B=\frac{U}{2}\frac{U^\dagger}{2}\frac{U}{2}=\frac{U}{8}.
```

Thus

```math
B'=3\frac{U}{2}-4\frac{U}{8}=U.
```

The good branch now has norm one for every normalized input. Since $W'$ is unitary, there is no norm left in the bad branch. Hence

```math
W'(|0^a\rangle|\psi\rangle)=|0^a\rangle U|\psi\rangle.
```

No postselection is needed in this exact special case.

### 9.5. Geometric intuition

When $B=U/2$, the amplitude of the good component is $1/2=\sin(\pi/6)$. OAA rotates the state within the two-dimensional good/bad plane, tripling the initial angle. The new good amplitude is

```math
\sin(3\theta)=3\sin\theta-4\sin^3\theta.
```

For $\theta=\pi/6$, it becomes $\sin(\pi/2)=1$. This is the scalar analogue of the matrix polynomial derived above.

![OAA polynomial](diagrams/oaa_polynomial.svg)

### 9.5.1. Derive the geometric rotation explicitly

For an input $|s\rangle=J|\psi\rangle$, write $W|s\rangle=\sin\theta|g\rangle+\cos\theta|b\rangle$ for normalized good and bad directions. In the exact case $B=U/2$, $\sin\theta=1/2$ for every input. The good-space projector restricted to this plane is $\operatorname{diag}(1,0)$. Moreover,

```math
W\Pi W^\dagger|g\rangle=\sin\theta W|s\rangle,\qquad W\Pi W^\dagger|b\rangle=\cos\theta W|s\rangle.
```

For the first equality, $|g\rangle=JU|\psi\rangle$, so $J^\dagger W^\dagger|g\rangle=B^\dagger U|\psi\rangle=|\psi\rangle/2$. The second follows by applying $W\Pi W^\dagger$ to $W|s\rangle$. Thus $W\Pi W^\dagger$ restricted to the plane projects onto the vector $(\sin\theta,\cos\theta)^T$. The amplification operator following the initial $W$ is $-WRW^\dagger R$. In the ordered basis $(g,b)$,

```math
\begin{aligned}
R&=\begin{pmatrix}-1&0\\0&1\end{pmatrix},\\
-WRW^\dagger R&=-\left[I-2\begin{pmatrix}\sin^2\theta&\sin\theta\cos\theta\\\sin\theta\cos\theta&\cos^2\theta\end{pmatrix}\right]R\\
&=\begin{pmatrix}\cos(2\theta)&\sin(2\theta)\\-\sin(2\theta)&\cos(2\theta)\end{pmatrix}.
\end{aligned}
```

Multiplying this rotation by the initial amplitude vector gives

```math
\begin{pmatrix}\cos(2\theta)&\sin(2\theta)\\-\sin(2\theta)&\cos(2\theta)\end{pmatrix}\begin{pmatrix}\sin\theta\\\cos\theta\end{pmatrix}=\begin{pmatrix}\sin(3\theta)\\\cos(3\theta)\end{pmatrix}.
```

For $\theta=\pi/6$ the output vector is $(1,0)^T$. The algebraic and geometric arguments therefore describe the same transformation, not two different algorithms.

### 9.6. Why this is not a general deterministic nonunitary algorithm

For a general singular value decomposition $B=L\Sigma V^\dagger$,

```math
BB^\dagger B=L\Sigma^3V^\dagger.
```

Therefore

```math
B'=L(3\Sigma-4\Sigma^3)V^\dagger.
```

The transformation acts on each singular value by $f(\sigma)=3\sigma-4\sigma^3$. Different singular values change differently. Thus it generally changes the relative amplitudes of the desired output. It does not merely multiply an arbitrary nonunitary $A$ by a constant. For example, a singular value of $0.2$ becomes $0.568$, whereas a singular value of $0.5$ becomes $1$.

This explains why OAA can implement an exact unitary in the special case above, but cannot deterministically apply every nonunitary operator. For approximate unitary Taylor segments, normalization and approximation errors must both be controlled. The current source implements the exact OAA algebra, not the complete robust segmented Taylor algorithm. We will return to polynomial transformations of singular values in V09 (QSVT).

### 9.7. Connect Taylor segments and OAA: why normalization two?

The polynomial $f(x)=3x-4x^3$ maps $1/2$ to $1$, not every $1/\alpha$ to one. Suppose the Taylor LCU has $\alpha_K\leq2$. Append the two cancelling terms

```math
\frac{2-\alpha_K}{2}I+\frac{2-\alpha_K}{2}(-I)=0.
```

They change no target matrix but increase the coefficient sum to exactly two. This yields a new unitary $W$ with encoded block $B=T_K/2$. A zero-weight pair can simply be omitted.

Substitute into the amplified-block formula:

```math
F=3B-4BB^\dagger B=\frac32 T_K-\frac12 T_K T_K^\dagger T_K.
```

If $T_K=U$ exactly, then $F=U$. Otherwise let $T=T_K$, $\eta=\|T-U\|$ and $\|T\|\leq1+\eta$. Subtract the exact identity and expand the product difference without commuting matrices:

```math
TT^\dagger T-UU^\dagger U=(T-U)T^\dagger T+U(T^\dagger-U^\dagger)T+UU^\dagger(T-U).
```

Taking norms and using $\|U\|=1$ gives

```math
\|TT^\dagger T-U\|\leq\eta[(1+\eta)^2+(1+\eta)+1].
```

Therefore a simple (not optimal) explicit bound is

```math
\boxed{\|F-U\|\leq\eta(3+\tfrac32\eta+\tfrac12\eta^2).}
```

This also bounds leakage: $F$ is a compression of a unitary, hence a contraction. If $d_F$ denotes the right-hand side and $d_F\leq1$, the good amplitude norm is at least $1-d_F$, so the bad-branch squared norm is at most $1-(1-d_F)^2\leq2d_F$. This does **not** make approximate amplification exactly deterministic.

### 9.8. Numerical bridge: use the existing source to test amplification

```python
import numpy as np
from scipy.linalg import expm
from main import I, X, Z, taylor_terms, target_matrix, lcu_unitary, oblivious_step
terms = [(0.7, X), (0.4, Z)]
expanded = taylor_terms(terms, 0.2, 2)
T = target_matrix(expanded)
U = expm(-0.2j * target_matrix(terms))
alpha = sum(abs(c) for c, _ in expanded)
# Pad the coefficient sum to two without changing T.
extra = (2-alpha)/2
padded = expanded + [(extra, I), (-extra, I)]
alpha, W = lcu_unitary(padded)
np.testing.assert_allclose(alpha, 2)
np.testing.assert_allclose(W[:2, :2], T/2, atol=1e-12)
W_amp = oblivious_step(W, 2)
F = W_amp[:2, :2]
np.testing.assert_allclose(F, 1.5*T - 0.5*T@T.conj().T@T, atol=1e-12)
eta = np.linalg.norm(T-U, 2)
bound = eta*(3+1.5*eta+0.5*eta**2)
assert np.linalg.norm(F-U, 2) <= bound + 1e-12
print('Before amplification:', np.linalg.norm(T/2-U, 2))
print('After amplification:', np.linalg.norm(F-U, 2))
```

This example validates one amplified segment with the existing functions. A full multisegment algorithm must additionally control leakage and its accumulation; simply applying the same joint unitary repeatedly to an ancilla that has leaked is not equivalent to multiplying its encoded blocks. Separate fresh ancillas would encode the product of those blocks, but the complete resource analysis is beyond this version. We therefore do not claim that the teaching code implements the full robust Taylor simulation algorithm.

---

## 10. Python implementation — map the mathematics to the source code

The existing Python source is unchanged. The snippets below call the functions already provided by V05; they are examples for the README, not additional files that need to be added.

### 10.1. Dense construction step by step

Run from the V05 directory:

```python
import numpy as np
from main import X, Z, normalize_terms, prepare, select
from main import lcu_unitary, target_matrix, postselect

terms = [(0.7, X), (0.3, Z)]
A = target_matrix(terms)
alpha, weights, unitaries = normalize_terms(terms)
P = prepare(weights)
S = select(unitaries)
PI = np.kron(P, np.eye(2))
W = PI.conj().T @ S @ PI

# Compare the manually composed circuit with the packaged function.
a, W_reference = lcu_unitary(terms)
np.testing.assert_allclose(W, W_reference, atol=1e-12)
np.testing.assert_allclose(W.conj().T @ W, np.eye(4), atol=1e-12)
np.testing.assert_allclose(alpha * W[:2, :2], A, atol=1e-12)

probability, output, full_state = postselect(terms, [1, 0])
print("alpha:", alpha)
print("target:\n", A)
print("success probability:", probability)
print("conditional output:", output)
```

Expected results (rounded):

```text
alpha: 1.0
target:
 [[ 0.3+0.j  0.7+0.j]
  [ 0.7+0.j -0.3+0.j]]
success probability: 0.58
conditional output: [0.3939193+0.j 0.91914503+0.j]
```

Why `W[:2, :2]`? The first two joint basis vectors have ancilla zero. Selecting the first two columns means inserting an input with zero ancilla; selecting the first two rows means extracting the zero-ancilla output. This is the matrix representation of $J^\dagger WJ$.

### 10.2. Source-code correspondence

| Function in `main.py` | Mathematical operation | Section |
|---|---|---|
| `pauli(label)` | Kronecker product of Pauli matrices | V01/V03 |
| `pauli_terms(terms)` | Convert coefficient/label pairs into matrices | 6 |
| `target_matrix(terms)` | Classical sum of weighted matrices | 1–2 |
| `normalize_terms(terms)` | Absorb phases, compute normalization, pad labels | 6.1–6.2 |
| `prepare(weights)` | Householder preparation matrix | 6.3 |
| `select(unitaries)` | Block diagonal controlled operator | 6.4 |
| `lcu_unitary(terms)` | Full PREPARE–SELECT–UNPREPARE unitary | 6.5 |
| `postselect(terms, psi)` | Probability, normalized output and full state | 6.6 |
| `taylor_terms(terms, t, order)` | Enumerate ordered products in Taylor polynomial | 8 |
| `taylor_error_bound(terms, t, order)` | Explicit Taylor tail bound | 8.5 |
| `oblivious_step(w, d)` | One OAA step on the full joint matrix | 9 |

### 10.3. Validate dissipative evolution

```python
import numpy as np
from main import I, Z, postselect

t = np.log(2)
eta = np.exp(-t)
terms = [((1 + eta) / 2, I), ((1 - eta) / 2, Z)]
psi = np.array([1., 1.]) / np.sqrt(2)
p, out, _ = postselect(terms, psi)
print(p, out)
np.testing.assert_allclose(p, 5 / 8)
np.testing.assert_allclose(out, np.array([2., 1.]) / np.sqrt(5))
```

### 10.4. Validate the Taylor expansion

```python
import numpy as np
from scipy.linalg import expm
from main import X, Z, target_matrix, taylor_terms, taylor_error_bound
from main import lcu_unitary

terms = [(0.7, X), (0.4, Z)]
t = 0.2
K = 2
expanded = taylor_terms(terms, t, K)
TK = target_matrix(expanded)
U = expm(-1j * t * target_matrix(terms))
alpha, W = lcu_unitary(expanded)
error = np.linalg.norm(TK - U, ord=2)
bound = taylor_error_bound(terms, t, K)
print(len(expanded), alpha, W.shape, error, bound)
assert error <= bound
np.testing.assert_allclose(alpha * W[:2, :2], TK, atol=1e-12)
```

The output confirms seven terms, normalization 1.2442, a 16-by-16 unitary and an error below the theoretical bound. Increasing `K` changes both the polynomial accuracy and the number of LCU terms.

### 10.5. Validate exact amplification

The following artificial example represents $I$ as a sum whose coefficient norm is two:

```math
A=I+0.5X-0.5X=I,\qquad \alpha=2.
```

It is deliberately redundant to demonstrate the amplification identity exactly, not to simulate identity efficiently.

```python
import numpy as np
from main import I, X, lcu_unitary, oblivious_step

alpha, W = lcu_unitary([(1., I), (0.5, X), (-0.5, X)])
np.testing.assert_allclose(W[:2, :2], I / 2, atol=1e-12)
W_amp = oblivious_step(W, 2)
np.testing.assert_allclose(W_amp[:2, :2], I, atol=1e-12)
np.testing.assert_allclose(W_amp[2:, :2], 0, atol=1e-12)
```

### 10.6. Qiskit implementation

`quantum.py` contains two complementary constructions:

- `two_term_xz(c_x, c_z)` uses the explicit elementary circuit in Sections 3–5. It requires positive X and Z weights.
- `lcu_circuit(terms)` implements the general construction using dense `UnitaryGate` and controlled operations, with Householder PREPARE.

```python
import numpy as np
from qiskit.quantum_info import Operator
from quantum import two_term_xz, lcu_circuit
from main import X, Z, target_matrix

terms = [(0.7, X), (0.3, Z)]
alpha, circuit = two_term_xz(0.7, 0.3)
print(circuit.draw())
W = Operator(circuit).data
np.testing.assert_allclose(alpha * W[:2, :2], target_matrix(terms), atol=1e-10)

alpha_general, general = lcu_circuit(terms)
np.testing.assert_allclose(
    alpha_general * Operator(general).data[:2, :2],
    target_matrix(terms), atol=1e-10
)
```

System qubit 0 occupies the lower-order bit and ancilla qubit 1 occupies the higher-order bit. Qiskit's displayed basis therefore agrees with our ancilla-first ordering. `Operator(circuit)` constructs a dense matrix for verification on a classical computer; it is not part of quantum hardware execution. The two full matrices need not be equal, because their preparation operators differ. Compare the encoded blocks instead.

---

## 11. Resource estimates, testing and limitations

### 11.1. What is the computational cost?

Let $d=2^n$ be the system dimension and $m$ the number of nonzero LCU terms. We require $a=\lceil\log_2 m\rceil$ label qubits. The full dense matrix has dimension $2^{n+a}\times2^{n+a}$.

| Resource | Cost / interpretation |
|---|---|
| One LCU gadget | One PREPARE, one SELECT, one UNPREPARE |
| Ancilla label qubits | $\lceil\log_2 m\rceil$ |
| Independent postselection trials | Expected $1/p$, assuming fresh normalized inputs and positive success probability |
| One OAA step | Three calls to $W$ or $W^\dagger$, plus two reflections |
| Explicit Taylor enumeration | $1+m+\cdots+m^K$ terms before combining or dropping terms |
| Dense classical matrix storage | $O((2^ad)^2)$ entries |

A SELECT call is not a single elementary hardware gate. Its implementation depends on the number, structure and controllability of the selected unitaries. Similarly, preparing arbitrary weights may be expensive. Scalable algorithms use structured coefficient preparation and SELECT oracles rather than explicitly synthesizing a large dense unitary. This project is a mathematical reference and verification tool, not a demonstration of quantum speedup.

### 11.2. Run the existing files

From the repository root:

```bash
source .venv/bin/activate
cd v05_linear_combination_of_unitaries
python main.py
python -m pytest test_lcu.py -v
python quantum.py
python -m pytest test_quantum.py -v
```

If needed, install dependencies into the existing virtual environment:

```bash
python -m pip install numpy scipy pytest qiskit
```

| File | Purpose |
|---|---|
| `main.py` | Dense mathematical reference |
| `quantum.py` | Qiskit circuits |
| `test_lcu.py` | Tests of preparation, encoded blocks, postselection, Taylor error and amplification |
| `test_quantum.py` | Circuit-to-matrix validation |
| `diagrams/` | Static SVGs for GitHub |

The source checks valid unitaries and nonzero normalization. Exact cancellation is allowed, but a completely zero coefficient list is rejected. `postselect()` returns `None` for a numerically vanishing good branch. `taylor_terms()` caps the number of enumerated terms to protect the small teaching implementation from excessive expansion; the cap is not a theoretical limitation of LCU.

---

## 12. Summary and transition to V06

We started with a weighted sum $A=\sum_j c_jU_j$, which need not be unitary. We derived a larger unitary $W$ satisfying

```math
\boxed{J^\dagger WJ=A/\alpha.}
```

The mathematical mechanism is straightforward once the individual operations are understood:

```mermaid
flowchart TD
  A[Weights and unitaries] --> B[Normalize weights and absorb phases]
  B --> C[PREPARE square-root amplitudes]
  C --> D[SELECT labelled unitary operations]
  D --> E[UNPREPARE to interfere branches]
  E --> F[Encoded block A / alpha]
  F --> G[Postselection and conditional state]
  F --> H[Amplification in suitable unitary cases]
  F --> I[V06: general block-encoding]
```

The main difference between V04 and V05 is that product formulas implement a product of elementary time evolutions directly, whereas LCU encodes a sum in a larger unitary and must account for success probabilities. V06 abstracts the encoded-block relation independently of how the larger unitary was constructed. This will allow us to multiply, add and transform encoded matrices, leading toward quantum linear solvers, qubitisation, QSP and QSVT.

## References

- A. M. Childs and N. Wiebe, [Hamiltonian Simulation Using Linear Combinations of Unitary Operations](https://arxiv.org/abs/1202.5822), 2012.
- D. W. Berry et al., [Simulating Hamiltonian Dynamics with a Truncated Taylor Series](https://arxiv.org/abs/1412.4687), 2015.
- A. Gilyén, Y. Su, G. H. Low, N. Wiebe, [Quantum Singular Value Transformation and Beyond](https://arxiv.org/abs/1806.01838), 2019.
