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

### 4.1. Problem formulation and motivation

Let $A$ and $B$ be two Hermitian matrices, and consider
the Hamiltonian

```math
H=A+B.
```

Our objective is to construct a quantum circuit implementing
the evolution operator

```math
U(t)=e^{-it(A+B)}.
```

Suppose that we already know how to implement the individual
evolution operators

```math
U_A(t)=e^{-itA},
\qquad
U_B(t)=e^{-itB}.
```

The natural question is whether we can construct $U(t)$
by composing these two operators.

If $A$ and $B$ commute, then

```math
[A,B]=AB-BA=0,
```

and consequently,

```math
e^{-it(A+B)}=e^{-itB}e^{-itA}.
```

However, when the operators do not commute, this equality
does not generally hold.

The fundamental idea of the Lie–Trotter method is that,
although the factorisation is not exact, it becomes
increasingly accurate when the evolution time is sufficiently
small.

Therefore, instead of approximating the entire evolution
in one step, we divide it into smaller time intervals.

---

### 4.2. Dividing the evolution into time slices

Let $t\geq 0$ denote the total evolution time.

Choose a positive integer $r$ and define the step size

```math
\delta=\frac{t}{r}.
```

Consequently,

```math
t=r\delta.
```

The exact evolution over a single time slice is

```math
V(\delta)=e^{-i\delta(A+B)}.
```

Since the Hamiltonian is time-independent,

```math
\begin{aligned}
U(t)
&=e^{-it(A+B)}\\
&=e^{-ir\delta(A+B)}\\
&=\left(e^{-i\delta(A+B)}\right)^r\\
&=V(\delta)^r.
\end{aligned}
```

We now approximate the evolution over a single time slice
by defining the first-order splitting operator

```math
\boxed{
S_1(\delta)=e^{-i\delta B}e^{-i\delta A}.
}
```

Here, the subscript 1 indicates that this is a first-order
approximation method.

Notice that $S_1(\delta)$ approximates $V(\delta)$:

```math
S_1(\delta)\approx V(\delta).
```

Applying this approximation repeatedly over all $r$ slices,
we define

```math
\begin{aligned}
U_1(t,r)
&=S_1(\delta)^r\\
&=\left(e^{-i\delta B}e^{-i\delta A}\right)^r\\
&=\left(
e^{-itB/r}e^{-itA/r}
\right)^r.
\end{aligned}
```

Therefore,

```math
\boxed{
U_1(t,r)=
\left(e^{-itB/r}e^{-itA/r}\right)^r
\approx U(t).
}
```

The distinction between these four operators is important.

| Operator | Meaning |
|----------|---------|
| $V(\delta)$ | Exact evolution over one time slice |
| $S_1(\delta)$ | Approximate evolution over one time slice |
| $U(t)$ | Exact evolution over the entire interval |
| $U_1(t,r)$ | Approximate evolution over the entire interval |

They are related by

```math
U(t)=V(\delta)^r,
\qquad
U_1(t,r)=S_1(\delta)^r.
```

```mermaid
flowchart TD
    H["Hamiltonian: H = A + B"]
    H --> T["Divide total time t into r slices"]
    T --> V["Exact evolution over one slice"]
    T --> S["Approximate evolution over one slice"]
    V --> VR["Repeat exact evolution r times"]
    S --> SR["Repeat approximate evolution r times"]
    VR --> U["Exact operator U(t)"]
    SR --> U1["Trotter approximation U1(t,r)"]
    U --> E["Global approximation error"]
    U1 --> E
```

![First-order Lie–Trotter circuit](diagrams/lie_trotter_circuit.svg)

For example, when $r=3$,

```math
\delta=\frac{t}{3},
```

and the circuit executes the following sequence:

```text
          Slice 1          Slice 2          Slice 3
       ┌────────────┐   ┌────────────┐   ┌────────────┐

|ψ₀⟩ ──[ Aδ ]─[ Bδ ]───[ Aδ ]─[ Bδ ]───[ Aδ ]─[ Bδ ]── |ψ₁⟩

       └────────────┘   └────────────┘   └────────────┘

                      Execution order →
```

Here, Aδ and Bδ denote the corresponding evolution
operators, not the Hamiltonians themselves:

```math
A_\delta=e^{-i\delta A},
\qquad
B_\delta=e^{-i\delta B}.
```

Matrix multiplication acts from right to left, so applying
the evolution under $A$ first and then under $B$ gives

```math
|\psi_1\rangle
=
e^{-i\delta B}e^{-i\delta A}|\psi_0\rangle.
```

Each elementary evolution uses the full slice duration
$\delta$ for its own Hamiltonian term.

This is an operator splitting, not physical free evolution
under $A+B$ for a duration $2\delta$. Actual circuit
execution time depends on the hardware and gate implementation.

---

### 4.3. Local approximation error: Taylor expansion

Before studying the global error of $U_1(t,r)$, we first
need to understand the approximation error introduced by
a single time slice.

Define the local error operator

```math
E_{\mathrm{local}}(\delta)
=
S_1(\delta)-V(\delta).
```

Equivalently,

```math
E_{\mathrm{local}}(\delta)
=
e^{-i\delta B}e^{-i\delta A}
-
e^{-i\delta(A+B)}.
```

Recall the matrix exponential series:

```math
e^M
=
I+M+\frac{M^2}{2!}
+\frac{M^3}{3!}+\cdots.
```

Expanding the exact evolution gives

```math
\begin{aligned}
V(\delta)
&=e^{-i\delta(A+B)}\\
&=I-i\delta(A+B)
-\frac{\delta^2}{2}(A+B)^2
+O(\delta^3).
\end{aligned}
```

Since matrix multiplication is not necessarily commutative,

```math
(A+B)^2=A^2+AB+BA+B^2.
```

Therefore,

```math
\begin{aligned}
V(\delta)
={}&I-i\delta(A+B)\\
&-\frac{\delta^2}{2}
(A^2+AB+BA+B^2)\\
&+O(\delta^3).
\end{aligned}
```

Now expand the approximate evolution:

```math
S_1(\delta)
=
e^{-i\delta B}e^{-i\delta A}.
```

Using Taylor expansions for both exponentials,

```math
\begin{aligned}
S_1(\delta)
={}&
\left(
I-i\delta B-\frac{\delta^2}{2}B^2
+O(\delta^3)
\right)\\
&\times
\left(
I-i\delta A-\frac{\delta^2}{2}A^2
+O(\delta^3)
\right).
\end{aligned}
```

Multiplying and retaining terms through second order,

```math
\begin{aligned}
S_1(\delta)
={}&I-i\delta(A+B)\\
&-\frac{\delta^2}{2}A^2
-\frac{\delta^2}{2}B^2\\
&-\delta^2BA
+O(\delta^3).
\end{aligned}
```

Subtracting the exact evolution,

```math
\begin{aligned}
S_1(\delta)-V(\delta)
&=
-\delta^2BA
+\frac{\delta^2}{2}(AB+BA)
+O(\delta^3)\\
&=
\frac{\delta^2}{2}(AB-BA)
+O(\delta^3).
\end{aligned}
```

By the definition of the commutator,

```math
[A,B]=AB-BA,
```

we obtain

```math
\boxed{
S_1(\delta)-V(\delta)
=
\frac{\delta^2}{2}[A,B]+O(\delta^3).
}
```

This result identifies the mathematical origin of the
approximation error.

The leading error term depends on two quantities:

- The square of the time step $\delta$.
- The commutator $[A,B]$.

Consequently, for fixed matrices $A$ and $B$,

```math
\|E_{\mathrm{local}}(\delta)\|_2
=
O(\delta^2)
```

as $\delta$ approaches zero.

If the operators commute, the splitting is exact, and
all approximation error terms vanish.

However, this Taylor expansion only describes the
asymptotic behaviour for small $\delta$.

To guarantee that the final simulation error remains below
a specified tolerance, we need a rigorous error bound.

---

### 4.4. Rigorous local error bound

We now prove that

```math
\boxed{
\|S_1(\delta)-V(\delta)\|_2
\leq
\frac{\delta^2}{2}\|[A,B]\|_2.
}
```

Unlike the Taylor expansion, this inequality does not
contain an unspecified higher-order remainder.

The proof uses:

1. Differentiation of operator-valued functions.
2. Unitary similarity transformations.
3. Variation of constants.
4. Integration and the operator norm.

#### Step A — Define two continuous evolutions

For an intermediate time $s\in[0,\delta]$, define

```math
V(s)=e^{-is(A+B)}
```

and

```math
W(s)=e^{-isB}e^{-isA}.
```

At $s=0$, both operators equal the identity:

```math
V(0)=W(0)=I.
```

At the end of the time slice,

```math
V(\delta)=e^{-i\delta(A+B)}
```

and

```math
W(\delta)=S_1(\delta).
```

Our objective is therefore to estimate

```math
\|W(\delta)-V(\delta)\|_2.
```

The following diagram illustrates the idea.

```mermaid
flowchart LR
    I["Identity operator"]
    I -->|"Exact generator A + B"| V["V(s)"]
    I -->|"Effective generator G(s)"| W["W(s)"]
    V --> E["Local error"]
    W --> E
```

#### Step B — Differentiate the exact evolution

Since $A+B$ is constant,

```math
\begin{aligned}
V'(s)
&=\frac{d}{ds}e^{-is(A+B)}\\
&=-i(A+B)e^{-is(A+B)}.
\end{aligned}
```

Therefore,

```math
\boxed{
V'(s)=-i(A+B)V(s).
}
```

Thus, $V(s)$ satisfies a matrix differential equation
whose Hamiltonian is $A+B$.

#### Step C — Differentiate the approximate evolution

Recall that

```math
W(s)=e^{-isB}e^{-isA}.
```

Using the product rule,

```math
\begin{aligned}
W'(s)
={}&
(-iB)e^{-isB}e^{-isA}\\
&+
e^{-isB}(-iA)e^{-isA}.
\end{aligned}
```

The first term can be written as

```math
(-iB)e^{-isB}e^{-isA}
=
-iBW(s).
```

For the second term, insert the identity operator

```math
I=e^{isB}e^{-isB}.
```

We obtain

```math
\begin{aligned}
e^{-isB}(-iA)e^{-isA}
&=
-i e^{-isB}A
e^{isB}e^{-isB}e^{-isA}\\
&=
-i e^{-isB}Ae^{isB}W(s).
\end{aligned}
```

Combining the two terms,

```math
\boxed{
W'(s)
=
-i\left(
B+e^{-isB}Ae^{isB}
\right)W(s).
}
```

Define the effective time-dependent Hamiltonian

```math
G(s)=B+e^{-isB}Ae^{isB}.
```

Then

```math
W'(s)=-iG(s)W(s).
```

This is an important observation.

Although $W(s)$ approximates evolution under the constant
Hamiltonian $A+B$, it is itself the exact evolution
generated by a different, time-dependent Hamiltonian $G(s)$.

We can now compare the two differential equations:

```math
\begin{aligned}
V'(s)&=-i(A+B)V(s),\\
W'(s)&=-iG(s)W(s).
\end{aligned}
```

The local approximation error originates from the difference
between these two generators.

#### Step D — Estimate the difference between the generators

Define

```math
\Delta(s)=G(s)-(A+B).
```

Substituting the definition of $G(s)$,

```math
\begin{aligned}
\Delta(s)
&=B+e^{-isB}Ae^{isB}-(A+B)\\
&=e^{-isB}Ae^{isB}-A.
\end{aligned}
```

Therefore,

```math
\boxed{
\Delta(s)=e^{-isB}Ae^{isB}-A.
}
```

To estimate this difference, introduce the conjugated operator

```math
F(s)=e^{-isB}Ae^{isB}.
```

Notice that

```math
F(0)=A.
```

Differentiating using the product rule,

```math
\begin{aligned}
F'(s)
={}&
-iBe^{-isB}Ae^{isB}\\
&+
e^{-isB}AiBe^{isB}.
\end{aligned}
```

Since $B$ commutes with any function of itself,

```math
Be^{-isB}=e^{-isB}B.
```

Consequently,

```math
\begin{aligned}
F'(s)
&=
-i e^{-isB}BAe^{isB}
+i e^{-isB}ABe^{isB}\\
&=
i e^{-isB}(AB-BA)e^{isB}\\
&=
i e^{-isB}[A,B]e^{isB}.
\end{aligned}
```

Therefore,

```math
\boxed{
F'(s)=i e^{-isB}[A,B]e^{isB}.
}
```

This explains precisely why the commutator appears in
the rigorous error analysis.

If $[A,B]=0$, then $F'(s)=0$, which implies

```math
F(s)=F(0)=A.
```

Consequently,

```math
G(s)=A+B.
```

The exact and approximate evolutions then satisfy the
same differential equation with the same initial condition.

Hence, they are identical.

For noncommuting operators, apply the fundamental theorem
of calculus:

```math
\begin{aligned}
F(s)-F(0)
&=\int_0^s F'(\tau)\,d\tau\\
&=
i\int_0^s
e^{-i\tau B}[A,B]e^{i\tau B}
\,d\tau.
\end{aligned}
```

Since $F(0)=A$, we obtain

```math
\Delta(s)
=
i\int_0^s
e^{-i\tau B}[A,B]e^{i\tau B}
\,d\tau.
```

Taking the spectral operator norm and using the triangle
inequality for integrals,

```math
\|\Delta(s)\|_2
\leq
\int_0^s
\left\|
e^{-i\tau B}[A,B]e^{i\tau B}
\right\|_2
\,d\tau.
```

Because $B$ is Hermitian, $e^{-i\tau B}$ is unitary.

The spectral operator norm is invariant under left and
right multiplication by unitary matrices:

```math
\|UMV\|_2=\|M\|_2
```

for unitary matrices $U$ and $V$.

Therefore,

```math
\left\|
e^{-i\tau B}[A,B]e^{i\tau B}
\right\|_2
=
\|[A,B]\|_2.
```

Substituting,

```math
\begin{aligned}
\|\Delta(s)\|_2
&\leq
\int_0^s\|[A,B]\|_2\,d\tau\\
&=s\|[A,B]\|_2.
\end{aligned}
```

Hence,

```math
\boxed{
\|\Delta(s)\|_2
\leq s\|[A,B]\|_2.
}
```

The difference between the two generators grows at most
linearly with the intermediate time $s$.

#### Step E — Derive the differential equation for the error

Define the error operator at time $s$:

```math
E(s)=W(s)-V(s).
```

Since both evolutions start from the identity,

```math
E(0)=0.
```

Differentiating,

```math
E'(s)=W'(s)-V'(s).
```

Using the differential equations derived above,

```math
\begin{aligned}
E'(s)
&=-iG(s)W(s)
+i(A+B)V(s).
\end{aligned}
```

Recall that

```math
G(s)=A+B+\Delta(s).
```

Therefore,

```math
\begin{aligned}
E'(s)
={}&-i(A+B)W(s)\\
&-i\Delta(s)W(s)\\
&+i(A+B)V(s).
\end{aligned}
```

Rearranging,

```math
\begin{aligned}
E'(s)
&=-i(A+B)(W(s)-V(s))\\
&\quad-i\Delta(s)W(s).
\end{aligned}
```

Since $E(s)=W(s)-V(s)$,

```math
\boxed{
E'(s)
=
-i(A+B)E(s)-i\Delta(s)W(s),
\qquad E(0)=0.
}
```

We have obtained a nonhomogeneous linear matrix
differential equation for the approximation error.

The term

```math
-i\Delta(s)W(s)
```

acts as a source of error.

#### Step F — Solve the error equation using variation of constants

Recall from V02 that the solution of a nonhomogeneous
linear differential equation

```math
x'(s)=Mx(s)+g(s),
\qquad x(0)=x_0,
```

is

```math
x(s)
=
e^{sM}x_0+
\int_0^s e^{(s-\tau)M}g(\tau)\,d\tau.
```

This is the variation of constants formula.

In our case,

```math
M=-i(A+B),
```

```math
g(s)=-i\Delta(s)W(s),
```

and

```math
E(0)=0.
```

Applying the formula gives

```math
\boxed{
E(s)
=
-i\int_0^s
e^{-i(s-\tau)(A+B)}
\Delta(\tau)W(\tau)
\,d\tau.
}
```

For completeness, this expression can also be derived
directly using an integrating factor.

Multiply the error equation by $e^{is(A+B)}$:

```math
\frac{d}{ds}
\left(e^{is(A+B)}E(s)\right)
=
-i e^{is(A+B)}\Delta(s)W(s).
```

Integrating from zero to $s$,

```math
e^{is(A+B)}E(s)
=
-i\int_0^s
e^{i\tau(A+B)}
\Delta(\tau)W(\tau)\,d\tau.
```

Multiplying from the left by $e^{-is(A+B)}$ yields
the variation of constants expression.

#### Step G — Obtain the rigorous local error estimate

Taking the operator norm,

```math
\begin{aligned}
\|E(s)\|_2
\leq
\int_0^s
\left\|
e^{-i(s-\tau)(A+B)}
\Delta(\tau)W(\tau)
\right\|_2
\,d\tau.
\end{aligned}
```

Both

```math
e^{-i(s-\tau)(A+B)}
```

and

```math
W(\tau)=e^{-i\tau B}e^{-i\tau A}
```

are unitary because $A$ and $B$ are Hermitian.

Hence,

```math
\left\|
e^{-i(s-\tau)(A+B)}
\Delta(\tau)W(\tau)
\right\|_2
=
\|\Delta(\tau)\|_2.
```

Consequently,

```math
\|E(s)\|_2
\leq
\int_0^s\|\Delta(\tau)\|_2\,d\tau.
```

From Step D,

```math
\|\Delta(\tau)\|_2
\leq
\tau\|[A,B]\|_2.
```

Therefore,

```math
\begin{aligned}
\|E(s)\|_2
&\leq
\int_0^s
\tau\|[A,B]\|_2\,d\tau\\
&=
\|[A,B]\|_2
\left[\frac{\tau^2}{2}\right]_0^s\\
&=
\frac{s^2}{2}\|[A,B]\|_2.
\end{aligned}
```

Finally, setting $s=\delta$ gives

```math
\boxed{
\|S_1(\delta)-V(\delta)\|_2
\leq
\frac{\delta^2}{2}\|[A,B]\|_2.
}
```

This completes the proof of the rigorous local error bound.

The same estimate holds for negative time steps by applying
the positive-time result to $-A$ and $-B$.

#### Summary of the local error derivation

```mermaid
flowchart TD
    A["Differentiate exact and approximate evolutions"]
    A --> B["Identify effective Hamiltonian G(s)"]
    B --> C["Find generator difference Delta(s)"]
    C --> D["Differentiate the conjugated operator"]
    D --> E["Obtain the commutator"]
    E --> F["First integration: generator error grows linearly"]
    F --> G["Derive the error differential equation"]
    G --> H["Apply variation of constants"]
    H --> I["Second integration: local error grows quadratically"]
```

The mathematical reason for the factor $\delta^2/2$
is that the generator difference is bounded linearly in
time, and integrating that linear bound produces a
quadratic bound.

---

### 4.5. From local error to global error

We have established that the approximation error over one
time slice satisfies

```math
\|S_1(\delta)-V(\delta)\|_2
\leq
\frac{\delta^2}{2}\|[A,B]\|_2.
```

However, the actual quantum simulation consists of $r$
consecutive time slices.

Recall our definitions:

```math
U_1(t,r)=S_1(\delta)^r
```

and

```math
U(t)=V(\delta)^r.
```

Therefore, the global error is

```math
E_{\mathrm{global}}(t,r)
=
U_1(t,r)-U(t).
```

Substituting,

```math
E_{\mathrm{global}}(t,r)
=
S_1(\delta)^r-V(\delta)^r.
```

To simplify notation, temporarily define

```math
W=S_1(\delta),
\qquad
V=V(\delta).
```

Here, $W$ and $V$ are fixed matrices representing the
approximate and exact evolution over a single time slice.

Thus,

```math
\boxed{
E_{\mathrm{global}}(t,r)=W^r-V^r.
}
```

Our task is now to estimate the difference between the
powers of two matrices.

#### Step A — The telescoping identity

For ordinary real or complex numbers,

```math
a^r-b^r
=
(a-b)\sum_{k=0}^{r-1}a^{r-1-k}b^k.
```

However, matrices do not necessarily commute.

We therefore cannot simply move the factor $W-V$ outside
the summation.

The appropriate noncommutative identity is

```math
\boxed{
W^r-V^r
=
\sum_{k=0}^{r-1}
W^{r-1-k}(W-V)V^k.
}
```

Importantly, this identity does not require $W$ and $V$
to commute.

#### Step B — Example with three time slices

Consider $r=3$.

The difference between the approximate and exact evolution is

```math
W^3-V^3.
```

Introduce the intermediate terms $W^2V$ and $WV^2$:

```math
\begin{aligned}
W^3-V^3
={}&(W^3-W^2V)\\
&+(W^2V-WV^2)\\
&+(WV^2-V^3).
\end{aligned}
```

Factoring each term while preserving the multiplication order,

```math
\begin{aligned}
W^3-V^3
={}&W^2(W-V)\\
&+W(W-V)V\\
&+(W-V)V^2.
\end{aligned}
```

Each term contains exactly one occurrence of the local
error operator $W-V$.

The following diagram illustrates the successive
replacement of exact time slices by approximate ones.

```text
Exact evolution       V   V   V
                          ↓
                      W   V   V
                          ↓
                      W   W   V
                          ↓
Approximate evolution W   W   W
```

The difference between each pair of successive rows
contains only one local replacement error.

Adding these differences gives the total error.

#### Step C — Proof of the general telescoping identity

Expand the right-hand side:

```math
\begin{aligned}
&\sum_{k=0}^{r-1}
W^{r-1-k}(W-V)V^k\\
&=
\sum_{k=0}^{r-1}
\left(
W^{r-k}V^k
-
W^{r-1-k}V^{k+1}
\right).
\end{aligned}
```

Writing out the terms explicitly,

```math
\begin{aligned}
={}&(W^r-W^{r-1}V)\\
&+(W^{r-1}V-W^{r-2}V^2)\\
&+(W^{r-2}V^2-W^{r-3}V^3)\\
&+\cdots\\
&+(WV^{r-1}-V^r).
\end{aligned}
```

Every intermediate term cancels, leaving

```math
W^r-V^r.
```

Hence,

```math
\boxed{
W^r-V^r
=
\sum_{k=0}^{r-1}
W^{r-1-k}(W-V)V^k.
}
```

This is called a telescoping identity because the
intermediate terms cancel successively.

#### Step D — Take the operator norm

Using the triangle inequality,

```math
\begin{aligned}
\|W^r-V^r\|_2
&=
\left\|
\sum_{k=0}^{r-1}
W^{r-1-k}(W-V)V^k
\right\|_2\\
&\leq
\sum_{k=0}^{r-1}
\left\|
W^{r-1-k}(W-V)V^k
\right\|_2.
\end{aligned}
```

Recall that the spectral operator norm is defined by

```math
\|M\|_2
=
\sup_{\|x\|_2=1}\|Mx\|_2.
```

It satisfies the submultiplicative property

```math
\|MN\|_2\leq\|M\|_2\|N\|_2.
```

Therefore,

```math
\begin{aligned}
\|W^r-V^r\|_2
\leq
\sum_{k=0}^{r-1}
\|W^{r-1-k}\|_2
\|W-V\|_2
\|V^k\|_2.
\end{aligned}
```

Since both $W$ and $V$ are unitary, all their nonnegative
integer powers are also unitary.

Furthermore, the spectral norm of any unitary matrix is one.

Consequently,

```math
\|W^{r-1-k}\|_2=1,
\qquad
\|V^k\|_2=1.
```

Substituting,

```math
\begin{aligned}
\|W^r-V^r\|_2
&\leq
\sum_{k=0}^{r-1}\|W-V\|_2\\
&=r\|W-V\|_2.
\end{aligned}
```

Hence,

```math
\boxed{
\|W^r-V^r\|_2
\leq r\|W-V\|_2.
}
```

Returning to our original notation,

```math
\boxed{
\|U_1(t,r)-U(t)\|_2
\leq
r\|S_1(\delta)-V(\delta)\|_2.
}
```

This is the fundamental relationship between the local
approximation error and the global approximation error.

Because every time slice is unitary, the previously
accumulated errors cannot be amplified in the spectral norm
by subsequent exact or approximate evolution operators.

The errors may accumulate, but their total norm is bounded
by the sum of the individual error norms.

---

### 4.6. The global Lie–Trotter error bound

Combining the local error estimate from Section 4.4 with
the global error estimate from Section 4.5,

```math
\begin{aligned}
\|U_1(t,r)-U(t)\|_2
&\leq
r\|S_1(\delta)-V(\delta)\|_2\\
&\leq
r\frac{\delta^2}{2}\|[A,B]\|_2.
\end{aligned}
```

Since

```math
\delta=\frac{t}{r},
```

we obtain

```math
\begin{aligned}
\|U_1(t,r)-U(t)\|_2
&\leq
\frac{r}{2}
\left(\frac{t}{r}\right)^2
\|[A,B]\|_2\\
&=
\frac{t^2}{2r}\|[A,B]\|_2.
\end{aligned}
```

Therefore,

```math
\boxed{
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{2r}\|[A,B]\|_2.
}
```

Equivalently, writing the operators explicitly,

```math
\boxed{
\left\|
\left(e^{-itB/r}e^{-itA/r}\right)^r
-
e^{-it(A+B)}
\right\|_2
\leq
\frac{t^2}{2r}\|[A,B]\|_2.
}
```

This is the central error bound for the first-order
Lie–Trotter product formula.

For fixed evolution time $t$ and fixed Hamiltonians
$A$ and $B$, it follows that

```math
\|U_1(t,r)-U(t)\|_2=O(r^{-1}).
```

Alternatively, since $r=t/\delta$,

```math
\frac{t^2}{2r}
=
\frac{t\delta}{2}.
```

Thus,

```math
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t\delta}{2}\|[A,B]\|_2.
```

For fixed total evolution time $t$,

```math
\|U_1(t,r)-U(t)\|_2=O(\delta).
```

This explains why the method is called first order.

| Quantity | Error scaling |
|----------|---------------|
| Local error | $O(\delta^2)$ |
| Number of time slices | $r=t/\delta$ |
| Global error | $O(r\delta^2)=O(t\delta)$ |
| Global error for fixed t | $O(\delta)$ |
| Global error in terms of r | $O(r^{-1})$ |

Notice that the local error is second order in the step size,
but the global error is first order because the number of
steps increases as the step size decreases.

These are upper bounds. For particular Hamiltonians,
the actual error may converge faster or vanish entirely.

---

### 4.7. Proof of convergence: Lie–Trotter product formula

From the global error bound,

```math
0
\leq
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{2r}\|[A,B]\|_2.
```

For fixed $t$, $A$ and $B$,

```math
\lim_{r\to\infty}
\frac{t^2}{2r}\|[A,B]\|_2
=0.
```

By the squeeze theorem,

```math
\lim_{r\to\infty}
\|U_1(t,r)-U(t)\|_2
=0.
```

Therefore, the approximate operator converges to the
exact operator in the spectral operator norm:

```math
\lim_{r\to\infty}U_1(t,r)=U(t).
```

Substituting their definitions gives

```math
\boxed{
e^{-it(A+B)}
=
\lim_{r\to\infty}
\left(
e^{-itB/r}e^{-itA/r}
\right)^r.
}
```

This proves the Lie–Trotter product formula for
finite-dimensional Hermitian operators.

Notice that we have not assumed the product formula
in order to derive its error bound.

Instead, the error bound itself establishes convergence
and consequently proves the formula.

---

### 4.8. Choosing the number of time slices

Suppose we want to guarantee that the approximation error
is at most a specified tolerance $\epsilon\gt 0$:

```math
\|U_1(t,r)-U(t)\|_2\leq\epsilon.
```

From the global error bound, it is sufficient to require

```math
\frac{t^2}{2r}\|[A,B]\|_2
\leq\epsilon.
```

Rearranging,

```math
r\geq
\frac{t^2\|[A,B]\|_2}{2\epsilon}.
```

Since $r$ must be a positive integer, a sufficient choice is

```math
\boxed{
r=
\max\left(
1,
\left\lceil
\frac{t^2\|[A,B]\|_2}{2\epsilon}
\right\rceil
\right).
}
```

This provides an explicit relationship between:

- The total simulation time.
- The degree of noncommutativity.
- The desired accuracy.
- The number of quantum circuit repetitions.

For fixed noncommuting Hamiltonians and a fixed nonzero
evolution time, the sufficient number of time slices scales
as

```math
r=O\left(\frac{1}{\epsilon}\right)
```

as the error tolerance approaches zero.

This is a sufficient resource estimate, not necessarily
the minimum number of slices required in practice.

---

### 4.9. Numerical toy example

Consider the single-qubit Hamiltonian introduced in V03:

```math
H=0.7X+0.4Z.
```

Define

```math
A=0.7X,
\qquad
B=0.4Z.
```

Recall that

```math
[X,Z]=-2iY.
```

Therefore,

```math
\begin{aligned}
[A,B]
&=[0.7X,0.4Z]\\
&=0.28[X,Z]\\
&=-0.56iY.
\end{aligned}
```

Since the Pauli Y matrix is unitary,

```math
\|Y\|_2=1.
```

Consequently,

```math
\boxed{\|[A,B]\|_2=0.56.}
```

Let the total simulation time be

```math
t=1.
```

Then the global error bound becomes

```math
\begin{aligned}
\|U_1(1,r)-U(1)\|_2
&\leq
\frac{1}{2r}(0.56)\\
&=\frac{0.28}{r}.
\end{aligned}
```

The theoretical error bounds are therefore:

| Number of slices r | Step size | Maximum error bound |
|-------------------:|----------:|--------------------:|
| 1 | 1 | 0.28 |
| 2 | 0.5 | 0.14 |
| 4 | 0.25 | 0.07 |
| 8 | 0.125 | 0.035 |
| 16 | 0.0625 | 0.0175 |
| 32 | 0.03125 | 0.00875 |
| 64 | 0.015625 | 0.004375 |
| 128 | 0.0078125 | 0.0021875 |

Suppose the desired accuracy is

```math
\epsilon=0.01.
```

We require

```math
r\geq\frac{0.28}{0.01}=28.
```

Therefore, 28 time slices are sufficient to guarantee
the desired operator accuracy.

Each slice contains two Pauli rotations:

```math
S_1(\delta)
=
R_Z(0.8\delta)R_X(1.4\delta).
```

This follows from

```math
R_P(\theta)=e^{-i\theta P/2}.
```

For $r=28$,

```math
\delta=\frac{1}{28}.
```

The complete circuit uses 56 rotation gates before
any circuit optimisation.

```text
       ┌───────────┐ ┌───────────┐
q₀: ───┤ Rx(1.4δ) ├─┤ Rz(0.8δ) ├───
       └───────────┘ └───────────┘
       └─────────────────────────┘
                Repeat 28 times
```

#### Classical numerical implementation

The following example computes the actual operator error
and compares it with the theoretical upper bound.

```python
import numpy as np
from scipy.linalg import expm

X = np.array([
    [0, 1],
    [1, 0]
], dtype=complex)

Z = np.array([
    [1, 0],
    [0, -1]
], dtype=complex)

A = 0.7 * X
B = 0.4 * Z

H = A + B
t = 1.0

# Exact evolution
U = expm(-1j * t * H)

# Commutator and its spectral norm
commutator = A @ B - B @ A
commutator_norm = np.linalg.norm(commutator, ord=2)

print("Commutator norm:", commutator_norm)

for r in [1, 2, 4, 8, 16, 28, 32, 64, 128]:

    delta = t / r

    # Exact evolution over one slice
    V = expm(-1j * delta * H)

    # Approximate evolution over one slice
    S1 = (
        expm(-1j * delta * B)
        @ expm(-1j * delta * A)
    )

    # Approximate evolution over the full interval
    U1 = np.linalg.matrix_power(S1, r)

    # Actual local approximation error
    local_error = np.linalg.norm(S1 - V, ord=2)

    # Theoretical local error bound
    local_bound = (
        delta**2 / 2
    ) * commutator_norm

    # Actual global approximation error
    global_error = np.linalg.norm(U1 - U, ord=2)

    # Theoretical global error bound
    global_bound = (
        t**2 / (2 * r)
    ) * commutator_norm

    print(
        f"r={r:3d} | "
        f"local error={local_error:.6e} | "
        f"global error={global_error:.6e} | "
        f"global bound={global_bound:.6e}"
    )

    assert local_error <= local_bound + 1e-12
    assert global_error <= global_bound + 1e-12
```

Notice the distinction between the following operations:

| Python expression | Mathematical meaning |
|-------------------|----------------------|
| `expm(-1j * t * H)` | Exact full evolution $U(t)$ |
| `expm(-1j * delta * H)` | Exact single-slice evolution $V(\delta)$ |
| `S1` | Approximate single-slice evolution |
| `np.linalg.matrix_power(S1, r)` | Approximate full evolution $U_1(t,r)$ |
| `A @ B - B @ A` | Commutator $[A,B]$ |
| `np.linalg.norm(M, ord=2)` | Spectral operator norm |

The theoretical bound is generally larger than the
actual numerical error because it is an upper bound,
not an exact error formula.

#### Qiskit implementation

```python
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator
import numpy as np

t = 1.0
r = 28

delta = t / r

qc = QuantumCircuit(1)

for _ in range(r):

    # Evolution generated by A = 0.7 X
    qc.rx(1.4 * delta, 0)

    # Evolution generated by B = 0.4 Z
    qc.rz(0.8 * delta, 0)

# Construct the matrix represented by the circuit
U_quantum = Operator(qc).data

print(qc.draw())

# Compare against the exact operator U computed above
error = np.linalg.norm(U_quantum - U, ord=2)

print("Quantum circuit error:", error)

assert error <= 0.01 + 1e-12
```

The NumPy/SciPy implementation constructs the approximation
using explicit matrices.

In contrast, the Qiskit implementation constructs the
approximation using elementary quantum gates.

The call to `Operator(qc)` explicitly constructs a matrix
only for classical validation of the small quantum circuit.
It is not a necessary step when executing the circuit on
a quantum computer.

---

### 4.10. Generalisation to multiple Hamiltonian terms

In practical quantum simulation problems, the Hamiltonian
typically contains more than two terms.

Consider

```math
H=\sum_{j=1}^{m}H_j,
```

where every $H_j$ is Hermitian.

The exact evolution is

```math
U(t)=
e^{-it\sum_{j=1}^{m}H_j}.
```

For a single time slice, define

```math
S_1(\delta)
=
e^{-i\delta H_m}
\cdots
e^{-i\delta H_2}
e^{-i\delta H_1}.
```

The first-order approximation over the full time interval is

```math
\boxed{
U_1(t,r)
=
\left(
e^{-itH_m/r}
\cdots
e^{-itH_2/r}
e^{-itH_1/r}
\right)^r.
}
```

The circuit executes the elementary Hamiltonian evolutions
in increasing index order:

```text
       ┌──────────────────────────────────────────┐
|ψ⟩ ────[ U₁ ]──[ U₂ ]──[ U₃ ]── ... ──[ Uₘ ]─────
       └──────────────────────────────────────────┘
                  Repeat for r slices
```

Here,

```math
U_j=e^{-i\delta H_j}.
```

#### Deriving the general local error bound

Define the partial Hamiltonian sums

```math
K_j=\sum_{\ell=1}^{j}H_\ell.
```

In particular,

```math
K_m=H.
```

Now separate the final term:

```math
K_m=K_{m-1}+H_m.
```

Applying the two-term local error bound,

```math
\begin{aligned}
&\left\|
e^{-i\delta H_m}
e^{-i\delta K_{m-1}}
-
e^{-i\delta K_m}
\right\|_2\\
&\qquad\leq
\frac{\delta^2}{2}
\|[K_{m-1},H_m]\|_2.
\end{aligned}
```

By linearity of the commutator,

```math
\begin{aligned}
[K_{m-1},H_m]
&=
\left[
\sum_{j=1}^{m-1}H_j,H_m
\right]\\
&=
\sum_{j=1}^{m-1}[H_j,H_m].
\end{aligned}
```

Taking the operator norm,

```math
\|[K_{m-1},H_m]\|_2
\leq
\sum_{j=1}^{m-1}\|[H_j,H_m]\|_2.
```

Therefore, separating the final Hamiltonian term introduces
an error of at most

```math
\frac{\delta^2}{2}
\sum_{j=1}^{m-1}\|[H_j,H_m]\|_2.
```

We then recursively split the remaining Hamiltonian sum
$K_{m-1}$.

More precisely, define the partial product

```math
P_j(\delta)
=
e^{-i\delta H_j}\cdots e^{-i\delta H_1}
```

and its approximation error

```math
d_j=
\left\|
P_j(\delta)-e^{-i\delta K_j}
\right\|_2.
```

Since $P_1(\delta)=e^{-i\delta H_1}$,

```math
d_1=0.
```

For $j\geq 2$, insert the intermediate operator

```math
e^{-i\delta H_j}e^{-i\delta K_{j-1}}.
```

Using the triangle inequality and unitarity,

```math
\begin{aligned}
d_j
&\leq
d_{j-1}
+
\frac{\delta^2}{2}
\|[K_{j-1},H_j]\|_2\\
&\leq
d_{j-1}
+
\frac{\delta^2}{2}
\sum_{\ell=1}^{j-1}
\|[H_\ell,H_j]\|_2.
\end{aligned}
```

Applying this recursively gives

```math
d_m
\leq
\frac{\delta^2}{2}
\sum_{j=2}^{m}
\sum_{\ell=1}^{j-1}
\|[H_\ell,H_j]\|_2.
```

Every distinct pair of Hamiltonian terms appears exactly once.

Hence, the general local error bound is

```math
\boxed{
\left\|
S_1(\delta)-e^{-i\delta H}
\right\|_2
\leq
\frac{\delta^2}{2}
\sum_{j\lt k}
\|[H_j,H_k]\|_2.
}
```

Using the same telescoping identity over $r$ time slices,

```math
\begin{aligned}
\|U_1(t,r)-U(t)\|_2
&\leq
r\frac{\delta^2}{2}
\sum_{j\lt k}\|[H_j,H_k]\|_2\\
&=
\frac{t^2}{2r}
\sum_{j\lt k}\|[H_j,H_k]\|_2.
\end{aligned}
```

Therefore,

```math
\boxed{
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{2r}
\sum_{j\lt k}
\|[H_j,H_k]\|_2.
}
```

This is the general first-order Lie–Trotter error bound
for a sum of finite-dimensional Hermitian operators.

---

### 4.11. Why commutator structure matters

Consider the three-qubit Hamiltonian

```math
H=H_1+H_2+H_3,
```

where

```math
H_1=X\otimes I\otimes I,
```

```math
H_2=I\otimes Z\otimes I,
```

and

```math
H_3=Z\otimes Z\otimes I.
```

Their commutation relationships are

```math
[H_1,H_2]=0,
```

```math
[H_2,H_3]=0,
```

but

```math
[H_1,H_3]
=
-2iY\otimes Z\otimes I.
```

Therefore,

```math
\|[H_1,H_3]\|_2=2.
```

The complete commutator sum is

```math
\begin{aligned}
\sum_{j\lt k}\|[H_j,H_k]\|_2
&=
\|[H_1,H_2]\|_2\\
&\quad+\|[H_1,H_3]\|_2\\
&\quad+\|[H_2,H_3]\|_2\\
&=0+2+0\\
&=2.
\end{aligned}
```

Hence,

```math
\boxed{
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{r}.
}
```

Only one pair contributes to the commutator error bound.

```mermaid
graph LR
    H1["H1: XII"]
    H2["H2: IZI"]
    H3["H3: ZZI"]

    H1 ---|"Commute"| H2
    H2 ---|"Commute"| H3
    H1 ---|"Noncommuting"| H3

    linkStyle 0 stroke:#0d9488,stroke-width:2px
    linkStyle 1 stroke:#0d9488,stroke-width:2px
    linkStyle 2 stroke:#dc2626,stroke-width:3px
```

This observation is extremely important for large quantum
systems.

A Hamiltonian may contain many terms, but if most pairs
commute, the commutator sum can remain relatively small.

For local Hamiltonians, operators acting on disjoint
sets of qubits commute automatically.

For example,

```math
[X\otimes I,I\otimes Z]=0.
```

This follows from the tensor product identity

```math
(A\otimes B)(C\otimes D)
=
AC\otimes BD.
```

Indeed,

```math
\begin{aligned}
(X\otimes I)(I\otimes Z)
&=X\otimes Z,\\
(I\otimes Z)(X\otimes I)
&=X\otimes Z.
\end{aligned}
```

Consequently, the structure of the Hamiltonian can
be more important than simply the number of terms.

This motivates modern commutator-based error bounds,
commuting Hamiltonian groups and optimised product formulas.

---

### 4.12. Computational complexity

Let

```math
H=\sum_{j=1}^{m}H_j.
```

Define the commutator quantity

```math
C_H=
\sum_{j\lt k}\|[H_j,H_k]\|_2.
```

The global approximation error satisfies

```math
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2C_H}{2r}.
```

To guarantee an error at most $\epsilon$, a sufficient
number of time slices is

```math
r=
\max\left(
1,
\left\lceil\frac{t^2C_H}{2\epsilon}\right\rceil
\right).
```

Each time slice contains $m$ elementary Hamiltonian
evolutions.

Therefore, before circuit optimisation, the total number
of elementary exponentials is

```math
N_{\mathrm{exp}}=mr.
```

Consequently, the sufficient exponential count scales as

```math
\boxed{
N_{\mathrm{exp}}
=
O\left(
m\left(1+\frac{t^2C_H}{\epsilon}\right)
\right).
}
```

However, an elementary Hamiltonian exponential is not
necessarily an elementary quantum gate.

Suppose each Hamiltonian term is a weighted Pauli string:

```math
H_j=h_jP_j.
```

Let $w_j$ denote the number of nonidentity Pauli operators
in $P_j$.

As established in V03, for $w_j\geq 1$, the corresponding
exponential can be implemented using:

- Local basis transformations.
- $2(w_j-1)$ CNOT gates.
- One RZ rotation.
- Inverse basis transformations.

An identity-only term contributes a global phase and
requires no such parity circuit.

If $w$ is the maximum Pauli weight, then the gate count
for each nonidentity Pauli evolution is $O(w)$.

Consequently,

```math
N_{\mathrm{gates}}=O(mrw).
```

Substituting the sufficient number of time slices,

```math
\boxed{
N_{\mathrm{gates}}
=
O\left(
mw\left(1+\frac{t^2C_H}{\epsilon}\right)
\right).
}
```

These are upper bounds for the described circuit construction.

They assume that the Pauli decomposition is already
available, the necessary qubits can interact directly,
and arbitrary single-qubit rotations are available.

Hardware routing, fault-tolerant rotation synthesis,
state preparation and measurement introduce additional costs.

#### Gate count versus circuit depth

Gate count measures the total number of gates.

Circuit depth measures the number of sequential layers
of gates that must be executed.

For example, gates acting on different qubits may be
executed simultaneously.

```text
Sequential execution:

q₀: ──[ A ]───────────
q₁: ──────────[ B ]───

Gate count = 2
Depth      = 2


Parallel execution:

q₀: ──[ A ]──
q₁: ──[ B ]──

Gate count = 2
Depth      = 1
```

Therefore, Hamiltonian locality and commuting groups
may enable circuit scheduling optimisations, although
commutativity alone does not guarantee parallel execution.

---

### 4.13. Summary and limitations

We have now derived the first-order Lie–Trotter product
formula from first principles.

The complete mathematical argument is

```mermaid
flowchart TD
    A["Hamiltonian H = A + B"]
    A --> B["Divide total evolution into r slices"]
    B --> C["Define exact and approximate local operators"]
    C --> D["Differentiate both local evolutions"]
    D --> E["Identify generator difference"]
    E --> F["Bound generator difference using commutator"]
    F --> G["Derive local quadratic error bound"]
    G --> H["Apply noncommutative telescoping identity"]
    H --> I["Derive global first-order error bound"]
    I --> J["Prove convergence"]
    J --> K["Choose r for desired accuracy"]
    K --> L["Estimate quantum circuit cost"]
```

The principal results are:

**Single-slice approximation:**

```math
S_1(\delta)=e^{-i\delta B}e^{-i\delta A}.
```

**Full simulation:**

```math
U_1(t,r)=S_1(t/r)^r.
```

**Local error bound:**

```math
\|S_1(\delta)-V(\delta)\|_2
\leq
\frac{\delta^2}{2}\|[A,B]\|_2.
```

**Global error bound:**

```math
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{2r}\|[A,B]\|_2.
```

**General Hamiltonian error bound:**

```math
\|U_1(t,r)-U(t)\|_2
\leq
\frac{t^2}{2r}
\sum_{j\lt k}\|[H_j,H_k]\|_2.
```

**Convergence:**

```math
\lim_{r\to\infty}U_1(t,r)
=
e^{-it(A+B)}.
```

The first-order method is simple and requires relatively
few gates per time slice.

However, its global approximation error decreases only
linearly with the step size.

For fixed Hamiltonians and evolution time, the sufficient
circuit cost obtained from this error bound scales
inversely with the desired error tolerance:

```math
O\left(\frac{1}{\epsilon}\right).
```

This becomes expensive when high accuracy is required.

The natural question is therefore:

> Can we reorganise the elementary evolution operators
> so that the leading quadratic local error term cancels,
> producing a higher-order approximation?

This question motivates the second-order Suzuki product
formula, also known as Strang splitting, which we investigate
in the next section.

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
