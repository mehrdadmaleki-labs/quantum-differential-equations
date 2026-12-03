# V01 — Mathematical Foundations

## 1. Introduction

Before developing quantum algorithms for differential equations,
we need a mathematical framework for representing states,
operators and continuous-time evolution.

The purpose of this version is to construct that framework
from first principles.

```mermaid
flowchart TD
    A["Vector Space"]
    B["Inner Product Space"]
    C["Hilbert Space"]
    D["Linear Operators"]
    E["Hermitian and Unitary Operators"]
    F["Spectral Decomposition"]
    G["Tensor Products"]
    H["Matrix Exponentiation"]
    I["Classical and Quantum Dynamics"]

    A --> B --> C --> D --> E --> F --> H --> I
    C --> G --> I
```

---

## 2. Vector Spaces

### Definition

A vector space $V$ over a field $\mathbb{F}$ is a set equipped
with two operations:

- Vector addition
- Scalar multiplication


```math
+:V\times V\rightarrow V
```



```math
\cdot:\mathbb{F}\times V\rightarrow V
```


These operations satisfy the vector space axioms, including
associativity, commutativity of addition, distributivity,
and the existence of zero and additive inverses.

In quantum computing, the underlying field is generally
the field of complex numbers:


```math
\mathbb{F}=\mathbb{C}.
```


### Example

Consider the two-dimensional complex vector space:


```math
V=\mathbb{C}^2.
```


Every element can be represented as


```math
v=
\begin{pmatrix}
a\\
b
\end{pmatrix},
\qquad a,b\in\mathbb{C}.
```


A standard basis is


```math
e_0=
\begin{pmatrix}
1\\
0
\end{pmatrix},
\qquad
e_1=
\begin{pmatrix}
0\\
1
\end{pmatrix}.
```


Therefore,


```math
v=ae_0+be_1.
```


In quantum mechanics, Dirac notation is used:


```math
|0\rangle=
\begin{pmatrix}
1\\
0
\end{pmatrix},
\qquad
|1\rangle=
\begin{pmatrix}
0\\
1
\end{pmatrix}.
```


Hence,


```math
|\psi\rangle=a|0\rangle+b|1\rangle.
```


This is the mathematical representation of a single-qubit state,
provided that it satisfies the normalisation condition.

---

## 3. Inner Product Spaces

### Motivation

A vector space provides algebraic structure, but it does not
necessarily provide a notion of length, angle or orthogonality.

An inner product introduces geometric structure.

### Definition

An inner product on a complex vector space is a mapping


```math
\langle\cdot,\cdot\rangle:
V\times V\rightarrow\mathbb{C}
```


satisfying:

1. Conjugate symmetry:


```math
\langle u,v\rangle
=
\overline{\langle v,u\rangle}.
```


2. Linearity in the second argument:


```math
\langle u,av+bw\rangle
=
a\langle u,v\rangle+b\langle u,w\rangle.
```


3. Positive definiteness:


```math
\langle v,v\rangle\geq 0,
```


with equality if and only if $v=0$.

For $\mathbb{C}^n$, the standard inner product is


```math
\langle u,v\rangle
=
\sum_{j=1}^{n}\overline{u_j}v_j
=
u^\dagger v.
```


Here, $\dagger$ denotes the conjugate transpose.

### Norm and distance

The inner product induces a norm:


```math
\|v\|=\sqrt{\langle v,v\rangle}.
```


The norm induces a distance:


```math
d(u,v)=\|u-v\|.
```


Two vectors are orthogonal if


```math
\langle u,v\rangle=0.
```


The Cauchy-Schwarz inequality states that


```math
|\langle u,v\rangle|
\leq
\|u\|\|v\|.
```


### Numerical example

Let


```math
u=
\begin{pmatrix}
1\\
i
\end{pmatrix},
\qquad
v=
\begin{pmatrix}
2\\
3
\end{pmatrix}.
```


Then


```math
\langle u,v\rangle
=
\begin{pmatrix}
1 & -i
\end{pmatrix}
\begin{pmatrix}
2\\
3
\end{pmatrix}
=
2-3i.
```


Furthermore,


```math
\|u\|=\sqrt{2}.
```


---

## 4. Hilbert Spaces

### Motivation

In infinite-dimensional vector spaces, a sequence may approach
a limit that does not belong to the original space.

For differential equations, functional analysis and quantum
mechanics, we need a space in which appropriate limiting
operations remain within the space.

### Cauchy sequence

A sequence $(v_n)$ is Cauchy if


```math
\forall\epsilon>0,\quad
\exists N\in\mathbb{N},\quad
m,n\geq N
\Longrightarrow
\|v_n-v_m\|<\epsilon.
```


### Definition

A Hilbert space is a complete inner product space.

Completeness means that every Cauchy sequence converges
to an element of the space.

Every finite-dimensional inner product space is complete.

Consequently,


```math
\mathcal{H}=\mathbb{C}^n
```


with its standard inner product is a Hilbert space.

An important infinite-dimensional example is


```math
L^2([0,1])
=
\left\{
f:\int_0^1|f(x)|^2\,dx<\infty
\right\},
```


where functions equal almost everywhere are identified.

Its inner product is


```math
\langle f,g\rangle
=
\int_0^1\overline{f(x)}g(x)\,dx.
```


Such spaces appear naturally in PDEs, operator theory
and mathematical quantum mechanics.

```mermaid
flowchart LR
    A["Vector Space"]
    B["Inner Product Space"]
    C["Hilbert Space"]

    A -->|"Add inner product"| B
    B -->|"Require completeness"| C
```

---

## 5. Quantum States

A pure state of a single qubit is represented by a
unit vector in a two-dimensional complex Hilbert space.


```math
|\psi\rangle=\alpha|0\rangle+\beta|1\rangle
```


where


```math
\alpha,\beta\in\mathbb{C}
```


and


```math
|\alpha|^2+|\beta|^2=1.
```


The coefficients $\alpha$ and $\beta$ are called
probability amplitudes.

According to the Born rule, measurement in the computational
basis produces:


```math
P(0)=|\alpha|^2,
\qquad
P(1)=|\beta|^2.
```


The amplitudes themselves are not probabilities.

### Example

Consider


```math
|\psi\rangle=
\frac{1}{\sqrt{2}}
\begin{pmatrix}
1\\
i
\end{pmatrix}.
```


Then


```math
P(0)=P(1)=\frac{1}{2}.
```


The relative phase between the two amplitudes can influence
subsequent interference, even though it does not change
these immediate measurement probabilities.

States differing only by a global phase represent
the same physical pure state:


```math
|\psi\rangle\sim e^{i\theta}|\psi\rangle.
```


---

## 6. Linear Operators

### Definition

A mapping


```math
A:V\rightarrow W
```


is linear if


```math
A(\alpha u+\beta v)
=
\alpha A(u)+\beta A(v).
```


In finite-dimensional vector spaces, linear operators
can be represented by matrices after choosing bases.

Consider


```math
A=
\begin{pmatrix}
1&2\\
3&4
\end{pmatrix},
\qquad
v=
\begin{pmatrix}
1\\
0
\end{pmatrix}.
```


Then


```math
Av=
\begin{pmatrix}
1\\
3
\end{pmatrix}.
```


The columns of a matrix represent the images of the
corresponding basis vectors.

### The adjoint operator

The adjoint $A^\dagger$ is characterised by


```math
\langle u,Av\rangle
=
\langle A^\dagger u,v\rangle.
```


For a complex matrix,


```math
A^\dagger=\overline{A}^{\,T}.
```


Unlike the ordinary transpose, the adjoint also takes
the complex conjugate of each element.

### Operator norm

The induced operator norm is


```math
\|A\|_2
=
\sup_{\|v\|_2=1}\|Av\|_2.
```


It measures the maximum amplification of a unit vector
under the operator.

For every vector $v$,


```math
\|Av\|_2\leq\|A\|_2\|v\|_2.
```


The operator norm will become particularly important
when studying block-encoding, numerical stability
and Hamiltonian simulation.

---

## 7. Hermitian Operators

### Definition

An operator $H$ is Hermitian if


```math
H^\dagger=H.
```


For example,


```math
H=
\begin{pmatrix}
2&i\\
-i&3
\end{pmatrix}.
```


Hermitian operators have real eigenvalues and, in finite
dimensions, admit an orthonormal basis of eigenvectors.

In quantum mechanics, observables and Hamiltonians
are represented by Hermitian operators.

### Why are the eigenvalues real?

Suppose


```math
Hv=\lambda v,
\qquad v\neq 0.
```


Then


```math
\langle v,Hv\rangle
=
\lambda\langle v,v\rangle.
```


Since $H=H^\dagger$,


```math
\langle v,Hv\rangle
=
\langle Hv,v\rangle
=
\overline{\lambda}\langle v,v\rangle.
```


Therefore,


```math
(\lambda-\overline{\lambda})\|v\|^2=0.
```


Since $v\neq 0$,


```math
\lambda=\overline{\lambda}.
```


Hence,


```math
\lambda\in\mathbb{R}.
```


---

## 8. Unitary Operators

### Definition

An operator $U$ is unitary if


```math
U^\dagger U=UU^\dagger=I.
```


Equivalently,


```math
U^{-1}=U^\dagger.
```


### Why are quantum gates unitary?

A unitary operator preserves the inner product:


```math
\langle Uu,Uv\rangle
=
u^\dagger U^\dagger Uv
=
u^\dagger v
=
\langle u,v\rangle.
```


In particular, it preserves the norm:


```math
\|U|\psi\rangle\|^2
=
\langle\psi|U^\dagger U|\psi\rangle
=
\langle\psi|\psi\rangle
=
1.
```


Thus, unitary evolution preserves the normalisation
of quantum states and is reversible.

Closed-system quantum evolution and ideal quantum gates
are represented by unitary operators. Measurements and
general open-system dynamics need not be unitary on
the system alone.

### Example: Hadamard gate


```math
H_{\mathrm{gate}}
=
\frac{1}{\sqrt{2}}
\begin{pmatrix}
1&1\\
1&-1
\end{pmatrix}.
```


Applying it to $|0\rangle$ gives


```math
H_{\mathrm{gate}}|0\rangle
=
\frac{1}{\sqrt{2}}
\begin{pmatrix}
1\\
1
\end{pmatrix}
=
\frac{|0\rangle+|1\rangle}{\sqrt{2}}.
```


```mermaid
flowchart LR
    A["Initial state: |0>"]
    B["Hadamard operator"]
    C["Superposition: |+>"]
    D["Measurement"]
    E["0 with probability 0.5"]
    F["1 with probability 0.5"]

    A --> B --> C --> D
    D --> E
    D --> F
```

### Hermitian versus unitary

| Property | Hermitian | Unitary |
|----------|-----------|---------|
| Definition | $A^\dagger=A$ | $A^\dagger A=I$ |
| Eigenvalues | Real | Absolute value 1 |
| Norm preserving | Not necessarily | Yes |
| Quantum role | Observable or Hamiltonian | Gate or closed-system evolution |

An operator may be both Hermitian and unitary.

---

## 9. Pauli Matrices

The Pauli matrices form fundamental building blocks
in quantum computing.


```math
I=
\begin{pmatrix}
1&0\\
0&1
\end{pmatrix}
```



```math
X=
\begin{pmatrix}
0&1\\
1&0
\end{pmatrix}
```



```math
Y=
\begin{pmatrix}
0&-i\\
i&0
\end{pmatrix}
```



```math
Z=
\begin{pmatrix}
1&0\\
0&-1
\end{pmatrix}
```


All three Pauli matrices are Hermitian and unitary.

They satisfy


```math
X^2=Y^2=Z^2=I.
```


For example,


```math
X|0\rangle=|1\rangle,
\qquad
X|1\rangle=|0\rangle.
```


However, they do not generally commute:


```math
XZ\neq ZX.
```


The commutator of two operators is defined as


```math
[A,B]=AB-BA.
```


For the Pauli matrices,


```math
[X,Y]=2iZ.
```


Commutators will become important in V04 when we study
the approximation errors of Trotter-Suzuki methods.

The matrices $I,X,Y,Z$ form a basis for the vector space
of complex $2\times2$ matrices.

Every single-qubit Hermitian Hamiltonian can be written as


```math
H=a_0I+a_1X+a_2Y+a_3Z,
```


where the coefficients are real.

---

## 10. Eigenvalues and Spectral Decomposition

An eigenvector of an operator $A$ is a nonzero vector
satisfying


```math
Av=\lambda v.
```


The corresponding scalar $\lambda$ is called an eigenvalue.

### Example

Consider


```math
X=
\begin{pmatrix}
0&1\\
1&0
\end{pmatrix}.
```


Its eigenvalues are obtained from


```math
\det(X-\lambda I)=0.
```


Therefore,


```math
\lambda^2-1=0,
```


giving


```math
\lambda_1=1,
\qquad
\lambda_2=-1.
```


The corresponding normalised eigenvectors are


```math
|+\rangle=
\frac{1}{\sqrt{2}}
\begin{pmatrix}
1\\
1
\end{pmatrix},
```



```math
|-\rangle=
\frac{1}{\sqrt{2}}
\begin{pmatrix}
1\\
-1
\end{pmatrix}.
```


### Spectral theorem

Every finite-dimensional Hermitian operator can be written as


```math
H=Q\Lambda Q^\dagger,
```


where $Q$ is unitary and $\Lambda$ is a real diagonal matrix.

Equivalently,


```math
H=\sum_j\lambda_j|v_j\rangle\langle v_j|.
```


Here,


```math
P_j=|v_j\rangle\langle v_j|
```


is the orthogonal projection onto the corresponding
eigenvector.

For the Pauli X operator,


```math
X=|+\rangle\langle+|-|-\rangle\langle-|.
```


### Why is spectral decomposition important?

It allows us to define functions of Hermitian operators:


```math
f(H)=Qf(\Lambda)Q^\dagger.
```


Equivalently,


```math
f(H)=\sum_j f(\lambda_j)
|v_j\rangle\langle v_j|.
```


Examples include:


```math
f(H)=H^2,
```



```math
f(H)=H^{-1},
```


when $H$ is invertible, and


```math
f(H)=e^{-iHt}.
```


Much of modern quantum algorithm design concerns
implementing matrix functions efficiently.

Spectral transformations are particularly important
in Hamiltonian simulation, quantum linear solvers,
QSP and QSVT.

---

## 11. Tensor Products

### Motivation

How do we represent a system containing multiple qubits?

Ordinary vector addition is insufficient because it does
not represent the joint states of composite systems.

We use the tensor product.

Given Hilbert spaces $\mathcal{H}_A$ and $\mathcal{H}_B$,
their composite space is


```math
\mathcal{H}_{AB}
=
\mathcal{H}_A\otimes\mathcal{H}_B.
```


In finite dimensions,


```math
\dim(\mathcal{H}_A\otimes\mathcal{H}_B)
=
\dim(\mathcal{H}_A)\dim(\mathcal{H}_B).
```


### Numerical example

Let


```math
u=
\begin{pmatrix}
a\\
b
\end{pmatrix},
\qquad
v=
\begin{pmatrix}
c\\
d
\end{pmatrix}.
```


Then


```math
u\otimes v=
\begin{pmatrix}
ac\\
ad\\
bc\\
bd
\end{pmatrix}.
```


For two qubits,


```math
|0\rangle\otimes|1\rangle
=
|01\rangle
=
\begin{pmatrix}
0\\
1\\
0\\
0
\end{pmatrix}.
```


The computational basis is


```math
\{|00\rangle,|01\rangle,|10\rangle,|11\rangle\}.
```


### State space growth

| Number of qubits | Hilbert space dimension |
|------------------|-------------------------|
| 1 | 2 |
| 2 | 4 |
| 3 | 8 |
| 4 | 16 |
| n | $2^n$ |

An n-qubit state belongs to


```math
\mathcal{H}_n=(\mathbb{C}^2)^{\otimes n}
\cong\mathbb{C}^{2^n}.
```


This exponential growth is fundamental to quantum computing.

However, representing a vector using logarithmically many
qubits does not imply that an arbitrary vector can be
efficiently prepared or read out.

### Entanglement

Not every composite state can be decomposed into a
tensor product of individual states.

For example, the Bell state


```math
|\Phi^+\rangle
=
\frac{|00\rangle+|11\rangle}{\sqrt{2}}
```


cannot be written as


```math
|\psi_A\rangle\otimes|\psi_B\rangle.
```


It is therefore an entangled state.

```mermaid
flowchart TD
    A["Qubit A: dimension 2"]
    B["Qubit B: dimension 2"]
    C["Tensor product: dimension 4"]
    D["Product states"]
    E["Entangled states"]

    A --> C
    B --> C
    C --> D
    C --> E
```

Tensor products also allow us to construct operators
acting on composite quantum systems, such as


```math
X\otimes I
\qquad\text{and}\qquad
Z\otimes Z.
```


---

## 12. Matrix Exponentiation

### Motivation

Matrix multiplication describes discrete transformations.

Differential equations, however, describe continuous
evolution.

The matrix exponential provides the connection between
linear operators and continuous-time dynamics.

### Definition

For a square matrix $A$, define


```math
e^A
=
\sum_{k=0}^{\infty}\frac{A^k}{k!}.
```


Therefore,


```math
e^{At}
=
I+At+\frac{A^2t^2}{2!}
+\frac{A^3t^3}{3!}+\cdots.
```


The series converges for every finite-dimensional
square matrix.

### Connection to differential equations

Consider the linear initial value problem


```math
\frac{dx(t)}{dt}=Ax(t),
\qquad x(0)=x_0.
```


Define


```math
x(t)=e^{At}x_0.
```


Differentiating the exponential series gives


```math
\frac{d}{dt}e^{At}
=
Ae^{At}.
```


Consequently,


```math
\frac{dx(t)}{dt}
=
Ae^{At}x_0
=
Ax(t).
```


Moreover,


```math
x(0)=e^0x_0=Ix_0=x_0.
```


Thus,


```math
\boxed{x(t)=e^{At}x_0}
```


is the solution.

---

## 13. From Hermitian Operators to Unitary Evolution

Let $H$ be a Hermitian operator.

Define


```math
U(t)=e^{-iHt}.
```


Since $H^\dagger=H$,


```math
U(t)^\dagger=e^{iHt}.
```


Therefore,


```math
U(t)^\dagger U(t)
=
e^{iHt}e^{-iHt}
=
I.
```


Consequently,


```math
\boxed{U(t)=e^{-iHt}\text{ is unitary}.}
```


Differentiating gives


```math
\frac{d}{dt}U(t)
=
-iHU(t).
```


For a quantum state


```math
|\psi(t)\rangle=U(t)|\psi(0)\rangle,
```


we obtain


```math
i\frac{d}{dt}|\psi(t)\rangle
=
H|\psi(t)\rangle.
```


This is the time-dependent Schrödinger equation
for a time-independent Hamiltonian, in units where
$\hbar=1$.

### Numerical example

Consider the Pauli X Hamiltonian:


```math
H=X.
```


Since


```math
X^2=I,
```


the exponential series can be separated into even
and odd powers:


```math
e^{-itX}
=
I\cos(t)-iX\sin(t).
```


Therefore,


```math
U(t)=
\begin{pmatrix}
\cos(t)&-i\sin(t)\\
-i\sin(t)&\cos(t)
\end{pmatrix}.
```


Let the initial state be


```math
|\psi(0)\rangle=|0\rangle.
```


Then


```math
|\psi(t)\rangle
=
\cos(t)|0\rangle-i\sin(t)|1\rangle.
```


The measurement probabilities are


```math
P(0)=\cos^2(t),
\qquad
P(1)=\sin^2(t).
```


Their sum is always one:


```math
P(0)+P(1)=1.
```


This is our first example of Hamiltonian evolution.

---

## 14. Classical versus Quantum Dynamics

Consider the classical differential equation


```math
\frac{dx}{dt}=-\gamma x,
\qquad \gamma>0.
```


Its solution is


```math
x(t)=e^{-\gamma t}x(0).
```


The magnitude decreases over time.

In contrast, closed-system quantum evolution satisfies


```math
|\psi(t)\rangle=e^{-iHt}|\psi(0)\rangle
```


and


```math
\|\psi(t)\|=\|\psi(0)\|.
```


```mermaid
flowchart TD
    A["Continuous-time dynamics"]

    A --> B["Classical linear system"]
    A --> C["Closed quantum system"]

    B --> D["Evolution: exp(At)"]
    C --> E["Evolution: exp(-iHt)"]

    D --> F["May amplify or dissipate"]
    E --> G["Preserves norm"]

    F --> H["Generally nonunitary"]
    G --> I["Unitary"]

    H --> J["Need quantum encoding methods"]
    I --> J
```

The central problem of this repository is now visible:

> How can a quantum computer, whose ideal gates are unitary,
> represent classical dynamics that are generally nonunitary?

This question motivates block-encoding, LCU, QSVT
and LCHS in later versions.

---

## 15. Python Implementation

The accompanying implementation demonstrates:

- Complex inner products
- Vector normalisation
- Hermitian and unitary operators
- Spectral decomposition
- Tensor products
- Matrix exponentiation
- Single-qubit Hamiltonian evolution

Run the demonstration:

```bash
python main.py
```

Run the correctness tests:

```bash
python -m pytest test_foundations.py -v
```

---

## 16. Computational Complexity

Let $N$ denote the dimension of a vector space.

| Operation | Classical dense complexity |
|-----------|----------------------------|
| Vector addition | $O(N)$ |
| Inner product | $O(N)$ |
| Matrix-vector multiplication | $O(N^2)$ |
| Standard dense matrix multiplication | $O(N^3)$ |
| Dense Hermitian eigendecomposition | $O(N^3)$ |
| Dense matrix storage | $O(N^2)$ |

For an n-qubit quantum system,


```math
N=2^n.
```


A classical state-vector representation therefore requires


```math
O(2^n)
```


complex numbers.

A dense matrix representation of a general n-qubit operator
requires


```math
O(4^n)
```


complex numbers.

These costs motivate structured representations and
quantum algorithms that avoid explicitly constructing
exponentially large matrices.

They do not, by themselves, establish quantum advantage.

---

## 17. Summary

In this version, we established the mathematical foundations
of quantum computation:


```math
\boxed{
\text{Vector Spaces}
\rightarrow
\text{Hilbert Spaces}
\rightarrow
\text{Operators}
\rightarrow
\text{Quantum Evolution}
}
```


The most important result is the connection between
Hermitian Hamiltonians and unitary time evolution:


```math
H=H^\dagger
\Longrightarrow
e^{-iHt}\text{ is unitary}.
```


We also identified the fundamental difference between
classical and quantum dynamics.

---

## 18. Next Version

[V02 — Classical Differential Equations](../v02_classical_differential_equations/)

The next version investigates:

- Ordinary and partial differential equations
- Initial and boundary conditions
- Linear and nonlinear dynamical systems
- Stability and dissipativity
- Operator semigroups
- Numerical integration
- Euler and Runge-Kutta methods
- Discretisation and approximation errors

These concepts will establish the classical mathematical
problems that our subsequent quantum algorithms will address.

---

## References

1. Nielsen and Chuang.
   Quantum Computation and Quantum Information.

2. Erwin Kreyszig.
   Introductory Functional Analysis with Applications.

3. Lin Lin.
   [Lecture Notes on Quantum Algorithms for Scientific Computation](https://arxiv.org/abs/2201.08309).