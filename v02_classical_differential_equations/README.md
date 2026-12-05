# V02 — Classical Differential Equations

[← V01: Mathematical Foundations](../v01_mathematical_foundations/) | [Project overview](../README.md) | [V03: Hamiltonian Simulation →](../v03_hamiltonian_simulation/)

## 1. Motivation: from operators to dynamical systems

In V01 we established the mathematical language of Hilbert spaces, linear operators and matrix exponentials. We now ask how a mathematical model evolves continuously in time, how to approximate that evolution on a classical computer, and why some of these problems are difficult.

Our eventual quantum algorithms need a well-defined classical problem, a reference solution, an error tolerance and an honest accounting of computational costs. This version supplies those foundations.

```mermaid
flowchart TD
    A[Continuous mathematical model] --> B[ODE: finite-dimensional state]
    A --> C[PDE: spatially distributed state]
    C --> D[Spatial discretisation]
    D --> B
    B --> E{Linear or nonlinear?}
    E -->|Linear constant coefficients| F[Matrix exponential]
    E -->|General dynamics| G[Numerical time integration]
    F --> H[Classical reference solution]
    G --> H
    H --> I[Accuracy, stability and complexity]
    I --> J[Later quantum algorithms]
```

## 2. Differential equations from first principles

A differential equation specifies a relationship between an unknown function and its derivatives. The derivative is the limit of a difference quotient:

```math
\dot x(t)=\lim_{h\to0}\frac{x(t+h)-x(t)}{h}.
```

An ordinary differential equation (ODE) involves derivatives with respect to one independent variable. A first-order initial value problem (IVP) is

```math
\dot x(t)=f(t,x(t)),\qquad x(0)=x_0,\qquad x(t)\in\mathbb R^N.
```

The initial condition selects a trajectory. Integrating both sides gives the equivalent integral equation:

```math
x(t)=x_0+\int_0^t f(s,x(s))\,ds.
```

This formulation is the basis of many numerical methods. The Picard–Lindelöf theorem guarantees a unique local solution when $f$ is continuous in time and locally Lipschitz in the state (uniformly in time on a suitable neighbourhood). A Lipschitz bound is

```math
\|f(t,x)-f(t,y)\|\le L\|x-y\|.
```

Local existence does not imply global existence: some solutions blow up in finite time.

A partial differential equation (PDE) involves partial derivatives with respect to multiple independent variables. For example, heat diffusion depends on both time and position:

```math
\partial_t u(t,s)=D\partial_s^2u(t,s),\qquad D>0.
```

Unlike an ODE, a PDE on a bounded spatial domain generally also needs boundary conditions. A second-order equation can often be converted to a first-order system. For example, the oscillator

```math
\ddot q+\omega^2q=0
```

becomes

```math
x=\begin{pmatrix}q\\\dot q\end{pmatrix},\qquad
\dot x=\begin{pmatrix}0&1\\-\omega^2&0\end{pmatrix}x.
```

## 3. Linear systems and the matrix exponential

A linear homogeneous autonomous system has the form

```math
\dot x=Ax,\qquad x(0)=x_0,
```

where $A$ is a constant matrix. As derived in V01, the solution is

```math
x(t)=e^{tA}x_0,\qquad e^{tA}=\sum_{k=0}^\infty\frac{t^k A^k}{k!}.
```

For an inhomogeneous equation $\dot x=Ax+b(t)$, the variation-of-constants formula gives

```math
x(t)=e^{tA}x_0+\int_0^t e^{(t-s)A}b(s)\,ds.
```

This additional forcing term is relevant to future quantum ODE algorithms and nonzero PDE boundary data.

### Toy example: rotation and damping

Take

```math
J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad J^2=-I.
```

Separate even and odd powers in the exponential series:

```math
e^{tJ}=I\cos t+J\sin t=\begin{pmatrix}\cos t&-\sin t\\\sin t&\cos t\end{pmatrix}.
```

With $x_0=(1,0)^T$, the solution is $(\cos t,\sin t)^T$. Its norm remains one. Now add damping, $B=J-\gamma I$, where $\gamma>0$. Because $J$ and $I$ commute,

```math
x(t)=e^{tB}x_0=e^{-\gamma t}e^{tJ}x_0,\qquad \|x(t)\|=e^{-\gamma t}\|x_0\|.
```

```mermaid
flowchart LR
    A[Initial vector] --> B[Rotation generator J]
    A --> C[Damped generator B]
    B --> D[Constant norm]
    C --> E[Exponentially decreasing norm]
```

The code uses $\gamma=0.5$. At $t=2$, the rotating state has norm 1 and the damped state has norm $e^{-1}\approx0.367879$.

## 4. Operator semigroups and the connection to quantum mechanics

Define $T(t)=e^{tA}$ for $t\ge0$. This family satisfies

```math
T(0)=I,\qquad T(t+s)=T(t)T(s),\qquad \lim_{t\downarrow0}T(t)x=x.
```

The semigroup property says that evolving for time $s$ and then time $t$ is equivalent to evolving for their sum. Its generator is

```math
Ax=\lim_{h\downarrow0}\frac{T(h)x-x}{h}.
```

In finite dimensions every constant matrix generates a strongly continuous semigroup (and its exponential even defines a group for all real times). In infinite dimensions, generators can be unbounded and are defined on an appropriate domain. Not every unbounded operator generates a strongly continuous semigroup.

For example, the Dirichlet Laplacian on $L^2(0,1)$, with domain $H^2(0,1)\cap H_0^1(0,1)$, generates the heat semigroup when multiplied by $D>0$.

For a closed quantum system, $A=-iH$ with $H=H^\dagger$. The resulting evolution is a unitary group:

```math
U(t)=e^{-itH},\qquad U(t)^\dagger U(t)=I.
```

By contrast, the heat semigroup is contractive and does not have a bounded inverse for positive times on $L^2(0,1)$. This is a genuine infinite-dimensional distinction from finite-dimensional matrix evolution.

## 5. Stability and dissipativity

### Stability of an equilibrium

An equilibrium $x_*$ of an autonomous ODE satisfies $f(x_*)=0$. Lyapunov stability means that trajectories starting sufficiently close to $x_*$ stay close for all future times. Asymptotic stability additionally requires convergence to the equilibrium.

For a finite-dimensional linear system $\dot x=Ax$, the zero equilibrium is asymptotically (indeed exponentially) stable exactly when every eigenvalue of $A$ has strictly negative real part:

```math
\max_j\operatorname{Re}\lambda_j(A)<0.
```

Eigenvalues on the imaginary axis require more care: nontrivial Jordan blocks can produce polynomial growth. Also, a stable nonnormal matrix can exhibit transient norm amplification before eventual decay.

### Dissipativity: a stronger instantaneous property

For complex-valued states, differentiate the squared Euclidean norm:

```math
\begin{aligned}
\frac{d}{dt}\|x(t)\|^2
&=\dot x^\dagger x+x^\dagger\dot x\\
&=x^\dagger(A^\dagger+A)x\\
&=2x^\dagger Sx,\qquad S=\frac{A+A^\dagger}{2}.
\end{aligned}
```

If $S\preceq0$, the norm cannot increase. If $S\preceq-\gamma I$ for $\gamma>0$, then integrating the differential inequality yields

```math
\|x(t)\|\le e^{-\gamma t}\|x(0)\|.
```

Stability and dissipativity are not synonymous. For example,

```math
A=\begin{pmatrix}-1&10\\0&-1\end{pmatrix}
```

has both eigenvalues equal to -1, but its Hermitian part has eigenvalues 4 and -6, allowing transient amplification.

### Preparing the LCHS formulation

Any constant matrix can be decomposed into its Hermitian and skew-Hermitian parts. With the sign convention used for later LCHS algorithms, write

```math
\dot x=-Mx,\qquad M=L+iH,
```

where

```math
L=\frac{M+M^\dagger}{2},\qquad H=\frac{M-M^\dagger}{2i}.
```

Both $L$ and $H$ are Hermitian. If $L\succeq0$, the evolution is contractive. The $-iH$ term is the ordinary Hamiltonian generator; the $-L$ term is responsible for norm decay. V10 investigates how to represent such nonunitary dynamics using Hamiltonian simulations.

## 6. Numerical integration: Euler's method

A closed-form solution is not always available, and even a matrix exponential can be expensive in high dimensions. We therefore approximate the trajectory using discrete steps.

Let $t_n=nh$ and let $x_n$ approximate $x(t_n)$. Taylor expansion gives

```math
x(t+h)=x(t)+h f(t,x(t))+O(h^2).
```

Dropping the higher-order terms produces explicit Euler:

```math
\boxed{x_{n+1}=x_n+h f(t_n,x_n).}
```

For sufficiently smooth problems on a fixed time interval, the one-step local error (starting from the exact state) is $O(h^2)$ and the accumulated global error is $O(h)$.

### Toy example

For $\dot x=-2x$, $x(0)=1$, the exact solution is $e^{-2t}$. With $h=0.1$,

```math
x_{n+1}=(1-2h)x_n=0.8x_n.
```

| Time | Euler approximation | Exact |
|---|---:|---:|
| 0.0 | 1 | 1 |
| 0.1 | 0.8 | 0.818731 |
| 0.2 | 0.64 | 0.670320 |
| 0.3 | 0.512 | 0.548812 |
| 1.0 | 0.107374 | 0.135335 |

## 7. Fourth-order Runge–Kutta (RK4)

Euler uses only the derivative at the beginning of the interval. Classical RK4 uses four derivative evaluations to account for curvature along the trajectory:

```math
\begin{aligned}
k_1&=f(t_n,x_n),\\
k_2&=f(t_n+h/2,x_n+hk_1/2),\\
k_3&=f(t_n+h/2,x_n+hk_2/2),\\
k_4&=f(t_n+h,x_n+hk_3),\\
x_{n+1}&=x_n+\frac{h}{6}(k_1+2k_2+2k_3+k_4).
\end{aligned}
```

```mermaid
flowchart TD
    A[Current time and state] --> B[k1: initial derivative]
    B --> C[k2: midpoint using k1]
    C --> D[k3: midpoint using k2]
    D --> E[k4: endpoint using k3]
    B --> F[Weighted average of derivatives]
    C --> F
    D --> F
    E --> F
    F --> G[Next state]
```

For the scalar test equation $\dot x=\lambda x$, let $z=h\lambda$. Substituting the four stages gives

```math
x_{n+1}=R(z)x_n,\qquad R(z)=1+z+\frac{z^2}{2}+\frac{z^3}{6}+\frac{z^4}{24}.
```

This matches the first five terms of the exponential series. More generally, the RK4 order conditions match the Taylor expansion of a sufficiently smooth nonlinear ODE through degree four. Its local error is $O(h^5)$ and global error $O(h^4)$.

For the same scalar decay problem, the measured absolute errors at $t=1$ are:

| Steps | Euler | RK4 |
|---:|---:|---:|
| 10 | 2.796e-2 | 4.265e-6 |
| 20 | 1.376e-2 | 2.452e-7 |
| 40 | 6.823e-3 | 1.470e-8 |
| 80 | 3.397e-3 | 8.996e-10 |

Halving the step size eventually reduces Euler error by about 2 and RK4 error by about 16, until floating-point error becomes significant.

## 8. Numerical stability and stiffness

For the scalar equation $\dot x=\lambda x$ with negative real $\lambda$, the exact solution decays. Euler gives

```math
x_n=(1+h\lambda)^n x_0.
```

To reproduce decay, we require $|1+h\lambda|<1$. For real $\lambda<0$ this becomes

```math
0<h<\frac{2}{|\lambda|}.
```

Consider the stiff system

```math
A=\begin{pmatrix}-1&0\\0&-100\end{pmatrix}.
```

The first component decays on a time scale of 1, the second on a time scale of 0.01. Euler must use $h<0.02$ to keep the fast mode stable, even when the main interest is the slower mode.

| Euler step | Fast-mode multiplier | Behaviour |
|---:|---:|---|
| 0.03 | -2 | Unstable |
| 0.01 | 0 | Stable, but excessively damped |

At $t=0.3$, the first choice yields 1024 for the fast component (initial value 1), whereas the true value is $e^{-30}$. The second gives zero: stable does not necessarily mean accurate.

Implicit Euler instead evaluates the derivative at the next state:

```math
x_{n+1}=x_n+h f(t_{n+1},x_{n+1}).
```

For a linear system this requires solving

```math
(I-hA)x_{n+1}=x_n.
```

For the scalar decay equation its multiplier is $(1-h\lambda)^{-1}$, stable throughout the left half-plane. It is often better suited to stiff problems but incurs a linear or nonlinear solve per step. This is one motivation for later quantum linear system algorithms, subject to conditioning and input/output assumptions.

## 9. Nonlinear dynamics

Consider a scalar dissipative quadratic ODE:

```math
\dot x=-x+x^2=-x(1-x),\qquad x(0)=x_0=0.2.
```

The equilibrium points are 0 and 1. Since $f'(x)=-1+2x$, the former is locally asymptotically stable and the latter unstable. For $0<x_0<1$, the trajectory decreases towards zero.

By separation of variables (on this interval),

```math
\int\frac{dx}{x(1-x)}=-\int dt,\qquad
\log\frac{x}{1-x}=-t+C.
```

Using the initial condition yields

```math
\boxed{x(t)=\frac{x_0}{x_0+(1-x_0)e^t}.}
```

![Nonlinear decay: exact solution versus RK4](results/nonlinear_decay.png)

The fixed-step RK4 experiment and SciPy's adaptive solver are both checked against this analytical solution. These are classical references.

Why can't we simply use the exponential of a constant matrix here? The state evolution is nonlinear in the initial state, so it is not represented by a fixed linear map on the original state space.

A preview of V11: introduce $y_1=x$, $y_2=x^2$, and so on. The chain rule gives

```math
\dot y_k=-k y_k+k y_{k+1},\qquad k\ge1.
```

This is an infinite linear system for the lifted variables. Truncating it introduces an additional approximation error, which will be studied in V11 (Carleman linearisation).

## 10. From a PDE to a matrix ODE: the heat equation

# V02 — Classical Differential Equations

[← V01: Mathematical Foundations](../v01_mathematical_foundations/) | [Project overview](../README.md) | [V03: Hamiltonian Simulation →](../v03_hamiltonian_simulation/)

## 1. Motivation: from operators to dynamical systems

In V01 we established the mathematical language of Hilbert spaces, linear operators and matrix exponentials. We now ask how a mathematical model evolves continuously in time, how to approximate that evolution on a classical computer, and why some of these problems are difficult.

Our eventual quantum algorithms need a well-defined classical problem, a reference solution, an error tolerance and an honest accounting of computational costs. This version supplies those foundations.

```mermaid
flowchart TD
    A[Continuous mathematical model] --> B[ODE: finite-dimensional state]
    A --> C[PDE: spatially distributed state]
    C --> D[Spatial discretisation]
    D --> B
    B --> E{Linear or nonlinear?}
    E -->|Linear constant coefficients| F[Matrix exponential]
    E -->|General dynamics| G[Numerical time integration]
    F --> H[Classical reference solution]
    G --> H
    H --> I[Accuracy, stability and complexity]
    I --> J[Later quantum algorithms]
```

## 2. Differential equations from first principles

A differential equation specifies a relationship between an unknown function and its derivatives. The derivative is the limit of a difference quotient:

```math
\dot x(t)=\lim_{h\to0}\frac{x(t+h)-x(t)}{h}.
```

An ordinary differential equation (ODE) involves derivatives with respect to one independent variable. A first-order initial value problem (IVP) is

```math
\dot x(t)=f(t,x(t)),\qquad x(0)=x_0,\qquad x(t)\in\mathbb R^N.
```

The initial condition selects a trajectory. Integrating both sides gives the equivalent integral equation:

```math
x(t)=x_0+\int_0^t f(s,x(s))\,ds.
```

This formulation is the basis of many numerical methods. The Picard–Lindelöf theorem guarantees a unique local solution when $f$ is continuous in time and locally Lipschitz in the state (uniformly in time on a suitable neighbourhood). A Lipschitz bound is

```math
\|f(t,x)-f(t,y)\|\le L\|x-y\|.
```

Local existence does not imply global existence: some solutions blow up in finite time.

A partial differential equation (PDE) involves partial derivatives with respect to multiple independent variables. For example, heat diffusion depends on both time and position:

```math
\partial_t u(t,s)=D\partial_s^2u(t,s),\qquad D>0.
```

Unlike an ODE, a PDE on a bounded spatial domain generally also needs boundary conditions. A second-order equation can often be converted to a first-order system. For example, the oscillator

```math
\ddot q+\omega^2q=0
```

becomes

```math
x=\begin{pmatrix}q\\\dot q\end{pmatrix},\qquad
\dot x=\begin{pmatrix}0&1\\-\omega^2&0\end{pmatrix}x.
```

## 3. Linear systems and the matrix exponential

A linear homogeneous autonomous system has the form

```math
\dot x=Ax,\qquad x(0)=x_0,
```

where $A$ is a constant matrix. As derived in V01, the solution is

```math
x(t)=e^{tA}x_0,\qquad e^{tA}=\sum_{k=0}^\infty\frac{t^k A^k}{k!}.
```

For an inhomogeneous equation $\dot x=Ax+b(t)$, the variation-of-constants formula gives

```math
x(t)=e^{tA}x_0+\int_0^t e^{(t-s)A}b(s)\,ds.
```

This additional forcing term is relevant to future quantum ODE algorithms and nonzero PDE boundary data.

### Toy example: rotation and damping

Take

```math
J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad J^2=-I.
```

Separate even and odd powers in the exponential series:

```math
e^{tJ}=I\cos t+J\sin t=\begin{pmatrix}\cos t&-\sin t\\\sin t&\cos t\end{pmatrix}.
```

With $x_0=(1,0)^T$, the solution is $(\cos t,\sin t)^T$. Its norm remains one. Now add damping, $B=J-\gamma I$, where $\gamma>0$. Because $J$ and $I$ commute,

```math
x(t)=e^{tB}x_0=e^{-\gamma t}e^{tJ}x_0,\qquad \|x(t)\|=e^{-\gamma t}\|x_0\|.
```

```mermaid
flowchart LR
    A[Initial vector] --> B[Rotation generator J]
    A --> C[Damped generator B]
    B --> D[Constant norm]
    C --> E[Exponentially decreasing norm]
```

The code uses $\gamma=0.5$. At $t=2$, the rotating state has norm 1 and the damped state has norm $e^{-1}\approx0.367879$.

## 4. Operator semigroups and the connection to quantum mechanics

Define $T(t)=e^{tA}$ for $t\ge0$. This family satisfies

```math
T(0)=I,\qquad T(t+s)=T(t)T(s),\qquad \lim_{t\downarrow0}T(t)x=x.
```

The semigroup property says that evolving for time $s$ and then time $t$ is equivalent to evolving for their sum. Its generator is

```math
Ax=\lim_{h\downarrow0}\frac{T(h)x-x}{h}.
```

In finite dimensions every constant matrix generates a strongly continuous semigroup (and its exponential even defines a group for all real times). In infinite dimensions, generators can be unbounded and are defined on an appropriate domain. Not every unbounded operator generates a strongly continuous semigroup.

For example, the Dirichlet Laplacian on $L^2(0,1)$, with domain $H^2(0,1)\cap H_0^1(0,1)$, generates the heat semigroup when multiplied by $D>0$.

For a closed quantum system, $A=-iH$ with $H=H^\dagger$. The resulting evolution is a unitary group:

```math
U(t)=e^{-itH},\qquad U(t)^\dagger U(t)=I.
```

By contrast, the heat semigroup is contractive and does not have a bounded inverse for positive times on $L^2(0,1)$. This is a genuine infinite-dimensional distinction from finite-dimensional matrix evolution.

## 5. Stability and dissipativity

### Stability of an equilibrium

An equilibrium $x_*$ of an autonomous ODE satisfies $f(x_*)=0$. Lyapunov stability means that trajectories starting sufficiently close to $x_*$ stay close for all future times. Asymptotic stability additionally requires convergence to the equilibrium.

For a finite-dimensional linear system $\dot x=Ax$, the zero equilibrium is asymptotically (indeed exponentially) stable exactly when every eigenvalue of $A$ has strictly negative real part:

```math
\max_j\operatorname{Re}\lambda_j(A)<0.
```

Eigenvalues on the imaginary axis require more care: nontrivial Jordan blocks can produce polynomial growth. Also, a stable nonnormal matrix can exhibit transient norm amplification before eventual decay.

### Dissipativity: a stronger instantaneous property

For complex-valued states, differentiate the squared Euclidean norm:

```math
\begin{aligned}
\frac{d}{dt}\|x(t)\|^2
&=\dot x^\dagger x+x^\dagger\dot x\\
&=x^\dagger(A^\dagger+A)x\\
&=2x^\dagger Sx,\qquad S=\frac{A+A^\dagger}{2}.
\end{aligned}
```

If $S\preceq0$, the norm cannot increase. If $S\preceq-\gamma I$ for $\gamma>0$, then integrating the differential inequality yields

```math
\|x(t)\|\le e^{-\gamma t}\|x(0)\|.
```

Stability and dissipativity are not synonymous. For example,

```math
A=\begin{pmatrix}-1&10\\0&-1\end{pmatrix}
```

has both eigenvalues equal to -1, but its Hermitian part has eigenvalues 4 and -6, allowing transient amplification.

### Preparing the LCHS formulation

Any constant matrix can be decomposed into its Hermitian and skew-Hermitian parts. With the sign convention used for later LCHS algorithms, write

```math
\dot x=-Mx,\qquad M=L+iH,
```

where

```math
L=\frac{M+M^\dagger}{2},\qquad H=\frac{M-M^\dagger}{2i}.
```

Both $L$ and $H$ are Hermitian. If $L\succeq0$, the evolution is contractive. The $-iH$ term is the ordinary Hamiltonian generator; the $-L$ term is responsible for norm decay. V10 investigates how to represent such nonunitary dynamics using Hamiltonian simulations.

## 6. Numerical integration: Euler's method

A closed-form solution is not always available, and even a matrix exponential can be expensive in high dimensions. We therefore approximate the trajectory using discrete steps.

Let $t_n=nh$ and let $x_n$ approximate $x(t_n)$. Taylor expansion gives

```math
x(t+h)=x(t)+h f(t,x(t))+O(h^2).
```

Dropping the higher-order terms produces explicit Euler:

```math
\boxed{x_{n+1}=x_n+h f(t_n,x_n).}
```

For sufficiently smooth problems on a fixed time interval, the one-step local error (starting from the exact state) is $O(h^2)$ and the accumulated global error is $O(h)$.

### Toy example

For $\dot x=-2x$, $x(0)=1$, the exact solution is $e^{-2t}$. With $h=0.1$,

```math
x_{n+1}=(1-2h)x_n=0.8x_n.
```

| Time | Euler approximation | Exact |
|---|---:|---:|
| 0.0 | 1 | 1 |
| 0.1 | 0.8 | 0.818731 |
| 0.2 | 0.64 | 0.670320 |
| 0.3 | 0.512 | 0.548812 |
| 1.0 | 0.107374 | 0.135335 |

## 7. Fourth-order Runge–Kutta (RK4)

Euler uses only the derivative at the beginning of the interval. Classical RK4 uses four derivative evaluations to account for curvature along the trajectory:

```math
\begin{aligned}
k_1&=f(t_n,x_n),\\
k_2&=f(t_n+h/2,x_n+hk_1/2),\\
k_3&=f(t_n+h/2,x_n+hk_2/2),\\
k_4&=f(t_n+h,x_n+hk_3),\\
x_{n+1}&=x_n+\frac{h}{6}(k_1+2k_2+2k_3+k_4).
\end{aligned}
```

```mermaid
flowchart TD
    A[Current time and state] --> B[k1: initial derivative]
    B --> C[k2: midpoint using k1]
    C --> D[k3: midpoint using k2]
    D --> E[k4: endpoint using k3]
    B --> F[Weighted average of derivatives]
    C --> F
    D --> F
    E --> F
    F --> G[Next state]
```

For the scalar test equation $\dot x=\lambda x$, let $z=h\lambda$. Substituting the four stages gives

```math
x_{n+1}=R(z)x_n,\qquad R(z)=1+z+\frac{z^2}{2}+\frac{z^3}{6}+\frac{z^4}{24}.
```

This matches the first five terms of the exponential series. More generally, the RK4 order conditions match the Taylor expansion of a sufficiently smooth nonlinear ODE through degree four. Its local error is $O(h^5)$ and global error $O(h^4)$.

For the same scalar decay problem, the measured absolute errors at $t=1$ are:

| Steps | Euler | RK4 |
|---:|---:|---:|
| 10 | 2.796e-2 | 4.265e-6 |
| 20 | 1.376e-2 | 2.452e-7 |
| 40 | 6.823e-3 | 1.470e-8 |
| 80 | 3.397e-3 | 8.996e-10 |

Halving the step size eventually reduces Euler error by about 2 and RK4 error by about 16, until floating-point error becomes significant.

## 8. Numerical stability and stiffness

For the scalar equation $\dot x=\lambda x$ with negative real $\lambda$, the exact solution decays. Euler gives

```math
x_n=(1+h\lambda)^n x_0.
```

To reproduce decay, we require $|1+h\lambda|<1$. For real $\lambda<0$ this becomes

```math
0<h<\frac{2}{|\lambda|}.
```

Consider the stiff system

```math
A=\begin{pmatrix}-1&0\\0&-100\end{pmatrix}.
```

The first component decays on a time scale of 1, the second on a time scale of 0.01. Euler must use $h<0.02$ to keep the fast mode stable, even when the main interest is the slower mode.

| Euler step | Fast-mode multiplier | Behaviour |
|---:|---:|---|
| 0.03 | -2 | Unstable |
| 0.01 | 0 | Stable, but excessively damped |

At $t=0.3$, the first choice yields 1024 for the fast component (initial value 1), whereas the true value is $e^{-30}$. The second gives zero: stable does not necessarily mean accurate.

Implicit Euler instead evaluates the derivative at the next state:

```math
x_{n+1}=x_n+h f(t_{n+1},x_{n+1}).
```

For a linear system this requires solving

```math
(I-hA)x_{n+1}=x_n.
```

For the scalar decay equation its multiplier is $(1-h\lambda)^{-1}$, stable throughout the left half-plane. It is often better suited to stiff problems but incurs a linear or nonlinear solve per step. This is one motivation for later quantum linear system algorithms, subject to conditioning and input/output assumptions.

## 9. Nonlinear dynamics

Consider a scalar dissipative quadratic ODE:

```math
\dot x=-x+x^2=-x(1-x),\qquad x(0)=x_0=0.2.
```

The equilibrium points are 0 and 1. Since $f'(x)=-1+2x$, the former is locally asymptotically stable and the latter unstable. For $0<x_0<1$, the trajectory decreases towards zero.

By separation of variables (on this interval),

```math
\int\frac{dx}{x(1-x)}=-\int dt,\qquad
\log\frac{x}{1-x}=-t+C.
```

Using the initial condition yields

```math
\boxed{x(t)=\frac{x_0}{x_0+(1-x_0)e^t}.}
```

![Nonlinear decay: exact solution versus RK4](results/nonlinear_decay.png)

The fixed-step RK4 experiment and SciPy's adaptive solver are both checked against this analytical solution. These are classical references.

Why can't we simply use the exponential of a constant matrix here? The state evolution is nonlinear in the initial state, so it is not represented by a fixed linear map on the original state space.

A preview of V11: introduce $y_1=x$, $y_2=x^2$, and so on. The chain rule gives

```math
\dot y_k=-k y_k+k y_{k+1},\qquad k\ge1.
```

This is an infinite linear system for the lifted variables. Truncating it introduces an additional approximation error, which will be studied in V11 (Carleman linearisation).

## 10. From a PDE to a matrix ODE: the heat equation

Consider heat diffusion on the interval $[0,1]$:

```math
\partial_t u(t,s)=D\partial_s^2u(t,s),\qquad D>0.
```

Here $u(t,s)$ is the temperature at position $s$ and time $t$, and
$D$ is the thermal diffusivity. The initial condition specifies the
starting temperature profile; boundary conditions specify the behaviour
at the two ends of the rod for subsequent times.

```mermaid
flowchart LR
    L[Left boundary: s = 0] --- M[Heat-conducting rod] --- R[Right boundary: s = 1]
```

### 10.1. Types of boundary conditions

**Dirichlet:** prescribe the temperature at the boundaries:

```math
u(t,0)=a,\qquad u(t,1)=b.
```

For $a=b=0$, both ends are maintained at zero temperature. Heat
can escape and the rod eventually cools to zero.

**Neumann:** prescribe the spatial derivative (equivalently, the flux
up to a sign and a physical coefficient):

```math
\partial_s u(t,0)=a,\qquad \partial_s u(t,1)=b.
```

When $a=b=0$, the ends are insulated. To see why the total heat
is conserved, integrate the PDE over the rod:

```math
\frac{d}{dt}\int_0^1u(t,s)\,ds
=D\left[\partial_su(t,1)-\partial_su(t,0)\right]=0.
```

**Robin:** prescribe a linear combination of temperature and outward
normal derivative. A cooling boundary can be modelled as

```math
-D\partial_nu=h_c(u-u_{\mathrm{env}}),\qquad h_c\gt0.
```

Here $h_c$ is a boundary exchange coefficient in the scaled model,
$u_{\mathrm{env}}$ is the environmental temperature, and the outward
normal derivative is $-\partial_s$ at the left endpoint and
$\partial_s$ at the right endpoint. Heat flows out when the rod is
warmer than the environment.

**Periodic:** identify the two endpoints, as if the rod formed a ring:

```math
u(t,0)=u(t,1),\qquad \partial_su(t,0)=\partial_su(t,1).
```

The net flux through the endpoints vanishes, so the spatial mean
is conserved.

| Condition | Prescribed quantity | Physical interpretation |
|---|---|---|
| Dirichlet | Function value | Fixed temperature |
| Neumann | Normal derivative | Specified heat flux |
| Robin | Value and derivative combination | Heat exchange with environment |
| Periodic | Matching values and derivatives | Connected endpoints |

![Comparison of four boundary conditions](diagrams/boundary_conditions.svg)

The graphs show exact illustrative solutions for $D=1$ at four times,
using different initial profiles compatible with their respective
boundary conditions:

```math
\begin{aligned}
u_D(t,s)&=e^{-\pi^2t}\sin(\pi s),\\
u_N(t,s)&=0.6+0.4e^{-\pi^2t}\cos(\pi s),\\
u_R(t,s)&=e^{-\pi^2t/4}\cos\left(\frac{\pi}{2}(s-\frac12)\right),\\
u_P(t,s)&=0.6+0.35e^{-4\pi^2t}\sin(2\pi s).
\end{aligned}
```

The Robin example uses $u_{\mathrm{env}}=0$ and $h_c=\pi/2$.
The Neumann and periodic examples approach the constant temperature
0.6, whereas the homogeneous Dirichlet and cooling Robin examples
approach zero. These are illustrative cases, not a comparison under
identical initial data.

### 10.2. Analytical solution by separation of variables

We now solve the original heat equation with homogeneous Dirichlet
boundary conditions and a sinusoidal initial profile:

```math
u(t,0)=u(t,1)=0,\qquad u(0,s)=\sin(\pi s).
```

**Step 1 — Separate time and space.** Seek a nonzero product solution:

```math
u(t,s)=T(t)X(s).
```

Substituting into the PDE gives

```math
T'(t)X(s)=DT(t)X''(s).
```

Where the factors are nonzero, divide by $DT(t)X(s)$:

```math
\frac{T'(t)}{DT(t)}=\frac{X''(s)}{X(s)}=-\lambda.
```

The left side depends only on time and the right side only on space;
therefore they must equal a constant. The separated equations (which
also hold at zeros by continuity) are

```math
\boxed{T'=-D\lambda T,\qquad X''+\lambda X=0.}
```

```mermaid
flowchart TD
    A[Heat equation] --> B[Product ansatz: u = T X]
    B --> C[Temporal ODE]
    B --> E[Spatial eigenvalue problem]
    E --> F[Dirichlet boundary conditions]
    F --> G[Sine eigenfunctions and eigenvalues]
    G --> C
    C --> H[Exponentially decaying modes]
    H --> I[Match initial profile]
    I --> J[Exact solution]
```

**Step 2 — Solve the spatial eigenvalue problem.** The boundary
conditions imply $X(0)=X(1)=0$. Multiplying $-X''=\lambda X$
by the complex conjugate of $X$ and integrating by parts gives

```math
\lambda\int_0^1|X(s)|^2\,ds=\int_0^1|X'(s)|^2\,ds.
```

For a nonzero eigenfunction the right-hand side is positive (a constant
function satisfying both zero boundary conditions must vanish), hence
$\lambda\gt0$. The general solution is

```math
X(s)=a\cos(\sqrt{\lambda}s)+b\sin(\sqrt{\lambda}s).
```

From $X(0)=0$ we obtain $a=0$. From $X(1)=0$ we obtain

```math
b\sin(\sqrt{\lambda})=0.
```

For a nontrivial solution, $b\ne0$, so $\sqrt{\lambda}=n\pi$,
where $n=1,2,\ldots$. Thus

```math
\boxed{\lambda_n=n^2\pi^2,\qquad X_n(s)=\sin(n\pi s).}
```

![First three Dirichlet eigenfunctions](diagrams/dirichlet_eigenmodes.svg)

**Step 3 — Solve the temporal ODE.** For each spatial mode,

```math
T_n'=-Dn^2\pi^2T_n,\qquad T_n(t)=c_ne^{-Dn^2\pi^2t}.
```

By linearity and completeness of the Fourier sine basis in $L^2(0,1)$,
we can construct the heat evolution of an initial profile $g$ as

```math
u(t,s)=\sum_{n=1}^{\infty}c_ne^{-Dn^2\pi^2t}\sin(n\pi s),
\qquad c_n=2\int_0^1 g(s)\sin(n\pi s)\,ds.
```

This series gives the heat semigroup solution for square-integrable
initial data, with the initial condition understood in $L^2$ in general.

**Step 4 — Apply the initial condition.** Since $g(s)=\sin(\pi s)$,
orthogonality gives $c_1=1$ and $c_n=0$ for $n\ge2$. Therefore

```math
\boxed{u(t,s)=e^{-D\pi^2t}\sin(\pi s).}
```

![Exact heat equation solution at different times](diagrams/heat_exact_solution.svg)

The spatial shape remains unchanged because the initial profile is a
single eigenfunction. Only its amplitude decays. Higher-frequency
modes decay more rapidly, with decay rates proportional to $n^2$.

**Verification.** Direct differentiation gives

```math
\partial_tu=-D\pi^2u,\qquad \partial_s^2u=-\pi^2u.
```

Hence $\partial_tu=D\partial_s^2u$, and the solution satisfies both
boundary conditions and the initial condition. Uniqueness also follows
from the energy identity: the difference $w$ of two sufficiently regular
solutions with the same data has zero initial and boundary values, and

```math
\frac{d}{dt}\|w(t)\|_{L^2}^2=-2D\|\partial_s w(t)\|_{L^2}^2\leq0.
```

Since its initial squared norm is zero, $w=0$.

### 10.3. Connection to spectral theory and operator semigroups

Define the Dirichlet Laplacian multiplied by $D$ on $L^2(0,1)$:

```math
A=D\frac{d^2}{ds^2},\qquad
\mathcal D(A)=H^2(0,1)\cap H_0^1(0,1).
```

The PDE becomes an abstract differential equation

```math
\dot u=Au,\qquad u(0)=u_0.
```

The eigenfunctions above satisfy

```math
AX_n=-Dn^2\pi^2 X_n.
```

Note the sign: $\lambda_n$ is an eigenvalue of $-d^2/ds^2$,
whereas $-D\lambda_n$ is an eigenvalue of $A$.
The operator $A$ generates the strongly continuous contractive heat
semigroup $e^{tA}$. Applying it to an eigenfunction gives

```math
e^{tA}X_n=e^{-Dn^2\pi^2t}X_n.
```

Since $u_0=X_1$, the solution follows immediately:

```math
u(t)=e^{tA}u_0=e^{-D\pi^2t}\sin(\pi s).
```

| Heat equation | Closed quantum system |
|---|---|
| Generator $A$ (negative self-adjoint here) | Generator $-iH$ with self-adjoint $H$ |
| Contractive semigroup | Unitary group |
| Exponential decay of eigenmodes | Phase rotation of eigenmodes |
| No bounded inverse at positive time | Reversible evolution |

The heat semigroup's inverse would multiply the nth eigenmode by
$e^{Dn^2\pi^2t}$, which is unbounded as $n$ increases for any $t\gt0$.
This is why reversing diffusion is ill-posed on $L^2(0,1)$.

The heat equation therefore illustrates the fundamental difference
between dissipative classical evolution and unitary quantum evolution.
Later, LCHS will provide a way to represent suitable nonunitary dynamics
using combinations of unitary Hamiltonian evolutions.

We now discretise the spatial differential operator to obtain a
finite-dimensional matrix problem suitable for numerical and eventually
quantum algorithms.

### 10.4. Spatial discretisation by finite differences

Use $N$ interior points and spatial step $h=1/(N+1)$, with $s_j=jh$. Taylor expansion about $s_j$ gives

```math
\begin{aligned}
u(t,s_j+h)&=u_j+h u'_j+\frac{h^2}{2}u''_j+\frac{h^3}{6}u'''_j+O(h^4),\\
u(t,s_j-h)&=u_j-h u'_j+\frac{h^2}{2}u''_j-\frac{h^3}{6}u'''_j+O(h^4).
\end{aligned}
```

Adding and rearranging gives the second-order central difference:

```math
\partial_s^2u(t,s_j)=\frac{u_{j-1}-2u_j+u_{j+1}}{h^2}+O(h^2).
```

Use the stencil at every interior grid point. Let $y_j(t)$ be the resulting semidiscrete approximation. With the boundary values set to zero,

```math
\dot y=Ay,\qquad A=\frac{D}{h^2}\begin{pmatrix}
-2&1&0&\cdots&0\\
1&-2&1&\ddots&\vdots\\
0&1&-2&\ddots&0\\
\vdots&\ddots&\ddots&\ddots&1\\
0&\cdots&0&1&-2
\end{pmatrix}.
```

```mermaid
flowchart LR
    B0[Boundary: 0] --- P1[Interior: y1]
    P1 --- P2[Interior: y2]
    P2 --- P3[Interior: y3]
    P3 --- B1[Boundary: 0]
```

For $N=3$ and $D=1$, $h=1/4$ and

```math
A=16\begin{pmatrix}-2&1&0\\1&-2&1\\0&1&-2\end{pmatrix}.
```

The PDE has become a finite-dimensional linear ODE. This is the method of lines: discretise space first, then solve the time-dependent system.

### 10.5. Spectral and computational properties

The matrix is real symmetric, tridiagonal and negative definite. To see the last property, let $v_0=v_{N+1}=0$. Then

```math
v^TA v=-\frac{D}{h^2}\sum_{j=0}^N(v_{j+1}-v_j)^2<0
```

for every nonzero real interior vector $v$. Its eigenvalues are

```math
\lambda_k=-\frac{4D}{h^2}\sin^2\left(\frac{k\pi}{2(N+1)}\right),\qquad k=1,\ldots,N.
```

The eigenvectors are discrete sine modes. The operator norm grows as $O(D/h^2)$ as the grid is refined, so explicit time stepping becomes stiff. Euler requires a time step smaller than $2/|\lambda_N|$, approximately $h^2/(2D)$ for large $N$.

In our experiment we use the matrix exponential $e^{tA}$ rather than time stepping, isolating spatial discretisation error (up to floating-point error).

![Heat equation: evolution on a finite-difference grid](results/heat_equation.png)

For $D=1$ and $t=0.1$, compare the discrete solution with the exact continuous solution sampled at the interior grid points:

| Interior points | Spatial step | Maximum absolute error |
|---:|---:|---:|
| 7 | 1/8 | 4.733e-3 |
| 15 | 1/16 | 1.182e-3 |
| 31 | 1/32 | 2.955e-4 |

The error reduces by roughly a factor of four when the spatial step is halved, consistent with second-order spatial convergence for this smooth problem.

The tridiagonal structure will be particularly useful in V06 and V13: each row contains at most three nonzero entries, whose positions and values can be computed without storing the full dense matrix. Efficient reversible oracle construction will still need to be demonstrated.

## 11. Error analysis and computational complexity

A useful solver separates modelling, spatial discretisation, time integration and floating-point errors. For a stable and sufficiently regular discretisation with spatial order $p$ and temporal order $q$, an error estimate may take the form

```math
\|u_{\mathrm{grid}}(T)-y_{\mathrm{computed}}(T)\|\le C_s h_s^p+C_t h_t^q+E_{\mathrm{roundoff}}.
```

The constants can depend on time, regularity, operator norms and stability; they are not automatically uniform under grid refinement.

Let $N$ denote the number of unknowns, $K$ the number of time steps and $s$ the maximum number of nonzero entries per matrix row.

| Method or operation | Representative classical cost |
|---|---|
| Dense matrix-vector product | $O(N^2)$ |
| Sparse matrix-vector product | $O(sN)$ |
| Euler integration, sparse linear system | $O(KsN)$ |
| RK4 integration, sparse linear system | $O(KsN)$ with four derivative evaluations per step |
| Standard dense matrix exponential | Typically $O(N^3)$ arithmetic and $O(N^2)$ storage |
| Sparse tridiagonal implicit Euler solve | $O(N)$ per step with an appropriate direct solver |

The teaching implementation uses dense matrices, even for the heat equation. These sparse costs describe alternative algorithms, not measured performance of our code. Classical Krylov methods, sparse exponentiation actions and FFT-based solvers can be much more efficient than full matrix exponentiation.

For an explicit heat solver in one spatial dimension, $s=3$ and stable step sizes scale as $O(h_s^2)$. Choosing a step proportional to $h_s^2$ for a fixed final time yields $K=O(N^2)$, hence $O(N^3)$ arithmetic for that particular sparse Euler scheme. This is not a lower bound for all classical heat solvers.

A future quantum algorithm must account for operator access, initial state preparation, normalisation, precision, success probability and measurement costs. Encoding $N$ amplitudes in $\lceil\log_2N\rceil$ qubits does not, by itself, establish speedup. Comparison must use matched accuracy and matched output tasks (full solution versus selected observables).

## 12. Python implementation and experiments

Files:

```text
v02_classical_differential_equations/
├── README.md
├── main.py
├── test_differential_equations.py
└── results/
    ├── nonlinear_decay.png
    └── heat_equation.png
```

Use the shared virtual environment at the repository root. From that root:

```bash
source .venv/bin/activate
pip install -r requirements.txt
cd v02_classical_differential_equations
python main.py
python -m pytest test_differential_equations.py -v
```

The implementation uses NumPy for state and operator representation, `scipy.linalg.expm` for matrix exponentiation, `scipy.integrate.solve_ivp` for an adaptive classical reference solver and Matplotlib for figures. Euler and RK4 are implemented directly in `integrate`, not delegated to SciPy.

Key interfaces:

| Function | Mathematical meaning |
|---|---|
| `linear_solution(A, x0, t)` | Matrix exponential applied to initial state |
| `integrate(f, x0, t_end, steps, method)` | Explicit fixed-step Euler or RK4 |
| `dissipative_part(A)` | Hermitian part of the generator |
| `nonlinear_exact(t, x0)` | Analytical solution of the quadratic ODE |
| `heat_matrix(n, ...)` | Finite-difference Laplacian matrix |
| `heat_exact(x, t, ...)` | Continuous sinusoidal heat solution |

The tests verify linear solutions, semigroup composition, norm preservation and decay, first- and fourth-order temporal convergence, nonlinear solution accuracy, Euler instability, the heat matrix and its discrete eigenmode, second-order spatial convergence and invalid method handling.

This version was executed and all 13 tests passed. It is a small classical teaching prototype, not a quantum solver or a production numerical library.

## 13. Summary and transition to V03

We now have two important types of evolution:

```math
\underbrace{\dot x=Ax}_{\text{classical linear dynamics}},\qquad
\underbrace{\dot\psi=-iH\psi}_{\text{closed quantum dynamics}}.
```

For the classical case, the matrix exponential may change the norm. For a Hermitian Hamiltonian, the quantum exponential preserves it. We have also seen how discretising a PDE produces a sparse matrix, and how nonlinear lifting can produce a higher-dimensional linear operator.

```mermaid
flowchart TD
    A[V01: Hilbert spaces and operators] --> B[V02: Classical differential equations]
    B --> C[V03: Hamiltonian simulation]
    C --> D[V04: Trotter-Suzuki]
    D --> E[Later: LCU, block-encoding and LCHS]
    B --> F[Later: Carleman and Koopman lifting]
    E --> G[Quantum differential equation algorithms]
    F --> G
```

**Next question:** Given a Hermitian Hamiltonian $H$ and a time $t$, how can a quantum circuit implement $e^{-itH}$ without constructing its full exponentially large matrix?

[V03 — Hamiltonian Simulation](../v03_hamiltonian_simulation/)

## References

- J. C. Butcher, *Numerical Methods for Ordinary Differential Equations*.
- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*.
- K.-J. Engel and R. Nagel, *One-Parameter Semigroups for Linear Evolution Equations*.
- Lin Lin, [Lecture Notes on Quantum Algorithms for Scientific Computation](https://arxiv.org/abs/2201.08309).
- D. An, J.-P. Liu and L. Lin, [Linear Combination of Hamiltonian Simulation for Nonunitary Dynamics](https://arxiv.org/abs/2303.01029).


Consider heat diffusion on the interval $[0,1]$:

```math
\partial_tu(t,s)=D\partial_s^2u(t,s),\qquad D>0.
```

Impose homogeneous Dirichlet boundary conditions and a sinusoidal initial profile:

```math
u(t,0)=u(t,1)=0,\qquad u(0,s)=\sin(\pi s).
```

The exact continuous solution is

```math
u(t,s)=e^{-D\pi^2t}\sin(\pi s).
```

### Spatial discretisation by finite differences

Use $N$ interior points and spatial step $h=1/(N+1)$, with $s_j=jh$. Taylor expansion about $s_j$ gives

```math
\begin{aligned}
u(t,s_j+h)&=u_j+h u'_j+\frac{h^2}{2}u''_j+\frac{h^3}{6}u'''_j+O(h^4),\\
u(t,s_j-h)&=u_j-h u'_j+\frac{h^2}{2}u''_j-\frac{h^3}{6}u'''_j+O(h^4).
\end{aligned}
```

Adding and rearranging gives the second-order central difference:

```math
\partial_s^2u(t,s_j)=\frac{u_{j-1}-2u_j+u_{j+1}}{h^2}+O(h^2).
```

Use the stencil at every interior grid point. Let $y_j(t)$ be the resulting semidiscrete approximation. With the boundary values set to zero,

```math
\dot y=Ay,\qquad A=\frac{D}{h^2}\begin{pmatrix}
-2&1&0&\cdots&0\\
1&-2&1&\ddots&\vdots\\
0&1&-2&\ddots&0\\
\vdots&\ddots&\ddots&\ddots&1\\
0&\cdots&0&1&-2
\end{pmatrix}.
```

```mermaid
flowchart LR
    B0[Boundary: 0] --- P1[Interior: y1]
    P1 --- P2[Interior: y2]
    P2 --- P3[Interior: y3]
    P3 --- B1[Boundary: 0]
```

For $N=3$ and $D=1$, $h=1/4$ and

```math
A=16\begin{pmatrix}-2&1&0\\1&-2&1\\0&1&-2\end{pmatrix}.
```

The PDE has become a finite-dimensional linear ODE. This is the method of lines: discretise space first, then solve the time-dependent system.

### Spectral and computational properties

The matrix is real symmetric, tridiagonal and negative definite. To see the last property, let $v_0=v_{N+1}=0$. Then

```math
v^TA v=-\frac{D}{h^2}\sum_{j=0}^N(v_{j+1}-v_j)^2<0
```

for every nonzero real interior vector $v$. Its eigenvalues are

```math
\lambda_k=-\frac{4D}{h^2}\sin^2\left(\frac{k\pi}{2(N+1)}\right),\qquad k=1,\ldots,N.
```

The eigenvectors are discrete sine modes. The operator norm grows as $O(D/h^2)$ as the grid is refined, so explicit time stepping becomes stiff. Euler requires a time step smaller than $2/|\lambda_N|$, approximately $h^2/(2D)$ for large $N$.

In our experiment we use the matrix exponential $e^{tA}$ rather than time stepping, isolating spatial discretisation error (up to floating-point error).

![Heat equation: evolution on a finite-difference grid](results/heat_equation.png)

For $D=1$ and $t=0.1$, compare the discrete solution with the exact continuous solution sampled at the interior grid points:

| Interior points | Spatial step | Maximum absolute error |
|---:|---:|---:|
| 7 | 1/8 | 4.733e-3 |
| 15 | 1/16 | 1.182e-3 |
| 31 | 1/32 | 2.955e-4 |

The error reduces by roughly a factor of four when the spatial step is halved, consistent with second-order spatial convergence for this smooth problem.

The tridiagonal structure will be particularly useful in V06 and V13: each row contains at most three nonzero entries, whose positions and values can be computed without storing the full dense matrix. Efficient reversible oracle construction will still need to be demonstrated.

## 11. Error analysis and computational complexity

A useful solver separates modelling, spatial discretisation, time integration and floating-point errors. For a stable and sufficiently regular discretisation with spatial order $p$ and temporal order $q$, an error estimate may take the form

```math
\|u_{\mathrm{grid}}(T)-y_{\mathrm{computed}}(T)\|\le C_s h_s^p+C_t h_t^q+E_{\mathrm{roundoff}}.
```

The constants can depend on time, regularity, operator norms and stability; they are not automatically uniform under grid refinement.

Let $N$ denote the number of unknowns, $K$ the number of time steps and $s$ the maximum number of nonzero entries per matrix row.

| Method or operation | Representative classical cost |
|---|---|
| Dense matrix-vector product | $O(N^2)$ |
| Sparse matrix-vector product | $O(sN)$ |
| Euler integration, sparse linear system | $O(KsN)$ |
| RK4 integration, sparse linear system | $O(KsN)$ with four derivative evaluations per step |
| Standard dense matrix exponential | Typically $O(N^3)$ arithmetic and $O(N^2)$ storage |
| Sparse tridiagonal implicit Euler solve | $O(N)$ per step with an appropriate direct solver |

The teaching implementation uses dense matrices, even for the heat equation. These sparse costs describe alternative algorithms, not measured performance of our code. Classical Krylov methods, sparse exponentiation actions and FFT-based solvers can be much more efficient than full matrix exponentiation.

For an explicit heat solver in one spatial dimension, $s=3$ and stable step sizes scale as $O(h_s^2)$. Choosing a step proportional to $h_s^2$ for a fixed final time yields $K=O(N^2)$, hence $O(N^3)$ arithmetic for that particular sparse Euler scheme. This is not a lower bound for all classical heat solvers.

A future quantum algorithm must account for operator access, initial state preparation, normalisation, precision, success probability and measurement costs. Encoding $N$ amplitudes in $\lceil\log_2N\rceil$ qubits does not, by itself, establish speedup. Comparison must use matched accuracy and matched output tasks (full solution versus selected observables).

## 12. Python implementation and experiments

Files:

```text
v02_classical_differential_equations/
├── README.md
├── main.py
├── test_differential_equations.py
└── results/
    ├── nonlinear_decay.png
    └── heat_equation.png
```

Use the shared virtual environment at the repository root. From that root:

```bash
source .venv/bin/activate
pip install -r requirements.txt
cd v02_classical_differential_equations
python main.py
python -m pytest test_differential_equations.py -v
```

The implementation uses NumPy for state and operator representation, `scipy.linalg.expm` for matrix exponentiation, `scipy.integrate.solve_ivp` for an adaptive classical reference solver and Matplotlib for figures. Euler and RK4 are implemented directly in `integrate`, not delegated to SciPy.

Key interfaces:

| Function | Mathematical meaning |
|---|---|
| `linear_solution(A, x0, t)` | Matrix exponential applied to initial state |
| `integrate(f, x0, t_end, steps, method)` | Explicit fixed-step Euler or RK4 |
| `dissipative_part(A)` | Hermitian part of the generator |
| `nonlinear_exact(t, x0)` | Analytical solution of the quadratic ODE |
| `heat_matrix(n, ...)` | Finite-difference Laplacian matrix |
| `heat_exact(x, t, ...)` | Continuous sinusoidal heat solution |

The tests verify linear solutions, semigroup composition, norm preservation and decay, first- and fourth-order temporal convergence, nonlinear solution accuracy, Euler instability, the heat matrix and its discrete eigenmode, second-order spatial convergence and invalid method handling.

This version was executed and all 13 tests passed. It is a small classical teaching prototype, not a quantum solver or a production numerical library.

## 13. Summary and transition to V03

We now have two important types of evolution:

```math
\underbrace{\dot x=Ax}_{\text{classical linear dynamics}},\qquad
\underbrace{\dot\psi=-iH\psi}_{\text{closed quantum dynamics}}.
```

For the classical case, the matrix exponential may change the norm. For a Hermitian Hamiltonian, the quantum exponential preserves it. We have also seen how discretising a PDE produces a sparse matrix, and how nonlinear lifting can produce a higher-dimensional linear operator.

```mermaid
flowchart TD
    A[V01: Hilbert spaces and operators] --> B[V02: Classical differential equations]
    B --> C[V03: Hamiltonian simulation]
    C --> D[V04: Trotter-Suzuki]
    D --> E[Later: LCU, block-encoding and LCHS]
    B --> F[Later: Carleman and Koopman lifting]
    E --> G[Quantum differential equation algorithms]
    F --> G
```

**Next question:** Given a Hermitian Hamiltonian $H$ and a time $t$, how can a quantum circuit implement $e^{-itH}$ without constructing its full exponentially large matrix?

[V03 — Hamiltonian Simulation](../v03_hamiltonian_simulation/)

## References

- J. C. Butcher, *Numerical Methods for Ordinary Differential Equations*.
- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*.
- K.-J. Engel and R. Nagel, *One-Parameter Semigroups for Linear Evolution Equations*.
- Lin Lin, [Lecture Notes on Quantum Algorithms for Scientific Computation](https://arxiv.org/abs/2201.08309).
- D. An, J.-P. Liu and L. Lin, [Linear Combination of Hamiltonian Simulation for Nonunitary Dynamics](https://arxiv.org/abs/2303.01029).
