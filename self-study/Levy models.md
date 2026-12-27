# Lévy Processes and Financial Pricing — Study Notes

## Table of Contents

1. [Characteristic Function of a Lévy Process](#1-characteristic-function-of-a-lévy-process)
2. [Characteristic Exponent and Lévy–Khintchine Formula](#2-characteristic-exponent-and-lévykhintchine-formula)
3. [Examples: Jump Diffusion and the Kou Model](#3-examples-jump-diffusion-and-the-kou-model)
4. [Financial Market Model and the EMM Condition](#4-financial-market-model-and-the-emm-condition)
5. [Foundations: Martingales, Measures, EMM, FTAP](#5-foundations-martingales-measures-emm-ftap)
6. [Pricing European Options](#6-pricing-european-options)
7. [Black–Scholes (Brownian Motion) vs. Lévy Processes](#7-blackscholes-brownian-motion-vs-lévy-processes)
8. [Quick Revision Questions](#8-quick-revision-questions)
9. [Notation Summary](#9-notation-summary)

---

## 1. Characteristic Function of a Lévy Process

### Definition

For a stochastic process $(X_t)_{t\ge 0}$ and a fixed time $t$, the **characteristic function** of $X_t$ is

$$
\Phi_t(\xi) \equiv \mathbb{E}\!\left[e^{i\xi X_t}\right], \qquad \xi\in\mathbb{R}.
$$

Basic properties:

$$
\Phi_t(0)=1, \qquad |\Phi_t(\xi)|\le 1.
$$

### Integrability and Fourier inversion

Assume the characteristic function is absolutely integrable:

$$
\Phi_t \in L^1(\mathbb{R}), \qquad \text{i.e.} \qquad \int_{\mathbb{R}} |\Phi_t(\xi)|\,d\xi < \infty.
$$

Then the law $P_t$ of $X_t$ has a **continuous bounded probability density** $p_t(x)$ with respect to Lebesgue measure, and

$$
\Phi_t(\xi) = \int_{\mathbb{R}} e^{i\xi x} p_t(x)\,dx,
$$

$$
p_t(x) = \frac{1}{2\pi}\int_{\mathbb{R}} e^{-i\xi x}\Phi_t(\xi)\,d\xi.
$$

The second formula is the **Fourier inversion formula**.

### Key point

If the characteristic function of $X_t$ is absolutely integrable, the distribution of $X_t$ has a continuous bounded density that can be recovered from $\Phi_t$ by Fourier inversion.

The Lévy-process structure is not needed for these formulas at a single fixed time $t$. It becomes important when studying the evolution of $\Phi_t$ in $t$, which leads to the characteristic exponent and the Lévy–Khintchine representation.

---

## 2. Characteristic Exponent and Lévy–Khintchine Formula

### 2.1 Characteristic exponent

For a Lévy process $(X_t)_{t\ge 0}$, independent and stationary increments imply

$$
\Phi_{t+s}(\xi) = \Phi_t(\xi)\Phi_s(\xi), \qquad \Phi_0(\xi)=1.
$$

Together with continuity in $t$, this gives

$$
\Phi_t(\xi) = e^{-t\psi(\xi)}, \qquad \xi\in\mathbb{R},
$$

for a continuous function $\psi:\mathbb{R}\to\mathbb{C}$ with $\psi(0)=0$.

The function $\psi$ is called the **characteristic exponent** of $X$. Equivalently,

$$
\log \Phi_t(\xi) = -t\psi(\xi).
$$

The minus sign is conventional: $\psi$ is the "negative" logarithm of the characteristic function.

### 2.2 Lévy–Khintchine formula

The characteristic exponent has the representation

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\mu\xi
+
\int_{\mathbb{R}\setminus\{0\}}
\left(
1-e^{i\xi x}
+i\xi x\,\mathbf{1}_{\{|x|\le 1\}}
\right)\Pi(dx),
$$

where:

- $\sigma^2 \ge 0$ is the variance parameter of the Gaussian/Brownian component;
- $\mu \in \mathbb{R}$ is a drift parameter;
- $\Pi(dx)$, also written $F(dx)$, is the **Lévy measure**, satisfying

$$
\int_{\mathbb{R}\setminus\{0\}}
\min\{1,x^2\}\,\Pi(dx) < \infty.
$$

### 2.3 Meaning of the terms

| Term | Meaning |
|---|---|
| $\dfrac{\sigma^2}{2}\xi^2$ | Gaussian part; produces the Brownian factor $e^{-t\sigma^2\xi^2/2}$ |
| $-i\mu\xi$ | Deterministic drift; produces the factor $e^{it\mu\xi}$ in $\Phi_t$ |
| Integral term | Jump part; $\Pi(dx)$ is the intensity of jumps of size $dx$ |
| $i\xi x\,\mathbf{1}_{\{|x|\le1\}}$ | Compensation term removing divergence caused by infinitely many small jumps |

**Compensation convention.** Changing the cutoff $|x|\le1$ changes the drift parameter $\mu$. The compensation term is a convention, not a physical feature.

### 2.4 Summary

Every Lévy process is, in law, determined by three ingredients:

1. Gaussian variance $\sigma^2$;
2. drift $\mu$;
3. Lévy measure $\Pi$ of jump sizes.

The characteristic function at time $t$ is

$$
\Phi_t(\xi)
=
\exp\!\left[
-t\left(
\frac{\sigma^2}{2}\xi^2 - i\mu\xi
+\int_{\mathbb{R}\setminus\{0\}}
\left(1-e^{i\xi x}+i\xi x\mathbf{1}_{\{|x|\le1\}}\right)\Pi(dx)
\right)
\right].
$$

This specifies how $\Phi_t$ evolves in $t$ and characterizes all possible Lévy processes.

---

## 3. Examples: Jump Diffusion and the Kou Model

### 3.1 Finite activity: $F(\mathbb{R})<\infty$

When the Lévy measure has finite total mass, $\Pi(\mathbb{R})<\infty$, the process has only finitely many jumps on every finite time interval. The jump part is a **compound Poisson process**.

### 3.2 Jump diffusion

The process is

$$
X_t = \gamma_0 t + \sigma W_t + \sum_{i=1}^{N_t} Y_i,
$$

where:

- $W_t$ is Brownian motion;
- $N_t$ is a Poisson process of intensity $\lambda$;
- $Y_i$ are i.i.d. jump sizes, independent of $W$ and $N$;
- $\gamma_0$ is the drift.

Its characteristic exponent is

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2 - i\gamma_0\xi
+\lambda\left(1-\mathbb{E}[e^{i\xi Y}]\right),
$$

and

$$
\Phi_t(\xi)
=
e^{-t\psi(\xi)}
=
\exp\!\left[
t\left(
i\gamma_0\xi-\frac{\sigma^2}{2}\xi^2
+\lambda(\mathbb{E}[e^{i\xi Y}]-1)
\right)
\right].
$$

Here the Lévy measure is $\Pi(dx)=\lambda\,P_Y(dx)$, so $\Pi(\mathbb{R})=\lambda<\infty$.

### 3.3 Kou model

In the Kou model, the jump sizes $Y_i$ have an asymmetric double-exponential density:

$$
p_Y(x)
=
(1-p)\Lambda_- e^{\Lambda_- x}\mathbf{1}_{\{x<0\}}
+
p\Lambda_+ e^{-\Lambda_+ x}\mathbf{1}_{\{x>0\}}.
$$

Parameters:

- negative jumps have exponential tail with rate $\Lambda_- > 0$;
- positive jumps have exponential tail with rate $\Lambda_+ > 0$;
- $0<p<1$ is the probability that a jump is positive.

**Remark on the parameter condition.** The usual Kou/risk-neutral condition is $\Lambda_+>1$, needed for $\mathbb{E}[e^Y]<\infty$. For the characteristic function alone, $\Lambda_+>0$ is enough.

Define the positive and negative jump intensities

$$
c_- = (1-p)\lambda, \qquad c_+ = p\lambda,
$$

so $c_-+c_+=\lambda$. The Lévy measure has density

$$
\Pi(dx)
=
c_-\Lambda_- e^{\Lambda_- x}\mathbf{1}_{\{x<0\}}\,dx
+
c_+\Lambda_+ e^{-\Lambda_+ x}\mathbf{1}_{\{x>0\}}\,dx.
$$

Substituting into

$$
\psi(\xi) = \frac{\sigma^2}{2}\xi^2 - i\gamma_0\xi
+\int_{\mathbb{R}}(1-e^{i\xi x})\,\Pi(dx)
$$

gives

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\gamma_0\xi
+\frac{i c_-\xi}{\Lambda_- + i\xi}
+\frac{i c_+\xi}{-\Lambda_+ + i\xi}.
$$

Equivalently, the last term can be written as

$$
\frac{i c_+\xi}{-\Lambda_+ + i\xi}
=
-\frac{i c_+\xi}{\Lambda_+ - i\xi}.
$$

Therefore

$$
\Phi_t(\xi) = \exp[-t\psi(\xi)].
$$

**Why the denominators look asymmetric.** The negative-jump term has $+\Lambda_-$ in the denominator because negative jumps are integrated over $x<0$. The positive-jump term has $-\Lambda_+$ because the exponential tail for $x>0$ decays as $e^{-\Lambda_+ x}$.

---

## 4. Financial Market Model and the EMM Condition

### 4.1 Exponential Lévy model

Let the risk-free interest rate be $r>0$. The price of a risky asset is described by

$$
S_t = S_0 \exp(X_t),
$$

where $(X_t)_{t\ge 0}$ is a Lévy process under a chosen **equivalent martingale measure (EMM)** $Q$.

### 4.2 The martingale condition

The discounted price process is a $Q$-martingale:

$$
e^{-rt}S_t
=
\mathbb{E}^Q\!\left[e^{-r\tau}S_\tau \mid \mathcal{F}_t\right],
\qquad \tau>t,
$$

with integrability $\mathbb{E}^Q[e^{-r\tau}S_\tau]<\infty$.

Equivalently,

$$
\mathbb{E}^Q[S_\tau\mid\mathcal{F}_t] = e^{r(\tau-t)}S_t.
$$

### 4.3 Derivation of the restriction on $Q$

Take $t=0$ and horizon $t$. The martingale condition gives

$$
S_0 = \mathbb{E}^Q[e^{-rt}S_t].
$$

Since $S_t=S_0e^{X_t}$,

$$
S_0
=
\mathbb{E}^Q[e^{-rt}S_0e^{X_t}]
=
S_0e^{-rt}\mathbb{E}^Q[e^{X_t}].
$$

Cancel $S_0>0$:

$$
1 = e^{-rt}\mathbb{E}^Q[e^{X_t}],
\qquad\text{i.e.}\qquad
\mathbb{E}^Q[e^{X_t}] = e^{rt}.
$$

Now use the characteristic function under $Q$:

$$
\Phi_t^Q(\xi) = \mathbb{E}^Q[e^{i\xi X_t}] = e^{-t\psi^Q(\xi)}.
$$

To obtain $\mathbb{E}^Q[e^{X_t}]$, set

$$
i\xi = 1 \quad\Longrightarrow\quad \xi = \frac{1}{i} = -i.
$$

Therefore

$$
\mathbb{E}^Q[e^{X_t}]
=
\Phi_t^Q(-i)
=
e^{-t\psi^Q(-i)}.
$$

**Remark.** This is an analytic continuation of the characteristic function from real $\xi$ to the complex point $-i$. It requires the exponential moment $\mathbb{E}^Q[e^{X_t}]$ to be finite.

Substituting:

$$
1
=
e^{-rt}e^{-t\psi^Q(-i)}
=
\exp\!\left[-t\bigl(r+\psi^Q(-i)\bigr)\right].
$$

This must hold for every $t>0$, hence

$$
r+\psi^Q(-i)=0.
$$

Equivalently,

$$
\psi^Q(-i) = -r,
\qquad
\Phi_t^Q(-i) = \mathbb{E}^Q[e^{X_t}] = e^{rt}.
$$

This is the **general limitation on the EMM**: every EMM $Q$ for the exponential Lévy model must have a characteristic exponent satisfying this relation.

### 4.4 In a jump-diffusion model

For

$$
X_t = \gamma_0 t + \sigma W_t + \sum_{i=1}^{N_t} Y_i,
$$

we have

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\gamma_0\xi
+\lambda\left(1-\mathbb{E}[e^{i\xi Y}]\right).
$$

Evaluating at $\xi=-i$:

$$
\psi(-i)
=
-\frac{\sigma^2}{2}
-\gamma_0
+\lambda\left(1-\mathbb{E}[e^Y]\right).
$$

The EMM condition $r+\psi^Q(-i)=0$ becomes

$$
r-\frac{\sigma^2}{2}-\gamma_0^Q
+\lambda^Q\left(1-\mathbb{E}^Q[e^Y]\right)=0,
$$

so

$$
\gamma_0^Q
=
r-\frac{\sigma^2}{2}
+\lambda^Q\left(1-\mathbb{E}^Q[e^Y]\right).
$$

This is the **risk-neutral drift**: the drift is adjusted so that the discounted exponential price is a martingale. The jump law under $Q$ can still differ from its law under $P$; that is the remaining jump-risk premium. This is why the EMM is usually not unique.

### 4.5 In the Kou model

Using the Kou characteristic exponent,

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\gamma_0\xi
+\frac{ic_-\xi}{\Lambda_-+i\xi}
+\frac{ic_+\xi}{-\Lambda_++i\xi},
$$

one obtains

$$
\psi(-i)
=
-\frac{\sigma^2}{2}
-\gamma_0
+\frac{c_-}{\Lambda_-+1}
-\frac{c_+}{\Lambda_+-1}.
$$

Thus the EMM condition gives

$$
\gamma_0^Q
=
r-\frac{\sigma^2}{2}
+\frac{c_-^Q}{\Lambda_-^Q+1}
-\frac{c_+^Q}{\Lambda_+^Q-1}.
$$

This also explains why $\Lambda_+>1$ appears in the Kou model: otherwise $\mathbb{E}[e^Y]$ and hence $\mathbb{E}[e^{X_t}]$ may be infinite, and the martingale condition cannot be imposed in this simple form.

---

## 5. Foundations: Martingales, Measures, EMM, FTAP

### 5.1 What is a martingale?

A **martingale** is a stochastic process whose expected future value equals its current value, given all information available now.

Let $(\Omega,\mathcal{F},(\mathcal{F}_t),P)$ be a filtered probability space. A process $M_t$ is a $P$-martingale if:

1. $M_t$ is adapted: $M_t$ is known at time $t$;
2. $\mathbb{E}^P[|M_t|]<\infty$;
3. for $s\le t$,

$$
\mathbb{E}^P[M_t\mid\mathcal{F}_s] = M_s.
$$

A martingale is a "fair game": no predictable gain or loss on average.

**Example.** Brownian motion $W_t$ is a martingale, since

$$
\mathbb{E}[W_t\mid\mathcal{F}_s] = W_s.
$$

**In finance.** If $e^{-rt}S_t$ is a martingale under $Q$, then

$$
e^{-rs}S_s = \mathbb{E}^Q[e^{-rt}S_t\mid\mathcal{F}_s],
$$

i.e. the discounted price is a fair game under the pricing measure.

### 5.2 What is a measure? What is change of measure?

A **probability measure** $P$ assigns probabilities to events $A$:

$$
P(A)\in[0,1], \qquad P(\Omega)=1.
$$

It tells us which events are likely.

Two measures are used in finance:

- $P$: the **physical/real-world measure**, describing actual market probabilities;
- $Q$: a **risk-neutral/pricing measure**, used for pricing derivatives.

#### Equivalent measures

Two measures $P$ and $Q$ are **equivalent**, written $P\sim Q$, if they agree on which events have zero probability:

$$
P(A)=0 \iff Q(A)=0.
$$

Thus $Q$ does not rule out events that $P$ considers possible, and vice versa.

#### Change of measure

Changing from $P$ to $Q$ means reweighting probabilities without changing the set of possible events. If $P\sim Q$, there is a positive random variable

$$
Z = \frac{dQ}{dP}
$$

called the Radon–Nikodym derivative, such that

$$
Q(A) = \mathbb{E}^P[Z\mathbf{1}_A].
$$

For expectations,

$$
\mathbb{E}^Q[X] = \mathbb{E}^P[ZX].
$$

Conditionally, one uses a density process $Z_t$:

$$
\mathbb{E}^Q[X\mid\mathcal{F}_t]
=
\frac{\mathbb{E}^P[ZX\mid\mathcal{F}_t]}{Z_t}.
$$

In Brownian models, **Girsanov's theorem** changes the drift of Brownian motion. In jump models, changing measure also changes jump intensities and jump-size distributions.

#### Why change measure in finance?

- Under $P$, risky assets may have expected return greater than $r$, reflecting risk premia.
- For pricing, we want a measure under which all traded assets have expected return $r$.
- Under that measure, today's price is the discounted expected future payoff.

$P$ is for forecasting; $Q$ is for pricing and hedging.

### 5.3 What is an EMM / risk-neutral measure?

An **equivalent martingale measure (EMM)**, denoted $Q$, is a probability measure such that:

1. $Q\sim P$, i.e. $Q$ is equivalent to the physical measure;
2. under $Q$, discounted traded asset prices are martingales.

For a risky asset $S_t$ and risk-free rate $r$,

$$
e^{-rt}S_t
$$

is a $Q$-martingale:

$$
e^{-rs}S_s
=
\mathbb{E}^Q[e^{-rt}S_t\mid\mathcal{F}_s],
\qquad s\le t.
$$

Equivalently,

$$
S_s = e^{-r(t-s)}\mathbb{E}^Q[S_t\mid\mathcal{F}_s],
$$

or

$$
\mathbb{E}^Q[S_t\mid\mathcal{F}_s] = e^{r(t-s)}S_s.
$$

The name **risk-neutral measure** comes from this: under $Q$, every traded asset has expected rate of return equal to the risk-free rate $r$. Risk premia are zero under $Q$.

For a payoff $H_T$ at time $T$, the price at time $t$ is

$$
V_t = \mathbb{E}^Q[e^{-r(T-t)}H_T\mid\mathcal{F}_t].
$$

### 5.4 Why are discounted asset prices martingales under an EMM?

**Definitional/mathematical answer.** By definition, an EMM is a measure under which discounted traded asset prices are martingales.

**Financial answer.** If the market has no arbitrage, prices must be consistent with a risk-neutral valuation rule. Suppose a derivative can be replicated by a self-financing trading strategy in the risky asset and the bank account. Then its price must equal the cost of the replicating portfolio. Under the risk-neutral measure, the expected return of every traded asset is $r$, so the discounted gains process is a martingale.

The martingale condition is the mathematical expression of:

- no arbitrage;
- fair pricing;
- expected return equal to the risk-free rate under the pricing measure.

In the exponential Lévy model $S_t=S_0e^{X_t}$, the martingale condition under $Q$ gives

$$
\mathbb{E}^Q[e^{-rt}S_t]=S_0
\quad\Longrightarrow\quad
\mathbb{E}^Q[e^{X_t}]=e^{rt}.
$$

Since $\Phi_t^Q(\xi)=e^{-t\psi^Q(\xi)}$, setting $\xi=-i$ gives

$$
\mathbb{E}^Q[e^{X_t}]
=
\Phi_t^Q(-i)
=
e^{-t\psi^Q(-i)}.
$$

Therefore

$$
e^{-t\psi^Q(-i)} = e^{rt},
$$

so

$$
r+\psi^Q(-i)=0.
$$

### 5.5 What is the Fundamental Theorem of Asset Pricing?

The **Fundamental Theorem of Asset Pricing (FTAP)** connects no-arbitrage and martingale measures.

$$
\text{No arbitrage}
\quad\Longleftrightarrow\quad
\text{existence of an equivalent martingale measure }Q.
$$

More precisely, under technical conditions:

1. **First FTAP:** The market has no arbitrage if and only if there exists at least one EMM $Q$.
2. **Second FTAP:** The market is complete if and only if the EMM $Q$ is unique.

An **arbitrage** is a trading strategy that costs nothing initially, has no risk of loss, and has a positive probability of gain. No-arbitrage is the minimal consistency condition for financial markets.

### 5.6 Complete vs. incomplete markets

#### Complete market

A market is **complete** if every contingent claim/payoff can be replicated by a self-financing trading strategy in the available assets.

Equivalently, every payoff $H_T$ can be written as

$$
H_T = V_0 + \sum_i \int_0^T \theta_t^i\,dS_t^i
$$

plus the bank account, with a suitable strategy $\theta$.

By the second FTAP:

$$
\text{complete market}
\quad\Longleftrightarrow\quad
\text{unique EMM }Q.
$$

In a complete market, derivative prices are uniquely determined by no-arbitrage.

**Example.** The Black–Scholes–Merton model with one Brownian motion and one risky asset is complete.

#### Incomplete market

A market is **incomplete** if some payoffs cannot be replicated by trading the available assets.

Then:

- there is usually **more than one EMM**;
- different EMMs give different prices for the same derivative;
- the no-arbitrage price is not unique; one gets a price interval;
- one needs an extra criterion to choose a pricing measure, e.g. utility maximization, minimal entropy, calibration.

Jump models such as the jump-diffusion and Kou models are typically **incomplete**, because jumps represent additional sources of risk that cannot all be hedged with the risky asset and the bank account alone. The EMM condition is only a "general limitation" on $Q$: it fixes some parameters, such as the risk-neutral drift, but not necessarily the jump intensities or jump-size distribution.

---

## 6. Pricing European Options

### 6.1 Risk-neutral pricing formula

The existence of an EMM allows calculation of the prices of European options $F(S_t,t)$, as in standard Black–Scholes theory, using

$$
e^{-rt}F(S_t,t)
=
\mathbb{E}_t^Q\!\left[e^{-rT}G(S_T)\right],
\qquad t<T,
$$

where:

- $S_t$: risky asset price at time $t$;
- $X_t$: Lévy process under the chosen EMM $Q$;
- $F(S_t,t)$: option price at time $t$;
- $G(S_T)$: payoff at maturity $T$;
- $r$: risk-free rate;
- $\mathbb{E}_t^Q[\cdot]=\mathbb{E}^Q[\cdot\mid\mathcal{F}_t]$.

A European option can be exercised only at maturity $T$.

This is the martingale property of the discounted option price under $Q$:

$$
e^{-rt}F(S_t,t)
=
\mathbb{E}^Q\!\left[e^{-rT}F(S_T,T)\mid\mathcal{F}_t\right].
$$

At maturity the option price equals its payoff:

$$
F(S_T,T)=G(S_T).
$$

Therefore

$$
e^{-rt}F(S_t,t)
=
\mathbb{E}^Q\!\left[e^{-rT}G(S_T)\mid\mathcal{F}_t\right],
$$

or equivalently

$$
F(S_t,t)
=
\mathbb{E}^Q\!\left[e^{-r(T-t)}G(S_T)\mid\mathcal{F}_t\right].
$$

The option price today is the **discounted expected payoff under the risk-neutral measure $Q$**. This is the same idea as Black–Scholes pricing, but the distribution of $X_T$ is now a Lévy distribution rather than Brownian motion.

If $t=0$,

$$
F(S_0,0) = e^{-rT}\mathbb{E}^Q[G(S_T)].
$$

### 6.2 Change of variables: logarithmic coordinates

Define

$$
f(x,t) = F(S_0e^x,t), \qquad g(x) = G(S_0e^x).
$$

Here $x$ is the logarithmic level relative to the initial price:

$$
S_t = S_0e^{X_t}.
$$

At time $t$, if $X_t=x$, then $S_t=S_0e^x$, so

$$
f(x,t) = F(S_0e^x,t)
$$

is the option price written as a function of the log-price $x=X_t$.

At maturity,

$$
g(X_T) = G(S_0e^{X_T}) = G(S_T),
$$

because $S_T=S_0e^{X_T}$.

The risk-neutral pricing formula becomes

$$
f(x,t)
=
\mathbb{E}^Q\!\left[
e^{-r(T-t)}g(X_T)\mid X_t=x
\right].
$$

### 6.3 Using independent and stationary increments

Write

$$
X_T = X_t + (X_T-X_t).
$$

Condition on $X_t=x$. Then

$$
X_T = x + (X_T-X_t).
$$

For a Lévy process, the increment $X_T-X_t$:

1. is independent of $X_t$;
2. has the same distribution as $X_{T-t}$, because increments are stationary.

Therefore

$$
\mathbb{E}^Q\!\left[g(X_T)\mid X_t=x\right]
=
\mathbb{E}^Q\!\left[g\bigl(x+(X_T-X_t)\bigr)\mid X_t=x\right]
=
\mathbb{E}^Q\!\left[g(x+X_{T-t})\right].
$$

Here $X_{T-t}$ denotes an independent copy of the increment over a horizon of length $T-t$. Hence

$$
f(x,t)
=
E\!\left[e^{-r(T-t)}g(x+X_{T-t})\right].
$$

The $Q$-superscript is implicit. This expectation is under the risk-neutral measure $Q$.

The option price depends on:

- the current log-level $x=X_t$;
- time to maturity $T-t$;
- the distribution of the Lévy increment $X_{T-t}$ under $Q$;
- the payoff function $g$.

This formula is used for Fourier methods or Monte Carlo simulation: simulate or integrate over the increment $X_{T-t}$.

### 6.4 Call and put payoffs

Let $K$ be the strike price.

#### Call option

The payoff at maturity is

$$
G(S_T) = (S_T-K)^+ = \max\{S_T-K,0\}.
$$

Since $S_T=S_0e^{X_T}$,

$$
g(x) = G(S_0e^x) = \max\{S_0e^x-K,0\}.
$$

The call price at time $t$, with $X_t=x$, is

$$
C(x,t)
=
e^{-r(T-t)}
\mathbb{E}^Q\!\left[
\max\{S_0e^{x+X_{T-t}}-K,0\}
\right].
$$

#### Put option

The payoff is

$$
G(S_T) = (K-S_T)^+ = \max\{K-S_T,0\}.
$$

Thus

$$
g(x) = G(S_0e^x) = \max\{K-S_0e^x,0\}.
$$

The put price is

$$
P(x,t)
=
e^{-r(T-t)}
\mathbb{E}^Q\!\left[
\max\{K-S_0e^{x+X_{T-t}},0\}
\right].
$$

At $t=0$, $X_0=0$, so $x=0$:

$$
C(S_0,0) = e^{-rT}\mathbb{E}^Q[(S_0e^{X_T}-K)^+],
$$

$$
P(S_0,0) = e^{-rT}\mathbb{E}^Q[(K-S_0e^{X_T})^+].
$$

### 6.5 Why the EMM is needed

The EMM $Q$ is the measure under which discounted prices are martingales:

$$
e^{-rt}S_t
=
\mathbb{E}^Q[e^{-rT}S_T\mid\mathcal{F}_t].
$$

The same principle applies to the option price:

$$
e^{-rt}F(S_t,t)
=
\mathbb{E}^Q[e^{-rT}G(S_T)\mid\mathcal{F}_t].
$$

That is why the existence of an EMM allows pricing European options as discounted expectations.

**Caveat.** In jump/Lévy models the market is usually **incomplete**, so the EMM is not unique. Different EMMs may give different option prices. The formula gives the price under a **chosen EMM $Q$**. In a complete market, the EMM would be unique and the price unique.

---

## 7. Black–Scholes (Brownian Motion) vs. Lévy Processes

### 7.1 Short answer

The **Black–Scholes model is a special case of a Lévy model**: it uses a **continuous** Brownian-driven log-price, with **no jumps**. A general **Lévy process** allows jumps, heavy tails, skewness, and possibly infinitely many small jumps. This changes the distribution, the pricing method, the hedging, and whether the market is complete.

### 7.2 The models

#### Black–Scholes / standard Brownian motion

In the Black–Scholes model the asset is geometric Brownian motion:

$$
S_t = S_0\exp(X_t),
$$

where under the risk-neutral measure $Q$,

$$
X_t = \left(r-\frac{\sigma^2}{2}\right)t + \sigma W_t^Q,
$$

with $W_t^Q$ a standard Brownian motion.

So $X_t$ has **continuous paths**. Its increments are Gaussian:

$$
X_t-X_s
\sim
N\!\left(\left(r-\frac{\sigma^2}{2}\right)(t-s),\ \sigma^2(t-s)\right).
$$

The characteristic exponent is

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\left(r-\frac{\sigma^2}{2}\right)\xi,
$$

and the characteristic function is

$$
\Phi_t(\xi)
=
\exp\!\left[
i\xi\left(r-\frac{\sigma^2}{2}\right)t
-\frac{\sigma^2}{2}\xi^2t
\right].
$$

In the Lévy–Khintchine formula this corresponds to

$$
\sigma>0, \qquad \Pi\equiv 0,
$$

i.e. **no jump measure**.

#### General Lévy model

Now

$$
S_t = S_0e^{X_t},
$$

where $X_t$ is a Lévy process under $Q$. Its characteristic exponent is

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\mu\xi
+
\int_{\mathbb{R}\setminus\{0\}}
\left(
1-e^{i\xi x}
+i\xi x\mathbf{1}_{\{|x|\le1\}}
\right)\Pi(dx),
$$

and

$$
\Phi_t(\xi) = e^{-t\psi(\xi)}.
$$

Here $\Pi$ is the **Lévy measure**, describing the intensity of jumps of size $dx$. A Lévy process can be:

- **jump-diffusion**: Brownian part plus finitely many jumps (compound Poisson);
- **pure jump**: no Brownian part;
- **finite activity**: $\Pi(\mathbb{R})<\infty$, finitely many jumps on finite intervals;
- **infinite activity**: infinitely many small jumps, e.g. variance gamma, NIG, CGMY.

### 7.3 Main differences

| Feature | Black–Scholes / Brownian | General Lévy |
|---|---|---|
| Paths | Continuous | May have jumps; càdlàg |
| Log-return distribution | Gaussian | Infinitely divisible, generally non-Gaussian |
| Tails | Light, all moments finite | Can be heavy; some exponential moments may fail |
| Skewness | Zero | Can be nonzero |
| Jumps | None | Yes, finite or infinite activity |
| Characteristic exponent | Quadratic only | Quadratic + drift + jump integral |
| Pricing | Closed-form Black–Scholes formula | Usually Fourier inversion / Monte Carlo / PIDE |
| PDE | Local Black–Scholes PDE | Partial integro-differential equation (PIDE) |
| Market completeness | Complete | Usually incomplete |
| EMM | Unique | Usually many |
| Hedging | Perfect delta hedging | Jump risk cannot generally be perfectly hedged with $S$ and bond |
| Volatility smile | Constant implied volatility | Can generate skew/smile |

### 7.4 Distribution of returns

#### Black–Scholes

$$
\log\frac{S_T}{S_0} = X_T
\sim
N\!\left(\left(r-\frac{\sigma^2}{2}\right)T,\ \sigma^2T\right).
$$

Log-returns are normal. The distribution is symmetric and has light tails. All moments are finite.

#### Lévy

$X_T$ is generally **not normal**. It may have:

- skewness — e.g. the Kou model has different positive and negative jump intensities;
- excess kurtosis / fat tails;
- a jump component;
- possibly infinite activity, so infinitely many small jumps in any interval.

For example, in the Kou model the jumps have a double-exponential distribution, so the log-return distribution is a mixture of Gaussian and jump components and has much heavier tails than the normal distribution.

### 7.5 Pricing

#### Black–Scholes

Because $X_T$ is Gaussian, the risk-neutral expectation can be computed explicitly:

$$
C(S_0,0)
=
e^{-rT}\mathbb{E}^Q[(S_0e^{X_T}-K)^+]
=
S_0\Phi(d_1)-Ke^{-rT}\Phi(d_2),
$$

where

$$
d_1 = \frac{\log(S_0/K)+(r+\sigma^2/2)T}{\sigma\sqrt T},
\qquad
d_2 = d_1-\sigma\sqrt T.
$$

So there is a **closed-form formula**.

#### Lévy

The general pricing formula is the same:

$$
F(S_t,t)
=
\mathbb{E}^Q\!\left[e^{-r(T-t)}G(S_T)\mid\mathcal{F}_t\right],
$$

or, with $x=X_t$,

$$
f(x,t)
=
\mathbb{E}^Q\!\left[e^{-r(T-t)}g(x+X_{T-t})\right],
$$

where

$$
g(x) = G(S_0e^x).
$$

For a call:

$$
C(x,t)
=
e^{-r(T-t)}
\mathbb{E}^Q\!\left[
\max\{S_0e^{x+X_{T-t}}-K,0\}
\right].
$$

But unlike Black–Scholes, this expectation usually has **no simple closed form**. One uses:

- Fourier inversion / characteristic function methods;
- numerical integration;
- Monte Carlo simulation;
- solving a PIDE.

The reason is that the jump term is nonlocal: a jump can move the price from any level to any other level, so the pricing equation contains an integral over jump sizes, not just local derivatives.

### 7.6 The pricing equation

#### Black–Scholes

The option price satisfies the local PDE

$$
\frac{\partial F}{\partial t}
+
\frac{\sigma^2S^2}{2}
\frac{\partial^2F}{\partial S^2}
+
rS\frac{\partial F}{\partial S}
-rF = 0.
$$

It is local because Brownian motion has continuous paths.

#### Lévy

With jumps, the equation becomes a **partial integro-differential equation (PIDE)**:

$$
\frac{\partial F}{\partial t}
+
\mathcal{L}F
-rF = 0,
$$

where $\mathcal{L}$ contains both a differential part and an integral over jump sizes:

$$
\mathcal{L}F
=
\text{(drift/diffusion terms)}
+
\int_{\mathbb{R}\setminus\{0\}}
\bigl(
F(Se^x,t)-F(S,t)-xS F_S(S,t)\mathbf{1}_{\{|x|\le1\}}
\bigr)\Pi(dx).
$$

The integral term is nonlocal. That is the mathematical source of the extra difficulty.

### 7.7 EMM and market completeness

#### Black–Scholes

There is essentially **one source of randomness**: Brownian motion. The market with one risky asset and one bond is **complete**, and the EMM $Q$ is **unique**. Every payoff can be replicated by a self-financing strategy in $S$ and the bond. Therefore the option price is unique and delta hedging works perfectly in continuous time.

#### Lévy

A jump model has **jump risk**, which is an additional source of randomness. With only the risky asset $S$ and the bond, one cannot generally hedge all jump risk. The market is usually **incomplete**, and there are **many EMMs**.

The condition

$$
r+\psi^Q(-i)=0
$$

is only one restriction on $Q$. It typically fixes the risk-neutral drift, but not the jump intensities or the jump-size distribution. Different choices of $Q$ give different option prices.

In a Lévy model one must:

- choose an EMM, e.g. by calibration to market option prices;
- use criteria such as Esscher transform, minimal entropy, or utility-based pricing;
- accept residual hedging error.

### 7.8 Volatility smile

Black–Scholes assumes constant $\sigma$. In reality, implied volatility depends on strike and maturity — the **volatility smile/skew**.

Lévy models can reproduce skew and fat tails through jumps and asymmetric jump distributions. That is one of the main reasons they are used in practice.

### 7.9 Summary

Black–Scholes is the **continuous, Gaussian, no-jump special case** of a Lévy model:

$$
\text{Black–Scholes}
\subset
\text{Lévy models}.
$$

- Brownian model: continuous paths, normal log-returns, unique EMM, complete market, closed-form formula, local PDE.
- Lévy model: possible jumps, non-Gaussian/heavy-tailed/skewed log-returns, usually incomplete market, many EMMs, no general closed form, PIDE/Fourier/Monte Carlo pricing, imperfect hedging.

---

## 8. Quick Revision Questions

### Q1. What is the characteristic function of $X_t$?

$$
\Phi_t(\xi)=\mathbb{E}[e^{i\xi X_t}], \qquad \xi\in\mathbb{R}.
$$

It always satisfies $\Phi_t(0)=1$ and $|\Phi_t(\xi)|\le1$.

### Q2. When does $X_t$ have a continuous bounded density?

When $\Phi_t\in L^1(\mathbb{R})$, i.e. $\int_{\mathbb{R}}|\Phi_t(\xi)|\,d\xi<\infty$. Then

$$
p_t(x) = \frac{1}{2\pi}\int_{\mathbb{R}}e^{-i\xi x}\Phi_t(\xi)\,d\xi.
$$

### Q3. What is the characteristic exponent?

For a Lévy process,

$$
\Phi_t(\xi) = e^{-t\psi(\xi)},
$$

with $\psi$ continuous and $\psi(0)=0$. The function $\psi$ is the characteristic exponent.

### Q4. State the Lévy–Khintchine formula.

$$
\psi(\xi)
=
\frac{\sigma^2}{2}\xi^2
-i\mu\xi
+
\int_{\mathbb{R}\setminus\{0\}}
\left(
1-e^{i\xi x}
+i\xi x\mathbf{1}_{\{|x|\le1\}}
\right)\Pi(dx),
$$

with

$$
\int_{\mathbb{R}\setminus\{0\}}\min\{1,x^2\}\,\Pi(dx)<\infty.
$$

### Q5. What are the three ingredients of a Lévy process?

Gaussian variance $\sigma^2$, drift $\mu$, and Lévy measure $\Pi$.

### Q6. What is a martingale?

A process $M_t$ with $\mathbb{E}[M_t\mid\mathcal{F}_s]=M_s$ for $s\le t$. A fair game.

### Q7. What is an EMM?

A probability measure $Q\sim P$ under which discounted traded asset prices are martingales:

$$
e^{-rs}S_s = \mathbb{E}^Q[e^{-rt}S_t\mid\mathcal{F}_s].
$$

### Q8. What is the EMM restriction for the exponential Lévy model?

$$
r+\psi^Q(-i)=0,
$$

equivalently $\mathbb{E}^Q[e^{X_t}]=e^{rt}$.

### Q9. What is the Fundamental Theorem of Asset Pricing?

No arbitrage $\Longleftrightarrow$ existence of an EMM. Completeness $\Longleftrightarrow$ uniqueness of the EMM.

### Q10. Complete vs. incomplete market?

- Complete: every payoff replicable; unique EMM; unique derivative price.
- Incomplete: some payoffs not replicable; many EMMs; derivative prices not unique without an extra criterion.

### Q11. Pricing formula for a European option?

$$
F(S_t,t)
=
\mathbb{E}^Q\!\left[e^{-r(T-t)}G(S_T)\mid\mathcal{F}_t\right].
$$

In log coordinates with $x=X_t$:

$$
f(x,t)
=
E\!\left[e^{-r(T-t)}g(x+X_{T-t})\right].
$$

### Q12. Call and put payoffs in log coordinates?

$$
g_{\text{call}}(x)=\max\{S_0e^x-K,0\},
\qquad
g_{\text{put}}(x)=\max\{K-S_0e^x,0\}.
$$

### Q13. Main difference between Black–Scholes and a Lévy model?

Black–Scholes: continuous Gaussian paths, no jumps, complete market, unique EMM, closed-form pricing, local PDE.

Lévy: jumps possible, non-Gaussian/heavy-tailed/skewed returns, usually incomplete, many EMMs, Fourier/Monte Carlo/PIDE pricing, imperfect hedging.

---

## 9. Notation Summary

| Symbol | Meaning |
|---|---|
| $X_t$ | Lévy process (log-price under $Q$) |
| $S_t=S_0e^{X_t}$ | Risky asset price |
| $\Phi_t(\xi)$ | Characteristic function of $X_t$ |
| $\psi(\xi)$ | Characteristic exponent, $\Phi_t=e^{-t\psi}$ |
| $\sigma^2$ | Gaussian variance parameter |
| $\mu$ | Drift parameter |
| $\Pi(dx)$, $F(dx)$ | Lévy measure |
| $\lambda$ | Poisson jump intensity (finite activity) |
| $Y_i$ | Jump sizes |
| $N_t$ | Poisson process |
| $W_t$ | Brownian motion |
| $r$ | Risk-free interest rate |
| $P$ | Physical measure |
| $Q$ | Equivalent martingale / risk-neutral measure |
| $P\sim Q$ | Equivalent measures |
| $Z=dQ/dP$ | Radon–Nikodym derivative |
| $\mathcal{F}_t$ | Information available at time $t$ |
| $F(S_t,t)$, $f(x,t)$ | Option price |
| $G(S_T)$, $g(x)$ | Payoff at maturity |
| $K$ | Strike price |
| $T$ | Maturity |
| $\Lambda_\pm$ | Kou jump tail rates |
| $c_\pm$ | Kou jump intensities, $c_-=(1-p)\lambda$, $c_+=p\lambda$ |
| $p$ | Probability of a positive jump in the Kou model |
