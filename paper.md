---
title: "Certified Morse Index One of the Three-Dimensional SU(2)-Higgs Sphaleron for Mass Ratios in [1.4, 1.7]"
description: "We prove that in static three-dimensional SU(2)-Higgs theory at zero Weinberg angle, for every Higgs-to-W mass ratio in [1.4, 1.7], a continuous branch of smooth Klinkhamer-Manton sphalerons exists on [0, infinity) and has physical Morse index exactly 1 and physical kernel dimension exactly 6."
author: "Michaël Perreault"
date: "2026-12-27"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Morse index one of the SU(2)-Higgs sphaleron"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We consider static finite-energy configurations of the three-dimensional $\mathrm{SU}(2)$-Higgs Yang-Mills-Higgs functional at zero Weinberg mixing angle, parameterized by the Higgs-to-$W$ mass ratio $\rho = m_H / m_W$. For every real $\rho \in [1.4, 1.7]$, an interval containing the measured electroweak ratio $\rho \approx 1.55781$, we prove that there exists a smooth Klinkhamer-Manton hedgehog sphaleron $(A, \phi)$ on $\mathbb{R}^3$, locally unique inside archived eight-dimensional shooting boxes across $300$ exact rational slabs and glued continuously across all $299$ shared rational slab junctions, which is a critical point of the energy on the affine space $(A, \phi) + H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ and whose gauge-invariant second variation on $H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ modulo infinitesimal gauge transformations $T(H^2(\mathbb{R}^3, \mathfrak{su}(2)))$ has exact physical Morse index $1$ and exact physical kernel dimension $6$. The unique simple negative eigenvalue lies in the grand-spin $K = 0$ even-parity three-component sector and satisfies $\mu_0(\rho) \in [-2.80, -0.6367]\,m_W^2$ uniformly across $[1.4, 1.7]$, with tighter exact dyadic two-sided brackets at $\rho \in \{1.4, 1.558, 1.7\}$ attached to the continued branch by full eight-coordinate box containment. The six-dimensional physical kernel is spanned by the three translation modes ($K = 1$ odd) and the three custodial isorotation modes ($K = 1$ even), while every remaining sector ($K = 0$ odd and all $K \ge 2$) is strictly positive at zero. The proof combines analytic spectral bridges, an exact symbolic SymPy verification of the angular-parity block matrices, a standalone zero-`libm` strict-C99 (with x86-64 MXCSR extensions) directed-rounding interval certifier verified bit-identically at `-O0` and `-O2` with zero FMA instructions, independent arbitrary-precision Python and Arb cross-checks, and a Lean 4 formalization checking separate algebraic identities, the $K \ge 5$ tail threshold over ordered rings, abstract ghost-splitting and codimension-1 index lemmas, and a conditional sector-summation theorem.

**Keywords.** electroweak sphaleron, Klinkhamer-Manton sphaleron, Morse index, SU(2)-Higgs theory, computer-assisted proof, interval arithmetic, Lean 4.

**MSC 2020.** 35Q40 (primary); 35P15, 65G40, 81T13 (secondary).

*Version 1.0.1, 2026-12-27. DOI: [10.5281/zenodo.25677694](https://doi.org/10.5281/zenodo.25677694). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## Background and motivation {#sec.background}

In static three-dimensional $\mathrm{SU}(2)$-Higgs theory (the Weinberg-Salam model at zero Weinberg mixing angle), topologically distinct vacua are separated by a finite energy barrier whose height is controlled by an unstable finite-energy saddle point, the electroweak sphaleron. Manton identified the non-contractible loop in configuration space responsible for this barrier [Man83], and Klinkhamer and Manton constructed the hedgehog sphaleron ansatz and computed its energy numerically [KM84]. Existence of non-minimal static solutions of the three-dimensional $\mathrm{SU}(2)$ Yang-Mills-Higgs equations was established variationally by Taubes [Tau82] for an adjoint Higgs field and by Burzlaff [Bur84] for the fundamental Higgs doublet radial hedgehog ansatz.

For semiclassical transition rates and baryon-number violation, the decisive spectral property of the sphaleron is its physical Morse index: the number of strictly negative eigenvalues of the second variation of the energy functional modulo gauge transformations. Numerical studies by Akiba, Kikuchi, and Yanagida [AKY89] (who treated the lowest modes directly and higher partial waves approximately), Yaffe [Yaf89], Brihaye and Kunz [BK90], Carson, Li, McLerran, and Wang [CLMW90], and Baacke and Junker [BJ94] indicated that for moderate Higgs-to-$W$ mass ratios $\rho = m_H / m_W$, including the physical electroweak value $\rho \approx 125.20 / 80.3692 \approx 1.55781$ [PDG24] (within $2 \times 10^{-4}$ of our benchmark $\rho = 1.558$), the sphaleron has a single unstable mode in the spherically symmetric ($K = 0$, even-parity) channel and six physical zero modes (three translations and three custodial isorotations), whereas at much larger ratios near $\rho \approx 12$ additional negative modes cross zero and bifurcate into bisphaleron branches [KB89; Yaf89].

Despite four decades of numerical consensus, no rigorous proof of the exact physical Morse index on a continuum of mass ratios has been available. A search of arXiv, OpenAlex, Crossref, Zenodo, GitHub, and Hexagon on 27 December 2026 (UTC) found no prior computer-assisted proof or rigorous determination of the Morse index of the electroweak Klinkhamer-Manton sphaleron on a continuous interval of mass ratios. Proving that the index equals $1$ (and not $0$ or $\ge 2$) across a continuum of parameters requires simultaneous control of four infinite-dimensional features: exact elimination of infinite-dimensional gauge zero modes without altering the physical spectrum; rigorous infinite-domain existence and continuation of the radial profile on $[0, \infty)$; uniform positivity across infinitely many grand-spin angular sectors $K \ge 5$; and exact eigenvalue counting in the singular low-spin coupled radial systems $K \in \{0, 1, 2\}$.

## Main result {#sec.main-result}

In dimensionless units with gauge coupling $g = 1$ and Higgs vacuum expectation value $v = 1$, the $W$-boson mass is $m_W = 1/2$, the Higgs mass is $m_H = \sqrt{2\lambda} = \rho / 2$, and the quartic coupling is $\lambda = \rho^2 / 8$, where $\rho = m_H / m_W > 0$. The static three-dimensional $\mathrm{SU}(2)$-Higgs energy functional is
$$E[A, \phi] = \int_{\mathbb{R}^3} \left[ \frac{1}{4} F_{ij}^a F_{ij}^a + \frac{1}{2} |D_i \phi|^2 + \frac{\lambda}{4}\bigl(|\phi|^2 - 1\bigr)^2 \right] d^3x. \tag{1}$$
Here $A_i = A_i^a T^a$ ($i, a \in \{1, 2, 3\}$) is an $\mathfrak{su}(2)$ gauge connection, $F_{ij}^a = \partial_i A_j^a - \partial_j A_i^a + \varepsilon_{abc} A_i^b A_j^c$ is its curvature, and $\phi = (\phi_0, \phi_1, \phi_2, \phi_3)^{\mathsf{T}} \in \mathbb{R}^4$ is the Higgs doublet in real coordinates. Detailed generator conventions are stated in Section \ref{sec.setup}.

```{=latex}
\begin{theorem}[Certified Morse index one on {$\rho \in [1.4, 1.7]$}]\label{thm:main}
```

For every real mass ratio $\rho = m_H / m_W \in [1.4, 1.7]$, the following hold.

1. **Infinite-domain profile, continuous branch, and global bounds.** There exists a smooth Klinkhamer-Manton hedgehog sphaleron radial profile $(w(r), h(r))$ on $r \in [0, \infty)$, locally unique within archived certified eight-dimensional shooting boxes $X^{(s)} \subset \mathbb{R}^8$ across $300$ exact rational slabs covering $[1.4, 1.7]$ with zero gaps and glued continuously across all $299$ shared rational endpoints by certified common-endpoint boxes $X_{\mathrm{pt}} \subset X^{(s-1)} \cap X^{(s)}$. The profile satisfies $w(0) = 1$, $h(0) = 0$, $\lim_{r \to \infty} w(r) = -1$, $\lim_{r \to \infty} h(r) = 1$, and strict global bounds $-1 < w(r) < 1$ and $0 < h(r) < 1$ for all $r \in (0, \infty)$ (with $w'(r) < 0$ and $h'(r) > 0$ on $(0, 1/4]$). The associated three-dimensional field $(A, \phi)$ is smooth on $\mathbb{R}^3$ and is a critical point of the full functional (1) on the affine space $(A, \phi) + H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$.
2. **Exact physical Morse index and kernel.** Modulo infinitesimal gauge transformations $T(H^2(\mathbb{R}^3, \mathfrak{su}(2)))$, the second variation $Q$ of $E[A, \phi]$ on $H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ at the sphaleron has:
   - exact physical Morse index $1$, realized by a unique simple negative eigenvalue $\mu_0(\rho) < 0$ in the grand-spin $K = 0$ even-parity three-component sector, satisfying $\mu_0(\rho) \in [-2.80, -0.6367]\,m_W^2$ uniformly across $[1.4, 1.7]$ (with tighter certified exact dyadic two-sided brackets at $\rho \in \{1.4, 1.558, 1.7\}$ attached to the continued branch by full eight-coordinate box containment);
   - exact physical kernel dimension $6$, spanned by the three-dimensional translation triplet in $K = 1$ odd ($5$-component block) and the three-dimensional custodial isorotation triplet in $K = 1$ even ($6$-component block);
   - strict positivity at zero (index $0$, nullity $0$) in every remaining angular-parity sector, namely $K = 0$ odd ($2$-component block) and all sectors $K \ge 2$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: results/slabs300_O2_all.txt
-->

The proof is organized as a layered verification architecture. Sections \ref{sec.setup} through \ref{sec.riccati} establish the analytic continuum bridges: full three-dimensional criticality and Coulomb-gauge smoothness, ghost-splitting elliptic regularity, exact translation and custodial zero modes via local Ward identities, completeness and exact symbolic identification of the grand-spin helicity blocks (`code/verify_blocks_symbolic.py`), the analytic $K \ge 5$ tail threshold, the origin and infinity contraction kernels and within-slab parameter continuity for the profile, and the shifted-Riccati Friedrichs index theory. A standalone zero-`libm` strict-C99 interval certifier (`code/sph_cert.c`, using GCC x86-64 MXCSR rounding extensions), built following interval-analysis principles [Moo66; Kra69; Tuc11], rigorously validates all $300$ slabs, all $299$ endpoint continuations, all benchmark enclosures, and all eight negative-control sabotage rejections. Finally, a standalone Lean 4 project (`lean/Sphaleron/`) checks separate algebraic identities (Lie commutators, Higgs gauge-fixing and custodial vacuum identities, unnormalized $L$-eigenbasis orthogonalization over $\mathbb{Z}[\sqrt{2}, \sqrt{3}]$, and the $K = 1$ odd translation differential identity), integer-to-ordered-ring arithmetic for the $K \ge 5$ inequality, abstract ghost-splitting and codimension-1/inverse-Riccati lemmas, and a conditional sector-summation theorem parameterized by an abstract witness structure, with zero `sorry` and standard axioms only. Section \ref{sec.verification} states the exact trust boundary separating Lean, SymPy, C99, and prose proofs.

# Energy functional, hedgehog ansatz, and criticality {#sec.setup}

## Lie algebra conventions and hedgehog reduction {#sec.hedgehog}

We identify the complex Higgs doublet with a real four-vector $\phi = (\phi_0, \phi_1, \phi_2, \phi_3)^{\mathsf{T}} \in \mathbb{R}^4$ via the quaternion $\phi_0 I_2 + i \sum_{a=1}^3 \phi_a \tau_a$, where $\tau_1, \tau_2, \tau_3$ are the Pauli matrices. The skew-symmetric $4 \times 4$ left-gauge generators $T^a$ and right-custodial generators $R^a$ ($a \in \{1, 2, 3\}$) satisfy
$$(T^a)^{\mathsf{T}} = -T^a, \qquad (R^a)^{\mathsf{T}} = -R^a, \qquad [T^a, T^b] = \varepsilon_{abc} T^c, \qquad [R^a, R^b] = \varepsilon_{abc} R^c, \qquad [T^a, R^b] = 0,$$
together with the Clifford anticommutation relation $T^a T^b + T^b T^a = -\frac{1}{2}\delta_{ab} I_4$, which implies $(T^a \phi)^{\mathsf{T}} (T^b \phi) = \frac{1}{4}|\phi|^2 \delta_{ab}$. On any purely vectorial four-vector $n = (0, n_1, n_2, n_3)^{\mathsf{T}}$ with $n \in \mathbb{R}^3$, these generators act by
$$\chi^a T^a n = \frac{1}{2}(\chi \cdot n,\; \chi \times n), \qquad \omega^a R^a n = \frac{1}{2}(-\omega \cdot n,\; \omega \times n). \tag{2}$$
Skew-symmetry, the $\mathfrak{su}(2)_L \times \mathfrak{su}(2)_R$ commutation relations, and the perpendicular square identity $-((2T^1)^2 + (2T^2)^2) = 2 I_4$ for the integer-scaled matrices $2 T^a$ and $2 R^a$ are formalized in `lean/Sphaleron/Algebra.lean` (`twoT_skew`, `twoR_skew`, `comm_twoT_01`, `comm_twoT_twoR`, `higgs_Tperp_sq_eq_half`), while the full Clifford anticommutation families $T^a T^b + T^b T^a = -\frac{1}{2}\delta_{ab} I_4$ and $R^a R^b + R^b R^a = -\frac{1}{2}\delta_{ab} I_4$ are verified symbolically in `code/verify_blocks_symbolic.py`. The covariant derivatives act on Higgs fields by $D_i \phi = \partial_i \phi + A_i^a T^a \phi$ and on adjoint $\mathfrak{su}(2)$ fields by $(D_i \chi)^a = \partial_i \chi^a + \varepsilon_{abc} A_i^b \chi^c$.

Let $r = |x|$ and $\hat{n} = x / r$ on $\mathbb{R}^3 \setminus \{0\}$. In radial profiles $(w(r), h(r))$ (related to Klinkhamer-Manton's $f(r)$ by $w(r) = 1 - 2 f(r)$), the hedgehog sphaleron ansatz is
$$A_i^a(x) = \frac{1 - w(r)}{r}\,\varepsilon_{aij} \hat{n}_j, \qquad \phi(x) = h(r)\,(0, \hat{n}_1, \hat{n}_2, \hat{n}_3)^{\mathsf{T}}. \tag{3}$$
Direct differentiation yields
$$F_{ij}^a = -\frac{w'}{r}(\varepsilon_{ajk} \hat{n}_k \hat{n}_i - \varepsilon_{aik} \hat{n}_k \hat{n}_j) + \frac{w^2 - 1}{r^2}\,\varepsilon_{ijk} \hat{n}_k \hat{n}_a, \qquad D_i \phi = \left(0,\; h' \hat{n}_i \hat{n} + \frac{h(1 + w)}{2r}(e_i - \hat{n}_i \hat{n})\right),$$
so that $\frac{1}{4} F_{ij}^a F_{ij}^a = (w')^2 / r^2 + (1 - w^2)^2 / (2 r^4)$ and $\frac{1}{2}|D_i \phi|^2 = \frac{1}{2}(h')^2 + h^2(1 + w)^2 / (4 r^2)$. Integrating over the unit sphere $S^2$ produces the reduced radial energy
$$\frac{E[w, h]}{4\pi} = \int_0^\infty \left[ (w')^2 + \frac{(1 - w^2)^2}{2 r^2} + \frac{1}{2} r^2 (h')^2 + \frac{1}{4} h^2 (1 + w)^2 + \frac{\lambda}{4} r^2 (h^2 - 1)^2 \right] dr, \tag{4}$$
whose radial Euler-Lagrange equations are
$$w'' = -\frac{w(1 - w^2)}{r^2} + \frac{1}{4} h^2 (1 + w), \qquad h'' = -\frac{2}{r} h' + \frac{h(1 + w)^2}{2 r^2} + \lambda h (h^2 - 1). \tag{5}$$
Notice that $\partial_i A_i^a = 0$ identically on $\mathbb{R}^3 \setminus \{0\}$ for any radial profile $w(r)$. Near $r = 0$, the leading behavior $w(r) = 1 - a r^2 + O(r^4)$, $w'(r) = -2 a r + O(r^3)$, $h(r) = b r + O(r^3)$, and $h'(r) = b + O(r^2)$ places $(A, \phi)$ in $W^{1,\infty}_{\mathrm{loc}}(\mathbb{R}^3)$; full Cartesian smoothness $(A, \phi) \in C^\infty(\mathbb{R}^3)$ follows from the Coulomb-gauge elliptic bootstrap in Proposition \ref{prop:crit}.

## Full three-dimensional criticality and regularity {#sec.criticality}

Stationarity of the reduced functional (4) implies both Cartesian smoothness at the origin and full three-dimensional criticality of (1) on the affine space $(A, \phi) + H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ (note that $(A, \phi)$ itself is not in $L^2(\mathbb{R}^3)$ because $|\phi(x)| \to 1$ and $|A(x)| \sim 2/r$ as $r \to \infty$).

```{=latex}
\begin{proposition}[Full three-dimensional criticality and smoothness]\label{prop:crit}
```

Let $(w, h)$ be a smooth solution of (5) on $(0, \infty)$ satisfying $w(r) = 1 - a r^2 + O(r^4)$, $w'(r) = -2 a r + O(r^3)$, $h(r) = b r + O(r^3)$, $h'(r) = b + O(r^2)$ as $r \to 0^+$, and exponential decay $1 + w(r), w'(r) = O(e^{-r/2})$, $1 - h(r), h'(r) = O(r^{-1} e^{-\mu_H r})$ as $r \to \infty$. Then the hedgehog field $(A, \phi)$ defined by (3) extends to $C^\infty(\mathbb{R}^3)$ with $A, \nabla A, \phi, \nabla \phi \in L^\infty(\mathbb{R}^3)$ and finite-energy factors $F_{ij}, D_i \phi, |\phi|^2 - 1 \in L^2(\mathbb{R}^3)$, and satisfies $DE[A, \phi](\psi) = 0$ for all $\psi \in H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$; that is, $(A, \phi)$ is a critical point of (1) on the affine space $(A, \phi) + H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.crit
label: PROVED
-->

*Proof of Proposition \ref{prop:crit}.* First, $(A, \phi)$ is smooth on $\mathbb{R}^3 \setminus \{0\}$. From the origin asymptotics, $A_i^a(x) = a\,\varepsilon_{aij} x_j + O(r^3)$ and $\phi(x) = b\,(0, x)^{\mathsf{T}} + O(r^3)$ with bounded first derivatives on $B_1 \setminus \{0\}$, so $(A, \phi)$ extends continuously across $x = 0$ with $A, \phi \in W^{1,\infty}_{\mathrm{loc}}(\mathbb{R}^3)$. Combined with the exponential decay at infinity, we have $A, \nabla A, \phi, \nabla \phi \in L^\infty(\mathbb{R}^3)$, while the explicit radial densities $|F|^2 = O(1)$ near $0$ and $O(r^{-2} e^{-r})$ at $\infty$, $|D\phi|^2 = O(1)$ near $0$ and $O(r^{-2} e^{-r})$ at $\infty$, and $(|\phi|^2 - 1)^2 = O(r^{-2} e^{-2\mu_H r})$ at $\infty$ give $F_{ij}, D_i \phi, |\phi|^2 - 1 \in L^2(\mathbb{R}^3)$.

Next, consider the compact symmetry group $G_{\mathrm{sym}} = \mathrm{SO}(3)_{\mathrm{diag}} \times \{I, \Pi_0\}$ acting linearly and isometrically on fields $(A, \phi)$ by simultaneous spatial and isospin rotation
$$(R \cdot A)_i^a(x) = R_{ij} R_{ab} A_j^b(R^{-1} x), \qquad (R \cdot \phi)(x) = \bigl(\phi_0(R^{-1} x),\, R\vec{\phi}(R^{-1} x)\bigr)$$
for $R \in \mathrm{SO}(3)$, and generalized parity $\Pi_0(A, \phi)(x) = (-A(-x), -\phi(-x))$, which is spatial inversion $x \mapsto -x$ composed with the central gauge element $-I_2 \in \mathrm{SU}(2)$. Under $\Pi_0$, both $F_{ij}(x) \mapsto F_{ij}(-x)$ and $(D_i \phi)(x) \mapsto (D_i \phi)(-x)$, so $G_{\mathrm{sym}}$ leaves $E[A, \phi]$ invariant, and $(A, \phi)$ is $G_{\mathrm{sym}}$-invariant by (3). Conversely, any $\mathrm{SO}(3)_{\mathrm{diag}}$-invariant perturbation $(a, \eta)$ on $\mathbb{R}^3 \setminus \{0\}$ has the isotropic tensor form $a_i^a(x) = f_1(r)\delta_{ai} + f_2(r)\hat{n}_a \hat{n}_i + f_3(r)\varepsilon_{aij}\hat{n}_j$ and $\eta(x) = (g_0(r), g_1(r)\hat{n})$. The parity involution $\Pi_0$ maps $(f_1, f_2, f_3, g_0, g_1)$ to $(-f_1, -f_2, +f_3, -g_0, +g_1)$, forcing $f_1 = f_2 = g_0 = 0$ and leaving precisely the hedgehog variations $a_i^a = -(\delta w(r)/r)\varepsilon_{aij}\hat{n}_j$ and $\eta = (0, \delta h(r)\hat{n})$.

For any test $\varphi \in C_c^\infty(\mathbb{R}^3 \setminus \{0\}, \mathbb{R}^9 \oplus \mathbb{R}^4)$, its Haar average $\bar{\varphi} := \int_{G_{\mathrm{sym}}} (g \cdot \varphi)\,dg$ lies in $C_c^\infty(\mathbb{R}^3 \setminus \{0\})^{G_{\mathrm{sym}}}$. By $G_{\mathrm{sym}}$-invariance (an elementary instance of Palais's principle [Pal79]),
$$DE[A, \phi](\varphi) = \int_{G_{\mathrm{sym}}} DE[A, \phi](g \cdot \varphi)\,dg = DE[A, \phi](\bar{\varphi}) = 0,$$
since $DE[A, \phi](\bar{\varphi})$ reduces to the first variation of (4), which vanishes by (5). Equivalently, direct three-dimensional substitution on $\mathbb{R}^3 \setminus \{0\}$ (verified symbolically in `code/verify_blocks_symbolic.py`) yields
$$-(D_j F_{ji})^a + (D_i \phi)^{\mathsf{T}} T^a \phi = +\left(w'' + \frac{w(1 - w^2)}{r^2} - \frac{1}{4} h^2(1 + w)\right)\frac{\varepsilon_{aij}\hat{n}_j}{r} = 0,$$
$$-D_i D_i \phi + \lambda(|\phi|^2 - 1)\phi = -\left(h'' + \frac{2}{r} h' - \frac{h(1 + w)^2}{2 r^2} - \lambda h(h^2 - 1)\right)(0, \hat{n})^{\mathsf{T}} = 0,$$
where the plus sign on $\varepsilon_{aij}\hat{n}_j / r$ matches the reduced variation coefficient $-2$ via $\delta A_i^a = -(\delta w / r)\varepsilon_{aij}\hat{n}_j$ and $\varepsilon_{aij}\varepsilon_{aik}\hat{n}_j\hat{n}_k = 2$.

To extend weakly across $x = 0$, fix a smooth radial cutoff $\chi \in C^\infty([0, \infty))$ with $\chi(s) = 0$ for $s \le 1$ and $\chi(s) = 1$ for $s \ge 2$, and set $\chi_\varepsilon(x) := \chi(|x|/\varepsilon)$ so $|\nabla \chi_\varepsilon| \le C/\varepsilon$. For any $\psi = (a, \eta) \in C_c^\infty(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$, $\chi_\varepsilon \psi \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ satisfies $DE[A, \phi](\chi_\varepsilon \psi) = 0$. Writing out
$$DE[A, \phi](a, \eta) = \int_{\mathbb{R}^3} \left[ \frac{1}{2} F_{ij}^a(D_i a_j - D_j a_i)^a + (D_i \phi)^{\mathsf{T}}(D_i \eta + a_i^a T^a \phi) + \lambda(|\phi|^2 - 1)\phi^{\mathsf{T}}\eta \right] d^3x$$
(where $\frac{1}{2} F_{ij}^a(D_i a_j - D_j a_i)^a = F_{ij}^a (D_i a_j)^a$ by antisymmetry of $F_{ij}^a$),
the only terms differentiating $\chi_\varepsilon$ are supported in $\{\varepsilon \le |x| \le 2\varepsilon\}$ and bounded by $C\int_{\varepsilon \le |x| \le 2\varepsilon} (|F| + |D\phi|)|\psi||\nabla \chi_\varepsilon|\,d^3x = O(\varepsilon^3 \cdot \varepsilon^{-1}) = O(\varepsilon^2) \to 0$ because $F, D\phi \in L^\infty(B_1)$. Passing to $\varepsilon \to 0^+$ gives $DE[A, \phi](\psi) = 0$ for all $\psi \in C_c^\infty(\mathbb{R}^3)$. By the same cutoff argument, since $|A(x)| = O(r)$ and $\partial_i A_i^a = 0$ on $\mathbb{R}^3 \setminus \{0\}$, the Coulomb gauge condition $\partial_i A_i^a = 0$ holds weakly on $\mathbb{R}^3$ (boundary term $O(\varepsilon^3) \to 0$).

Using $\partial_i A_i^a = 0$, the weak three-dimensional Euler-Lagrange system on $\mathbb{R}^3$ takes the uniformly elliptic quasilinear Laplacian form
$$-\Delta A_i^a = \mathcal{N}_A(A, \nabla A, \phi, \nabla \phi), \qquad -\Delta \phi = \mathcal{N}_\phi(A, \nabla A, \phi, \nabla \phi),$$
where $\mathcal{N}_A$ and $\mathcal{N}_\phi$ are polynomials in $(A, \nabla A, \phi, \nabla \phi)$. Because $A, \phi \in W^{1,\infty}_{\mathrm{loc}}(\mathbb{R}^3)$, the right-hand sides lie in $L^\infty_{\mathrm{loc}}(\mathbb{R}^3) \subset L^p_{\mathrm{loc}}(\mathbb{R}^3)$ for every $1 < p < \infty$. Standard elliptic $L^p$ regularity yields $A, \phi \in W^{2,p}_{\mathrm{loc}}(\mathbb{R}^3) \hookrightarrow C^{1,\alpha}_{\mathrm{loc}}(\mathbb{R}^3)$ for all $\alpha \in (0, 1)$, and Schauder/Sobolev bootstrapping gives $(A, \phi) \in C^\infty(\mathbb{R}^3)$.

Finally, because $F_{ij}, D_i \phi, |\phi|^2 - 1 \in L^2(\mathbb{R}^3)$ and $A, \phi \in L^\infty(\mathbb{R}^3)$, Cauchy-Schwarz yields $|DE[A, \phi](a, \eta)| \le C\|(a, \eta)\|_{H^1(\mathbb{R}^3)}$ for all $(a, \eta) \in H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$. Density of $C_c^\infty(\mathbb{R}^3)$ in $H^1(\mathbb{R}^3)$ therefore implies $DE[A, \phi](\psi) = 0$ for every $\psi \in H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$. $\square$

## Background-gauge-fixed Hessian {#sec.hessian}

Expanding $E[A + a, \phi + \eta]$ to second order in $\psi = (a_i^a, \eta_\mu) \in H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ gives the unfixed quadratic form
$$\begin{aligned}
Q(\psi, \psi) = \int_{\mathbb{R}^3} \Bigl[ &\frac{1}{2}|D_i a_j - D_j a_i|^2 + \varepsilon_{abc} F_{ij}^a a_i^b a_j^c + |D_i \eta|^2 + 2(D_i \phi)^{\mathsf{T}}(a_i^a T^a \eta) \\
&- 2 a_i^a \phi^{\mathsf{T}} T^a (D_i \eta) + \frac{1}{4}|\phi|^2 |a_i|^2 + \lambda(|\phi|^2 - 1)|\eta|^2 + 2\lambda(\phi^{\mathsf{T}}\eta)^2 \Bigr] d^3x.
\end{aligned} \tag{6}$$
Define the background-gauge operator $G : H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4) \to L^2(\mathbb{R}^3, \mathfrak{su}(2))$ by
$$G(a, \eta)^a := (D_i a_i)^a - \phi^{\mathsf{T}} T^a \eta, \tag{7}$$
and form the background-gauge-fixed quadratic form $Q_{\mathrm{gf}}(\psi, \psi) := Q(\psi, \psi) + \|G(\psi)\|_{L^2}^2$. Integration by parts on $H^1(\mathbb{R}^3)$ gives
$$\int_{\mathbb{R}^3} \left(\frac{1}{2}|D_i a_j - D_j a_i|^2 + |D_i a_i|^2\right) d^3x = \int_{\mathbb{R}^3} \left(|D_i a_j|^2 + \varepsilon_{abc} F_{ij}^a a_i^b a_j^c\right) d^3x,$$
which doubles the magnetic-moment term to $+2\varepsilon_{abc} F_{ij}^a a_i^b a_j^c$, while integrating $-2(D_i a_i)^a (\phi^{\mathsf{T}} T^a \eta)$ by parts yields $+2 a_i^a (D_i \phi)^{\mathsf{T}} T^a \eta + 2 a_i^a \phi^{\mathsf{T}} T^a (D_i \eta)$, cancelling the derivative cross-term $-2 a_i^a \phi^{\mathsf{T}} T^a (D_i \eta)$ identically and doubling the algebraic mixing term to $+4 a_i^a (D_i \phi)^{\mathsf{T}} T^a \eta$. Finally, the exact polynomial identity
$$\sum_{a=1}^3 (\phi^{\mathsf{T}} T^a \eta)^2 = \frac{1}{4}\bigl(|\phi|^2 |\eta|^2 - (\phi^{\mathsf{T}}\eta)^2\bigr)$$
(formally proved in `lean/Sphaleron/Algebra.lean`, `higgs_gf_identity`) converts the Higgs potential into $\bigl(\lambda(h^2 - 1) + h^2/4\bigr)|\eta|^2 + (2\lambda - 1/4) h^2 (\hat{n} \cdot \vec{\eta})^2$. Thus $Q_{\mathrm{gf}}(\psi, \psi) = \langle \psi, H_{\mathrm{gf}} \psi \rangle_{L^2}$ is governed by the $13$-component matrix Schrödinger operator $H_{\mathrm{gf}} = -D_A^2 + W(x)$.

# Gauge domains, ghost splitting, and zero modes {#sec.ghost}

## Elliptic regularity of the ghost operator and orthogonal splitting {#sec.ghost-split}

Let $V := H^1(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ be the form domain equipped with the $L^2$ inner product $\langle \cdot, \cdot \rangle_{L^2}$, and let $\mathcal{G} := H^2(\mathbb{R}^3, \mathfrak{su}(2))$ be the space of infinitesimal gauge parameters. Since $A, \nabla A, \phi, \nabla \phi \in L^\infty(\mathbb{R}^3)$, the infinitesimal gauge map $T : \mathcal{G} \to V$, $T\chi = (-D_i \chi, \chi^a T^a \phi)$, is bounded from $H^2$ to $H^1$, and $G = T^* : V \to L^2(\mathbb{R}^3, \mathfrak{su}(2))$ is bounded from $H^1$ to $L^2$. Their composition is the Faddeev-Popov ghost operator
$$M \chi := G(T \chi) = -D_A^2 \chi + \frac{h(r)^2}{4}\chi. \tag{8}$$

```{=latex}
\begin{proposition}[Ghost spectral gap, $H^1$ splitting, and index transfer]\label{prop:ghost}
```

Assume $(A, \phi)$ satisfies the hypotheses of Proposition \ref{prop:crit} and $h(r) > 0$ for all $r > 0$. Then:

1. $M : H^2(\mathbb{R}^3, \mathfrak{su}(2)) \to L^2(\mathbb{R}^3, \mathfrak{su}(2))$ is a self-adjoint bounded isomorphism with $\sigma_{\mathrm{ess}}(M) = [1/4, \infty)$ and strictly positive spectral gap $\lambda_1(M) > 0$.
2. The operators $\pi_g := T M^{-1} G$ and $\pi_p := I - \pi_g$ are bounded complementary projections on $V = H^1$ giving an $L^2$-orthogonal topological direct sum $V = T(H^2) \oplus V_{\mathrm{phys}}$, where $V_{\mathrm{phys}} := \ker(G) \cap H^1$.
3. For all $\psi_1, \psi_2 \in V$ with $\chi_k = M^{-1} G \psi_k \in H^2$,
   $$Q_{\mathrm{gf}}(\psi_1, \psi_2) = Q(\pi_p \psi_1, \pi_p \psi_2) + \langle M \chi_1, M \chi_2 \rangle_{L^2}.$$
   Consequently $\mathrm{ind}(Q_{\mathrm{gf}}) = \mathrm{ind}_{\mathrm{phys}}(Q)$ and $\ker(Q_{\mathrm{gf}}) = \ker_{\mathrm{phys}}(Q) := \{ \psi \in V_{\mathrm{phys}} : Q(\psi, \varphi) = 0 \;\forall \varphi \in V \}$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.ghost
label: PROVED
-->

*Proof of Proposition \ref{prop:ghost}.* Compare $M$ with the constant-coefficient vacuum operator $M_\infty = -\Delta + 1/4$, which is self-adjoint on $H^2(\mathbb{R}^3, \mathfrak{su}(2))$ with $\sigma(M_\infty) = [1/4, \infty)$ and bounded inverse $M_\infty^{-1} : L^2 \to H^2$. Because $\partial_i A_i = 0$ identically,
$$M - M_\infty = -2 A_i \times \partial_i - A_i \times (A_i \times \cdot) + \frac{h(r)^2 - 1}{4},$$
whose coefficients vanish as $|x| \to \infty$ ($|A_i| = O(r^{-1})$, $|A_i|^2 = O(r^{-2})$, $h^2 - 1 = O(r^{-1} e^{-\mu_H r})$). On each bounded ball $B_R$, the embedding $H^2(B_R) \hookrightarrow H^1(B_R)$ is compact by Rellich-Kondrachov, while outside $B_R$ the operator norm of $\mathbf{1}_{|x| > R}(M - M_\infty) M_\infty^{-1}$ on $L^2$ tends to $0$ as $R \to \infty$. Thus $(M - M_\infty) M_\infty^{-1}$ is compact on $L^2(\mathbb{R}^3, \mathfrak{su}(2))$, so by Weyl's essential spectrum theorem [RS78] $\sigma_{\mathrm{ess}}(M) = [1/4, \infty)$ and the self-adjoint domain of $M$ is $H^2(\mathbb{R}^3, \mathfrak{su}(2))$. For every nonzero $\chi \in H^1(\mathbb{R}^3, \mathfrak{su}(2))$,
$$\langle \chi, M \chi \rangle_{L^2} = \int_{\mathbb{R}^3} \left(|D_A \chi|^2 + \frac{h(r)^2}{4}|\chi|^2\right) d^3x > 0$$
because $h(r) > 0$ for all $r > 0$. Hence $M$ has no eigenvalues in $(-\infty, 0]$, so $\lambda_1(M) > 0$ and $M : H^2 \to L^2$ has bounded inverse $M^{-1} : L^2 \to H^2$.

Boundedness of $G : H^1 \to L^2$, $M^{-1} : L^2 \to H^2$, and $T : H^2 \to H^1$ implies that $\pi_g = T M^{-1} G$ is a bounded projection on $V = H^1$ ($\pi_g^2 = T M^{-1}(G T) M^{-1} G = \pi_g$) with $\mathrm{Ran}(\pi_g) = T(H^2)$ and $\mathrm{Ran}(\pi_p) = \ker(\pi_g) = \ker(G) \cap H^1 = V_{\mathrm{phys}}$. For any $\chi \in H^2$ and $\varphi \in V_{\mathrm{phys}}$, $\langle T\chi, \varphi \rangle_{L^2} = \langle \chi, G\varphi \rangle_{L^2} = 0$, proving $L^2$-orthogonality.

For any $\chi \in C_c^\infty(\mathbb{R}^3, \mathfrak{su}(2))$ and $\psi \in V$, differentiating gauge invariance $E[\exp(t\chi) \cdot ((A, \phi) + s\psi)] = E[(A, \phi) + s\psi]$ at $s = t = 0$ yields the Ward identity $Q(T\chi, \psi) + DE[A, \phi](\delta_\chi \psi) = 0$. By Proposition \ref{prop:crit}, $DE[A, \phi] = 0$, so $Q(T\chi, \psi) = 0$. By density of $C_c^\infty$ in $H^2$ and continuity of $T : H^2 \to H^1$ and $Q$ on $H^1 \times H^1$, we have $Q(T\chi, \psi) = 0$ for all $\chi \in H^2$ and $\psi \in V$. Expanding $Q_{\mathrm{gf}}(\psi_1, \psi_2) = Q(\pi_p \psi_1 + T\chi_1, \pi_p \psi_2 + T\chi_2) + \langle G\psi_1, G\psi_2 \rangle_{L^2}$ gives $Q(\pi_p \psi_1, \pi_p \psi_2) + \langle M\chi_1, M\chi_2 \rangle_{L^2}$, where $B(\pi_g \psi, \pi_g \psi) := \|M\chi\|_{L^2}^2 \ge \lambda_1(M)^2 \|\chi\|_{L^2}^2 > 0$ whenever $\pi_g \psi \neq 0$. All hypotheses of the abstract transfer theorem in `lean/Sphaleron/GhostSplit.lean` (`kernel_eq_phys`, `neg_mode_projects_neg`, `neg_subspace_injective`) are therefore satisfied, proving $\mathrm{ind}(Q_{\mathrm{gf}}) = \mathrm{ind}_{\mathrm{phys}}(Q)$ and $\ker(Q_{\mathrm{gf}}) = \ker_{\mathrm{phys}}(Q)$. $\square$

## Exact physical zero modes in $K = 1$ {#sec.zero-modes}

Continuous spatial translations and global right custodial rotations generate six linearly independent physical zero modes of $Q_{\mathrm{gf}}$.

```{=latex}
\begin{proposition}[Six physical zero modes in $K = 1$]\label{prop:zero-modes}
```

Assume $(w, h)$ satisfies the hypotheses of Proposition \ref{prop:crit} with $a = -w''(0)/2 > 0$ and $b = h'(0) > 0$. Then:

1. **Translation triplet ($K = 1$ odd, dimension $3$).** For each $k \in \{1, 2, 3\}$, the gauge-covariant translation $\psi_{\mathrm{trans}, k} := (F_{ki}, D_k \phi)$ belongs to $V_{\mathrm{phys}} \setminus \{0\}$, transforms in the grand-spin $K = 1$ odd-parity five-component sector, and satisfies $Q_{\mathrm{gf}}(\psi_{\mathrm{trans}, k}, \cdot) = 0$.
2. **Custodial triplet ($K = 1$ even, dimension $3$).** For each $\omega \in \mathbb{R}^3 \setminus \{0\}$, letting $\delta_R(A, \phi) := (0, \omega^a R^a \phi)$, $\chi_\infty(\hat{n}) := \omega - 2(\omega \cdot \hat{n})\hat{n}$, and fixing a smooth radial cutoff $\zeta \in C^\infty([0, \infty))$ with $\zeta(r) = 0$ for $r \le 1$ and $\zeta(r) = 1$ for $r \ge 2$, the field $\psi_0 := \delta_R(A, \phi) - T(\zeta \chi_\infty)$ belongs to $C^\infty(\mathbb{R}^3) \cap H^2(\mathbb{R}^3) \subset V$, and its physical projection $\psi_{\mathrm{rot}}(\omega) := \pi_p \psi_0 \in V_{\mathrm{phys}}$ is nonzero, transforms in the grand-spin $K = 1$ even-parity six-component sector, and satisfies $Q_{\mathrm{gf}}(\psi_{\mathrm{rot}}(\omega), \cdot) = 0$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.zero-modes
label: PROVED
-->

*Proof of Proposition \ref{prop:zero-modes}.* For part 1, the gauge-covariant translation $(a_i = F_{ki}, \eta = D_k \phi)$ differs from the ordinary derivative $(\partial_k A_i, \partial_k \phi)$ by the infinitesimal gauge transformation $T(A_k)$, and satisfies $G(F_{ki}, D_k \phi)^a = (D_i F_{ki})^a - \phi^{\mathsf{T}} T^a D_k \phi = 0$ identically by the Yang-Mills equation of Proposition \ref{prop:crit}. In the $K = 1$ odd five-component radial block (Section \ref{sec.helicity}), the $k = 3$ mode reduces to
$$y_{\mathrm{trans}}(r) = \left(-w'(r),\; \frac{r h'(r)}{\sqrt{2}},\; \frac{1 - w(r)^2}{r},\; w'(r),\; \frac{h(r)(1 + w(r))}{2}\right)^{\mathsf{T}}.$$
Near $r = 0$, the second component is $(b/\sqrt{2}) r + O(r^3) \not\equiv 0$ since $b > 0$; as $r \to \infty$, $y_{\mathrm{trans}}$ decays exponentially, so $\psi_{\mathrm{trans}, k} \in V_{\mathrm{phys}} \setminus \{0\}$. Moreover $(-d^2/dr^2 + V_{K=1,\mathrm{odd}}) y_{\mathrm{trans}} = 0$ holds as an exact polynomial identity modulo (5), formalized over $\mathbb{Z}$ in `lean/Sphaleron/Algebra.lean` (`translation_zero_mode_components`) and cross-checked numerically to $1.50 \times 10^{-51}$ in `code/verify_zero_modes.py`.

For part 2, with the reflected asymptotic gauge parameter $\chi_\infty(\hat{n}) = \omega - 2(\omega \cdot \hat{n})\hat{n}$, we have $\chi_\infty(\hat{n}) \cdot \hat{n} = -\omega \cdot \hat{n}$ and $\chi_\infty(\hat{n}) \times \hat{n} = \omega \times \hat{n}$. By (2), $\chi_\infty^a T^a \hat{n} = \omega^a R^a \hat{n}$ identically on $S^2$, and the vacuum covariant derivative vanishes identically: $D_i^{\mathrm{vac}} \chi_\infty = \partial_i \chi_\infty + \frac{2}{r}(e_i \times \hat{n}) \times \chi_\infty = 0$. Both identities are formally proved in `lean/Sphaleron/Algebra.lean` (`custodial_vac_cancel`, `custodial_cov_deriv_vac`). Consequently, $\psi_0 = (D_i(\zeta \chi_\infty), (1 - \zeta) h \omega^a R^a \hat{n})$ equals $(0, \omega^a R^a \phi)$ on $r \le 1$ (smooth at $0$), while on $r \ge 2$ its Higgs component vanishes identically and its gauge component $D_i \chi_\infty = -\frac{1 + w(r)}{r}(e_i \times \hat{n}) \times \chi_\infty$ decays exponentially as $O(r^{-1} e^{-r/2})$. Hence $\psi_0 \in C^\infty(\mathbb{R}^3) \cap H^2(\mathbb{R}^3) \subset V$. Under $\mathrm{SO}(3)_{\mathrm{diag}}$, $\omega \mapsto \psi_0(\omega)$ transforms as a $K = 1$ vector; under $\Pi_0$, $\chi_\infty(-\hat{n}) = \chi_\infty(\hat{n})$ while $\hat{n} \mapsto -\hat{n}$ flips the sign of both $R^a \hat{n}$ and $D_i \chi_\infty$, giving odd orbital parity $L \in \{1, 3\}$, which is the $K = 1$ even-parity label ($L \equiv K \pmod 2$).

Because neither $\delta_R(A, \phi)$ nor $T(\zeta \chi_\infty)$ decays individually at infinity, we establish $Q(\psi_0, \varphi) = 0$ by local Ward identities against arbitrary compactly supported tests $\varphi = (a, \eta) \in C_c^\infty(\mathbb{R}^3, \mathbb{R}^9 \oplus \mathbb{R}^4)$ with $\mathrm{supp}(\varphi) \subset B_R$. Choose a cutoff $\rho_R \in C_c^\infty(\mathbb{R}^3)$ with $\rho_R \equiv 1$ on $B_{R+1}$. Because $e^{t \omega^a R^a}$ is orthogonal on $\mathbb{R}^4$ and commutes with the left-gauge generators $T^a$, it leaves $|D_i^{(A+sa)}(\phi + s\eta)|$ and $|\phi + s\eta|$ invariant pointwise everywhere (in particular preserving $|\phi(x)| = h(r)$ without requiring $h(r) = 1$ outside $B_R$). Consequently, the energy difference $E[A + s a,\, e^{t \omega^a R^a}(\phi + s\eta)] - E[A, \phi]$ integrates only over $\mathrm{supp}(\varphi) \subset B_R$, is finite, and is independent of $t$; differentiating at $s = t = 0$ gives the full local custodial Ward identity $Q_{\mathrm{loc}}(\delta_R(A, \phi), \varphi) + DE[A, \phi](0, \omega^a R^a \eta) = 0$, hence $Q_{\mathrm{loc}}(\delta_R(A, \phi), \varphi) = 0$ by Proposition \ref{prop:crit}. Likewise, since $\rho_R \equiv 1$ on a neighborhood of $\mathrm{supp}(\varphi)$ and $\rho_R \zeta \chi_\infty \in C_c^\infty(\mathbb{R}^3, \mathfrak{su}(2))$, the local gauge Ward identity gives $Q_{\mathrm{loc}}(T(\zeta \chi_\infty), \varphi) = Q(T(\rho_R \zeta \chi_\infty), \varphi) = -DE[A, \phi](\delta_{\rho_R \zeta \chi_\infty}\varphi) = 0$. Subtracting yields $Q(\psi_0, \varphi) = 0$ for all $\varphi \in C_c^\infty(\mathbb{R}^3)$. Since $\psi_0 \in H^1(\mathbb{R}^3)$ and $Q$ is continuous on $H^1 \times H^1$, density of $C_c^\infty(\mathbb{R}^3)$ in $H^1(\mathbb{R}^3)$ implies $Q(\psi_0, \varphi) = 0$ for all $\varphi \in V$.

Setting $\xi := M^{-1}(G \psi_0) \in H^2(\mathbb{R}^3, \mathfrak{su}(2))$ and $\psi_{\mathrm{rot}} := \pi_p \psi_0 = \psi_0 - T\xi \in V_{\mathrm{phys}}$, Proposition \ref{prop:ghost} gives $Q_{\mathrm{gf}}(\psi_{\mathrm{rot}}, \cdot) = 0$, and $G_{\mathrm{sym}}$-equivariance of $\pi_p$ keeps $\psi_{\mathrm{rot}}$ in the $K = 1$ even six-component sector. Finally, suppose for contradiction that $\psi_{\mathrm{rot}} = 0$. Writing $\chi_{\mathrm{tot}} := \zeta \chi_\infty + \xi$, the gauge component of $\delta_R(A, \phi) = T(\chi_{\mathrm{tot}})$ gives $D_i \chi_{\mathrm{tot}} = 0$ on $\mathbb{R}^3$, hence $[F_{ij}, \chi_{\mathrm{tot}}] = [D_i, D_j]\chi_{\mathrm{tot}} = 0$ everywhere. Near $r = 0$, $w(r) = 1 - a r^2 + O(r^4)$ with $a > 0$, so $w'(r)/r \to -2a \neq 0$ and $(w(r)^2 - 1)/r^2 \to -2a \neq 0$ as $r \to 0^+$. Thus on a punctured ball $0 < |x| < \varepsilon$, the three curvature matrices $F_{12}, F_{23}, F_{31}$ span all of $\mathfrak{su}(2)$. Since $\mathfrak{su}(2)$ has trivial center, $\chi_{\mathrm{tot}} = 0$ on $0 < |x| < \varepsilon$; because $\partial_i |\chi_{\mathrm{tot}}|^2 = 2\langle D_i \chi_{\mathrm{tot}}, \chi_{\mathrm{tot}} \rangle = 0$, this forces $\chi_{\mathrm{tot}} \equiv 0$ on $\mathbb{R}^3$. Yet $\xi \in H^2(\mathbb{R}^3) \subset C_0(\mathbb{R}^3)$ implies $\lim_{|x| \to \infty} |\chi_{\mathrm{tot}}(x)| = |\chi_\infty(\hat{n})| = |\omega| > 0$, a contradiction. Therefore $\psi_{\mathrm{rot}}(\omega) \neq 0$ for every $\omega \neq 0$. $\square$

# Helicity decomposition and high-spin tail positivity {#sec.helicity}

## Unitary body-frame reduction and completeness {#sec.body-frame}

Apply the unitary radial rescaling $U_{\mathrm{rad}} : L^2(\mathbb{R}^3, \mathbb{R}^{13}; r^2 dr\,d\Omega) \to L^2((0, \infty) \times S^2, \mathbb{R}^{13}; dr\,d\Omega)$, $(U_{\mathrm{rad}}\psi)(r, \Omega) = r \psi(r, \Omega)$, under which $-\partial_r^2 - (2/r)\partial_r$ transforms unitarily into $-\partial_r^2$. Rotate into the spherical body frame $(e_\theta, e_\varphi, e_r = \hat{n})$ via the $\mathrm{SO}(3)$ rotation $R(\theta, \varphi) = \exp(\varphi J_3)\exp(\theta J_2)$ acting simultaneously on spatial indices (spin-$1$ generator $(S_a)_{bc} = -i\varepsilon_{abc}$), gauge isospin indices (same spin-$1$ generator $S_a$ in the adjoint representation), and Higgs indices (diagonal generator $i(T + R)$, which fixes $e_0$ and rotates $(e_1, e_2, e_3)$ as a vector so $\phi = h(r) e_3$ is constant).

Define the $13 \times 13$ Hermitian internal generators $\widetilde{T}_a = \mathrm{diag}(I_3 \otimes S_a, i T^a)$, $\widetilde{S}_a = \mathrm{diag}(S_a \otimes I_3, i R^a)$, and total internal helicity $\Sigma_a = \widetilde{T}_a + \widetilde{S}_a$ ($a \in \{1, 2, 3\}$). In the moving frame $(e_\theta, e_\varphi, e_r)$, the hedgehog gauge connection (3) has $A_r = 0$, $r A_\theta = -(1 - w) T^2$, and $r A_\varphi = (1 - w) T^1$, so $r A_\Omega = (1 - w)\hat{n} \times T$. Under the frame rotation $R(\theta, \varphi)$, the orbital angular momentum $L = -i x \times \nabla$ shifts by the frame spin connection $-\Sigma$, so the transverse covariant angular momentum $(-i x \times D)_\perp$ (a quarter-turn of the tangential covariant derivative $-i r D_\Omega$, having the same square $-r^2 D_\Omega^2$) has body-frame components $K_\perp - \Sigma_\perp + (1 - w)\widetilde{T}_\perp = K_\perp - \widetilde{S}_\perp - w \widetilde{T}_\perp$, where $K = L + \Sigma$ is the grand-spin operator and subscript $\perp$ denotes the two transverse body-frame components $(x, y) = (\theta, \varphi)$. Squaring yields the exact angular operator
$$C(w) = (K_\perp - \widetilde{S}_\perp - w \widetilde{T}_\perp)^2 = A_0 + w A_1 + w^2 A_2, \tag{9}$$
where $K_\perp^2 = K(K+1) - \Sigma_z^2$, $A_0 = K_\perp^2 - 2 K_\perp \cdot \widetilde{S}_\perp + \widetilde{S}_\perp^2$, $A_1 = -2 K_\perp \cdot \widetilde{T}_\perp + \{\widetilde{S}_\perp, \widetilde{T}_\perp\}$, and $A_2 = \widetilde{T}_\perp^2$. In the same body frame, the magnetic-moment term $2\varepsilon_{abc} F_{ij}^a$ becomes $-(2(w^2 - 1)/r^2) S_z T_z - (2 w'/r)(S_x T_x + S_y T_y)$ (writing $S_p := S_x T_x + S_y T_y$), while the algebraic gauge-Higgs mixing $4 a_i^a (D_i \phi)^{\mathsf{T}} T^a \eta = -4 a_i^a \eta^{\mathsf{T}} T^a (D_i \phi)$ becomes $h'(r) C_{h'} + (h(1+w)/(2r)) C_{pe}$, where $(C_{h'})_{3a,\mu} = -2(T^a e_3)_\mu$ and $(C_{pe})_{ia,\mu} = -2(T^a e_i)_\mu$ for $i \in \{1, 2\}$ (symmetrized between gauge and Higgs blocks).

Let $\{|\lambda\rangle\}$ be the orthonormal eigenbasis of $\Sigma_z$ on $\mathbb{C}^{13}$ constructed from spherical spin-$1$ states $|\pm 1\rangle = (\mp e_1 - i e_2)/\sqrt{2}$, $|0\rangle = e_3$: its spectrum is $\{-2, -1, 0, +1, +2\}$ with multiplicities $1, 3, 5, 3, 1$ (explicitly: $g_{0,0}, g_{+,-}, g_{-,+}, h_0, h_r$ for $\lambda = 0$; $g_{\pm,0}, g_{0,\pm}, h_\pm$ for $\lambda = \pm 1$; and $g_{\pm,\pm}$ for $\lambda = \pm 2$). By the Peter-Weyl theorem on $\mathrm{SU}(2)$ [BtD85], the spin-weighted spherical harmonics $\sqrt{(2K+1)/(4\pi)}\,D^K_{m,\lambda}(\varphi, \theta, 0)^* |\lambda\rangle$ ($K \ge 0$, $-K \le m \le K$, $|\lambda| \le K$) form a complete orthonormal basis of $L^2(S^2, \mathbb{C}^{13})$. On the conjugated Wigner $D$-functions $D^K_{m,\lambda}(\varphi, \theta, 0)^*$, the body-frame ladder operator $K_- = K_x - i K_y$ raises the right index $\lambda \mapsto \lambda + 1$ with factor $\sqrt{K(K+1) - \lambda(\lambda + 1)}$, while $K_+ = K_x + i K_y$ lowers $\lambda \mapsto \lambda - 1$ with factor $\sqrt{K(K+1) - \lambda(\lambda - 1)}$ (giving exact ladder factors $k_1 = \sqrt{K(K+1)}$ for $\lambda = 0 \leftrightarrow \pm 1$ and $k_2 = \sqrt{(K-1)(K+2)}$ for $\lambda = \pm 1 \leftrightarrow \pm 2$). Writing $K_\perp \cdot G_\perp = \frac{1}{2}(K_- G_+ + K_+ G_-)$ with $G_\pm = G_x \pm i G_y$, the raising matrix element from $|\lambda\rangle$ to $|\lambda + 1\rangle$ is $\frac{1}{2}\sqrt{K(K+1) - \lambda(\lambda + 1)}\,\langle \lambda + 1 | G_+ | \lambda \rangle$, with its Hermitian adjoint for the lowering entry (matching `KG` in `code/verify_blocks_symbolic.py`).

Passing to the real parity-adapted orthonormal basis $V_K$ given by
$$\text{even }(L \equiv K \pmod 2):\quad g_{0,0},\;\frac{g_{+,-}+g_{-,+}}{\sqrt{2}},\; h_0;\quad \frac{g_{+,0}+g_{-,0}}{\sqrt{2}},\;\frac{g_{0,+}+g_{0,-}}{\sqrt{2}},\;\frac{i(h_+-h_-)}{\sqrt{2}};\quad \frac{g_{+,+}+g_{-,-}}{\sqrt{2}},$$
$$\text{odd }(L \equiv K+1 \pmod 2):\quad \frac{i(g_{+,-}-g_{-,+})}{\sqrt{2}},\; h_r;\quad \frac{i(g_{+,0}-g_{-,0})}{\sqrt{2}},\;\frac{i(g_{0,+}-g_{0,-})}{\sqrt{2}},\;\frac{h_++h_-}{\sqrt{2}};\quad \frac{i(g_{+,+}-g_{-,-})}{\sqrt{2}}$$
(truncated to $|\lambda| \le K$), every operator decouples identically into two real-symmetric blocks of dimensions $(3, 2)$ for $K = 0$, $(6, 5)$ for $K = 1$, and $(7, 6)$ for all $K \ge 2$. Because points have zero $H^1$-capacity in $\mathbb{R}^3$, $C_c^\infty(\mathbb{R}^3 \setminus \{0\}, \mathbb{R}^{13})$ is a form core of $Q_{\mathrm{gf}}$ on $H^1(\mathbb{R}^3, \mathbb{R}^{13})$; under $U_{\mathrm{rad}}$ and the Peter-Weyl expansion, finite linear combinations of $u_{K,m,\pm}(r) Y_{K,m,\pm}(\Omega)$ with $u_{K,m,\pm} \in C_c^\infty((0, \infty))$ form a core of $Q_{\mathrm{gf}}$, proving that $H_{\mathrm{gf}}$ is unitarily equivalent to the orthogonal direct sum $\bigoplus_{K \ge 0}\bigoplus_{m=-K}^K (H_{K,\mathrm{even}} \oplus H_{K,\mathrm{odd}})$ of the radial Friedrichs extensions (Section \ref{sec.friedrichs}).

Crucially, because $\max|\mathrm{spec}(\Sigma_z)| = 2$, for every $K \ge 2$ all $13$ helicity states satisfy $|\lambda| \le K$, so the body-frame potential matrix $W_K(r)$ stabilizes identically for all $K \ge 2$. The exact symbolic script `code/verify_blocks_symbolic.py` (`results/verify_blocks_symbolic.txt`, zero floating-point approximation) verifies Eq. (9) and proves exact zero-residual symbolic equality between the body-frame derivation above and all ten real-symmetric coefficient matrices ($A_0, A_1, A_2, P_a, P_h, P_r, S_z T_z, S_p, C_{h'}, C_{pe}$) parsed directly from the C source `code/sph_blocks.h` for both parities at $K = 0$, $K = 1$, general symbolic $K \ge 2$, and explicit $K = 2, 3, 4, 5$ ($140/140$ exact matrix identities). For the five low-spin ODE blocks ($K=0$ even/odd, $K=1$ even/odd, $K=2$ even), `lean/Sphaleron/Algebra.lean` (`Q_k0e_exact` through `Q_k2e_exact`, zero axioms) verifies unnormalized column matrices $\widetilde{Q}_{K,\pm}$ over $\mathbb{Z}[\sqrt{2}, \sqrt{3}]$ with exact integer column squared norms $d_i$ (ranging over $\{1, 2, 3, 5, 6, 15, 42, 45, 70\}$) satisfying $\widetilde{Q}_{K,\pm}^{\mathsf{T}} \widetilde{Q}_{K,\pm} = \mathrm{diag}(d_i)$ and $\widetilde{Q}_{K,\pm}^{\mathsf{T}} C_K(1) \widetilde{Q}_{K,\pm} = \mathrm{diag}(d_i L_i(L_i + 1))$; dividing column $i$ by $\sqrt{d_i}$ yields the orthogonal matrix $Q_{K,\pm}$ satisfying $Q_{K,\pm}^{\mathsf{T}} C_K(1) Q_{K,\pm} = \mathrm{diag}(L_i(L_i + 1))$ (note that $C_K(1)$ itself is not diagonal in the parity basis, e.g. $(C_0(1))_{01} = 2\sqrt{2}$ in $K = 0$ even). Exact symbolic equality of the normalized $Q_{K,\pm}$ parsed from `code/sph_blocks.h` is also verified with zero residual in `code/verify_blocks_symbolic.py` and numerically to $< 10^{-44}$ in `code/verify_arb_mpmath.py`.

## Analytic positivity for all $K \ge 5$ {#sec.tail}

The stabilization of $W_K(r)$ at $K = 2$ reduces infinitely many high-spin sectors to a single scalar constant $c_1(\rho) := \sup_{r > 0} \lambda_{\max}\bigl(-r^2 W_{K=2}(r)\bigr)$.

```{=latex}
\begin{proposition}[Uniform positivity for all $K \ge 5$]\label{prop:tail}
```

Assume $(w, h)$ satisfies $-1 < w(r) < 1$ for all $r > 0$, $W_{K=2}(r) > 0$ on $[R_\infty, \infty)$ (with $R_\infty = 14$), and $r^2 W_{K=2}(r) \ge -c_1 I_{13}$ for all $r \in (0, R_\infty]$ with
$$c_1 < \frac{57}{4} - 4\sqrt{6} \approx 4.45204103.$$
Then $r^2 W_{K=2}(r) \ge -c_1 I_{13}$ holds globally on $(0, \infty)$, and for every grand-spin $K \ge 5$ and both parities, the radial operator $H_{K,\pm} = -d^2/dr^2 + C_K(w(r))/r^2 + W_K(r)$ is strictly positive definite at zero on its Friedrichs form domain.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.tail
label: PROVED
-->

*Proof of Proposition \ref{prop:tail}.* Because $W_{K=2}(r) > 0$ on $[R_\infty, \infty)$, we have $r^2 W_{K=2}(r) > 0 \ge -c_1 I_{13}$ on $[R_\infty, \infty)$ as well (in `code/sph_spectral.h`, `certify_inf_potential_pos` bounds $W_{K=2}(r)$ itself strictly above $0$ on $[14, \infty)$ by lower-bounding its diagonal part minus the operator norm of the decaying off-diagonal perturbation), so the global bound $r^2 W_{K=2}(r) \ge -c_1 I_{13}$ follows on all of $(0, \infty)$ and $V_K(r) = C_K(w(r))/r^2 + W_K(r) \ge W_K(r) > 0$ on $[R_\infty, \infty)$ since $C_K(w) \ge 0$.

At $w = +1$, $A_i = 0$ so $C_K(+1) = L^2 \ge (K - 2)(K - 1) I$ for all $K \ge 2$ because $|\Sigma| \le 2$. At $w = -1$, $A_i^{\mathrm{vac}} = (2/r)\varepsilon_{aij}\hat{n}_j = U_{\mathrm{hh}}^{-1} \partial_i U_{\mathrm{hh}}$ is pure gauge with the hedgehog gauge transformation $U_{\mathrm{hh}}(x) = i(\hat{n} \cdot \tau) \in \mathrm{SU}(2)$. For any spatial rotation $R \in \mathrm{SO}(3)$, letting $g_R \in \mathrm{SU}(2)$ be either lift of $R$ under $\mathrm{SU}(2) \to \mathrm{SO}(3)$ so that $g_R(\hat{n} \cdot \tau)g_R^{-1} = (R\hat{n}) \cdot \tau$, we have $U_{\mathrm{hh}}(R x) = g_R U_{\mathrm{hh}}(x) g_R^{-1}$. Hence gauge transformation by $U_{\mathrm{hh}}$ (acting by $\mathrm{Ad}(U_{\mathrm{hh}})$ on adjoint gauge perturbations and by left multiplication by $U_{\mathrm{hh}}$ on the Higgs doublet) commutes with the diagonal grand-spin action of $\mathrm{SO}(3)$ and defines a unitary equivalence within each fixed-$K$ sector mapping $C_K(-1)$ onto $C_K(+1) = L^2$. Therefore $C_K(\pm 1) \ge (K - 2)(K - 1) I$ for all $K \ge 2$.

At any $r > 0$, since $-1 < w(r) < 1$, pick the nearer vacuum endpoint $\sigma = \mathrm{sign}(w(r)) \in \{-1, +1\}$ (taking $\sigma = +1$ if $w(r) = 0$), so $s := |w(r) - \sigma| = 1 - |w(r)| \in [0, 1]$. Writing $C_K(w) = (X_\sigma - (w - \sigma)\widetilde{T}_\perp)^2$ with $X_\sigma^2 = C_K(\sigma) \ge (K - 2)(K - 1) I$ and $\|\widetilde{T}_\perp\|^2 \le 2$ (where `higgs_Tperp_sq_eq_half` in `lean/Sphaleron/Algebra.lean` proves $-((2T^1)^2 + (2T^2)^2) = 2 I_4$ over $\mathbb{Z}$, `gauge_Tperp_le_two` at `Algebra.lean:181` proves the integer sum-of-squares inequality $v_0^2 + v_1^2 + 2 v_2^2 \le 2(v_0^2 + v_1^2 + v_2^2)$ over $\mathbb{Z}$, and the real operator norm bound $\|\widetilde{T}_\perp\|^2 \le 2$ on $\mathbb{C}^{13}$ follows by the same sum of squares on $\mathbb{C}^9$ and is also verified via the exact symbolic spectrum $\{2, 1, 1/2\}$ of $\widetilde{T}_\perp^2$ in `code/verify_blocks_symbolic.py`), Cauchy-Schwarz and the reverse-triangle quadratic inequality (`reverse_triangle_quad` in `lean/Sphaleron/TailBound.lean`) yield
$$C_K(w(r)) \ge \bigl(\sqrt{(K - 2)(K - 1)} - \sqrt{2}\bigr)^2 I \qquad \text{for all } K \ge 5.$$
On the finite interval $(0, R_\infty)$ ($R_\infty = 14$), integrating the pointwise identity $\bigl|u' - u/(2r)\bigr|^2 = |u'|^2 - |u|^2/(4 r^2) - \frac{d}{dr}(|u|^2/(2r))$ for any $u \in C_c^\infty((0, \infty), \mathbb{R}^n)$ gives the finite-interval Hardy inequality [HLP52] with a nonnegative endpoint term:
$$\int_0^{14} |u'|^2 dr \ge \frac{1}{4}\int_0^{14} \frac{|u|^2}{r^2}\,dr + \frac{|u(14)|^2}{28} \ge \frac{1}{4}\int_0^{14} \frac{|u|^2}{r^2}\,dr,$$
which extends by density to all $u \in D(q_{K,\pm}) \subset H_0^1((0, \infty))$. Since $(K-2)(K-1) \ge 12$ for all $K \ge 5$,
$$\bigl(\sqrt{(K - 2)(K - 1)} - \sqrt{2}\bigr)^2 + \frac{1}{4} \ge \bigl(\sqrt{12} - \sqrt{2}\bigr)^2 + \frac{1}{4} = \frac{57}{4} - 4\sqrt{6} > c_1.$$
Hence for every nonzero $u \in D(q_{K,\pm})$,
$$\langle u, H_{K,\pm} u \rangle \ge \left(\frac{57}{4} - 4\sqrt{6} - c_1\right)\int_0^{14} \frac{|u|^2}{r^2}\,dr + \frac{|u(14)|^2}{28} + \int_{14}^\infty \bigl(|u'|^2 + u^{\mathsf{T}} W_K u\bigr)\,dr > 0.$$
Separately, `tail_threshold_all_K_ge_5` (`lean/Sphaleron/TailBound.lean`) certifies $\frac{57}{4} - 4\sqrt{6} > 4.452$, so our certified C99 bound $c_1 < 4.19 < 4.452$ across $[1.4, 1.7]$ strictly implies the hypothesis $c_1 < \frac{57}{4} - 4\sqrt{6}$. $\square$

# Infinite-domain profile certification and branch continuation {#sec.profile}

## Origin Fuchsian contraction on $[0, R_0]$ {#sec.origin}

Set $R_0 = 1/4$ and $u(r) = 1 - w(r)$. Substituting $w = 1 - u$ into (5) yields the Fuchsian Euler-operator system
$$r^2 u'' - 2 u = F_u(r, u, h) := -3 u^2 + u^3 - \frac{1}{4} r^2 h^2 (2 - u), \tag{10}$$
$$r^2 h'' + 2 r h' - 2 h = F_h(r, u, h) := h\left(-2 u + \frac{1}{2} u^2\right) + \lambda r^2 h(h^2 - 1). \tag{11}$$
Expanding $u(r) = P_u(r) + r^{2N+2}\alpha(r)$ and $h(r) = P_h(r) + r^{2N+1}\beta(r)$ with exact degree-$2N$ and degree-$(2N-1)$ Fuchsian power series $P_u, P_h$ ($N = 8$, up to $r^{16}$ and $r^{15}$) parameterized by $(a, b) = (u_2, h_1)$, the residuals $\widetilde{F}_u := F_u - (r^2 P_u'' - 2 P_u) = O(r^{2N+2})$ and $\widetilde{F}_h := F_h - (r^2 P_h'' + 2 r P_h' - 2 P_h) = O(r^{2N+1})$ satisfy the exact Volterra integral equations obtained by inverting the Euler operators (fundamental solutions $\{r^2, r^{-1}\}$ and $\{r, r^{-2}\}$):
$$\alpha(r) = r^{-(2N+2)} \int_0^r \frac{(r/t)^2 - t/r}{3 t}\,\widetilde{F}_u(t)\,dt, \qquad \beta(r) = r^{-(2N+1)} \int_0^r \frac{r/t - (t/r)^2}{3 t}\,\widetilde{F}_h(t)\,dt. \tag{12}$$
Both kernels are strictly nonnegative on $0 < t \le r$. For any continuous residuals obeying $|\widetilde{F}_u(t)| \le M_u t^{2N+2}$ and $|\widetilde{F}_h(t)| \le M_h t^{2N+1}$ on $[0, R_0]$, integrating termwise yields the exact common weighted operator norm
$$\frac{1}{3}\left(\frac{1}{2N} - \frac{1}{2N+3}\right) = \frac{1}{(2N)(2N+3)} = \frac{1}{304} \qquad (N = 8)$$
on $C^0([0, R_0])$. In `code/sph_profile.h` (`origin_eval_jet`), rigorous polynomial-tail majorants certify self-map and contraction ($L_{\mathrm{op}} < 1/2$) in the weighted Banach space, and implicit differentiation of the fixed point yields certified interval enclosures for both $(w, w', h, h')(R_0)$ and the Jacobian $\partial(w, w', h, h')(R_0) / \partial(a, b)$.

## Stable-manifold contraction at infinity on $[R_\infty, \infty)$ {#sec.infinity}

Set $R_\infty = 14$, $p(r) = 1 + w(r)$, and $Q(r) = r(1 - h(r))$. Direct substitution of $w = -1 + p$ and $h = 1 - Q/r$ into (5) transforms the sphaleron equations into the perturbed linear system
$$p'' - \left(\frac{1}{4} + \frac{2}{r^2}\right) p = N_p(r, p, Q), \qquad Q'' - \mu_H^2 Q = N_Q(r, p, Q), \tag{13}$$
with exact nonlinearities
$$N_p(r, p, Q) = \frac{p^3 - 3 p^2}{r^2} + \left(\frac{Q^2}{4 r^2} - \frac{Q}{2 r}\right) p, \qquad N_Q(r, p, Q) = -\left(1 - \frac{Q}{r}\right)\frac{p^2}{2 r} - \frac{\lambda}{r}\left(3 Q^2 - \frac{Q^3}{r}\right). \tag{14}$$
The homogeneous $p$-equation has exact fundamental solutions $u_-(r) = (1 + 2/r) e^{-(r - R_\infty)/2}$ and $u_+(r) = (1 - 2/r) e^{+(r - R_\infty)/2}$ with constant Wronskian $W(u_-, u_+) = 1$, while the homogeneous $Q$-equation has fundamental solutions $e^{\mp \mu_H(r - R_\infty)}$ with Wronskian $2\mu_H$. Decaying solutions with linear amplitudes $(p_0, Q_0)$ at $R_\infty$ solve the Green-kernel fixed-point system
$$p(r) = p_0 \frac{u_-(r)}{u_-(R_\infty)} - u_-(r)\int_{R_\infty}^r u_+(t) N_p(t)\,dt - u_+(r)\int_r^\infty u_-(t) N_p(t)\,dt, \tag{15}$$
$$\begin{aligned}
Q(r) = Q_0 e^{-\mu_H(r - R_\infty)} - \frac{1}{2\mu_H}\Bigl[ &e^{-\mu_H(r - R_\infty)}\int_{R_\infty}^r e^{+\mu_H(t - R_\infty)} N_Q(t)\,dt \\
&+ e^{+\mu_H(r - R_\infty)}\int_r^\infty e^{-\mu_H(t - R_\infty)} N_Q(t)\,dt \Bigr].
\end{aligned} \tag{16}$$
In the weighted Banach norm $\|(p, Q)\| := \max\bigl(\sup_{r \ge R_\infty} e^{(r - R_\infty)/2}|p(r)|,\; \sup_{r \ge R_\infty} e^{\mu_H(r - R_\infty)}|Q(r)|\bigr)$ (valid for $1/2 < \mu_H < 0.99$, which covers $\rho \in [1.4, 1.7]$ since $\mu_H = \rho/2 \in [0.70, 0.85]$), each nonlinear term is bounded by a decaying exponential $C e^{-\gamma(t - R_\infty)}$ with $\gamma \in \{1,\, \frac{1}{2} + \mu_H\}$ for $N_p$ and $\gamma \in \{1,\, 2\mu_H\}$ for $N_Q$. Evaluating the resulting integrals of decaying exponentials over $[R_\infty, r]$ and $[r, \infty)$ (matching `code/sph_profile.h`, lines 486-521) bounds the weighted $p$-operator by $(1 + 2/R_\infty)\bigl(\frac{1}{\gamma - 1/2} + \frac{1}{\gamma + 1/2}\bigr)$ and the weighted $Q$-operator by $\frac{1}{2\mu_H}\bigl(\frac{1}{\gamma - \mu_H} + \frac{1}{\gamma + \mu_H}\bigr)$. Hence `inf_eval_jet` in `code/sph_profile.h` requires zero calls to `exp()`, uses strict directed-rounding interval reciprocals throughout, certifies $L_{\mathrm{tail}} < 1/4$, and extracts certified enclosures of $(w, w', h, h')(R_\infty)$ and $\partial(w, w', h, h')(R_\infty)/\partial(p_0, Q_0)$ by implicit differentiation.

## Three-leg shooting, Krawczyk slabs, and benchmark attachment {#sec.krawczyk}

Across the interior $[R_0, R_\infty] = [0.25, 14.0]$, three shooting legs ($[0.25, 1.0]$ in $96$ steps of $dt = 1/128$, $[1.0, 4.5]$ in $112$ steps of $dt = 1/32$, $[4.5, 9.0]$ in $144$ steps of $dt = 1/32$, and backward $[14.0, 9.0]$ in $160$ steps of $dt = -1/32$, totaling $512$ exact dyadic steps) are integrated by an order-$8$ interval Taylor method (degree-$7$ Taylor polynomial plus $O(h^8)$ remainder) with Lohner mean-value centering. An eight-dimensional weighted Krawczyk operator [Kra69] on $x = (a, b, w(4.5), w'(4.5), h(4.5), h'(4.5), p_0, Q_0)$ certifies existence and local uniqueness inside an archived box $X^{(s)} \subset \mathbb{R}^8$ on each of the $300$ exact rational slabs
$$I_s = \left[\frac{4200 + 3s}{3000},\; \frac{4200 + 3(s+1)}{3000}\right], \qquad s = 0, 1, \dots, 299.$$

To establish continuous dependence on $\rho$ within each slab $I_s$ before gluing adjacent slabs, pass on $[R_\infty, \infty)$ to the rescaled unknowns $\widetilde{p}(r) := e^{(r - R_\infty)/2} p(r)$ and $\widetilde{Q}(r) := e^{\mu_H(r - R_\infty)} Q(r)$, which live in the single $\rho$-independent Banach space $C_b^0([R_\infty, \infty), \mathbb{R}^2)$ under the uniform $\sup$ norm. Because the transformed Green-kernel fixed-point operator depends continuously on $(p_0, Q_0, \rho)$ and is a uniform contraction ($L_{\mathrm{tail}} < 1/4$) across $I_s$, its unique fixed point and boundary values $(w, w', h, h')(R_\infty; p_0, Q_0, \rho)$ depend continuously on $(p_0, Q_0, \rho)$. Likewise, the origin Volterra contraction on the fixed space $C^0([0, R_0], \mathbb{R}^2)$ yields continuous dependence of $(w, w', h, h')(R_0; a, b, \rho)$, and smooth ODE dependence across $[R_0, R_\infty]$ makes the eight-dimensional shooting map $F(x, \rho)$ continuous on $X^{(s)} \times I_s$. Since the Krawczyk contractor maps $X^{(s)}$ into itself with uniform contraction norm $\le 0.5205 < 1$ across $I_s$, the uniform contraction principle implies that the unique root $x^*(\rho) \in X^{(s)}$ varies continuously with $\rho \in I_s$. At every shared rational endpoint $\rho_s = (4200 + 3s)/3000$ ($s = 1, \dots, 299$), `certify_endpoint_continuation` certifies a point-parameter Krawczyk box $X_{\mathrm{pt}}$ and verifies componentwise for all eight coordinates that $X_{\mathrm{pt}} \subset X^{(s-1)} \cap X^{(s)}$ (recorded as `cont=1` per slab in `results/slabs300_O2_all.txt`); by local uniqueness in both adjacent boxes, the left and right slab branches coincide identically at every junction, proving a single continuous branch on $[1.4, 1.7]$.

Moreover, at each of the three benchmark points $\rho \in \{14/10, 1558/1000, 17/10\}$ (which satisfy exact integer membership in covering slabs $s = 0$, $s = 158$, and $s = 299$, respectively), `code/sph_cert.c` verifies full eight-coordinate point-box containment $X_{\mathrm{pt}} \subset X^{(s)}$ both in `--points` mode and directly against the live continued-branch slab boxes inside `--slabs 300 0 300`. Thus the tighter two-sided eigenvalue brackets at $\rho \in \{1.4, 1.558, 1.7\}$ attach rigorously to the exact same continued sphaleron branch. On every slab, the certifier proves $-1 < w(r) < 1$ and $h(r) > 0$ for all $r \in (0, \infty)$ (with $w'(r) < 0$ and $h'(r) > 0$ on $(0, 1/4]$).

The strict upper bound $h(r) < 1$ on $(0, \infty)$ then follows directly from the Higgs equation (5) by an interior maximum argument: since $h(0) = 0 < 1$ (excluding $r = 0$) and $\lim_{r \to \infty} h(r) = 1$, if $h$ ever attained a value $\ge 1$ on $(0, \infty)$ then $h$ would attain a global maximum $h(r_{\max}) \ge 1$ at an interior point $r_{\max} \in (0, \infty)$ where $h'(r_{\max}) = 0$ and $h''(r_{\max}) \le 0$. Yet (5) gives $h''(r_{\max}) = h(r_{\max})(1 + w(r_{\max}))^2/(2 r_{\max}^2) + \lambda h(r_{\max})(h(r_{\max})^2 - 1) > 0$ because $-1 < w(r_{\max}) < 1$, $h(r_{\max}) \ge 1$, and $\lambda > 0$, a contradiction. Thus $-1 < w(r) < 1$ and $0 < h(r) < 1$ hold globally on $(0, \infty)$, providing the uniform inputs required by Propositions \ref{prop:ghost} and \ref{prop:tail}.

At the benchmark points, `certify_energy` (`code/sph_cert.c`, lines 170-218) computes a certified enclosure of $E/(4\pi v)$ by summing interval bounds on the five reduced energy-density terms of (4) over $16$ subintervals of $[0, R_0]$, all $512$ interior Taylor steps on $[R_0, R_\infty]$, and an analytic exponential tail majorant on $[14, \infty)$ built from $|p(r)| \le P_{\mathrm{cert}} e^{-(r - 14)/2}$, $|p'(r)| \le P'_{\mathrm{cert}} e^{-(r - 14)/2}$, $|Q(r)| \le M_{Q,\mathrm{cert}} e^{-\mu_H(r - 14)}$, and $|Q'(r)| \le \mu_H M_{Q,\mathrm{cert}} e^{-\mu_H(r - 14)}$. Differentiating (16) with respect to $r$ cancels the two moving-limit terms $-\frac{1}{2\mu_H} N_Q(r) + \frac{1}{2\mu_H} N_Q(r) = 0$ identically and multiplies the absolute kernel majorants by $\mu_H$, so $|Q'(r)| \le \mu_H M_{Q,\mathrm{cert}} e^{-\mu_H(r - 14)}$ holds rigorously on $[14, \infty)$ even though `code/sph_profile.h` line 582 stores a looser auxiliary `Qp_cert` containing an extra $\mu_H d_{Q,\mathrm{all}}$ term.

Figure \ref{fig:profile} displays illustrative sphaleron radial profiles $(w(r), h(r))$ across $[1.4, 1.7]$ together with the localized radial energy density at $\rho = 1.558$.

![Illustrative Klinkhamer-Manton sphaleron profiles and radial energy density (computed by float64 RK4 shooting from the midpoints of the certified benchmark $(a, b)$ boxes). Left: gauge profile $w(r)$ and Higgs profile $h(r)$ at $\rho = 1.558$ (solid and dashed lines) with shaded bands between the $\rho = 1.4$ and $\rho = 1.7$ endpoint curves, showing the origin Fuchsian zone $0 \le r \le 0.25$ and shooting junction nodes $R_{m1} = 4.5$, $R_{m2} = 9.0$. Right: total, gauge, and Higgs contributions to the radial energy density at $\rho = 1.558$.\label{fig:profile}](figures/fig1_profile_and_energy.png){width=96%}

<!-- audio-description
Two-panel figure on linear dimensionless radius axes. Panel (a) shows illustrative sphaleron radial profiles on r from 0 to 10 with vertical range -1.12 to 1.15: a shaded light-blue strip marks the origin series interval [0, 0.25], vertical dotted lines mark R_m1 = 4.5 and R_m2 = 9.0, the solid blue gauge profile w(r) descends monotonically from +1 at r = 0 to nearly -1 at r = 10 (crossing zero near r = 2.2), and the dashed vermilion Higgs profile h(r) rises monotonically from 0 at r = 0 to +1, with faint shaded bands around each curve spanning the rho = 1.4 and rho = 1.7 endpoints. Panel (b) shows illustrative radial energy density d(E / 4 pi v)/dr at rho = 1.558 on r from 0 to 8: the solid black total density curve (with pale blue shading beneath it) rises from 0 to a single smooth peak near 0.86 around r = 1.5 and decays exponentially toward 0 by r = 7, decomposed into the blue dash-dot gauge field term (peaking near 0.48) and green dashed Higgs plus potential term (peaking near 0.37).
-->

With the global profile branch certified on $[0, \infty)$ across all $300$ slabs, we turn to the shifted-Riccati index theory for the five low-spin radial systems.

# Shifted-Riccati index theory and spectral certification {#sec.riccati}

## Friedrichs extension and regular matrix frame {#sec.friedrichs}

Fix one of the five low-spin ODE blocks $H = -d^2/dr^2 + V(r)$ on $L^2((0, \infty), \mathbb{R}^n; dr)$. As $r \to \infty$, $w(r) \to -1$, $w'(r) \to 0$, $h(r) \to 1$, and $h'(r) \to 0$, so $V(r)$ converges to a constant diagonal mass matrix $V_\infty$ whose diagonal entries are $m_W^2 = 1/4$ (gauge and Goldstone components) and $m_H^2 = 2\lambda = \rho^2/4 \in [0.49, 0.7225] > 1/4$ (radial Higgs component). Because $V(r) - V_\infty \to 0$ as $r \to \infty$ while on $(0, R_0)$ the Friedrichs form domain $D(q) \subset H_0^1((0, \infty))$ embeds compactly into $L^2((0, R_0))$ by Rellich-Kondrachov, the difference between the resolvent of $H$ and the direct-sum resolvent of $-d^2/dr^2 + V_\infty$ on $L^2((R_0, \infty))$ is compact; hence by Weyl's essential spectrum theorem [RS78], $\sigma_{\mathrm{ess}}(H) = [1/4, \infty)$ and $\inf \sigma_{\mathrm{ess}}(H) = 1/4$. Fix a spectral shift $\delta < 1/4 = \inf \sigma_{\mathrm{ess}}(H)$ (specifically $\delta = 0.5\,m_W^2 = 0.125$ for the main index count, or $\delta = \mu_{\mathrm{lo}}/4, \mu_{\mathrm{hi}}/4$ for the $K = 0$ even brackets). In the exact $L$-eigenbasis $Q_{K,\pm}$,
$$V(r) - \delta I_n = \frac{\mathrm{diag}(L_i(L_i + 1))}{r^2} + \Delta V(r), \qquad \Delta V \in C^\infty([0, R_0]), \qquad L_i \in \mathbb{Z}_{\ge 0}.$$
On the core $C_c^\infty((0, \infty), \mathbb{R}^n)$, the quadratic form $q_\delta[u] = \int_0^\infty (|u'|^2 + u^{\mathsf{T}}(V - \delta I) u)\,dr$ is semibounded below and closable; its closure defines the unique Friedrichs self-adjoint extension $H$ with form domain
$$D(q) = \left\{ u \in H_0^1((0, \infty), \mathbb{R}^n) : \sum_{i=1}^n L_i(L_i + 1) \int_0^\infty r^{-2}|u_i(r)|^2\,dr < \infty \right\}.$$
Channels with $L_i = 0$ carry the Dirichlet condition $u_i(0) = 0$ (matching $H^1(\mathbb{R}^3)$ regularity of $\psi_i = u_i/r$), while channels with $L_i \ge 1$ satisfy $L_i(L_i + 1) \ge 2 > 3/4$ and are limit-point at $r = 0$.

Set $D_L := \mathrm{diag}(L_i + 1) \ge I_n$. By the Fuchsian Volterra contraction on $(0, R_0]$ (`certify_riccati_volterra_at` in `code/sph_spectral.h`), the shifted-Riccati remainder $R(r) = r S(r) - D_L$ solves
$$R_{ij}(r) = r^{-(L_i + L_j + 1)} \int_0^r t^{L_i + L_j}\bigl[t^2 \Delta V(t) - R(t)^2\bigr]_{ij}\,dt \tag{17}$$
uniquely in $O(r^2)$ with $R(r)$ symmetric and smooth on $[0, R_0]$. Thus $S(r) = D_L/r + O(r)$ is smooth, symmetric, and finite on $(0, R_0]$, solves $S' = (V - \delta I) - S^2$, and obeys $S(r) \ge (1/r - C r) I_n$ for a constant $C \ge 0$.

Define the regular matrix frame $Y(r)$ on $(0, R_0]$ as the unique solution of the first-order linear ODE $Y'(r) = S(r) Y(r)$ normalized at the regular interior point $R_0$ by $Y(R_0) = I_n$. Then $Y(r)$ is smooth and invertible on $(0, R_0]$, solves $-Y'' + (V - \delta I)Y = 0$, and is Lagrangian ($Y^{\mathsf{T}} Y' - (Y')^{\mathsf{T}} Y = Y^{\mathsf{T}}(S - S^{\mathsf{T}})Y = 0$). For every $c \in \mathbb{R}^n$, $y(r) = Y(r) c$ satisfies
$$\frac{d}{dr}|y(r)|^2 = 2 y(r)^{\mathsf{T}} S(r) y(r) \ge 2\left(\frac{1}{r} - C r\right)|y(r)|^2.$$
Integrating backward from $R_0$ to $r \in (0, R_0]$ yields $|y(r)| \le |c|\,e^{C R_0^2 / 2}(r / R_0) = O(r)$ and hence $|y'(r)| = |S(r) y(r)| = O(1)$ as $r \to 0^+$. In particular, $y(0) = 0$, $\int_0^{R_0}(|y'|^2 + r^{-2}|y|^2)\,dr < \infty$, and the origin boundary term $y(\varepsilon)^{\mathsf{T}} y'(\varepsilon) = O(\varepsilon) \to 0$ vanishes as $\varepsilon \to 0^+$.

## Zero-crossing, one-crossing, and conjugate-point index bridges {#sec.riccati-bridges}

Wherever $S(r)$ is invertible, $T(r) := S(r)^{-1} = Y(r) Y'(r)^{-1}$ is real-symmetric and solves the inverse-Riccati ODE
$$T' = I_n - T(V - \delta I)T. \tag{18}$$
If $T(r)$ stays smooth and finite on $[r_1, R_\infty]$ with $Y'(r_1)$ invertible and $Y(r_1) = T(r_1) Y'(r_1)$, then $Y'(r)$ solves the smooth linear ODE $(Y')' = (V - \delta I) T Y'$, so $\det Y'(r) \neq 0$ on all of $[r_1, R_\infty]$ and $\dim\ker Y(r) = \dim\ker T(r)$ everywhere on $[r_1, R_\infty]$. At any crossing $r_*$ with $T(r_*) v = 0$ ($|v| = 1$), (18) gives the strictly positive crossing speed
$$v^{\mathsf{T}} T'(r_*) v = v^{\mathsf{T}}\bigl(I_n - T(r_*)(V(r_*) - \delta I) T(r_*)\bigr) v = |v|^2 = 1 > 0, \tag{19}$$
formalized in `lean/Sphaleron/MorseIndex.lean`. By analytic perturbation theory for real-symmetric matrix families [Kat95], every zero eigenvalue of $T(r)$ crosses strictly upward from $-$ to $+$ with speed $1$; hence crossings are isolated and the total crossing multiplicity on $[r_1, R_\infty]$ equals $n_-(T(r_1)) - n_-(T(R_\infty))$.

```{=latex}
\begin{proposition}[Shifted-Riccati index bounds and conjugate-point upper bound]\label{prop:riccati}
```

Assume $V(r) - \delta I_n > 0$ on $[R_\infty, \infty)$ and $S(r)$ starts from the Volterra solution (17) on $(0, R_0]$.

1. **Zero-crossing bound.** If $S(r)$ remains smooth and finite on $(0, R_\infty]$ with $S(R_\infty) > 0$, then $q_\delta[u] \ge 0$ for all $u \in D(q)$, so $H$ has $0$ eigenvalues strictly below $\delta$.
2. **One-crossing bound.** If $S(r)$ remains smooth and finite on $(0, r_1]$, $T(r_1) = S(r_1)^{-1}$ has Sylvester inertia $(1, 0, n-1)$, $T(r)$ remains smooth and finite on $[r_1, R_\infty]$, and $T(R_\infty) > 0$, then $H$ has at most $1$ eigenvalue strictly below $\delta$ (counted with multiplicity).
3. **Conjugate-point strict upper bound.** Under the hypotheses of part 2, the lowest eigenvalue $\lambda_1(H)$ satisfies the strict inequality $\lambda_1(H) < \delta$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.riccati
label: PROVED
-->

*Proof of Proposition \ref{prop:riccati}.* For part 1, take any $u \in C_c^\infty((0, \infty), \mathbb{R}^n)$. Integrating the pointwise Riccati identity $|u' - S u|^2 = |u'|^2 + u^{\mathsf{T}}(V - \delta I)u - \frac{d}{dr}(u^{\mathsf{T}} S u)$ over $(0, R_\infty]$ gives
$$q_\delta[u] = \int_0^{R_\infty} |u' - S u|^2 dr + u(R_\infty)^{\mathsf{T}} S(R_\infty) u(R_\infty) + \int_{R_\infty}^\infty \bigl(|u'|^2 + u^{\mathsf{T}}(V - \delta I) u\bigr)\,dr \ge 0.$$
Form-core density of $C_c^\infty((0, \infty))$ in $D(q)$ yields $q_\delta[u] \ge 0$ on $D(q)$.

For part 2, $n_-(T(r_1)) - n_-(T(R_\infty)) = 1 - 0 = 1$ and (19) yield a unique simple crossing $r_* \in (r_1, R_\infty)$ with unit null vector $v$ ($\ker T(r_*) = \mathrm{span}\{v\}$) and $S(R_\infty) = T(R_\infty)^{-1} > 0$. Decomposing $\mathbb{R}^n = \mathrm{span}\{v\} \oplus v^\perp$, Schur-complement inversion of $T(r)$ on $0 < |r - r_*| < \varepsilon$ produces the exact simple-pole Laurent expansion
$$S(r) = T(r)^{-1} = \frac{v v^{\mathsf{T}}}{r - r_*} + B(r), \qquad B \in C^\infty((r_* - \varepsilon, r_* + \varepsilon)).$$
Define the continuous linear functional $\ell(u) := v^{\mathsf{T}} u(r_*)$ on $D(q) \subset H_0^1((0, \infty))$. For any $u \in C_c^\infty((0, \infty))$ with $\ell(u) = 0$, write $v^{\mathsf{T}} u(r) = (r - r_*)\varphi(r)$ ($\varphi \in C^\infty$), so $u(r)^{\mathsf{T}} S(r) u(r) = (r - r_*)\varphi(r)^2 + u(r)^{\mathsf{T}} B(r) u(r)$ is continuous across $r_*$. Integrating the Riccati identity on $(0, r_* - \eta]$ and $[r_* + \eta, R_\infty]$ and letting $\eta \to 0^+$, the interior boundary difference $[u^{\mathsf{T}} S u]_{r_* - \eta} - [u^{\mathsf{T}} S u]_{r_* + \eta}$ cancels identically to $0$, yielding $q_\delta[u] \ge 0$. Fixing a bump $\varphi_0 \in C_c^\infty((0, \infty), \mathbb{R}^n)$ with $\ell(\varphi_0) = 1$, any $u \in D(q) \cap \ker(\ell)$ is approximated in the form norm by $u_k \in C_c^\infty((0, \infty))$ and hence by $\widetilde{u}_k := u_k - \ell(u_k)\varphi_0 \in C_c^\infty((0, \infty)) \cap \ker(\ell)$, giving $q_\delta[u] = \lim_k q_\delta[\widetilde{u}_k] \ge 0$. By `codim_one_no_2d_neg_subspace` (`lean/Sphaleron/MorseIndex.lean`), no $2$-dimensional subspace of $D(q)$ is strictly negative for $q_\delta$, proving that $H$ has at most $1$ eigenvalue strictly below $\delta$.

For part 3, since $\ker Y(r_*) = Y'(r_*)^{-1}\ker T(r_*)$ is $1$-dimensional, choose $c \neq 0$ with $Y(r_*) c = 0$, set $u_*(r) := Y(r) c$ on $(0, r_*]$, and extend by $0$ on $(r_*, \infty)$ to obtain $\widetilde{u}$. By Section \ref{sec.friedrichs}, $u_* = O(r)$ and $u_*' = O(1)$ as $r \to 0^+$, so $\widetilde{u} \in D(q)$ and integrating by parts on $[\varepsilon, r_*]$ with $\varepsilon \to 0^+$ gives $q_\delta[\widetilde{u}] = -\lim_{\varepsilon \to 0^+} u_*(\varepsilon)^{\mathsf{T}} u_*'(\varepsilon) = 0$. By ODE uniqueness, $u_*'(r_*^-) = Y'(r_*) c \neq 0$. Choosing any $\chi \in C_c^\infty((0, \infty), \mathbb{R}^n)$ with $\chi(r_*) = u_*'(r_*^-)$, integration by parts on $(0, r_*]$ gives
$$q_\delta[\widetilde{u} + \varepsilon \chi] = 2\varepsilon q_\delta(\widetilde{u}, \chi) + \varepsilon^2 q_\delta[\chi] = 2\varepsilon |u_*'(r_*^-)|^2 + O(\varepsilon^2) < 0$$
for sufficiently small $\varepsilon < 0$. By Rayleigh-Ritz min-max [RS78], $\lambda_1(H) = \inf_{u \in D(q) \setminus \{0\}} q_0[u] / \|u\|_{L^2}^2 < \delta$. $\square$

## Assembly of Theorem \ref{thm:main} {#sec.assembly}

*Proof of Theorem \ref{thm:main}.* On every one of the $300$ rational slabs covering $[1.4, 1.7]$, `code/sph_cert.c` certifies:

1. $c_1(\rho) < 419/100 = 4.19 < 4452/1000 < \frac{57}{4} - 4\sqrt{6}$ and $W_{K=2}(r) > 0$ on $[14, \infty)$ (hence $V_K(r) > 0$), proving strict positivity at $0$ for all $K \ge 5$ by Proposition \ref{prop:tail};
2. pointwise interval $\mathrm{LDL}^{\mathsf{T}}$ positivity of $C_K(w(r)) + \frac{1}{4} I + r^2 W_K(r)$ on $(0, 14]$ and $W_K(r) > 0$ on $[14, \infty)$ for the five intermediate blocks $K = 2$ odd, $K = 3$ (even, odd), and $K = 4$ (even, odd), proving strict positivity at $0$;
3. shifted-Riccati counts at $\delta = 0.5\,m_W^2 = 0.125$ via Proposition \ref{prop:riccati}: $0$ crossings for $K = 0$ odd and $K = 2$ even (strictly positive at $0$), and $1$ crossing for $K = 0$ even, $K = 1$ odd, and $K = 1$ even (each having at most $1$ eigenvalue below $\delta = 0.5\,m_W^2$);
4. for $K = 0$ even, an explicit $C_c^1((0, \infty))$ trial vector $u(r) = b((r - 0.25)/8)\,(1, -1.5, 0.75)^{\mathsf{T}}$ with $b(s) = s^2(1 - s)^8$ supported on $[0.25, 8.25]$ yields a certified Rayleigh quotient $\le -0.6367\,m_W^2 < 0$, while a zero-crossing shifted-Riccati certificate at $\delta = -2.80\,m_W^2 = -0.70$ proves $\mu_0(\rho) \ge -2.80\,m_W^2$.

Combining (3) with Proposition \ref{prop:zero-modes} (which supplies an exact zero eigenvalue in $K = 1$ odd and $K = 1$ even, each with azimuthal multiplicity $2K + 1 = 3$) and (4) (which forces the single eigenvalue $\mu_0(\rho)$ of $K = 0$ even below $\delta$ to be strictly negative, with multiplicity $2(0)+1 = 1$), the Lean 4 conditional bookkeeping theorem `sphaleron_morse_index_one` (`lean/Sphaleron/MorseIndex.lean`) proves that $H_{\mathrm{gf}}$ has Morse index $1$ and kernel dimension $3 + 3 = 6$. By Proposition \ref{prop:ghost}, this transfers identically to the physical Morse index and kernel dimension modulo gauge. Moreover, the negative eigenvalue $\mu_0(\rho)$ itself transfers directly to the physical operator on $V_{\mathrm{phys}}$: letting $\psi_- \in D(H_{\mathrm{gf}}) \subset V$ be the normalized $K = 0$ even eigenfunction ($H_{\mathrm{gf}}\psi_- = \mu_0 \psi_-$, $\mu_0 < 0$) and $\pi_g \psi_- = T\chi_-$ its $L^2$-orthogonal gauge projection ($\chi_- = M^{-1} G\psi_- \in H^2$), testing $H_{\mathrm{gf}}\psi_- = \mu_0 \psi_-$ against $\pi_g \psi_-$ via Proposition \ref{prop:ghost}(3) gives
$$0 \le \|M\chi_-\|_{L^2}^2 = Q_{\mathrm{gf}}(\pi_g \psi_-, \psi_-) = \mu_0 \langle \pi_g \psi_-, \psi_- \rangle_{L^2} = \mu_0 \|\pi_g \psi_-\|_{L^2}^2 \le 0,$$
which forces $\chi_- = 0$ and $\pi_g \psi_- = 0$. Hence $\psi_- = \pi_p \psi_- \in V_{\mathrm{phys}}$ automatically satisfies the background gauge condition $G(\psi_-) = 0$, and $Q(\psi_-, \varphi) = Q_{\mathrm{gf}}(\psi_-, \varphi) = \mu_0 \langle \psi_-, \varphi \rangle_{L^2}$ for all $\varphi \in V$. This completes the proof of Theorem \ref{thm:main}. $\square$

Figure \ref{fig:enclosures} shows the certified piecewise-constant slab upper bounds on $c_1(\rho)$ against the $K \ge 5$ threshold together with the uniform and benchmark enclosures of $\mu_0(\rho)/m_W^2$ across all $300$ slabs.

![Spectral certifications across all 300 exact rational slabs for $1.4 \le \rho \le 1.7$. Left: per-slab certified upper bound on $c_1(\rho)$ plotted as exact piecewise-constant slab steps ($\le 4.18673$) versus the rational gate $4.19$ and the analytic $K \ge 5$ threshold $\frac{57}{4} - 4\sqrt{6} \approx 4.45204$, maintaining a uniform margin $> 0.2653$. Right: uniform 300-slab step enclosure $-2.80 \le \mu_0/m_W^2 \le \mathrm{RQ}_{\mathrm{hi}} \le -0.6367$ for the $K = 0$ even unstable eigenvalue together with the tight certified exact dyadic benchmark brackets attached to the continued branch and archived independent reference values from `results/verify_arb_mpmath.txt`.\label{fig:enclosures}](figures/fig2_spectral_enclosures.png){width=96%}

<!-- audio-description
Two-panel spectral certification plot across mass ratio rho from 1.4 to 1.7. Panel (a) displays the analytic K >= 5 tail margin on vertical range 3.86 to 4.54: a solid vermilion horizontal line marks the threshold 57/4 - 4*sqrt(6) at about 4.4520, a dashed orange horizontal line marks the uniform rational gate 419/100 = 4.19, and a solid blue piecewise-constant step curve shows the certified per-slab upper bound c_1(rho) decreasing from 4.18673 at rho = 1.4 to about 4.15713 on the final slab at rho = 1.7 (while the last-50-slab maximum is at most 4.16216; three black circles mark the benchmark points 1.4, 1.558, and 1.7), separated from the threshold by a light-green shaded band labeled Uniform analytic margin > 0.2653. Panel (b) displays the certified K = 0 even unstable eigenvalue mu_0 / m_W^2 on vertical range -3.05 to -0.35: a light-blue shaded enclosure spans between the dashed purple horizontal lower bound at -2.80 and the dash-dot vermilion Rayleigh upper bound curve near -0.64, while three black-capped error bars centered on blue dots connected by a dotted blue line mark the tight certified dyadic brackets around -2.557 at 1.4, -2.662 at 1.558 (along a vertical dotted line at physical rho about 1.5578), and -2.752 at 1.7.
-->

Figure \ref{fig:margins} displays the uniform logarithmic positivity pivots and Krawczyk contraction margins across all $300$ slabs alongside an approximate inverse-Riccati trajectory of $T(r) = S(r)^{-1}$ for the $K = 0$ even block at $\rho = 1.558$, $\delta = 0.5\,m_W^2$, illustrating the unique simple upward crossing at unit slope.

![Uniform certificate margins and approximate inverse-Riccati crossing geometry. Left: certified minimum pivots and Krawczyk contraction margin $1 - \|M\|_r$ across all 300 slabs plotted as exact piecewise-constant slab steps with exact outward lower bounds ($\ge 2.3000$, $\ge 0.4439$, $\ge 0.2367$, and $\ge 0.4795$). Right: illustrative approximate eigenvalues of $T(r) = S(r)^{-1}$ for the $K = 0$ even block at $\rho = 1.558$, $\delta = 0.5\,m_W^2$, obtained by float64 RK4 integration started from the leading asymptote $D_L / r$ at $r = 0.25$ (upper positive trajectories clipped above the vertical axis limit), showing the unique simple zero crossing with unit slope $v^{\mathsf{T}} T'(r_*) v = 1$.\label{fig:margins}](figures/fig3_riccati_and_margins.png){width=96%}

<!-- audio-description
Two-panel margin and Riccati crossing plot. Panel (a) shows four piecewise-constant step series on a logarithmic vertical scale (0.18 to 4.2) across rho from 1.4 to 1.7: solid blue pointwise pivots for K = 2, 3, 4 (all at least 2.3000), dotted purple Krawczyk contraction margins 1 - ||M||_r (at least 0.4795), dashed green c_1 pivots against 4.452 (at least 0.4439), and dash-dot vermilion Riccati pivots for K = 0, 1, 2 (at least 0.2367). Panel (b) plots the three eigenvalues of T(r) = S(r)^(-1) for K = 0 even at rho = 1.558 and delta = 0.5 m_W^2 over r from 1.75 to 5.5 and vertical range -1.05 to 1.85: the solid vermilion lowest eigenvalue lambda_1(T(r)) rises through zero once at a black dot marked r_* about 2.15 with an overlaid solid black unit-slope tangent segment, while the two positive branches lambda_2(T(r)) (blue dash-dot) and lambda_3(T(r)) (green dotted) stay strictly above zero and exit the upper axis limit.
-->

All three certified positivity pivot series plotted in Figure \ref{fig:margins} (the pointwise intermediate-block pivots, the $c_1 < 4.452$ tail-gate pivots, and the shifted-Riccati pivots) stay at least $0.2367$, the auxiliary $c_1 < 4.19$ gate pivot stays at least $0.005642307081379471$ (`min_c1_piv419 = 0x1.71c6346375a8p-8` in `SUMMARY_HEX`), and all Krawczyk contraction norms stay at most $0.5205 < 1$ across the $300$ slabs, confirming uniform non-degeneracy of the finite-interval certificates throughout $[1.4, 1.7]$.

# Certified quantitative results {#sec.results}

All reported certified scalar bounds and eight-dimensional shooting boxes are archived with lossless IEEE-754 binary64 hexadecimal float (`%a`) endpoints in `results/points_O2.txt` and `results/slabs300_O2_all.txt` (while the $299$ shared-endpoint continuation checks are archived as pass/fail flags `cont=1` on slabs $1$ through $299$, with `cont=0` on slab $0$). For the benchmark points (Table \ref{tab:benchmarks}) and the global 300-slab summary, `code/sph_cert.c` computes and prints certified outward integer-scaled rationals directly inside MXCSR directed-rounding interval arithmetic (`cert_lb_rat` and `cert_ub_rat`), never relying on `printf` decimal rounding. The six 50-slab grouped rows in Table \ref{tab:slabs} are obtained by taking exact rational extrema over the archived lossless `%a` per-slab values in `results/slabs300_O2_all.txt` and rounding strictly outward.

## Benchmark points attached to the continued branch {#sec.benchmarks}

Table \ref{tab:benchmarks} summarizes the certified outward rational bounds at $\rho \in \{14/10, 1558/1000, 17/10\}$, each verified to satisfy eight-coordinate point-box containment $X_{\mathrm{pt}} \subset X^{(s)}$ inside covering slabs $s = 0$, $158$, and $299$, respectively, alongside independent high-precision reference values from `code/verify_arb_mpmath.py`.

| $\rho$ | Quantity | Certified outward enclosure | Independent reference |
|:--------------|:-------------------|:------------------------------------|:------------------------|
| $14/10$ | $a = -w''(0)/2$ | $[0.326935325,\, 0.326935456]$ | $0.326935390741$ |
| $14/10$ | $b = h'(0)$ | $[0.503868146,\, 0.503868254]$ | $0.503868199818$ |
| $14/10$ | $E/(4\pi v)$ | $[1.85231,\, 1.93232]$ | $1.891877269$ |
| $14/10$ | $c_1$ | $\le 4.18327$ | $4.115443$ (sampled) |
| $14/10$ | $\mu_0 / m_W^2$ | $[-2.562500,\, -2.531250]$ | $-2.55736351$ |
| $1558/1000$ | $a = -w''(0)/2$ | $[0.339569480,\, 0.339569585]$ | $0.339569532961$ |
| $1558/1000$ | $b = h'(0)$ | $[0.530869872,\, 0.530869953]$ | $0.530869912522$ |
| $1558/1000$ | $E/(4\pi v)$ | $[1.87587,\, 1.95772]$ | $1.916341319$ |
| $1558/1000$ | $c_1$ | $\le 4.16753$ | $4.098903$ (sampled) |
| $1558/1000$ | $\mu_0 / m_W^2$ | $[-2.671875,\, -2.640625]$ | $-2.66154202$ |
| $17/10$ | $a = -w''(0)/2$ | $[0.350380903,\, 0.350380993]$ | $0.350380948847$ |
| $17/10$ | $b = h'(0)$ | $[0.554934961,\, 0.554935027]$ | $0.554934993731$ |
| $17/10$ | $E/(4\pi v)$ | $[1.89572,\, 1.97904]$ | $1.936915802$ |
| $17/10$ | $c_1$ | $\le 4.15324$ | $4.08410$ (sampled) |
| $17/10$ | $\mu_0 / m_W^2$ | $[-2.765625,\, -2.718750]$ | $-2.7516648$ |

: Certified outward rational enclosures and exact dyadic $\mu_0/m_W^2$ brackets at the three benchmark mass ratios, each verified by full eight-coordinate containment inside its covering slab of the continued branch (`results/points_O2.txt`), together with independent high-precision reference values (`results/verify_arb_mpmath.txt`).\label{tab:benchmarks}

The exact lossless IEEE-754 `%a` hexadecimal endpoints archived in `results/points_O2.txt` are collected in Table \ref{tab:bench-hex}.

| $\rho$ | Quantity | Lower endpoint (`%a`) | Upper endpoint (`%a`) |
|:---|:---|:---|:---|
| $14/10$ | $a$ | `0x1.4ec82245ffbc7p-2` | `0x1.4ec82afe9ba4ep-2` |
| $14/10$ | $b$ | `0x1.01fb017540c56p-1` | `0x1.01fb050ad9741p-1` |
| $14/10$ | $E/(4\pi v)$ | `0x1.da313a83b92ap+0` | `0x1.eeac7e858105p+0` |
| $14/10$ | $c_1$ | $0$ | `0x1.0bba97p+2` |
| $14/10$ | $\mu_0 / m_W^2$ | `-0x1.48p+1` | `-0x1.44p+1` |
| $1558/1000$ | $a$ | `0x1.5bb81a16c98e1p-2` | `0x1.5bb82109aa002p-2` |
| $1558/1000$ | $b$ | `0x1.0fce2d081cc18p-1` | `0x1.0fce2fbbbb9e4p-1` |
| $1558/1000$ | $E/(4\pi v)$ | `0x1.e0394c173fd86p+0` | `0x1.f52ce585af19dp+0` |
| $1558/1000$ | $c_1$ | $0$ | `0x1.0ab8c4p+2` |
| $1558/1000$ | $\mu_0 / m_W^2$ | `-0x1.56p+1` | `-0x1.52p+1` |
| $17/10$ | $a$ | `0x1.66ca406979c1fp-2` | `0x1.66ca46635fce4p-2` |
| $17/10$ | $b$ | `0x1.1c206f6ac77ccp-1` | `0x1.1c20719c1061fp-1` |
| $17/10$ | $E/(4\pi v)$ | `0x1.e54e75159a68bp+0` | `0x1.faa216778a076p+0` |
| $17/10$ | $c_1$ | $0$ | `0x1.09ceadp+2` |
| $17/10$ | $\mu_0 / m_W^2$ | `-0x1.62p+1` | `-0x1.5cp+1` |

: Lossless IEEE-754 binary64 hexadecimal certificates for the three benchmark points (`results/points_O2.txt`). All eight shooting box coordinates `pt_X0` through `pt_X7` and covering slab boxes `slab_X0` through `slab_X7` are archived in the same file.\label{tab:bench-hex}

Independent high-precision Python (`mpmath` at $30$-$50$ digits plus `python-flint` Arb ball arithmetic in `code/verify_arb_mpmath.py`, alongside the exact symbolic SymPy identity proof in `code/verify_blocks_symbolic.py`) parses the exact `%a` brackets directly from `results/points_O2.txt` and `results/slabs300_O2_all.txt`, parses all ten matrices and all five $Q_{K,\pm}$ directly from the C source `code/sph_blocks.h`, verifies all eight-coordinate benchmark containments, confirms $c_{1,\mathrm{sampled}} < c_{1,\mathrm{ub}}$ and evaluates the Arb $K = 5$ margin against the exact rational $c_{1,\mathrm{ub}}$, and refines the $K = 0$ even determinant mesh ($h = 0.04$ versus $h = 0.02$) at exact fixed radii $R = 12$ and $R = 16$. Every independent reference value in Table \ref{tab:benchmarks} lies strictly inside its exact `%a` C99 enclosure.

## Uniform 300-slab cover of $[1.4, 1.7]$ {#sec.slabs}

Table \ref{tab:slabs} groups exact outward extrema computed from the archived lossless `%a` per-slab values across all $300$ slabs (`results/slabs300_O2_all.txt`). Every single slab is archived individually with all eight `%a` box coordinates and its continuation flag (`cont=0` on slab $0$, and `cont=1` on all $299$ shared-endpoint junctions $s = 1, \dots, 299$); the global $4.19$ gate pivot minimum (`min_c1_piv419 = 0x1.71c6346375a8p-8`, approximately $0.005642307081379472 \ge 0.0056$) is archived in the summary lines of the same file.

| Slabs | $\rho$ range | Max Krawczyk | Max $c_1$ UB | Min $c_1$ piv (4.452) | Min pt piv | Min Ric piv | Worst RQ UB |
|:---|:---|:---|:---|:---|:---|:---|:---|
| $[0, 50)$ | $[1.40, 1.45]$ | $\le 0.3603$ | $\le 4.18673$ | $\ge 0.4439$ | $\ge 2.3000$ | $\ge 0.3647$ | $\le -0.6443$ |
| $[50, 100)$ | $[1.45, 1.50]$ | $\le 0.3860$ | $\le 4.18169$ | $\ge 0.4521$ | $\ge 2.3014$ | $\ge 0.3374$ | $\le -0.6435$ |
| $[100, 150)$ | $[1.50, 1.55]$ | $\le 0.4122$ | $\le 4.17684$ | $\ge 0.4596$ | $\ge 2.3025$ | $\ge 0.3108$ | $\le -0.6423$ |
| $[150, 200)$ | $[1.55, 1.60]$ | $\le 0.4387$ | $\le 4.17198$ | $\ge 0.4674$ | $\ge 2.3044$ | $\ge 0.2847$ | $\le -0.6408$ |
| $[200, 250)$ | $[1.60, 1.65]$ | $\le 0.4794$ | $\le 4.16677$ | $\ge 0.4754$ | $\ge 2.3059$ | $\ge 0.2605$ | $\le -0.6389$ |
| $[250, 300)$ | $[1.65, 1.70]$ | $\le 0.5205$ | $\le 4.16216$ | $\ge 0.4828$ | $\ge 2.3075$ | $\ge 0.2367$ | $\le -0.6367$ |

: Outward extrema grouped in blocks of 50 slabs from the lossless `%a` per-slab values across the complete 300-slab partition of $[1.4, 1.7]$ (`results/slabs300_O2_all.txt`). The `Min $c_1$ piv (4.452)` column reports the minimum $\mathrm{LDL}^{\mathsf{T}}$ pivot against the $4.452$ tail gate; Rayleigh quotient upper bounds are in units of $m_W^2$.\label{tab:slabs}

Globally across all $300$ slabs, the lossless `%a` extrema (and C99-computed outward rationals printed in `SUMMARY_OUT` of `results/slabs300_O2_all.txt`) are: Krawczyk norm `0x1.0a73abb99fe25p-1` ($\le 0.5205 < 1$), $299/299$ common-endpoint continuations verified (`cont=1` on slabs $1$ through $299$), `max_c1_ub = 0x1.0bf33fp+2` ($\le 4.18673 < 4.19 < 4.452$), `min_c1_piv419 = 0x1.71c6346375a8p-8` ($\ge 0.0056$), `min_c1_piv4452 = 0x1.c698ac896c55ap-2` ($\ge 0.4439$), `min_pt_piv = 0x1.2667682454ec3p+1` ($\ge 2.3000$), `min_ric_piv = 0x1.e4ccbd8dc47fep-3` ($\ge 0.2367$), and `worst_RQ_hi = -0x1.45feb4896faep-1` ($\le -0.6367\,m_W^2$), with uniform lower bound $\mu_0(\rho) \ge -2.80\,m_W^2$ certified on every slab.

# Formal verification and verification boundary {#sec.verification}

## Lean 4 formalization and explicit trust boundary {#sec.lean-boundary}

The directory `lean/` is a standalone Lean 4 project on Lean v4.36.0 (`lake build`, fail-fast `lake env leanchecker` on all five modules `Sphaleron.Algebra`, `Sphaleron.TailBound`, `Sphaleron.GhostSplit`, `Sphaleron.MorseIndex`, and `Sphaleron`, plus `AxiomsCheck.lean`). It builds with zero `sorry`, zero `native_decide`, and only the standard axioms `propext`, `Classical.choice`, and `Quot.sound` (archived with SHA-256 digests of all eight Lean source files in `results/lean_check.txt`).

To keep the trust boundary completely transparent, Lean formally checks four separate self-contained components and a conditional bookkeeping root:

- in `lean/Sphaleron/Algebra.lean`: skew-symmetry and commutation relations for $2T^a$ and $2R^a$ (not the full Clifford anticommutator family, which is checked symbolically in `code/verify_blocks_symbolic.py`), the Higgs gauge-fixing quadratic identity (`higgs_gf_identity`), custodial vacuum cancellation and covariant constancy, the integer algebraic identities underlying $\|\widetilde{T}_\perp\|^2 \le 2$ (`higgs_Tperp_sq_eq_half` for $-((2T^1)^2 + (2T^2)^2) = 2I_4$ and `gauge_Tperp_le_two` at `Algebra.lean:181` for the integer inequality $v_0^2 + v_1^2 + 2v_2^2 \le 2(v_0^2 + v_1^2 + v_2^2)$, whereas the real norm bound on $\mathbb{C}^{13}$ follows by the same sum of squares on $\mathbb{C}^9$ and the symbolic spectrum $\{2, 1, 1/2\}$ in `code/verify_blocks_symbolic.py`), block dimension bounds, unnormalized column orthogonality $\widetilde{Q}_{K,\pm}^{\mathsf{T}} \widetilde{Q}_{K,\pm} = \mathrm{diag}(d_i)$ and diagonalization $\widetilde{Q}_{K,\pm}^{\mathsf{T}} C_K(1) \widetilde{Q}_{K,\pm} = \mathrm{diag}(d_i L_i(L_i + 1))$ over $\mathbb{Z}[\sqrt{2}, \sqrt{3}]$ for all five ODE blocks (yielding $Q_{K,\pm}^{\mathsf{T}} C_K(1) Q_{K,\pm} = \mathrm{diag}(L_i(L_i + 1))$ after dividing each column by $\sqrt{d_i}$), and the $K = 1$ odd translation zero-mode differential identity over $\mathbb{Z}$;
- in `lean/Sphaleron/TailBound.lean`: the integer-to-ordered-ring reverse-triangle quadratic inequality and the exact $K \ge 5$ threshold $\bigl(\sqrt{(K-2)(K-1)} - \sqrt{2}\bigr)^2 + 1/4 > 4.452$;
- in `lean/Sphaleron/GhostSplit.lean`: the abstract algebraic index and kernel transfer theorems (`kernel_eq_phys`, `neg_mode_projects_neg`, `neg_subspace_injective`);
- in `lean/Sphaleron/MorseIndex.lean` and `lean/Sphaleron.lean`: the abstract codimension-1 index bound, inverse-Riccati crossing-form positivity, and the conditional sector-summation theorems (`block_counts_exact`, `sphaleron_morse_index_one`, `main_morse_index_one`).

In particular, the Lean root `Sphaleron.main_morse_index_one` assumes abstract per-sector count inequalities and zero-mode lower bounds packaged in the structure `CertifiedSphaleronWitness`; it contains no mass-ratio parameter $\rho$, no field definitions, no imported C99 outputs, and no instantiated witness. Exact symbolic verification of Eq. (9), all $10$ C-source block matrices across $K = 0, 1$ and general symbolic $K \ge 2$, the normalized $Q_{K,\pm}$, full Clifford anticommutators, and 3D Euler-Lagrange signs is performed by `code/verify_blocks_symbolic.py` (`results/verify_blocks_symbolic.txt`). Unbounded Sobolev/elliptic analysis on $\mathbb{R}^3$, parameter continuity, and singular Friedrichs/Riccati bridges (Propositions \ref{prop:crit} through \ref{prop:riccati}) are proved in prose in Sections \ref{sec.setup} through \ref{sec.riccati} (inventoried in `PROVENANCE.md`), and the numerical enclosures for the profile, five low ODE blocks, and pointwise/tail sectors are supplied by the C99 interval certifier.

## C99 directed-rounding hygiene and negative controls {#sec.c99-audit}

The standalone C99 certifier (`code/sph_cert.c` and four headers, zero external libraries beyond standard C99 headers, zero `libm` calls) compiles cleanly under `gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin`. Its numerical core is strict C99, while hardware MXCSR rounding-mode switching in `code/sph_interval.h` uses GCC x86-64 extensions (`__asm__ volatile ("stmxcsr"/"ldmxcsr")` with compiler memory barriers and `__attribute__((noinline))`), explicitly clearing both FTZ (bit 15) and DAZ (bit 6) and runtime-verifying all rounding modes and gradual underflow at startup (`verify_rounding_env()`). Every symmetric-matrix store avoids chained diagonal assignment undefined behavior, and all array indexing uses explicit nested 2D subscripts. Disassembly audits (`results/disasm_audit.txt`) verify zero FMA instructions, zero hardware square-root instructions, and zero x87 instructions in both `-O2` and `-O0` binaries. UndefinedBehaviorSanitizer (`-fsanitize=undefined -fno-sanitize-recover=all`) passes cleanly on `--points`, `--sabotage`, and `--slabs 300 0 5` (`results/ubsan_audit.txt`). Full bit-identical `-O0 == -O2` parity (zero bytes diff, matching SHA-256) holds on `--points`, `--sabotage`, and the complete 300-slab archive (`results/parity_check.txt`).

In addition, `--sabotage` (`results/sabotage_O2.txt`) verifies that $8/8$ deliberately falsified spectral claims (impossible $c_1 < 4.05$ bound, pointwise positivity on $K = 2$ even, $0$-crossing claims on $K = 0$ even at $+0.5\,m_W^2$ and $-2.40\,m_W^2$, $1$-crossing claims below the true eigenvalue at $-3.00\,m_W^2$ on $K = 0$ even and $-0.10\,m_W^2$ on $K = 1$ even, $0$-crossing on $K = 1$ odd at $+0.50\,m_W^2$, and essential-spectrum violation at $+1.20\,m_W^2$ on $K = 2$ even) are rejected with their exact expected error codes and `g_bad = 0`.

# Concluding remarks {#sec.concluding}

Theorem \ref{thm:main} settles the exact physical Morse index ($1$) and physical kernel dimension ($6$) of the three-dimensional $\mathrm{SU}(2)$-Higgs Klinkhamer-Manton sphaleron across the continuum of mass ratios $\rho = m_H / m_W \in [1.4, 1.7]$, encompassing the physical electroweak ratio $\rho \approx 1.55781$. The proof works by combining three structural reductions: exact ghost-splitting orthogonalization removes gauge redundancy without shifting the physical spectrum; measuring the angular operator against the nearer vacuum $w \in \{-1, +1\}$ via hedgehog gauge equivalence lowers the high-spin threshold to $K \ge 5$ with a wide uniform margin; and shifted-Riccati integration in the exact algebraic $L$-eigenbases turns eigenvalue counting for the remaining five singular radial systems into finite-interval Sylvester inertia checks.

In the literature on electroweak sphalerons [KM84; Yaf89; BK90; CLMW90; BJ94], the theorem promotes the longstanding numerical index-one picture near the physical Higgs mass to a mathematically certified statement on a continuous parameter interval. As for scope, Theorem \ref{thm:main} covers zero Weinberg mixing angle ($\theta_W = 0$), the closed mass-ratio interval $\rho \in [1.4, 1.7]$, and local uniqueness of the radial profile within the archived eight-dimensional shooting boxes along the continued branch. Nonzero Weinberg mixing angle, higher mass ratios approaching the Yaffe-Kunz-Brihaye bisphaleron bifurcations, and global uniqueness over all of configuration space lie outside the scope of this work.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/electroweak-sphaleron-morse-index (DOI: 10.5281/zenodo.25677694). The top-level `Makefile` provides the replay commands:

```text
make c99 ubsan parity  # strict C99, UBSan, -O0/-O2 300-slab parity
make python            # SymPy, block, zero-mode, and Arb checks
make lean              # Lean 4 build, leanchecker, axioms check
make figures           # regenerate Okabe-Ito PDF and PNG figures
make verify-sums       # verify SHA-256 checksums in results/
```

The C99 certifier requires only GCC on x86-64 Linux with no external math libraries; the Python symbolic verification, cross-checks, and figure script use Python 3 with `sympy`, `mpmath`, `python-flint`, `numpy`, and `matplotlib`; and the Lean 4 verification uses Lean v4.36.0 via `elan`.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AKY89]** T. Akiba, H. Kikuchi, T. Yanagida, *Free energy of the sphaleron in the Weinberg-Salam model*, Phys. Rev. D **40** (1989), no. 2, 588-600, doi:10.1103/PhysRevD.40.588.
- **[BJ94]** J. Baacke, S. Junker, *Quantum fluctuations around the electroweak sphaleron*, Phys. Rev. D **49** (1994), no. 4, 2055-2073, doi:10.1103/PhysRevD.49.2055.
- **[BK90]** Y. Brihaye, J. Kunz, *Normal modes around the SU(2) sphalerons*, Phys. Lett. B **249** (1990), no. 1, 90-96, doi:10.1016/0370-2693(90)90531-A.
- **[BtD85]** T. Bröcker, T. tom Dieck, *Representations of Compact Lie Groups*, Springer, Berlin, 1985.
- **[Bur84]** J. Burzlaff, *A classical lump in SU(2) gauge theory with a Higgs doublet*, Nucl. Phys. B **233** (1984), no. 2, 262-268, doi:10.1016/0550-3213(84)90415-2.
- **[CLMW90]** L. Carson, X. Li, L. McLerran, R.-T. Wang, *Exact computation of the small-fluctuation determinant around a sphaleron*, Phys. Rev. D **42** (1990), no. 6, 2127-2143, doi:10.1103/PhysRevD.42.2127.
- **[HLP52]** G. H. Hardy, J. E. Littlewood, G. Pólya, *Inequalities*, 2nd ed., Cambridge University Press, Cambridge, 1952.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, 2nd ed., Classics in Mathematics, Springer, Berlin, 1995.
- **[KB89]** J. Kunz, Y. Brihaye, *New sphalerons in the Weinberg-Salam theory*, Phys. Lett. B **216** (1989), no. 3-4, 353-359, doi:10.1016/0370-2693(89)91130-1.
- **[KM84]** F. R. Klinkhamer, N. S. Manton, *A saddle-point solution in the Weinberg-Salam theory*, Phys. Rev. D **30** (1984), no. 10, 2212-2220, doi:10.1103/PhysRevD.30.2212.
- **[Kra69]** R. Krawczyk, *Newton-Algorithmen zur Bestimmung von Nullstellen mit Fehlerschranken*, Computing **4** (1969), no. 3, 187-201, doi:10.1007/BF02234767.
- **[Man83]** N. S. Manton, *Topology in the Weinberg-Salam theory*, Phys. Rev. D **28** (1983), no. 8, 2019-2026, doi:10.1103/PhysRevD.28.2019.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[Pal79]** R. S. Palais, *The principle of symmetric criticality*, Comm. Math. Phys. **69** (1979), no. 1, 19-30, doi:10.1007/BF01941322.
- **[PDG24]** S. Navas et al., *Review of Particle Physics*, Phys. Rev. D **110** (2024), no. 3, 030001, doi:10.1103/PhysRevD.110.030001.
- **[RS78]** M. Reed, B. Simon, *Methods of Modern Mathematical Physics. IV: Analysis of Operators*, Academic Press, New York, 1978.
- **[Tau82]** C. H. Taubes, *The existence of a non-minimal solution to the SU(2) Yang-Mills-Higgs equations on $\mathbb{R}^3$. Part I*, Comm. Math. Phys. **86** (1982), no. 2, 257-298, doi:10.1007/BF01206014.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
- **[Yaf89]** L. G. Yaffe, *Static solutions of SU(2)-Higgs theory*, Phys. Rev. D **40** (1989), no. 10, 3463-3473, doi:10.1103/PhysRevD.40.3463.
