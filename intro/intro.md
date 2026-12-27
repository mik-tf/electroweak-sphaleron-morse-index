---
title: "Why does the electroweak sphaleron have only one way down?"
description: "A plain-language introduction to the certified Morse index of the electroweak Klinkhamer-Manton sphaleron: how a mountain pass in field space separates two vacua, why it has exactly one unstable direction across Higgs-to-W mass ratios from 1.4 to 1.7, and how interval arithmetic and Lean 4 prove it."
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
header_title: "Why does the electroweak sphaleron have only one way down?"
---

**Abstract.** In the zero-Weinberg-angle $\mathrm{SU}(2)$-Higgs limit of electroweak theory, empty space is not a single valley on an energy landscape, but an infinite chain of identical valleys separated by mountain ridges. Sitting on the barrier between neighboring valleys is an unstable, localized lump of weak-force and Higgs fields called the sphaleron. Physicists have calculated numerically since the 1980s that this configuration is a true index-one saddle with exactly one local downhill direction, a property that controls how baryon-number-violating transitions happen in the early universe. Yet turning those calculations into a mathematical proof has remained open because the energy landscape has infinitely many dimensions. This introduction explains how a combination of symmetry, classical differential-equation geometry, exact symbolic algebra, directed-rounding interval arithmetic, and formal verification in Lean 4 proves that, at zero Weinberg mixing angle, the sphaleron has exactly one unstable direction and six neutral symmetry directions across the entire mass-ratio interval from $1.4$ to $1.7$, including the measured Higgs-to-$W$ boson mass ratio near $1.55781$. It accompanies the research paper *Certified Morse Index One of the Three-Dimensional SU(2)-Higgs Sphaleron for Mass Ratios in [1.4, 1.7]*.

**Keywords.** electroweak sphaleron; Klinkhamer-Manton sphaleron; Morse index; saddle point; interval arithmetic; formal verification.

*Version 1.0.1, 2026-12-27. DOI: [10.5281/zenodo.25677694](https://doi.org/10.5281/zenodo.25677694). This text is licensed under CC BY 4.0.*

# A mountain pass in field space {#sec.pass}

Picture a chain of deep valleys separated by a ridge. A hiker walking from one valley to the next crosses the ridge over a mountain pass. Stand right at the center of that pass and look around: along the path forward and backward the ground slopes down into the two valleys, while to the left and right the canyon walls rise steeply upward.

The number of independent directions in which the ground slopes downward at a critical point is called its *Morse index*. A valley bottom has Morse index zero (every direction goes up). A simple mountain pass has Morse index one (one direction goes down, all others rise or stay flat). A hilltop in two dimensions has Morse index two (every direction goes down). Notice that Morse index one is a *local* property of the pass: it certifies that there is only one downhill direction in a neighborhood of the saddle, without by itself proving that no lower pass exists elsewhere in configuration space.

In 1983 Nicholas Manton noticed that the static energy landscape of the $\mathrm{SU}(2)$-Higgs electroweak theory (at zero Weinberg mixing angle, where the weak hypercharge coupling is turned off) has exactly this chain-of-valleys geometry [Man83]. One year later, Frans Klinkhamer and Nicholas Manton constructed the hedgehog saddle-point configuration sitting on the ridge between neighboring vacua and named it the *sphaleron*, from a Greek word meaning "ready to fall" [KM84]. At the core of the sphaleron, the Higgs field drops to zero while the weak gauge field twists around it like a hedgehog's spines; far from the core, both fields relax exponentially back to the vacuum.

Figure 1 gives an illustrative view of the radial shape of the sphaleron and where its energy sits in space, evaluated at the benchmark mass ratio $\rho = 1.558$ near the measured Higgs-to-$W$ ratio $m_H / m_W \approx 1.55781$ [PDG24].

![Illustrative radial profiles and energy density (computed by float64 shooting from the midpoints of the certified benchmark boxes). Left: the gauge profile $w(r)$ transitions smoothly from $+1$ at the center to $-1$ at infinity, while the Higgs profile $h(r)$ rises from $0$ to $+1$ (solid and dashed curves at $\rho = 1.558$; shaded bands span the $\rho = 1.4$ and $\rho = 1.7$ endpoint curves). Right: the radial energy density is sharply localized around the core before decaying exponentially to the vacuum.](../figures/fig1_profile_and_energy.png){width=96%}

The localized energy profile makes the sphaleron look deceptively simple. Proving its Morse index is much harder, because a three-dimensional field configuration can be perturbed in infinitely many independent directions.

# Why one downhill direction matters {#sec.why-one}

Suppose a hiker stands at a saddle on a ridge, only to discover that stepping sideways also goes downhill. Then the configuration is not an index-one mountain pass at all, but a higher saddle with Morse index two or more. In fact, Laurence Yaffe [Yaf89] and Jutta Kunz and Yves Brihaye [KB89] showed numerically in 1989 that if the Higgs boson were about twelve times heavier than the $W$ boson, the sphaleron actually *does* develop extra downhill directions and splits into new branches called bisphalerons.

Near the real-world mass ratio $m_H / m_W \approx 1.55781$, numerical computations by Akiba, Kikuchi, and Yanagida [AKY89] (treating the lowest modes directly and higher waves approximately), Yaffe [Yaf89], Brihaye and Kunz [BK90], and Carson, Li, McLerran, and Wang [CLMW90] all pointed to the same clean picture in the zero-Weinberg-angle $\mathrm{SU}(2)$-Higgs model: the sphaleron should have Morse index exactly one, plus six completely flat directions that cost zero energy because they merely shift the lump in three-dimensional space (three translations) or rotate its internal Higgs orientation (three custodial rotations).

Floating-point calculations, however, can check only a finite list of mass ratios, a finite box radius, and a finite number of perturbation shapes. To turn that physical picture into a mathematical theorem for *every* real mass ratio in $[1.4, 1.7]$ and *every* three-dimensional perturbation, four obstacles must be cleared simultaneously.

First, gauge freedom adds infinitely many spurious flat directions that do not change the physics; they must be factored out cleanly without changing the count of negative modes. Second, the sphaleron profile lives on the infinite half-line $[0, \infty)$ and has no closed-form formula. Third, perturbations split into infinitely many angular momentum channels $K = 0, 1, 2, \dots$, and every single channel up to infinity must be ruled out. Fourth, the theorem must hold for the *uncountable continuum* of real numbers $\rho \in [1.4, 1.7]$, not merely at sampled grid points.

# Taming infinitely many directions {#sec.taming}

The proof tackles those four obstacles by breaking the infinite-dimensional problem into layers where each tool does what it does best.

To remove redundant gauge directions, the proof adds a background-gauge fixing term whose associated "ghost" operator is strictly positive everywhere because the certified Higgs field never vanishes away from the origin. An orthogonal splitting theorem, formalized in Lean 4, guarantees that adding this positive gauge-fixing term leaves both the number of negative modes and the number of genuine flat directions completely unchanged.

Next, because the sphaleron is spherically symmetric up to an internal rotation, all thirteen field components decouple by a combined angular momentum called *grand-spin* $K = 0, 1, 2, \dots$ and by parity (even or odd). Each $(K, \text{parity})$ sector is a small system of at most seven coupled one-dimensional differential equations.

For all large grand-spin channels $K \ge 5$, centrifugal repulsion grows like $(K-2)(K-1)/r^2$, aided by Hardy's inequality $+1/(4r^2)$. By measuring the sphaleron's potential against whichever vacuum ($w = +1$ or $w = -1$) is closer at each radius, the proof shows analytically (and checks in Lean 4) that every channel with $K \ge 5$ is strictly uphill whenever a single potential constant $c_1(\rho)$ stays below $\frac{57}{4} - 4\sqrt{6} \approx 4.4520$. Across all $300$ slices covering $[1.4, 1.7]$, the certified upper bound on $c_1(\rho)$ never exceeds $4.18673$, leaving a uniform analytic margin greater than $0.265$ for infinitely many channels at once.

For the intermediate channels ($K = 2$ odd, and both parities of $K = 3$ and $K = 4$), checking positivity at every radius using interval matrix factorizations rules out any negative or zero modes completely.

That leaves just five low channels ($K = 0$ even and odd, $K = 1$ even and odd, and $K = 2$ even). Here the proof uses a shifted matrix Riccati equation, the multi-dimensional cousin of counting how many times a pendulum swings through zero. Tracking the signature of the Riccati matrix from $r = 0$ to $r = \infty$ at energy shift $\delta = 0.5\,m_W^2$ proves that $K = 0$ odd and $K = 2$ even have zero crossings (hence strictly uphill), while $K = 0$ even, $K = 1$ odd, and $K = 1$ even each cross zero at most once. Because we already have explicit flat modes in $K = 1$ odd (three translations) and $K = 1$ even (three custodial rotations), those two channels have zero negative modes and exact nullity $3 + 3 = 6$. In $K = 0$ even, an explicit compactly supported test deformation gives a strictly negative energy curvature ($\le -0.6367\,m_W^2$), proving that its single crossing corresponds to one simple negative eigenvalue.

Figure 2 illustrates both the uniform $K \ge 5$ safety margin and the certified enclosures of the unique unstable eigenvalue across the entire interval $[1.4, 1.7]$.

![Left: the certified potential constant $c_1(\rho)$ plotted as exact piecewise-constant steps across all 300 exact rational slabs stays uniformly below $4.19$ and well below the analytic $K \ge 5$ threshold $\frac{57}{4} - 4\sqrt{6} \approx 4.4520$. Right: the unique $K = 0$ even unstable eigenvalue $\mu_0(\rho)/m_W^2$ is trapped uniformly between $-2.80$ and $-0.6367$ across all 300 slabs, with tight certified dyadic boxes at $\rho = 1.4$, $1.558$, and $1.7$.](../figures/fig2_spectral_enclosures.png){width=96%}

Across the entire interval $[1.4, 1.7]$, the $K \ge 5$ tail margin stays above $0.265$ and the unique unstable eigenvalue stays strictly negative ($\le -0.6367\,m_W^2$), while the six physical symmetry modes lie exactly at zero.

# How a computer proves a continuum theorem {#sec.how-computer}

A natural question is how a finite computer run can prove something for every real number $\rho$ between $1.4$ and $1.7$. The answer is *interval arithmetic* [Moo66; Tuc11]. Instead of computing with single approximate decimals, the standalone C99 certifier replaces every real number with a closed interval $[a, b]$ and instructs the CPU hardware to round every lower endpoint downward and every upper endpoint upward. Every intermediate value is mathematically guaranteed to lie inside its computed interval.

To cover the continuous range $[1.4, 1.7]$, the certifier splits it into $300$ exact rational slabs of width $1/1000$, from $4200/3000$ to $5100/3000$. On each slab, the entire interval of mass ratios is fed into the differential equations at once. Near the origin ($r \le 0.25$) and near infinity ($r \ge 14$), analytic fixed-point contractions bound the infinite tails without ever truncating space; across the interior $[0.25, 14]$, an order-8 interval Taylor integrator and an eight-dimensional Krawczyk contraction prove that a true sphaleron profile exists and is locally unique inside an archived box. At each of the $299$ shared endpoints where two slabs meet, a certified point box fits inside both adjacent slab boxes, gluing the $300$ pieces into a single continuous family.

To guard against compiler bugs or arithmetic shortcuts, the certifier uses no math library (`libm`), uses GCC x86-64 extensions solely for hardware rounding-mode control, forbids fused multiply-add instructions (verified to zero instructions in disassembled machine code), produces byte-for-byte identical raw hexadecimal certificates at optimization levels `-O0` and `-O2`, passes UndefinedBehaviorSanitizer cleanly, and rejects all eight deliberately falsified sabotage claims for their exact expected mathematical reasons. An exact symbolic SymPy script verifies the angular-parity matrix blocks directly against the C source with zero residual, and an independent arbitrary-precision Python and Arb program cross-checks the profiles, energies, and eigenvalues. Meanwhile, Lean 4 checks separate algebraic identities, the $K \ge 5$ threshold inequality over ordered rings, abstract ghost-splitting and codimension-1 index lemmas, and a conditional sector-summation theorem with zero `sorry` and only standard axioms, whose abstract witness structure takes per-sector count constraints and zero-mode lower bounds as hypotheses (with no mass-ratio parameter, analytic bridges, or C99 bounds encoded inside Lean).

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read-paper .unnumbered}

This introduction accompanies the research paper *Certified Morse Index One of the Three-Dimensional SU(2)-Higgs Sphaleron for Mass Ratios in [1.4, 1.7]* by Michaël Perreault (version 1.0, December 2026), which contains all definitions, complete analytic proofs, exact hexadecimal and outward rational tables, the standalone C99 certifier, the symbolic and arbitrary-precision Python verifiers, the Lean 4 project, and the verification archive (target public repository: https://github.com/mik-tf/electroweak-sphaleron-morse-index).

# References {#sec.refs .unnumbered}

- **[AKY89]** T. Akiba, H. Kikuchi, T. Yanagida, *Free energy of the sphaleron in the Weinberg-Salam model*, Phys. Rev. D **40** (1989), no. 2, 588-600, doi:10.1103/PhysRevD.40.588.
- **[BK90]** Y. Brihaye, J. Kunz, *Normal modes around the SU(2) sphalerons*, Phys. Lett. B **249** (1990), no. 1, 90-96, doi:10.1016/0370-2693(90)90531-A.
- **[CLMW90]** L. Carson, X. Li, L. McLerran, R.-T. Wang, *Exact computation of the small-fluctuation determinant around a sphaleron*, Phys. Rev. D **42** (1990), no. 6, 2127-2143, doi:10.1103/PhysRevD.42.2127.
- **[KB89]** J. Kunz, Y. Brihaye, *New sphalerons in the Weinberg-Salam theory*, Phys. Lett. B **216** (1989), no. 3-4, 353-359, doi:10.1016/0370-2693(89)91130-1.
- **[KM84]** F. R. Klinkhamer, N. S. Manton, *A saddle-point solution in the Weinberg-Salam theory*, Phys. Rev. D **30** (1984), no. 10, 2212-2220, doi:10.1103/PhysRevD.30.2212.
- **[Man83]** N. S. Manton, *Topology in the Weinberg-Salam theory*, Phys. Rev. D **28** (1983), no. 8, 2019-2026, doi:10.1103/PhysRevD.28.2019.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[PDG24]** S. Navas et al., *Review of Particle Physics*, Phys. Rev. D **110** (2024), no. 3, 030001, doi:10.1103/PhysRevD.110.030001.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
- **[Yaf89]** L. G. Yaffe, *Static solutions of SU(2)-Higgs theory*, Phys. Rev. D **40** (1989), no. 10, 3463-3473, doi:10.1103/PhysRevD.40.3463.
