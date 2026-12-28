---
title: "When a vortex vibration melts into empty space: the two-vortex Abelian-Higgs spectral wall"
description: "A plain-language introduction to the certified transverse spectral wall threshold and dipole threshold resonance for two planar Abelian-Higgs vortices: how pulling a pair of magnetic flux tubes apart pushes an internal vibration smoothly into the radiation continuum at a unique critical half-separation in (1.2626, 1.2628), leaving behind a non-square-integrable dipole tail."
author: "Michaël Perreault"
date: "2026-12-28"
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
header_title: "When a vortex vibration melts into empty space"
---

**Abstract.** In the critical-coupling planar Abelian-Higgs model of superconductivity and cosmic strings, two vortices placed anywhere on a flat plane exert zero static force on one another. Yet if the pair is gently struck so that its cores vibrate in an internal *shape mode*, pulling the vortices apart gradually raises the mode's frequency until it collides with the radiation continuum and disappears. In soliton physics, such a disappearance point is called a *spectral wall*, a mechanism first discovered in one-dimensional kink collisions and later observed numerically for colliding planar vortices near half-separation $|d| \approx 1.25$. This plain-language introduction explains why proving rigorously that this disappearance actually happens on the infinite plane (without a hidden shallow bound state clinging to the threshold) is surprisingly delicate, how a conformal map turns the infinite half-plane into a finite disk where the problem becomes compact, and how directed-rounding interval arithmetic, arbitrary-precision cross-checks, and Lean 4 certify a unique transverse crossing in $d_* \in (1.2626, 1.2628)$ (full vortex separation $2 d_* \in (2.5252, 2.5256)$) together with a genuine dipole threshold resonance. It accompanies the research paper *Certified Transverse Spectral Wall Threshold and Dipole Resonance for Two Planar Abelian-Higgs Vortices*.

**Keywords.** Abelian-Higgs vortices; spectral wall; threshold resonance; Birman-Schwinger operator; conformal mapping; computer-assisted proof; Lean 4.

**MSC 2020.** 35Q40 (primary); 35P05, 35P15, 65G40, 81T13 (secondary).

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25703960](https://doi.org/10.5281/zenodo.25703960). This text is licensed under CC BY 4.0.*

# Two vortices that feel no static force, yet talk through vibrations {#sec.vortices}

In the planar Abelian-Higgs model (the mathematical core of Ginzburg-Landau superconductivity in two dimensions), magnetic flux penetrates a superconductor in quantized tubes called *vortices*. At the exact critical boundary between Type I and Type II superconductors, attractive scalar forces and repulsive magnetic forces cancel to the last decimal place. Clifford Taubes proved in 1980 that you can place two vortices at any pair of locations $(-d, 0)$ and $(+d, 0)$ on the plane and obtain a unique static equilibrium of the exact same energy, no matter what the separation $2d$ is [Tau80; JT80].

Even though two static vortices neither attract nor repel, they can still vibrate. Think of the two vortex cores as a twin-lobed potential well $V_d(x, y) = 1 - |\phi_d(x, y)|^2$ dug into the flat vacuum, where the Higgs field $|\phi_d|$ vanishes at the two vortex centers $(\pm d, 0)$ and recovers exponentially to $1$ far away. Just as a shallow pond can trap localized standing ripples below the minimum frequency of open-ocean waves, this potential well can trap discrete vibrational *shape modes* with squared frequency $\omega^2 < 1$ [GH95; AGMG15; AGMG16].

When the two vortices sit right on top of each other ($d = 0$), the merged double vortex holds a pair of degenerate dipole vibrations that oscillate either horizontally along the $x$-axis or vertically along the $y$-axis. As soon as you pull the vortices apart along the $x$-axis, that symmetry breaks [AGMM24]: the horizontal mode sinks deeper into the double well, while the vertical mode (symmetric under $x \mapsto -x$ and antisymmetric under $y \mapsto -y$, with a nodal line running right through both vortex centers along $y = 0$) is squeezed upward toward the continuum edge $\omega^2 = 1$. Figure 1 shows the twin-cored potential well together with the near-threshold vertical dipole trial mode at the lower bracket endpoint $d = 1.2626$ (where $\mu_1 > 1$, visually approximating the threshold resonance at $d_* \in (1.2626, 1.2628)$).

![Two-vortex potential well and near-threshold dipole trial mode at half-separation $d = 1.2626$ (lower endpoint of the certified crossing bracket, where $\mu_1 > 1$). Left: contours of $V_d(x, y) = 1 - |\phi_d(x, y)|^2$, peaking at $1$ at the two vortex centers $(\pm d, 0)$ along the dashed mirror axis $y = 0$. Right: the even-$x$, odd-$y$ near-threshold trial mode at $d = 1.2626$, showing opposite-sign lobes above and below the nodal axis whose certified dipole moment across $1.2626 \le d \le 1.2628$ produces a slowly decaying $y / r^2$ far-field tail at $d_*$.](../figures/fig1_potential_and_mode.png){width=90%}

<!-- audio-description
Two-panel contour plot of the planar two-vortex potential well and threshold dipole mode at d = 1.2626. Panel (a) shows the positive potential well V_d peaking at the two vermilion vortex centers (-d, 0) and (+d, 0) on the dashed nodal axis y = 0. Panel (b) shows the odd-y, even-x threshold resonance mode with a positive vermilion lobe in the upper half-plane and a negative blue mirror lobe in the lower half-plane, annotated with the certified dipole lower bound c_*(d_*) > 5.60 and the non-L^2 tail proportional to y/r^2.
-->

As the separation increases, this two-lobed vertical vibration gets pushed closer and closer to the edge of the radiation continuum until it can no longer stay trapped around the pair.

# What a spectral wall is, and why finite boxes cannot prove one {#sec.wall}

In 2019, Christoph Adam, Katarzyna Oles, Tomasz Romanczukiewicz, and Andrzej Wereszczynski discovered in one-dimensional soliton collisions that when an excited shape mode hits the continuum threshold and ceases to be normalizable, its sudden loss of localization creates an invisible obstacle in moduli space called a *spectral wall* [AORW19]. In 2024, Alberto Alonso-Izquierdo, Juan Mateos Guilarte, Morgan Rees, and Andrzej Wereszczynski observed numerically that the rising vertical shape mode of two separated planar Abelian-Higgs vortices reaches the continuum edge $\omega^2 = 1$ near half-separation $|d| \approx 1.25$ and acts as a spectral wall in collisions of excited vortices [AMRW24].

Why was a numerical observation not yet a mathematical proof? Two subtle mathematical obstacles stand in the way:

First, **a finite computational box can hide an exponentially weak bound state.** On an infinite plane, a vibration hovering at $\omega^2 = 0.999999$ spreads out over thousands of vortex radii. Put the problem inside any finite box with boundary walls, and the box squeezes that wide wave upward above $1$, making it look unbound when it is actually still bound on $\mathbb{R}^2$.

Second, **a local calculation near $d = 0$ cannot rule out wobbles or recrossings.** Perturbation theory around coinciding vortices predicts how the mode initially rises [AGMM24], but it carries no controlled remainder out to $d \approx 1.26$ and cannot guarantee that the mode crosses the threshold cleanly only once rather than dipping back below $1$.

# Folding the infinite half-plane into a disk {#sec.cayley}

To defeat both obstacles at once, the proof works directly at zero binding energy ($\omega^2 = 1$) using the *Birman-Schwinger operator* $K_d$. Rather than tracking a frequency $\omega^2(d)$ that becomes nearly flat against the continuum edge, $K_d$ asks a crisp geometric question: by what factor $\mu_1(d)$ would we need to divide the potential well $V_d$ so that a wave sits right at the edge of escape? By the Birman-Schwinger principle, the number of discrete bound states below the continuum edge equals the number of eigenvalues $\mu_k(d)$ of $K_d$ strictly greater than $1$.

Because our vibration is antisymmetric across the horizontal line $y = 0$, it vanishes identically on $y = 0$, so the entire problem lives on the upper half-plane $\{y > 0\}$ with zero boundary values. Now comes the key geometric move: the classic *Cayley conformal map* $z = 3 i (1 - w) / (1 + w)$ folds the entire infinite upper half-plane bijectively onto the finite unit disk $\{|w| < 1\}$, sending spatial infinity smoothly to the single boundary point $w = -1$. Because the two-dimensional Dirichlet energy is conformally invariant and the vortex potential $V_d$ decays exponentially faster than the conformal distortion grows, the infinite-plane Birman-Schwinger operator turns into a compact, well-behaved operator on the unit disk!

On the unit disk, the proof can attack the infinite-dimensional spectrum head-on using three interlocking tools:

1. **Global elliptic barriers for the two-vortex background.** Removing the two logarithmic vortex singularities with an exact exponential-integral ansatz leaves a smooth two-dimensional equation whose residual is trapped globally by a two-term analytic barrier combining modified Bessel functions around the cores and a polynomial-decay shield at large radius.
2. **Schur-complement spectral enclosures.** Splitting the unit disk into its lowest Dirichlet Bessel modes plus an explicit infinite-dimensional tail error turns upper bounds on $\mu_1(d)$ and $\mu_2(d)$ into finite matrix positivity checks (certified by interval Cholesky factorization) with zero unquantified truncation error.
3. **Uniform negative slope across $64$ contiguous boxes.** Covering the entire window $d \in [0.8, 1.6]$ without gaps by $64$ exact rational boxes and bounding the Hellmann-Feynman derivative via the Davis-Kahan angle inequality proves that $\mu_1(d)$ drops strictly downward everywhere on $[0.8, 1.6]$ with slope at most $-0.078892$, while $\mu_2(d)$ stays below $0.316581$.

Figure 2 displays the certified spectrum and uniform negative slope across all $64$ boxes, together with a magnified inset of the unique threshold crossing inside $d_* \in (1.2626, 1.2628)$ (corresponding to full vortex separation $2 d_* \in (2.5252, 2.5256)$).

![Left: certified $64$-box enclosure of the top Birman-Schwinger eigenvalue $\mu_1(d)$ (blue) and certified upper envelope of $\mu_2(d) \le 0.316581$ (green) across $0.8 \le d \le 1.6$, with independent high-precision check points (vermilion diamonds) and a zoomed inset showing the unique threshold crossing $d_* \in (1.2626, 1.2628)$ ($2 d_* \in (2.5252, 2.5256)$). Right: certified box upper bound on the slope $d\mu_1/dd$, remaining uniformly below $-0.078892 < -0.07 < 0$ across the entire interval.](../figures/fig2_spectral_wall_crossing.png){width=90%}

<!-- audio-description
Two-panel figure of the certified Birman-Schwinger spectrum and derivative across 64 rational boxes covering d in [0.8, 1.6]. Panel (a) shows the blue band for mu_1(d) crossing the dashed continuum edge mu = 1 cleanly once, the green upper bound mu_2(d) <= 0.316581, a vertical gap arrow >= 0.6348, vermilion diamond independent mpmath points, and a zoomed inset isolating d_* in (1.2626, 1.2628). Panel (b) displays the vermilion step curve of the certified slope upper bound staying uniformly below -0.078892 across all 64 boxes, far below the shaded forbidden non-negative slope region.
-->

Thus, inside the vertical even-$x$, odd-$y$ symmetry sector on $d \in [0.8, 1.6]$, the pair holds exactly one discrete vibration for $d < d_*$ and none at all for $d \ge d_*$.

# A genuine dipole resonance, not an embedded bound state {#sec.resonance}

Right at the critical separation $d_*$, where $\mu_1(d_*) = 1$, a subtle question remains: does the threshold wavefunction $\psi_*$ still decay fast enough to be a true square-integrable bound state (an embedded eigenvalue), or does it leak out into empty space as a genuine *threshold resonance*?

Symmetry and a single certified integral answer this decisively. Because $\psi_*$ is antisymmetric across $y = 0$ and symmetric across $x = 0$, its net charge (monopole moment) and horizontal dipole moment cancel out to zero. Its vertical dipole moment, however, adds up constructively across all four quadrants. Certifying directly across the entire crossing bracket $[1.2626, 1.2628]$ that the upper half-plane vertical dipole moment stays strictly above $5.60$ proves that at $d_*$, far away from the vortices, $\psi_*(x, y)$ decays like a two-dimensional dipole proportional to $y / r^2$. Integrating the square of $y / r^2$ over the infinite plane diverges logarithmically ($\int r^{-1}\,dr = \infty$), proving that the mode genuinely loses normalizability at $d_*$. Moreover, because the vortex Higgs modulus $|\phi_{d_*}|$ approaches $1$ exponentially at infinity, lifting this scalar resonance back into the full gauge-Higgs perturbation equations [AGMM24] preserves the exact same non-normalizable $y / r^2$ modulus tail in the physical Higgs fluctuation.

# Independent verification across three pillars {#sec.verification}

Every quantitative inequality in the theorem is verified by a standalone strict-C99 directed-rounding interval arithmetic program with zero external math library calls, audited at the machine-instruction level for zero fused multiply-add, hardware square-root, or legacy x87 instructions, verified byte-identically across compiler optimization levels (`-O0`, `-O2`) and undefined-behavior sanitization, and tested against ten paired negative-control checks (four gate-wire checks and six witness/operator/spectrum/cover perturbations) that are all rejected with their exact expected error codes [Moo66; Tuc11]. An independent arbitrary-precision Python check (`verify_arb.py`) separately tests the a priori tail inequality and three vortex-core barrier ratios in $200$-bit ball arithmetic, evaluates $64$ interior sample PDE residuals and boundary mismatches at the four rational points in $200$-bit ball arithmetic, checks the $46$ supplied Bessel-Dirichlet zeros in $50$-digit `mpmath`, and computes four finite-dimensional conformal-disk spectral projections plus a local secant estimate in $30$-digit `mpmath`. Finally, a standalone Lean 4.36.0 formalization audits all $48$ public theorem declarations ($24$ domain and structural assembly theorems plus $24$ ordered-ring foundation helpers) with zero `sorry` and standard kernel axioms only ($41$ axiom-free), while the unbounded continuum bridges are proved analytically in the research paper.

The theorem is intentionally scoped to the static even-$x$, odd-$y$ Class A scalar partner sector on $d \in [0.8, 1.6]$: global uniqueness over all separations, other symmetry or coupled gauge blocks (such as the centered Class B $1/r$ threshold solution at coincidence [AGMG16]), and time-dependent scattering dynamics (such as the dynamical trapping radius observed numerically in [AMRW24]) remain separate questions.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read-paper .unnumbered}

This introduction accompanies the research paper *Certified Transverse Spectral Wall Threshold and Dipole Resonance for Two Planar Abelian-Higgs Vortices* by Michaël Perreault (version 1.0, December 2026), which contains all formal proofs, exact hexadecimal tables, the C99 certifier, the Arb/`mpmath` cross-checks, the Lean 4.36.0 library, and the verification archive (target public repository: https://github.com/mik-tf/abelian-higgs-two-vortex-spectral-wall).

# References {#sec.refs .unnumbered}

- **[AGMG15]** A. Alonso-Izquierdo, W. García Fuertes, J. Mateos Guilarte, *A note on BPS vortex bound states*, arXiv:1509.06632 (2015).
- **[AGMG16]** A. Alonso-Izquierdo, W. García Fuertes, J. Mateos Guilarte, *Dissecting zero modes and bound states on BPS vortices in Ginzburg-Landau superconductors*, J. High Energy Phys. **2016** (2016), no. 5, 074, doi:10.1007/JHEP05(2016)074, arXiv:1602.09084.
- **[AGMM24]** A. Alonso-Izquierdo, W. García Fuertes, N. S. Manton, J. Mateos Guilarte, *Spectral flow of vortex shape modes over the BPS 2-vortex moduli space*, J. High Energy Phys. **2024** (2024), no. 1, 020, doi:10.1007/JHEP01(2024)020, arXiv:2310.17486.
- **[AMRW24]** A. Alonso-Izquierdo, J. Mateos Guilarte, M. Rees, A. Wereszczynski, *Spectral wall in collisions of excited Abelian Higgs vortices*, Phys. Rev. D **110** (2024), no. 6, 065004, doi:10.1103/PhysRevD.110.065004.
- **[AORW19]** C. Adam, K. Oles, T. Romanczukiewicz, A. Wereszczynski, *Spectral walls in soliton collisions*, Phys. Rev. Lett. **122** (2019), no. 24, 241601, doi:10.1103/PhysRevLett.122.241601, arXiv:1903.12100.
- **[GH95]** M. Goodband, M. Hindmarsh, *Bound states and instabilities of vortices*, arXiv:hep-ph/9503457 (1995).
- **[JT80]** A. Jaffe, C. H. Taubes, *Vortices and Monopoles: Structure of Static Gauge Theories*, Progress in Physics **2**, Birkhäuser, Boston, 1980.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[Tau80]** C. H. Taubes, *Arbitrary $N$-vortex solutions to the first order Ginzburg-Landau equations*, Comm. Math. Phys. **72** (1980), no. 3, 277-292, doi:10.1007/BF01197552.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
