---
title: "Certified Transverse Spectral Wall Threshold and Dipole Resonance for Two Planar Abelian-Higgs Vortices"
description: "We prove that for critical planar two-vortex Abelian-Higgs fields on d in [4/5, 8/5], the even-x, odd-y Class A Birman-Schwinger top eigenvalue mu_1(d) (separated from mu_2 <= 0.316581 by gap >= 0.634844, slope <= -0.078892) crosses 1 uniquely at d_* in (1.2626, 1.2628) with dipole moment c_*(d_*) > 5.60."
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
header_title: "Two-vortex planar Abelian-Higgs spectral wall"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove a unique, strictly transverse spectral threshold crossing and non-$L^2$ dipole threshold resonance for the critical-coupling planar Abelian-Higgs two-vortex family on half-separation $d \in [4/5, 8/5] = [0.8, 1.6]$ (full separation $2d \in [1.6, 3.2]$). Let $(\phi_d, A_d)$ be the Taubes two-vortex solution with simple zeros at $(\pm d, 0)$, $H_d = -\Delta + |\phi_d|^2$ the Class A scalar partner operator with well $V_d = 1 - |\phi_d|^2 > 0$, and $K_d$ the zero-energy Birman-Schwinger operator of $H_d - 1 = -\Delta - V_d$ on the even-$x$, odd-$y$ sector $L^2_{eo}(\mathbb{R}^2)$, unitarily equivalent via a Cayley map to a compact positive self-adjoint operator on $L^2_e(\mathbb{D})$. Across all $64$ exact rational boxes $[(64+j)/80, (65+j)/80]$ covering $[4/5, 8/5]$, we certify that the top eigenvalue $\mu_1(d)$ is simple, separated from $\mu_2(d) \le 0.316581 < 1$ by gap $\mu_1(d) - \mu_2(d) \ge 0.634844 > 0.60$, and strictly decreasing with $d\mu_1/dd \le -0.078892 < -0.07 < 0$. Endpoint and bracket enclosures prove $\mu_1(d) = 1$ has a unique solution $d_* \in (12626/10000, 12628/10000) = (1.2626, 1.2628)$ ($2d_* \in (2.5252, 2.5256)$), giving exactly one bound state below $1$ on $[4/5, d_*)$ and zero on $[d_*, 8/5]$ in $L^2_{eo}(\mathbb{R}^2)$. At $d_*$, symmetry kills the monopole and horizontal dipole moments while interval certification over $[12626/10000, 12628/10000]$ proves vertical dipole moment $c(d) \in [5.603621, 5.698907]$, hence $c(d_*) > 5.60$ ($P_y(d_*) = 2c(d_*) > 11.20$), yielding a non-$L^2$ $y/r^2$ threshold tail preserved under the unit-frequency Class A Higgs lift. The proof combines analytic bridges, a zero-`libm` C99 MXCSR certifier (zero FMA/hwsqrt/x87, `-O0 == -O2 == UBSan` parity, $10/10$ sabotage rejections), $200$-bit Arb / $50$-digit `mpmath` checks, and a zero-`sorry` Lean 4.36.0 kernel ($48/48$ audited theorems).

**Keywords.** Abelian-Higgs vortices, Taubes equation, spectral wall, threshold resonance, Birman-Schwinger operator, Cayley conformal map, Schur complement, computer-assisted proof, interval arithmetic, Lean 4.

**MSC 2020.** 35Q40 (primary); 35P05, 35P15, 65G40, 81T13 (secondary).

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25703960](https://doi.org/10.5281/zenodo.25703960). Research paper. The text and figures are licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## Background and prior work {#sec.background}

At critical Bogomol'nyi coupling in two spatial dimensions, static finite-energy configurations of the planar Abelian-Higgs (Ginzburg-Landau) model with topological winding number $n \ge 1$ are classified completely by Taubes' existence and uniqueness theorem [Tau80; JT80]: every unordered $n$-tuple of vortex centers in $\mathbb{R}^2$ determines a unique gauge equivalence class of Bogomol'nyi-Prasad-Sommerfield (BPS) vortex solutions $(\phi, A)$ minimizing the static energy at $E = \pi n$. Because the static energy is independent of the vortex positions, the $n$-vortex moduli space $\mathcal{M}_n \cong \mathbb{C}^n$ is spanned by $2n$ zero modes, and low-energy vortex dynamics is governed to leading order by geodesic motion on $\mathcal{M}_n$.

When internal normal modes (shape modes) of the vortices are excited, geodesic motion is modified dramatically by the spatial dependence of the discrete fluctuation spectrum along $\mathcal{M}_n$. Normal modes of axially symmetric centered vortices were first computed numerically by Goodband and Hindmarsh [GH95] and analyzed systematically via a supersymmetric factorization into Class A and Class B perturbation channels by Alonso-Izquierdo, García Fuertes, and Mateos Guilarte [AGMG15; AGMG16] (see also [AM24] for a mode-by-mode multiplet decomposition). In particular, [AGMG15; AGMG16] showed that the positive-frequency discrete modes of the Class A fluctuation operator reduce cleanly to the scalar Schrödinger operator
$$H = -\Delta + |\phi|^2 \tag{1}$$
on $L^2(\mathbb{R}^2)$ with continuum threshold $\sigma_{\mathrm{ess}}(H) = [1, \infty)$, and also identified an explicit Class B threshold solution decaying as $1/r$ (with logarithmically divergent $L^2$ norm) at $n = 2$ coincidence $d = 0$.

For one-dimensional kink-impurity scattering, Adam, Oles, Romanczukiewicz, and Wereszczynski [AORW19] discovered the *spectral wall* mechanism: when an excited discrete shape mode crosses the mass threshold into the continuum at a critical point of moduli space, the loss of normalizability creates an effective barrier in collective-coordinate dynamics that can reflect or trap an incoming excited soliton depending on the mode amplitude. For separated planar BPS two-vortex configurations with zeros at $(\pm d, 0)$, Alonso-Izquierdo, García Fuertes, Manton, and Mateos Guilarte [AGMM24] derived the scalar reduction and explicit Class A supersymmetric lift (their equations (14) and (15)), computed the leading quadratic splitting $\omega^2(d) \approx 0.97303 \pm 0.025873\,d^2$ of the degenerate centered $n = 2$ doublet near coincidence $d = 0$ (equation (33); reused in collective-coordinate models [AMMW24]), and tracked the separated spectrum numerically on a finite grid. Soon after, Alonso-Izquierdo, Mateos Guilarte, Rees, and Wereszczynski [AMRW24] observed numerically that the rising odd-$y$, even-$x$ shape mode reaches the continuum edge $\omega^2 = 1$ near half-separation $|d| \approx 1.25$ (quoting $[1.2, 2.0]$ as an approximate range and observing dynamical trapping near $|d| \approx 1.7$ in full PDE scattering).

On the rigorous analytical side, several complementary advances have appeared recently. Christiansen, Datchev, and Griffin [CDG24] established logarithmic (Lambert-$W$) threshold disappearance laws for two-dimensional Schrödinger operators in angular momentum one for compactly supported radial potentials. Gavrea, Harland, and Speight [GHS26] proved scalar lifting and bound-state existence theorems for gauged $\mathbb{C}P^1$ vortices. Li and Orriols [LO26] obtained uniform planar coercivity estimates for $-\Delta + |\phi|^2$ on multi-vortex backgrounds near minimal surfaces. Most closely on the computer-assisted spectral side, Lührmann, Palacios, Pusateri, Schlag, and Shahshahani [LPPSS26] rigorously certified the discrete spectrum and excluded threshold resonance for the radial degree-one Abelian-Higgs vortex using interval ODE propagation and Bessel $K_0$ tail majorants.

To position our contribution accurately: the spectral wall mechanism [AORW19], the Class A scalar reduction and supersymmetric lift [AGMG15; AGMG16; AGMM24], the local $d^2$ perturbation splitting near $d = 0$ [AGMM24], and the numerical observation of the separated two-vortex shape mode reaching the continuum edge near $|d| \approx 1.25$ [AMRW24] are all prior work. In a six-source literature audit conducted on 2026-12-27 (including independent cross-family proof-body inspection), we found numerical studies of the BPS two-vortex wall and rigorous degree-one spectral estimates, but no earlier proof of a unique transverse threshold crossing in the even-$x$, odd-$y$ scalar sector for separated two-vortex configurations over half-separations $d \in [0.8, 1.6]$. Converting the numerical observation into a rigorous infinite-plane theorem requires resolving two structural obstructions that finite-box discretizations and small-$d$ perturbations cannot overcome: (i) a finite-box eigenvalue above $1$ cannot rule out an exponentially shallow infinite-plane bound state near the continuum edge, and (ii) local perturbative splitting at $d = 0$ cannot rule out non-monotonicity or recrossing at finite separation.

## Main result {#sec.main-result}

For every half-separation $d > 0$, let $(\phi_d, A_d)$ be the unique critical-coupling planar Taubes two-vortex solution [Tau80] with simple zeros at $(d, 0)$ and $(-d, 0)$ (full vortex separation $2d$). Setting $u_d := \ln(|\phi_d|^2) < 0$ on $\mathbb{R}^2 \setminus \{(\pm d, 0)\}$, the Taubes equation reads
$$-\Delta u_d + e^{u_d} = 1 - 4\pi\bigl(\delta_{(d,0)} + \delta_{(-d,0)}\bigr), \qquad \lim_{|z| \to \infty} u_d(z) = 0. \tag{2}$$
Subtracting the continuum edge $1$ from the Class A scalar partner operator $H_d = -\Delta + |\phi_d|^2$ yields $H_d - 1 = -\Delta - V_d$, where the strictly positive, exponentially decaying potential well is
$$V_d(x, y) := 1 - |\phi_d(x, y)|^2 = 1 - e^{u_d(x, y)} > 0. \tag{3}$$
Let $L^2_{eo}(\mathbb{R}^2) := \{\psi \in L^2(\mathbb{R}^2) : \psi(-x, y) = \psi(x, y),\; \psi(x, -y) = -\psi(x, y)\}$ be the even-$x$, odd-$y$ reflection subspace, which identifies unitarily (via restriction to $y > 0$ multiplied by $\sqrt{2}$) with $L^2_e(\mathbb{R}^2_+)$ equipped with Dirichlet boundary conditions on $\{y = 0\}$. Under the Cayley conformal bijection
$$z = i R\,\frac{1 - w}{1 + w}, \qquad R = 3, \tag{4}$$
mapping the open unit disk $\mathbb{D} = \{w \in \mathbb{C} : |w| < 1\}$ onto the upper half-plane $\mathbb{R}^2_+ = \{z = x + i y : y > 0\}$, the zero-energy Birman-Schwinger operator of $H_d - 1$ on $L^2_{eo}(\mathbb{R}^2)$ is unitarily equivalent (Proposition \ref{prop:cayley}) to the compact, positive, self-adjoint operator on the even-$\theta$ subspace $L^2_e(\mathbb{D}) := \{u \in L^2(\mathbb{D}) : u(\bar{w}) = u(w)\}$ given by
$$K_d := (-\Delta_{\mathbb{D}})^{-1/2} M_{\widetilde{V}_d} (-\Delta_{\mathbb{D}})^{-1/2}, \qquad \widetilde{V}_d(w) := V_d(z(w))\,J(w), \qquad J(w) := \frac{4 R^2}{|1 + w|^4}. \tag{5}$$
Here $-\Delta_{\mathbb{D}}$ is the Dirichlet Laplacian on $\mathbb{D}$ (with even-$\theta$ eigenvalues $j_{m,k}^2$, $m \ge 0$, $k \ge 1$). Let $\mu_1(d) \ge \mu_2(d) \ge \cdots > 0$ denote the eigenvalues of $K_d$ counted with multiplicity. By the Birman-Schwinger principle, the number of discrete eigenvalues of $H_d$ strictly below $1$ in $L^2_{eo}(\mathbb{R}^2)$ equals the number of eigenvalues of $K_d$ strictly greater than $1$.

```{=latex}
\begin{theorem}[Unique transverse spectral wall threshold and dipole resonance on {$[4/5, 8/5]$}]\label{thm:main}
```

For the critical-coupling planar two-vortex Taubes family on the half-separation window $d \in [4/5, 8/5] = [0.8, 1.6]$ (full separation $2d \in [1.6, 3.2]$), the Birman-Schwinger operator $K_d$ on the even-$x$, odd-$y$ Class A scalar partner sector $L^2_{eo}(\mathbb{R}^2)$ satisfies all of the following rigorously certified properties:

1. **Strict uniform subthreshold separation ($\mu_2 < 1$ and spectral gap).** For every $d \in [4/5, 8/5]$, the top eigenvalue $\mu_1(d)$ is simple and uniformly separated from $\mu_2(d)$:
   $$\mu_2(d) \le 0.316581 < 1, \qquad \mu_1(d) - \mu_2(d) \ge 0.634844 > 0.60,$$
   certified across all $64$ contiguous exact rational boxes $[(64+j)/80, (65+j)/80]$ (exact IEEE-754 bounds $\mu_2(d) \le \mathtt{0x1.442dca9e0e308p{-}2}$ and $\mu_1(d) - \mu_2(d) \ge \mathtt{0x1.450a526c4f8e4p{-}1}$).
2. **Uniform strict monotonicity and transversality.** The function $d \mapsto \mu_1(d)$ is continuously differentiable and strictly decreasing across the entire window $[4/5, 8/5]$, with uniform negative derivative bound
   $$\frac{d\mu_1}{dd}(d) \le -0.078892 < -0.07 < 0 \qquad \text{for all } d \in [4/5, 8/5]$$
   (exact IEEE-754 upper bound $\mathtt{-0x1.4324ee0ccb2a4p{-}4}$).
3. **Endpoint signs, unique localized threshold crossing, and exact mode count.** At the window endpoints and at the exact rational bracket endpoints $d_{\mathrm{lo}} = 12626/10000 = 1.2626$ and $d_{\mathrm{hi}} = 12628/10000 = 1.2628$, outward-rounded decimal enclosures of the exact hexadecimal certificates satisfy
   $$\mu_1(4/5) \in [1.098584923,\, 1.100437777] > 1, \qquad \mu_1(8/5) \in [0.920010115,\, 0.922205457] < 1,$$
   $$\mu_1(12626/10000) \in [1.000002138,\, 1.000039143] > 1, \qquad \mu_1(12628/10000) \in [0.999955349,\, 0.999992355] < 1.$$
   Consequently, there exists a **unique** threshold crossing $d_* \in [4/5, 8/5]$ solving $\mu_1(d_*) = 1$, strictly enclosed in
   $$d_* \in \left(\frac{12626}{10000},\; \frac{12628}{10000}\right) = (1.2626,\, 1.2628), \qquad 2 d_* \in \left(\frac{25252}{10000},\; \frac{25256}{10000}\right) = (2.5252,\, 2.5256)$$
   (widths $2 \times 10^{-4}$ in $d$ and $4 \times 10^{-4}$ in $2d$). In particular, within $L^2_{eo}(\mathbb{R}^2)$ over $[4/5, 8/5]$:
   - for every $d \in [4/5, d_*)$, $H_d$ has **exactly one** discrete eigenvalue strictly below $1$ ($\mu_1(d) > 1 > \mu_2(d)$);
   - for every $d \in [d_*, 8/5]$, $H_d$ has **zero** discrete eigenvalues strictly below $1$ ($\mu_1(d) \le 1$ and $\mu_2(d) < 1$).
4. **Simple nonzero $y/r^2$ threshold resonance tail and Class A supersymmetric lift.** At $d_*$, the threshold solution $\psi_* = (-\Delta_{\mathbb{D}})^{-1/2} u_1(d_*)$ (extended oddly across $y = 0$) of $(-\Delta - V_{d_*})\psi_* = 0$ is a simple finite-energy solution in $C^\infty(\mathbb{R}^2) \cap \dot{H}^1(\mathbb{R}^2)$ in the even-$x$, odd-$y$ sector. Its monopole moment and horizontal ($x$) dipole moment vanish identically by symmetry, while its upper half-plane vertical dipole moment $c(d) := \iint_{\mathbb{R}^2_+} y V_d(x, y) \psi_1(d; x, y)\,dx\,dy$ is directly certified in interval arithmetic across the entire crossing bracket $d \in [12626/10000, 12628/10000]$ to satisfy $c(d) > 5.60 > 0$ uniformly (and in particular $c(d_*) > 5.60 > 0$, first-quadrant moment $c_Q(d_*) = \frac{1}{2} c(d_*) > 2.80 > 0$, full-plane vertical dipole moment $P_y(d_*) = 2 c(d_*) = 4 c_Q(d_*) > 11.20 > 0$). Hence $\psi_*(x, y) = \frac{P_y(d_*)}{2\pi}\,\frac{y}{r^2} + O(r^{-2})$ as $r = |(x, y)| \to \infty$, which fails $L^2(\mathbb{R}^2)$ integrability logarithmically ($\int_{R_0}^\infty r^{-1}\,dr = \infty$), proving a genuine zero-energy threshold resonance rather than an embedded $L^2$ eigenvalue. Under the unit-frequency ($\omega^2 = 1$) Class A supersymmetric lift $(\delta A_1, \delta A_2, \delta\phi_1, \delta\phi_2) = (\partial_y \psi_*, -\partial_x \psi_*, \phi_{1,d_*}\psi_*, \phi_{2,d_*}\psi_*)$ [AGMM24, eq. (15)], since $|\phi_{d_*}(z)| \to 1$ exponentially at infinity, the lifted physical Higgs perturbation retains this nonzero $y/r^2$ non-$L^2$ modulus tail.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: results/boxes_64_O2.txt
-->

Figure 1 illustrates the geometric origin of Theorem \ref{thm:main} at the lower endpoint $d_{\mathrm{lo}} = 1.2626$ of the certified crossing bracket (where $\mu_1(d_{\mathrm{lo}}) > 1$). The twin-cored potential well $V_d$ is symmetric across both axes, whereas the near-threshold trial mode vanishes identically along the horizontal mirror line $y = 0$ and concentrates into two opposite-sign vertical dipole lobes approximating $\psi_*$, whose nonzero dipole moment drives the non-$L^2$ far-field tail at $d_*$.

![Two-vortex potential well and near-threshold dipole trial mode at the lower crossing-bracket endpoint $d_{\mathrm{lo}} = 1.2626$ (where $\mu_1 > 1$, computed directly from the archived $50 \times 50$ Chebyshev witness and $45$-mode conformal-disk trial eigenvector). Left: contours of $V_d(x, y) = 1 - |\phi_d(x, y)|^2$, attaining $1$ at the two vortex zeros $(\pm d, 0)$ along the dashed nodal mirror axis $y = 0$. Right: normalized near-threshold trial mode at $d_{\mathrm{lo}} = 1.2626$ in the even-$x$, odd-$y$ sector, displaying the opposite-sign vertical dipole lobes whose certified moment $c(d) > 5.60 > 0$ across $[1.2626, 1.2628]$ produces the non-$L^2$ $y/r^2$ far-field tail at $d_*$.](figures/fig1_potential_and_mode.pdf){width=98%}

<!-- audio-description
Two-panel contour figure of the planar two-vortex potential well and threshold resonance mode at half-separation d = 1.2626. Panel (a) displays the positive potential well V_d(x,y) = 1 - |phi_d|^2 peaking at the two vortex zeros (-d, 0) and (+d, 0) marked by vermilion circles along the dashed horizontal nodal axis y = 0. Panel (b) shows the odd-y, even-x threshold resonance wavefunction psi_*(x,y) with a broad vermilion positive lobe in y > 0 and its reflected blue negative lobe in y < 0, annotated with the certified dipole lower bound c_*(d_*) > 5.60 > 0 and non-L^2 y/r^2 tail.
-->

The paper is organized into six sections following this introduction. Section \ref{sec.taubes} establishes the singularity-removed Taubes PDE, the global a priori subsolution and exponential decay (Proposition \ref{prop:apriori}), and the two-term analytic comparison barriers for $w_d$ and $\partial_d w_d$ (Proposition \ref{prop:barrier}). Section \ref{sec.cayley} proves the Cayley conformal Birman-Schwinger equivalence (Proposition \ref{prop:cayley}) and the planar Ladyzhenskaya $L^2(\mathbb{D})$ perturbation bounds (Proposition \ref{prop:lady}). Section \ref{sec.schur} develops the certified Bessel-Dirichlet completeness sweep, Schur-complement and rank-1 deflated Cholesky eigenvalue enclosures (Proposition \ref{prop:schur}), and Hellmann-Feynman plus Davis-Kahan monotonicity certification across the $64$-box cover (Proposition \ref{prop:slope}). Section \ref{sec.dipole} proves the nonzero vertical dipole moment, $y/r^2$ non-$L^2$ threshold resonance tail, and Class A supersymmetric lift (Proposition \ref{prop:dipole}), completing the proof of Theorem \ref{thm:main}. Section \ref{sec.results} tabulates the lossless IEEE-754 hexadecimal and outward-rounded decimal certificates alongside the independent $200$-bit Arb and $50$-digit `mpmath` cross-check, and Section \ref{sec.verification} details the C99 directed-rounding audits, the Lean 4.36.0 formalization, and the exact verification trust boundary.

# Two-vortex Taubes PDE, global barriers, and derivative enclosures {#sec.taubes}

## Singularity removal and smooth background PDE {#sec.singularity}

For $d > 0$, let $r_\pm(x, y) := \sqrt{(x \mp d)^2 + y^2}$ denote the distances from the two vortex zeros $(\pm d, 0)$. Following Taubes [Tau80; JT80], the unique solution $u_d$ of (2) satisfies $u_d < 0$ everywhere on $\mathbb{R}^2 \setminus \{(\pm d, 0)\}$, is invariant under both reflections $(x, y) \mapsto (-x, y)$ and $(x, y) \mapsto (x, -y)$, has logarithmic singularities $u_d(z) = \ln r_\pm^2 + O(1)$ as $r_\pm \to 0$, and decays exponentially at infinity.

To remove both logarithmic singularities smoothly and localize their source terms as Gaussians, fix the rational screening parameter $\alpha := 3/20 = 0.15$ and define
$$u_0(x, y; d) := -E_1(\alpha r_+^2) - E_1(\alpha r_-^2), \qquad E_1(t) := \int_t^\infty \frac{e^{-s}}{s}\,ds \quad (t > 0). \tag{6}$$
Since $E_1(t) = -\ln t - \gamma_E + O(t)$ as $t \to 0^+$ (with Euler's constant $\gamma_E$) and $-\Delta_z (-E_1(\alpha |z|^2)) = -4\pi \delta_0 + 4\alpha e^{-\alpha |z|^2}$ in the sense of distributions on $\mathbb{R}^2$, decomposing
$$u_d(x, y) = u_0(x, y; d) + w_d(x, y) \tag{7}$$
removes the delta singularities exactly and defines a smooth, even-$x$, even-$y$ remainder $w_d \in C^\infty(\mathbb{R}^2)$ solving the nonsingular semilinear elliptic equation
$$-\Delta w_d + g_0(x, y; d)\,e^{w_d} = 1 - s_0(x, y; d) \quad \text{on } \mathbb{R}^2, \qquad \lim_{|z| \to \infty} w_d(z) = 0, \tag{8}$$
where
$$g_0(x, y; d) := e^{u_0(x, y; d)} = g(\alpha r_+^2)\,g(\alpha r_-^2), \qquad g(t) := e^{-E_1(t)}, \qquad s_0(x, y; d) := 4\alpha\bigl(e^{-\alpha r_+^2} + e^{-\alpha r_-^2}\bigr). \tag{9}$$
Observe that $g \in C^\infty([0, \infty))$ with $g(0) = 0$, $g(t) \sim e^{\gamma_E} t$ as $t \to 0^+$, and $g'(t) = g(t) e^{-t} / t > 0$ bounded uniformly by $g'(0^+) = e^{\gamma_E} < 1.79$. In particular, $g_0 \in C^\infty(\mathbb{R}^2)$ vanishes quadratically at $(\pm d, 0)$ and approaches $1$ with super-exponential Gaussian accuracy as $|z| \to \infty$.

Differentiating (8) formally with respect to the half-separation parameter $d$ shows that $v_d := \partial_d w_d \in C^\infty(\mathbb{R}^2)$ solves the linear coercive elliptic equation
$$(-\Delta + e^{u_d})\,v_d = -f_d \quad \text{on } \mathbb{R}^2, \qquad \lim_{|z| \to \infty} v_d(z) = 0, \tag{10}$$
where the smooth forcing term is
$$f_d(x, y) := (\partial_d g_0)\,e^{w_d} + \partial_d s_0, \tag{11}$$
with explicit smooth expressions
$$\partial_d g_0 = 2\alpha\bigl[(d - x)\,g'(\alpha r_+^2)\,g(\alpha r_-^2) + (x + d)\,g(\alpha r_+^2)\,g'(\alpha r_-^2)\bigr], \qquad \partial_d s_0 = -8\alpha^2\bigl[(d - x)\,e^{-\alpha r_+^2} + (x + d)\,e^{-\alpha r_-^2}\bigr]. \tag{12}$$
Because $e^{u_d} = g_0 e^{w_d} > 0$ on $\mathbb{R}^2 \setminus \{(\pm d, 0)\}$ and $e^{u_d}(z) \to 1$ at infinity, the operator $-\Delta + e^{u_d}$ is strictly positive and invertible from $H^2(\mathbb{R}^2)$ to $L^2(\mathbb{R}^2)$; standard implicit-function differentiation of (8) in $H^2(\mathbb{R}^2)$ confirms that $d \mapsto w_d \in H^2(\mathbb{R}^2) \cap C^\infty(\mathbb{R}^2)$ is real-analytic on $(0, \infty)$ with derivative $v_d$ solving (10).

## Global Taubes subsolution and a priori exterior decay {#sec.apriori}

```{=latex}
\begin{proposition}[Global Taubes subsolution and a priori exponential decay]\label{prop:apriori}
```

For every half-separation $d > 0$, define
$$v_0(x, y; d) := \ln\!\left(\frac{r_+^2}{r_+^2 + 9}\right) + \ln\!\left(\frac{r_-^2}{r_-^2 + 9}\right). \tag{13}$$
Then $v_0(z; d) < u_d(z) < 0$ for all $z \in \mathbb{R}^2 \setminus \{(\pm d, 0)\}$. Moreover, for every $d \in [4/5, 8/5]$, setting $t_0 := -2\ln\bigl(\frac{6.4^2}{6.4^2 + 9}\bigr) \in (0.397253, 0.397254)$, we have $(1 - e^{-t_0})/t_0 > (17/20)^2 = 0.7225$ and
$$0 < -u_d(z) \le t_0\,\frac{K_0(0.85\,|z|)}{K_0(6.8)} \qquad \text{for all } |z| \ge 8. \tag{14}$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.apriori
label: PROVED
certificate: results/points_O2.txt
-->

*Proof.* Using $\Delta \ln(r^2 + a^2) = 4 a^2 / (r^2 + a^2)^2$ with $a^2 = 9$ and $\Delta \ln r^2 = 4\pi \delta_0$, a direct calculation gives $-\Delta v_0 = -4\pi(\delta_{(d,0)} + \delta_{(-d,0)}) + \frac{36}{(r_+^2 + 9)^2} + \frac{36}{(r_-^2 + 9)^2}$. Putting $p := r_+^2 \ge 0$, $q := r_-^2 \ge 0$, $A := p + 9$, and $B := q + 9$, the strict subsolution condition $1 - e^{v_0} - \frac{36}{A^2} - \frac{36}{B^2} > 0$ clears denominators to
$$A^2 B^2 - p q A B - 36 A^2 - 36 B^2 = 9 A B^2 + 9 A^2 B - 81 A B - 36 A^2 - 36 B^2.$$
In `TaubesBarriers.lean`, the verified lemmas `taubes_subsolution_margin_pos` and `taubes_subsolution_margin_identity` prove that this polynomial equals
$$9 p q^2 + 9 p^2 q + 243 p q + 45 p^2 + 45 q^2 + 810 p + 810 q + 729 \ge 729 > 0$$
for all $p, q \ge 0$. Thus $h_{\mathrm{sub}} := u_d - v_0$ is smooth across $(\pm d, 0)$, tends to $0$ at infinity, and satisfies $-\Delta h_{\mathrm{sub}} + (e^{u_d} - e^{v_0}) > 0$ everywhere on $\mathbb{R}^2$. At any interior minimum of $h_{\mathrm{sub}}$ where $h_{\mathrm{sub}} \le 0$, we would have $-\Delta h_{\mathrm{sub}} \le 0$ and $e^{u_d} - e^{v_0} \le 0$, a contradiction; hence $u_d > v_0$ globally.

For $d \in [4/5, 8/5]$ and $|z| \ge 8$, the triangle inequality gives $r_\pm \ge 8 - 8/5 = 32/5 = 6.4$, so $0 < -u_d(z) < -v_0(z; d) \le t_0$. By convexity of $t \mapsto e^{-t}$, the function $\eta(t) := (1 - e^{-t})/t$ is strictly decreasing on $(0, \infty)$. Since $\eta(t_0) \approx 0.825257 > 0.7225 = 0.85^2$ (certified by `ah_cert.c` and independently at $200$-bit Arb precision in `results/arb_verification.txt`), the positive function $\psi(z) := -u_d(z)$ obeys on $\{|z| \ge 8\}$:
$$-\Delta \psi + 0.85^2 \psi \le -\Delta \psi + (1 - e^{-\psi}) = 0.$$
Since $W(z) := t_0 K_0(0.85 |z|) / K_0(6.8)$ solves $(-\Delta + 0.85^2) W = 0$ on $\{|z| > 8\}$, satisfies $W \ge \psi$ on $\{|z| = 8\}$, and tends to $0$ at infinity, the elliptic maximum principle on $\{|z| \ge 8\}$ yields (14). $\square$

## Global two-term analytic barriers and Taylor-model PDE enclosures {#sec.barrier}

To convert a certified $L^\infty$ residual bound on a large finite square $\Omega_L = [-L, L]^2$ into a tight pointwise error bound $|w_d - \bar{w}_d| \le B_w$ that does not blow up near the vortex cores (where $e^{u_d} = |\phi_d|^2$ vanishes!) and also controls the conformal $L^2(\mathbb{D})$ weight $(r + 3)^4/36$ in the far field, we construct a two-term global analytic barrier combining an exponentially decaying modified-Bessel core barrier and a polynomial-decay outer barrier:
$$\Phi(x, y; d) := K_0(\gamma s_+) + K_0(\gamma s_-), \qquad s_\pm := \sqrt{r_\pm^2 + a^2}, \qquad \gamma := \frac{7}{10}, \quad a := \frac{5}{2}, \tag{15}$$
$$h(r) := \left(1 + \frac{r^2}{64}\right)^{-2}, \qquad \Psi_p(x, y; d) := h(r) + 6\,\Phi(x, y; d). \tag{16}$$

```{=latex}
\begin{proposition}[Global elliptic comparison barriers and 1-step exterior bootstrap]\label{prop:barrier}
```

For the two-term barrier functions $\Phi$ and $\Psi_p$ defined in (15) and (16), the following comparison bounds hold:

1. **Analytic Laplacian lower bounds.** For $s = \sqrt{r^2 + a^2}$ and $u = \gamma s$, the smoothed modified Bessel function satisfies, everywhere on $\mathbb{R}^2$,
   $$-\Delta K_0(\gamma s) = \left(-\gamma^2 \frac{r^2}{r^2 + a^2} + 2\gamma \frac{a^2}{s^3}\,\frac{K_1(\gamma s)}{K_0(\gamma s)}\right) K_0(\gamma s) > -\gamma^2 K_0(\gamma s). \tag{17}$$
   For $h(r) = (1 + r^2/64)^{-2}$ with $u_h = 1 + r^2/64 \ge 1$, the exact identity $\Delta h / h = \frac{1}{8}(2 u_h - 3)/u_h^2 \le \frac{1}{24}$ yields $-\Delta h \ge -\frac{1}{24} h$ everywhere on $\mathbb{R}^2$.
2. **Nonlinear two-term residual-to-error principle.** Let $\bar{w} \in C^2(\overline{\Omega_L})$ have residual $R_w := -\Delta \bar{w} + g_0 e^{\bar{w}} - 1 + s_0$ satisfying the pointwise envelope $|R_w(z)| \le \rho_\Phi \Phi(z) + \rho_h h(z)$ for all $z \in \Omega_L$ (certified on the partition of $\Omega_L$ by checking $|R_w|/\Phi \le \rho_\Phi$ on cells contained in $\{r \le 6\}$ and $|R_w|/h \le \rho_h$ on all remaining cells, including cells straddling $\{r = 6\}$, since $\Phi, h > 0$), with boundary mismatch $|w_d - \bar{w}| \le \delta_{\partial}$ on $\partial\Omega_L$. Suppose $c_\Phi := \inf_{\Omega_L} (-\Delta + g_0 e^{\bar{w}})\Phi / \Phi > 0$ and $c_\Psi := \inf_{\Omega_L} (-\Delta + g_0 e^{\bar{w}})\Psi_p / h > 0$. If positive constants $\varepsilon_\Phi, \varepsilon_h$ satisfy $\varepsilon_h \ge \delta_\partial / \inf_{\partial\Omega_L} h$ and, setting $B := \varepsilon_\Phi \Phi + \varepsilon_h \Psi_p = (\varepsilon_\Phi + 6\varepsilon_h)\Phi + \varepsilon_h h$ and $B_{\max} := \sup_{\Omega_L} B$,
   $$c_\Phi \varepsilon_\Phi - \frac{1}{2}\Bigl(\sup_{\Omega_L} e^{\bar{w}}\Bigr) B_{\max} (\varepsilon_\Phi + 6\varepsilon_h) \ge \rho_\Phi, \qquad c_\Psi \varepsilon_h - \frac{1}{2}\Bigl(\sup_{\Omega_L} e^{\bar{w}}\Bigr) B_{\max} \varepsilon_h \ge \rho_h, \tag{18}$$
   then $|w_d(z) - \bar{w}(z)| \le B(z)$ for every $z \in \overline{\Omega_L}$.
3. **1-step exterior bootstrap and linear derivative enclosure.** If $t_1 \ge \sup_{|z| = R_{\mathrm{boot}}} (|\bar{w}| + B + |u_0|)$ satisfies $(1 - e^{-t_1})/t_1 > \gamma_b^2$, then $0 < -u_d(z) \le C_{\mathrm{ext},w} K_0(\gamma_b |z|)$ for all $|z| \ge R_{\mathrm{boot}}$ with $C_{\mathrm{ext},w} = t_1 / K_0(\gamma_b R_{\mathrm{boot}})$, tightening $\delta_\partial$ on $\partial\Omega_L$ in a second pass of (18). Likewise, for an approximate parametric derivative $\bar{v} \in C^2(\overline{\Omega_L})$ with residual $R_v := (-\Delta + g_0 e^{\bar{w}})\bar{v} + (\partial_d g_0) e^{\bar{w}} + \partial_d s_0$ satisfying $|R_v| \le \rho_{v,\Phi}\Phi + \rho_{v,h} h$ on $\Omega_L$, coupling error $M_{\mathrm{err}} := (2 + \|\bar{v}\|_\infty)(\sup e^{\bar{w}}) e^{\delta_w}$ yields an effective linear residual bounded by $\rho_{v,\Phi}^{\mathrm{eff}} \Phi + \rho_{v,h}^{\mathrm{eff}} h$ for the true operator $-\Delta + e^{u_d}$, giving $|v_d(z) - \bar{v}(z)| \le \varepsilon_{v,\Phi}\Phi(z) + \varepsilon_{v,h}\Psi_p(z)$ on $\overline{\Omega_L}$ and, via the exterior forcing comparison proved below, $|v_d(z)| \le C_{\mathrm{ext},v} K_0(0.95 |z|)$ and $|\partial_d V_d(z)| \le C_{\mathrm{ext},dV} K_0(0.95 |z|)$ on $\{|z| \ge R_{\mathrm{boot}}\}$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.barrier
label: PROVED
certificate: results/boxes_64_O2.txt
-->

*Proof.* Part 1: For $K_0(\gamma s)$ with $s = \sqrt{r^2 + a^2}$, radial differentiation gives $\partial_r s = r/s$, $\partial_r^2 s + \frac{1}{r}\partial_r s = (r^2 + 2 a^2)/s^3$, and $K_0''(u) + \frac{1}{u}K_0'(u) = K_0(u)$ with $K_0'(u) = -K_1(u) < 0$. Substituting into $-\Delta K_0(\gamma s) = -\gamma^2 (\partial_r s)^2 K_0''(\gamma s) - \gamma(\Delta s) K_0'(\gamma s)$ and replacing $K_0''(u) = K_0(u) + K_1(u)/u$ gives (17) identically. Moreover, the ratio $K_1(u)/K_0(u)$ is strictly decreasing on $(0, \infty)$: from the integral representation $K_\nu(u) = \int_0^\infty e^{-u\cosh t}\cosh(\nu t)\,dt$, we have $K_1(u)/K_0(u) = \mathbb{E}_u[\cosh T]$ under the probability density $p_u(t) = e^{-u\cosh t}/K_0(u)$ on $(0, \infty)$, and differentiating with respect to $u$ yields
$$\frac{d}{du}\!\left(\frac{K_1(u)}{K_0(u)}\right) = -\mathbb{E}_u[\cosh^2 T] + \bigl(\mathbb{E}_u[\cosh T]\bigr)^2 = -\mathrm{Var}_u(\cosh T) < 0.$$
Thus on every cell $[u_{\mathrm{lo}}, u_{\mathrm{hi}}]$, $K_1(u)/K_0(u)$ attains its exact minimum at the upper endpoint $u_{\mathrm{hi}}$ without interval dependency inflation. Because the $K_1/K_0$ term is strictly positive, $-\Delta K_0(\gamma s) > -\gamma^2 K_0(\gamma s)$ everywhere, while at a vortex center $r = 0$ the negative term vanishes and the positive curvature term yields $+\frac{2\gamma}{a} \frac{K_1(\gamma a)}{K_0(\gamma a)} \approx 0.706 > 0.40$ even though $|\phi_d|^2 = 0$ there. For $h(r) = u_h^{-2}$, direct differentiation gives $\Delta h = \frac{1}{8}(2 u_h - 3) u_h^{-4}$, and `poly_barrier_laplacian_bound` in Lean verifies $u_h^2 + 9 - 6 u_h = (u_h - 3)^2 \ge 0$, whence $3(2 u_h - 3) \le u_h^2$ and $(2 u_h - 3)/u_h^2 \le 1/3$, giving $-\Delta h \ge -\frac{1}{24} h$ globally.

Part 2: Write $\bar{w}_+ := \bar{w} + B$ and $\bar{w}_- := \bar{w} - B$. Using the elementary inequalities $e^B - 1 \ge B$ and $1 - e^{-B} \ge B - \frac{1}{2} B^2$ (valid for all $B \ge 0$), together with $0 \le g_0 \le 1$, we obtain on $\Omega_L$:
$$-\Delta \bar{w}_+ + g_0 e^{\bar{w}_+} - (1 - s_0) \ge R_w + (-\Delta + g_0 e^{\bar{w}}) B \ge 0,$$
$$-\Delta \bar{w}_- + g_0 e^{\bar{w}_-} - (1 - s_0) \le R_w - (-\Delta + g_0 e^{\bar{w}}) B + \frac{1}{2} g_0 e^{\bar{w}} B^2 \le 0,$$
where the second inequality follows directly from (18) because $(-\Delta + g_0 e^{\bar{w}}) B \ge c_\Phi \varepsilon_\Phi \Phi + c_\Psi \varepsilon_h h$ and $\frac{1}{2} g_0 e^{\bar{w}} B^2 \le \frac{1}{2}(\sup e^{\bar{w}}) B_{\max} ((\varepsilon_\Phi + 6\varepsilon_h)\Phi + \varepsilon_h h)$, so the difference dominates $\rho_\Phi \Phi + \rho_h h \ge |R_w|$ everywhere on $\Omega_L$ (including on any cell straddling $\{r = 6\}$). Since $\bar{w}_- \le w_d \le \bar{w}_+$ on $\partial\Omega_L$ (as $B \ge \varepsilon_h h \ge \delta_\partial$ on $\partial\Omega_L$), the elliptic comparison principle for $-\Delta u + g_0 e^u$ on $\Omega_L$ implies $\bar{w}_- \le w_d \le \bar{w}_+$ everywhere on $\overline{\Omega_L}$.

Part 3: The exterior bootstrap repeats the maximum-principle argument of Proposition \ref{prop:apriori} on $\{|z| \ge R_{\mathrm{boot}}\}$ with the sharper boundary value $t_1$ and decay rate $\gamma_b$ ($\gamma_b = 49/50$ on boxes with $R_{\mathrm{boot}} = 10$; $\gamma_b = 999/1000$ on points and the crossing bracket with $R_{\mathrm{boot}} = 14$), shrinking $\delta_\partial$ on $\partial\Omega_L$ to the level of the Chebyshev boundary error ($\sim 10^{-15}$).

For the derivative $v_d$ on boxes ($R_{\mathrm{boot}} = 10$, $d \in [4/5, 8/5]$), we first establish a global bound on $|f_d|/\Phi$ over all of $\mathbb{R}^2$ to initialize the boundary value on $\partial\Omega_L$, and a uniform exterior forcing envelope on $\{|z| \ge 10\}$:
- On $[-10, 10]^2$, write $\bar{f} := (\partial_d g_0) e^{\bar{w}} + \partial_d s_0$, so $f_d - \bar{f} = (\partial_d g_0) e^{\bar{w}}(e^{w_d - \bar{w}} - 1)$. Bounding the two terms separately gives $|f_d|/\Phi \le |\bar{f}|/\Phi + (e^{\delta_w} - 1)\,|(\partial_d g_0) e^{\bar{w}}|/\Phi$, both ratios scanned over $[-10, 10]^2$ in `scan_taubes_domain`.
- On $\{|z| = r \ge 10\}$ (which contains $\mathbb{R}^2 \setminus [-10, 10]^2$), we have $r_\pm \ge r - 1.6 \ge 8.4$. Since $u_d < 0$ globally on $\mathbb{R}^2$, $e^{w_d} = e^{u_d - u_0} < e^{-u_0} \le \exp(2 E_1(0.15 \times 8.4^2)) =: C_{w,10}$. Using $0 \le g \le 1$, $g'(t) = g(t) e^{-t}/t \le e^{-t}/t$, and $|x \mp d| \le r_\pm$ in (12), together with strict decrease of $t \mapsto t e^{-0.15 t^2}$ for $t \ge 8.4 > (0.3)^{-1/2}$, we obtain for every $|z| = r \ge 10$:
  $$|(\partial_d g_0) e^{w_d}| \le \frac{4 C_{w,10}}{r - 1.6}\,e^{-0.15(r - 1.6)^2} \le G(r) := \frac{4 C_{w,10}}{8.4}\,e^{-0.15(r - 1.6)^2}, \qquad |\partial_d s_0| \le \frac{9}{25}(r - 1.6)\,e^{-0.15(r - 1.6)^2},$$
  hence $|f_d(z)| \le F(r) := \bigl(\frac{4 C_{w,10}}{8.4} + \frac{9}{25}(r - 1.6)\bigr) e^{-0.15(r - 1.6)^2}$ everywhere on $\{|z| \ge 10\}$.
- For all $r \ge 10$, $\frac{d}{dr}\ln F(r) \le \frac{9/25}{4 C_{w,10}/8.4 + (9/25)(8.4)} - \frac{3}{10}(8.4) < -2.41$ and $\frac{d}{dr}\ln G(r) \le -2.52$. On the other hand, since $s_\pm \le \sqrt{(r + 1.6)^2 + 6.25} \le r + 2$ for all $r \ge 10$ (as $0.8 r \ge 8 > 4.81$), we have $\Phi(z) \ge 2 K_0(0.7(r + 2))$. By strict decrease of $K_1/K_0$ proved in Part 1, $\frac{d}{dr}\ln K_0(0.7(r + 2)) \ge -0.7 K_1(8.4)/K_0(8.4)$ and $\frac{d}{dr}\ln K_0(0.95 r) \ge -0.95 K_1(9.5)/K_0(9.5)$ for all $r \ge 10$. In `ah_cert.c`, verifying that the upper bound on $\frac{d}{dr}\ln F(r)$ lies strictly below both logarithmic-derivative lower bounds proves that $r \mapsto F(r)/(2 K_0(0.7(r + 2)))$, $r \mapsto F(r)/K_0(0.95 r)$, and $r \mapsto G(r)/K_0(0.95 r)$ are all strictly decreasing on $[10, \infty)$. Consequently, $\sup_{|z| \ge 10} |f_d(z)|/\Phi(z) \le F(10)/(2 K_0(8.4))$, yielding a certified global constant $M_f := \sup_{\mathbb{R}^2}(|f_d|/\Phi)/c_{\Phi,\mathrm{true}}$ and hence $|v_d| \le M_f \Phi$ everywhere on $\mathbb{R}^2$ (in particular on $\partial\Omega_L$) by the linear maximum principle for $-\Delta + e^{u_d}$.

Next, for the linear derivative error $e_v := v_d - \bar{v}$ on $\Omega_L$, subtracting (10) from the defining equation of $R_v$ yields
$$(-\Delta + e^{u_d}) e_v = -R_v - (e^{u_d} - g_0 e^{\bar{w}})\bar{v} - (\partial_d g_0)(e^{w_d} - e^{\bar{w}}).$$
By the mean-value theorem and $e^{w_d} \le e^{\bar{w}} e^{\delta_w}$ (with $|\partial_d g_0| \le 2$ on $\Omega_L$: integrating the derivative bound $g'(s) \le e^{\gamma_E}$ from Section \ref{sec.singularity} with $g(0) = 0$ gives $g(t)/t \le e^{\gamma_E}$ for all $t > 0$, whence $g'(t) = (g(t)/t) e^{-t} \le e^{\gamma_E} e^{-t}$ and each center in (12) contributes at most $2\alpha e^{\gamma_E} r_\pm e^{-\alpha r_\pm^2} < 0.7$ for all $r_\pm \ge 0$), the right-hand side is bounded in modulus by $|R_v| + M_{\mathrm{err}} B_w(z)$, where $B_w = (\varepsilon_{1,\Phi} + 6\varepsilon_{1,h})\Phi + \varepsilon_{1,h} h$. The linear maximum principle for $-\Delta + e^{u_d}$ (with certified downward-rounded lower bounds $c_{\Phi,\mathrm{true}} = c_\Phi - \delta_{\phi^2} > 0.35$ and $c_{\Psi,\mathrm{true}} = c_\Psi - \delta_{\phi^2} \sup(\Psi_p / h) > 0.45$) yields a Stage-1 enclosure on $\Omega_L$, hence an upper bound $B_{v,10}$ on $\sup_{|z| = 10} |v_d|$. On $\{|z| \ge 10\}$, we have $e^{u_d} \ge 1 - t_1$; verifying $(1 - t_1 - 0.95^2) B_{v,10} > F(10)$ together with strict decrease of $F(r)/K_0(0.95 r)$ guarantees
$$|f_d(z)| \le F(r) \le F(10)\,\frac{K_0(0.95 r)}{K_0(9.5)} < (1 - t_1 - 0.95^2)\,B_{v,10}\,\frac{K_0(0.95 r)}{K_0(9.5)} \le (-\Delta + e^{u_d})\!\left(B_{v,10}\frac{K_0(0.95 |z|)}{K_0(9.5)}\right)$$
throughout the entire exterior $\{|z| \ge 10\}$. The elliptic maximum principle then yields $|v_d(z)| \le C_{\mathrm{ext},v} K_0(0.95 |z|)$ with $C_{\mathrm{ext},v} = B_{v,10}/K_0(9.5)$ for all $|z| \ge 10$, tightening the boundary mismatch on $\partial\Omega_L$ in Stage 2. Finally, since $\partial_d V_d = -e^{u_d} v_d - (\partial_d g_0) e^{w_d}$ with $0 < e^{u_d} < 1$ and $G(r) \le (G(10)/K_0(9.5)) K_0(0.95 r)$ for all $r \ge 10$, setting $C_{\mathrm{ext},dV} := C_{\mathrm{ext},v} + G(10)/K_0(9.5)$ yields $|\partial_d V_d(z)| \le C_{\mathrm{ext},dV} K_0(0.95 |z|)$ everywhere on $\{|z| \ge 10\}$. $\square$

In the C99 certifier `code/ah_cert.c`, approximate Chebyshev witnesses $\bar{w}, \bar{v}, \bar{a}$ (where $\bar{a} \approx \partial_d^2 w_d$ supplies quadratic parameter interpolation $\bar{w}_d = \bar{w} + \Delta d\,\bar{v} + \frac{1}{2}\Delta d^2\,\bar{a}$ across each rational box $[d_c - h_d, d_c + h_d]$ with $h_d = 1/160$) are represented in sinh-stretched coordinates $x = S \sinh(\beta \xi_x)$, $y = S \sinh(\beta \xi_y)$ ($S = 3$; $\beta = 59/20$, $L \approx 28.61$ at points and the crossing bracket with $N = 50$; $\beta = 5/2$, $L \approx 18.15$ on boxes with $N = 32$) and scanned over the first quadrant via adaptive degree-3 center-cancelled Taylor models (`scan_taubes_domain`) on a shared-endpoint partition of $[0, \pi/2]$ whose cell centers and radii are verified at every subdivision to enclose each subinterval with zero gaps, while the convex-combination ratio $\frac{q_+ K_{0,+} + q_- K_{0,-}}{K_{0,+} + K_{0,-}}$ in `eval_barrier_lower` is bounded from below without interval dependency wrapping by evaluating at the two endpoints of the weight interval $w \in [w_{\mathrm{lo}}, w_{\mathrm{hi}}]$ (`affine_min_endpoints` in Lean).

# Conformal Cayley-disk Birman-Schwinger reduction and Ladyzhenskaya bounds {#sec.cayley}

## Unitary conformal compactification of the Birman-Schwinger operator {#sec.conformal}

```{=latex}
\begin{proposition}[Cayley conformal Birman-Schwinger equivalence]\label{prop:cayley}
```

For every $d > 0$, let $z(w) = i R \frac{1-w}{1+w}$ ($R = 3$) map the open unit disk $\mathbb{D}$ conformally onto the upper half-plane $\mathbb{R}^2_+$, with real coordinates $w = u + i v = \rho e^{i\theta}$, $d_2(u, v) := (1 + u)^2 + v^2 = |1 + w|^2$,
$$z_x(u, v) = \frac{2 R v}{d_2}, \qquad z_y(u, v) = \frac{R(1 - \rho^2)}{d_2}, \qquad J(w) = |z'(w)|^2 = \frac{4 R^2}{d_2^2} = \frac{|z(w) + i R|^4}{4 R^2}. \tag{19}$$
Then:

1. **Conformal weight and reflection symmetry.** Complex conjugation $w \mapsto \bar{w}$ leaves $z_y$ and $J$ invariant and sends $z_x \mapsto -z_x$, so pullback $U_{\mathrm{conf}} \psi := \psi \circ z$ restricts to an isometric isomorphism from the homogeneous Dirichlet Sobolev space $\dot{H}^1_{0,e}(\mathbb{R}^2_+)$ (even in $x$, vanishing on $y = 0$, normed by $\|\nabla \psi\|_{L^2(\mathbb{R}^2_+)}$) onto $H^1_{0,e}(\mathbb{D})$ (even in $\theta$, normed by $\|\nabla \widetilde{\psi}\|_{L^2(\mathbb{D})}$).
2. **Compactness and Birman-Schwinger identity.** Since $V_d(z) > 0$ decays exponentially at infinity while $J(w(z)) = O(|z|^4)$, the conformal potential $\widetilde{V}_d(w) := V_d(z(w)) J(w)$ belongs to $C^\infty(\mathbb{D}) \cap L^\infty(\mathbb{D})$ and vanishes to infinite order at $w = -1$. Consequently, the operator
   $$K_d := (-\Delta_{\mathbb{D}})^{-1/2} M_{\widetilde{V}_d} (-\Delta_{\mathbb{D}})^{-1/2} \tag{20}$$
   is compact, positive, and self-adjoint on $L^2_e(\mathbb{D})$. Its eigenvalues $\mu_1(d) \ge \mu_2(d) \ge \cdots > 0$ coincide with the nonzero eigenvalues of the zero-energy Birman-Schwinger operator $V_d^{1/2}(-\Delta_{\mathbb{R}^2_+})^{-1} V_d^{1/2}$ on $L^2_e(\mathbb{R}^2_+)$, and the number of discrete eigenvalues of $H_d = -\Delta + |\phi_d|^2$ strictly below $1$ in $L^2_{eo}(\mathbb{R}^2)$ equals $\#\{k \ge 1 : \mu_k(d) > 1\}$ counted with multiplicity.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.cayley
label: PROVED
certificate: results/boxes_64_O2.txt
-->

*Proof.* Part 1: Direct algebra (formalized in cleared-denominator integer form by `cayley_radial_identity`, `cayley_inverse_jacobian_identity`, and `cayley_reflection_symmetry` in `lean/AbelianHiggsWall/CayleyConformal.lean`) yields (19), $|z(w)|^2 = R^2(2(1 + \rho^2)/d_2 - 1)$, and the reflection properties $z_x(u, -v) = -z_x(u, v)$, $z_y(u, -v) = z_y(u, v)$. Because $z : \mathbb{D} \to \mathbb{R}^2_+$ is holomorphic and bijective, the Dirichlet integral is conformally invariant: for every $\psi \in C_c^\infty(\mathbb{R}^2_+)$ with $\widetilde{\psi} = \psi \circ z$,
$$\iint_{\mathbb{R}^2_+} |\nabla_z \psi(z)|^2\,dx\,dy = \iint_{\mathbb{D}} |\nabla_w \widetilde{\psi}(w)|^2\,dA(w), \qquad \iint_{\mathbb{R}^2_+} V_d(z)\,|\psi(z)|^2\,dx\,dy = \iint_{\mathbb{D}} \widetilde{V}_d(w)\,|\widetilde{\psi}(w)|^2\,dA(w). \tag{21}$$
By density of even-$x$ compactly supported smooth functions in $\dot{H}^1_{0,e}(\mathbb{R}^2_+)$ and even-$\theta$ functions in $H^1_{0,e}(\mathbb{D})$ (since the single boundary point $w = -1$ has zero planar capacity), $U_{\mathrm{conf}}$ extends to a unitary map $\dot{H}^1_{0,e}(\mathbb{R}^2_+) \to H^1_{0,e}(\mathbb{D})$.

Part 2: For any fixed $d > 0$, applying the global subsolution $v_0 < u_d < 0$ of Proposition \ref{prop:apriori} on $\{|z| \ge R_d\}$ (with $d$-dependent radius $R_d$) yields $d$-dependent constants $C_d, \gamma_d > 0$ such that $0 < V_d(z) \le C_d e^{-\gamma_d |z|}$ on $\mathbb{R}^2$ (and explicit uniform constants on $d \in [4/5, 8/5]$ from (14)), while $J(w(z)) \le (|z| + 3)^4 / 36$, a cleared-denominator inequality formalized in Lean by `ladyzhenskaya_conformal_weight_bound`. Hence $\widetilde{V}_d \in C^\infty(\mathbb{D}) \cap L^\infty(\mathbb{D})$ vanishes to infinite order at $w = -1$. Define the weighted conformal embedding $A : L^2_e(\mathbb{D}) \to L^2_e(\mathbb{R}^2_+)$ by
$$(A u)(z) := V_d(z)^{1/2}\,\bigl((-\Delta_{\mathbb{D}})^{-1/2} u\bigr)(w(z)).$$
By (21), $\|A u\|_{L^2(\mathbb{R}^2_+)}^2 = \iint_{\mathbb{D}} \widetilde{V}_d |(-\Delta_{\mathbb{D}})^{-1/2} u|^2\,dA = \langle u, K_d u \rangle_{L^2(\mathbb{D})}$, so $A$ is compact (since $(-\Delta_{\mathbb{D}})^{-1/2}$ is compact and $\widetilde{V}_d \in L^\infty(\mathbb{D})$) and $A^* A = K_d$ is compact, positive, and self-adjoint on $L^2_e(\mathbb{D})$. Moreover, $A$ is injective (as $V_d > 0$ everywhere and $(-\Delta_{\mathbb{D}})^{-1/2}$ is injective) and has dense range in $L^2_e(\mathbb{R}^2_+)$ (for every $\eta \in C_{c,e}^\infty(\mathbb{R}^2_+)$, $V_d^{-1/2}\eta \in C_{c,e}^\infty(\mathbb{R}^2_+)$ pulls back to $(V_d^{-1/2}\eta) \circ z \in C_{c,e}^\infty(\mathbb{D}) \subset \mathrm{Dom}((-\Delta_{\mathbb{D}})^{1/2})$, so $\eta = A((-\Delta_{\mathbb{D}})^{1/2}((V_d^{-1/2}\eta)\circ z))$). By the polar decomposition $A = U |A|$, the partial isometry $U : L^2_e(\mathbb{D}) \to L^2_e(\mathbb{R}^2_+)$ is unitary, establishing unitary equivalence between $K_d = A^* A$ on $L^2_e(\mathbb{D})$ and $A A^* = V_d^{1/2}(-\Delta_{\mathbb{R}^2_+})^{-1} V_d^{1/2}$ on $L^2_e(\mathbb{R}^2_+)$.

To connect the eigenvalue count of $K_d$ to $H_d - 1 = -\Delta - V_d$ on $L^2_{eo}(\mathbb{R}^2)$, note that by odd-$y$ reflection, $H_d - 1$ on $L^2_{eo}(\mathbb{R}^2)$ is unitarily equivalent to the Dirichlet operator $-\Delta_{\mathbb{R}^2_+} - V_d$ on $L^2_e(\mathbb{R}^2_+)$. For every $\lambda > 0$, the Birman-Schwinger operator $B_d(\lambda) := V_d^{1/2}(-\Delta_{\mathbb{R}^2_+} + \lambda)^{-1} V_d^{1/2}$ on $L^2_e(\mathbb{R}^2_+)$ is compact, positive, and strictly decreasing in $\lambda$ in quadratic form, and by the Birman-Schwinger principle [Bir61; Sch61; RS78], the number of eigenvalues of $-\Delta_{\mathbb{R}^2_+} - V_d$ strictly below $-\lambda$ equals $\#\{k : \nu_k(\lambda) > 1\}$ where $\nu_k(\lambda)$ are the eigenvalues of $B_d(\lambda)$. By (21) and $u = (-\Delta_{\mathbb{D}})^{1/2} \widetilde{\psi}$, the Rayleigh quotient of $K_d$ is
$$\frac{\langle u, K_d u \rangle_{L^2(\mathbb{D})}}{\|u\|_{L^2(\mathbb{D})}^2} = \frac{\iint_{\mathbb{D}} \widetilde{V}_d |\widetilde{\psi}|^2\,dA}{\iint_{\mathbb{D}} |\nabla \widetilde{\psi}|^2\,dA} = \frac{\iint_{\mathbb{R}^2_+} V_d |\psi|^2\,dx\,dy}{\iint_{\mathbb{R}^2_+} |\nabla \psi|^2\,dx\,dy}, \tag{22}$$
while for any $\lambda > 0$ the variational quotient for $B_d(\lambda)$ adds $+\lambda \|\psi\|_{L^2(\mathbb{R}^2_+)}^2$ to the denominator, giving $\nu_k(\lambda) \le \mu_k(d)$ immediately. Conversely, for any $k$-dimensional subspace $W_k \subset H^1_{0,e}(\mathbb{D})$ and $\varepsilon > 0$, because $\{w = -1\}$ has zero planar capacity, $C_{c,e}^\infty(\mathbb{D})$ is dense in $H^1_{0,e}(\mathbb{D})$; approximating a basis of $W_k$ in $H^1_0(\mathbb{D})$ yields a $k$-dimensional subspace $\widetilde{W}_k \subset C_{c,e}^\infty(\mathbb{D})$ whose pushforward $W_k^{\mathrm{phys}} \subset C_{c,e}^\infty(\mathbb{R}^2_+)$ has compact support (hence uniformly bounded $\|\psi\|_{L^2(\mathbb{R}^2_+)}^2 / \|\nabla \psi\|_{L^2(\mathbb{R}^2_+)}^2$ on $W_k^{\mathrm{phys}} \setminus \{0\}$). Letting $\lambda \downarrow 0^+$ on $W_k^{\mathrm{phys}}$ and applying the Courant-Fischer min-max principle proves $\nu_k(\lambda) \uparrow \mu_k(d)$, so the total number of strictly negative eigenvalues of $-\Delta_{\mathbb{R}^2_+} - V_d$ equals $\#\{k \ge 1 : \mu_k(d) > 1\}$. $\square$

## Planar Ladyzhenskaya $L^2(\mathbb{D})$ perturbation bounds {#sec.ladyzhenskaya}

Because the Chebyshev witness $\bar{w}$ only approximates $w_d$ on a finite square $\Omega_L$ and we truncate the conformal quadrature outside a splitting radius $R_{\mathrm{split}}$ ($R_{\mathrm{split}} = 14.5$ on boxes, $20.0$ on endpoints, $21.5$ on threshold bracket points and the crossing bracket), we need a sharp, closed-form operator-norm bound on $K_d - K_{\mathrm{ref}}$ that tolerates the algebraic growth $J(w) \sim |z|^4 / 36$ without losing precision. Using the planar Ladyzhenskaya inequality gives an $L^2(\mathbb{D})$ perturbation bound that is far sharper than an $L^\infty(\mathbb{D})$ bound.

```{=latex}
\begin{proposition}[Ladyzhenskaya conformal $L^2(\mathbb{D})$ operator perturbation bound]\label{prop:lady}
```

For any real-valued reflection-even measurable function $W \in L^2_e(\mathbb{D})$ ($W(\bar{w}) = W(w)$), the bounded self-adjoint operator $T_W := (-\Delta_{\mathbb{D}})^{-1/2} M_W (-\Delta_{\mathbb{D}})^{-1/2}$ on $L^2_e(\mathbb{D})$ satisfies
$$\|T_W\|_{\mathrm{op}} \le \frac{1}{\sqrt{2}\,j_{0,1}}\,\|W\|_{L^2(\mathbb{D})}, \tag{23}$$
where $j_{0,1} \approx 2.40482556$ is the first positive zero of $J_0$. Let $\mathcal{Q} \subset \mathbb{D}$ be the union of all $(\rho, \theta)$ cells retained by the quadrature (`quad_cell_rec`) and $\mathcal{Q}^c := \mathbb{D} \setminus \mathcal{Q}$ the union of skipped cells, with $z(\mathcal{Q}) \subseteq \{|z| \le R_{\mathrm{split}}\}$ and $z(\mathcal{Q}^c) \subseteq \{|z| \ge A_{\mathrm{tail}}\}$ where $A_{\mathrm{tail}} \ge R_{\mathrm{boot}}$. Define $V_{\mathrm{ref}}(z(w)) := 1 - g_0(z(w)) e^{\bar{w}(z(w))}$ for $w \in \mathcal{Q}$ and $V_{\mathrm{ref}}(z(w)) := 0$ for $w \in \mathcal{Q}^c$. If $|w_d - \bar{w}| \le B_w$ on $\{|z| \le R_{\mathrm{split}}\}$ with $\sup B_w \le \delta_w$ and $0 < -u_d(z) \le C_{\mathrm{ext},w} K_0(\gamma_b |z|)$ for $|z| \ge R_{\mathrm{boot}}$, then $\|K_d - K_{\mathrm{ref}}\|_{\mathrm{op}} \le \Delta_K$, where
$$\Delta_K := \frac{1}{\sqrt{2}\,j_{0,1}} \left( e^{2\delta_w}\,\|B_w\|_{L^2(W_{\mathrm{conf}},\, |z| \le R_{\mathrm{split}})}^2 + \frac{\pi^2 C_{\mathrm{ext},w}^2}{72 \gamma_b}\,e^{-2\gamma_b A_{\mathrm{tail}}}\,\sum_{k=0}^{4} \frac{4!}{(4-k)!}\,\frac{(A_{\mathrm{tail}} + 3)^{4-k}}{(2\gamma_b)^{k+1}} \right)^{1/2}, \tag{24}$$
with conformal weight $W_{\mathrm{conf}}(r) := (r + 3)^4 / 36$ on $\mathbb{R}^2_+$. An analogous bound $\Delta_{K'}$ controls $\|K_d' - K_{\mathrm{ref}}'\|_{\mathrm{op}}$ from $B_w$, $B_v$, and $C_{\mathrm{ext},dV}$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.lady
label: PROVED
certificate: results/points_O2.txt
-->

*Proof.* For any $u \in L^2_e(\mathbb{D})$ with $\|u\|_{L^2(\mathbb{D})} = 1$, set $\psi := (-\Delta_{\mathbb{D}})^{-1/2} u \in H^1_{0,e}(\mathbb{D})$. Then $\|\nabla \psi\|_{L^2(\mathbb{D})} = 1$ and, by the Dirichlet Poincaré inequality on $\mathbb{D}$, $\|\psi\|_{L^2(\mathbb{D})} \le j_{0,1}^{-1}$. Extending $\psi$ by zero to $\mathbb{R}^2$, summing the one-dimensional identities $v(x)^2 = \int_{-\infty}^x 2 v v' = -\int_x^\infty 2 v v'$ yields $v(x)^2 \le \|v\|_2 \|v'\|_2$ on every horizontal and vertical line; multiplying the two slice bounds, applying Cauchy-Schwarz, and using AM-GM ($2\|\partial_x \psi\|_2 \|\partial_y \psi\|_2 \le \|\nabla \psi\|_2^2$) yields the two-dimensional Ladyzhenskaya inequality
$$\|\psi\|_{L^4(\mathbb{D})}^4 \le \frac{1}{2}\,\|\psi\|_{L^2(\mathbb{D})}^2\,\|\nabla \psi\|_{L^2(\mathbb{D})}^2 \le \frac{1}{2 j_{0,1}^2}.$$
Because $W$ is real-valued and reflection-even, $T_W$ maps $L^2_e(\mathbb{D})$ into itself and is self-adjoint; applying Cauchy-Schwarz to its quadratic form yields
$$|\langle u, T_W u \rangle_{L^2(\mathbb{D})}| = \left|\iint_{\mathbb{D}} W |\psi|^2\,dA\right| \le \|W\|_{L^2(\mathbb{D})}\,\|\psi\|_{L^4(\mathbb{D})}^2 \le \frac{1}{\sqrt{2}\,j_{0,1}}\,\|W\|_{L^2(\mathbb{D})},$$
proving (23).

Now apply (23) to the real reflection-even perturbation $W = \widetilde{V}_d - \widetilde{V}_{\mathrm{ref}}$. Because $\mathcal{Q}$ and $\mathcal{Q}^c$ are disjoint and partition $\mathbb{D}$, and the integrand is nonnegative, changing variables $dA(w) = J(w)^{-1}\,dx\,dy$ and enlarging each nonnegative integral from $z(\mathcal{Q}) \subseteq \{|z| \le R_{\mathrm{split}}\}$ and $z(\mathcal{Q}^c) \subseteq \{|z| \ge A_{\mathrm{tail}}\}$ separately gives
$$\|(V_d - V_{\mathrm{ref}}) J\|_{L^2(\mathbb{D})}^2 = \iint_{\mathcal{Q}} |(V_d - \bar{V}) J|^2\,dA + \iint_{\mathcal{Q}^c} |V_d J|^2\,dA \le \iint_{\{|z| \le R_{\mathrm{split}}\}} |V_d - \bar{V}|^2\,\frac{(r + 3)^4}{36}\,dx\,dy + \iint_{\{|z| \ge A_{\mathrm{tail}}\}} |V_d|^2\,\frac{(r + 3)^4}{36}\,dx\,dy,$$
using the Lean-verified bound $J(w(z)) \le (r + 3)^4 / 36$ (with no overlap contradiction even when $A_{\mathrm{tail}} < R_{\mathrm{split}}$). On $\{|z| \le R_{\mathrm{split}}\}$, since $g_0 e^{w_d} = e^{u_d} \le 1$ globally on $\mathbb{R}^2$ (by Taubes' theorem $u_d < 0$) and $|w_d - \bar{w}| \le B_w \le \delta_w$, the mean-value theorem gives at every point $\xi$ between $w_d$ and $\bar{w}$: $g_0 e^\xi = e^{u_d} e^{\xi - w_d} \le e^{\delta_w}$, whence $|V_d - \bar{V}| \le e^{\delta_w} B_w$. On $\{|z| \ge A_{\mathrm{tail}}\} \subseteq \{|z| \ge R_{\mathrm{boot}}\}$, we use $0 < V_d = 1 - e^{u_d} \le -u_d \le C_{\mathrm{ext},w} K_0(\gamma_b r)$ and the elementary upper bound $K_0(t) \le \sqrt{\frac{\pi}{2 t}}\,e^{-t}$ for all $t > 0$ (which follows directly from $\cosh\theta \ge 1 + \theta^2/2$ in the integral representation $K_0(t) = \int_0^\infty e^{-t \cosh\theta}\,d\theta$). Integrating $\int_0^\pi d\theta = \pi$ and $\int_{A_{\mathrm{tail}}}^\infty r \cdot \frac{\pi}{2 \gamma_b r}\,e^{-2\gamma_b r}\,\frac{(r+3)^4}{36}\,dr$ in closed form produces the exact exterior term in (24). The derivative bound $\Delta_{K'}$ follows identically using $|\partial_d(g_0 e^{w_d}) - \partial_d(g_0 e^{\bar{w}})| \le (\sup e^{\bar{w}}) e^{\delta_w}\bigl((2 + \|\bar{v}\|_\infty) B_w + B_v\bigr)$ on $\{|z| \le R_{\mathrm{split}}\}$ and the certified exterior bound $|\partial_d V_d(z)| \le C_{\mathrm{ext},dV} K_0(0.95 r)$ from Proposition \ref{prop:barrier} on $\{|z| \ge A_{\mathrm{tail}}\}$ ($A_{\mathrm{tail}} \ge R_{\mathrm{boot}} = 10$). $\square$

# Schur-complement spectral enclosures and Hellmann-Feynman monotonicity {#sec.schur}

## Certified Bessel-Dirichlet spectrum and separable quadrature {#sec.bessel}

On the even-$\theta$ subspace $L^2_e(\mathbb{D})$, the Dirichlet Laplacian $-\Delta_{\mathbb{D}}$ has complete orthonormal eigenbasis
$$e_{m,k}(\rho, \theta) := \frac{J_m(j_{m,k}\rho)\,\cos(m\theta)}{\sqrt{c_m}\,|J_{m+1}(j_{m,k})|}, \qquad c_0 = \pi,\quad c_{m \ge 1} = \frac{\pi}{2}, \qquad (-\Delta_{\mathbb{D}}) e_{m,k} = j_{m,k}^2 e_{m,k}, \tag{25}$$
indexed by $m \ge 0$, $k \ge 1$, where $j_{m,k}$ is the $k$-th positive zero of the Bessel function $J_m$. To guarantee that the $M$-dimensional projection space $P = \mathrm{span}\{e_1, \dots, e_M\}$ contains *every* eigenvalue strictly below $\Lambda_{\mathrm{next}} = j_{M+1}^2$ with zero omitted modes and zero unchecked gap below $j_{M+1}$, `certify_bessel_spec` in `code/ah_cert.c` proves spectrum completeness from scratch in zero-`libm` interval arithmetic:

1. Each of the $M + 1$ candidate zeros $j_{m,k}$ ($1 \le a \le M + 1$) is bracketed by strict sign change of $J_m$ and bisected to near-machine precision, then proven unique inside its outward-enclosed neighborhood $[z_{\mathrm{lo},a}, z_{\mathrm{hi},a}] \supseteq [j_{a,\mathrm{lo}} - 0.012, j_{a,\mathrm{hi}} + 0.012]$ by verifying $0 \notin J_m'([z_{\mathrm{lo},a}, z_{\mathrm{hi},a}])$ and checking pairwise disjointness of all neighborhoods for each $m$.
2. Strict ordering $j_{1,\mathrm{hi}} < j_{2,\mathrm{lo}}, \dots, j_{M,\mathrm{hi}} < j_{M+1,\mathrm{lo}}$ is checked, and the sweep cutoff is set to the upper endpoint $X_{\mathrm{cut}} := j_{M+1,\mathrm{hi}}$ of the $(M+1)$-st root.
3. For every integer $m > X_{\mathrm{cut}}$, the classical Bessel-ODE energy identity $\int_0^{j_{m,1}} (r (J_m')^2 + (m^2/r - r) J_m^2)\,dr = 0$ guarantees $j_{m,1} > m > X_{\mathrm{cut}}$ analytically. For every $0 \le m \le \lfloor X_{\mathrm{cut}} \rfloor$, `certify_bessel_spec` verifies $0 \notin J_m$ on every interval outside the certified monotone neighborhoods inside $(0, X_{\mathrm{cut}}]$ and checks that the total count of isolated zeros in $(0, X_{\mathrm{cut}}]$ equals $M + 1$ exactly (Sabotage Test 9 drops a single mode and is rejected with `BESSEL_COMPLETENESS`). Because every positive zero in $(0, j_{M+1,\mathrm{hi}}]$ is accounted for, every eigenvalue on $P^\perp L^2_e(\mathbb{D})$ is rigorously at least $\Lambda_{\mathrm{next}} = j_{M+1}^2$.

This certifies `M_BOX = 18` with $\Lambda_{\mathrm{next}} \in [152.241153, 152.241154]$ (`[0x1.307b787a0e144p+7, 0x1.307b787a2e6cbp+7]`) and `M_PT = 45` with $\Lambda_{\mathrm{next}} \in [382.379891, 382.379899]$ (`[0x1.7e614099bc0d2p+8, 0x1.7e61410041b49p+8]`), independently checked at the listed $(m, k)$ pairs against $50$-digit `mpmath.besseljzero` to max error $3.47 \times 10^{-15}$.

Using the cosine product identity $2\cos(m_a\theta)\cos(m_b\theta) = \cos(|m_a - m_b|\theta) + \cos((m_a + m_b)\theta)$, the $M \times M$ matrix entries of $M_1 := P M_{\widetilde{V}_{\mathrm{ref}}} P$, $M_2 := P M_{\widetilde{V}_{\mathrm{ref}}^2} P$, and $dM_1 := P M_{\partial_d \widetilde{V}_{\mathrm{ref}}} P$ factor separably in $(\rho, \theta)$: `compute_bs_quadrature` evaluates $\widetilde{V}_{\mathrm{ref}}$, $\widetilde{V}_{\mathrm{ref}}^2$, and $\partial_d \widetilde{V}_{\mathrm{ref}}$ as degree-3 Taylor models on an exact dyadic 3-zone radial partition $[0, 1/2] \cup [1/2, 7/8] \cup [7/8, 1]$ (where every cell and subcell endpoint, center, shift, and half-width is an exact binary64 dyadic rational verified at runtime with zero rounding error) crossed with a 3-zone partition of $[0, \pi]$, projects analytically in $\theta$ against $\cos(n\theta)$ using exact closed-form interval Fourier moments, and integrates radially against degree-3 Taylor models of $\rho J_{m_a}(j_{m_a, k_a}\rho) J_{m_b}(j_{m_b, k_b}\rho)$ centered at the exact same binary64 subcell midpoints.

## Schur-complement and rank-1 deflated Cholesky spectral bounds {#sec.schur-prop}

Let $D := \mathrm{diag}(j_1^2, \dots, j_M^2)$, $K_{11} := D^{-1/2} M_1 D^{-1/2}$, $P^\perp := I - P$, and define the certified finite-dimensional Schur error matrix and tail floor:
$$E := \frac{1}{\Lambda_{\mathrm{next}}}\,D^{-1/2}\bigl(M_2 - M_1^2\bigr) D^{-1/2}, \qquad \mu_{\mathrm{floor}} := \frac{\max\bigl(0,\, \mathrm{ess\,sup}_{\mathbb{D}} \widetilde{V}_{\mathrm{ref}}\bigr)}{\Lambda_{\mathrm{next}}}. \tag{26}$$

```{=latex}
\begin{proposition}[Infinite-dimensional Schur-complement and rank-1 deflated bounds]\label{prop:schur}
```

For the reference Birman-Schwinger operator $K_{\mathrm{ref}} = (-\Delta_{\mathbb{D}})^{-1/2} M_{\widetilde{V}_{\mathrm{ref}}} (-\Delta_{\mathbb{D}})^{-1/2}$ on $L^2_e(\mathbb{D})$:

1. **Tail and cross-block operator inequalities.** On $P^\perp L^2_e(\mathbb{D})$, $K_{22} := P^\perp K_{\mathrm{ref}} P^\perp \le \mu_{\mathrm{floor}}\,P^\perp$, and for every $x_1 \in P L^2_e(\mathbb{D})$, $\|K_{21} x_1\|_{L^2(\mathbb{D})}^2 \le \langle x_1, E x_1 \rangle$.
2. **Upper bound on $\mu_1(K_{\mathrm{ref}})$ and lower bound via Rayleigh-Ritz.** For any unit vector $v_1 \in P L^2_e(\mathbb{D})$, $\mu_1(K_{\mathrm{ref}}) \ge \langle v_1, K_{11} v_1 \rangle$. Conversely, if $\mu > \mu_{\mathrm{floor}}$ and the $M \times M$ symmetric matrix
   $$S(\mu) := \mu I_M - K_{11} - (\mu - \mu_{\mathrm{floor}})^{-1} E \tag{27}$$
   is strictly positive definite (certified by interval Cholesky factorization), then $\mu_1(K_{\mathrm{ref}}) < \mu$.
3. **Rank-1 deflated upper bound on $\mu_2(K_{\mathrm{ref}})$.** If $\mu > \mu_{\mathrm{floor}}$, $\alpha_{\mathrm{def}} > 0$, and the rank-1 shifted matrix $S(\mu) + \alpha_{\mathrm{def}}\,v_1 v_1^{\mathsf{T}}$ is strictly positive definite, then $\mu_2(K_{\mathrm{ref}}) < \mu$.
4. **Weyl perturbation and eigenvector residual.** With $\Delta_K \ge \|K_d - K_{\mathrm{ref}}\|_{\mathrm{op}}$, we have $\mu_1(K_d) \in [\mu_{1,\mathrm{ref}}^{\mathrm{lo}} - \Delta_K,\; \mu_{1,\mathrm{ref}}^{\mathrm{hi}} + \Delta_K]$ and $\mu_2(K_d) \le \mu_{2,\mathrm{ref}}^{\mathrm{hi}} + \Delta_K$. Setting $r_1 := \langle v_1, K_{11} v_1 \rangle$, the infinite-dimensional residual satisfies
   $$\|(K_d - r_1 I) v_1\|_{L^2(\mathbb{D})} \le \rho_1 := \sqrt{\|K_{11} v_1 - r_1 v_1\|_2^2 + \langle v_1, E v_1 \rangle} + \Delta_K. \tag{28}$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.schur
label: PROVED
certificate: results/boxes_64_O2.txt
-->

*Proof.* Part 1: On $P^\perp L^2_e(\mathbb{D})$, $(-\Delta_{\mathbb{D}})^{-1} \le \Lambda_{\mathrm{next}}^{-1} I$ by the certified Bessel completeness sweep, so (because only an upper quadratic-form bound is required even when $\widetilde{V}_{\mathrm{ref}}$ may be signed) $\langle x_2, K_{22} x_2 \rangle \le \max(0, \mathrm{ess\,sup}_{\mathbb{D}} \widetilde{V}_{\mathrm{ref}})\,\|(-\Delta_{\mathbb{D}})^{-1/2} x_2\|^2 \le \mu_{\mathrm{floor}} \|x_2\|^2$. For $x_1 \in P L^2_e(\mathbb{D})$ with $y_1 := D^{-1/2} x_1 \in P L^2_e(\mathbb{D})$, we have $K_{21} x_1 = (-\Delta_{\mathbb{D}})^{-1/2} P^\perp (M_{\widetilde{V}_{\mathrm{ref}}} y_1)$, hence
$$\|K_{21} x_1\|^2 \le \frac{1}{\Lambda_{\mathrm{next}}}\,\|P^\perp (M_{\widetilde{V}_{\mathrm{ref}}} y_1)\|^2 = \frac{1}{\Lambda_{\mathrm{next}}}\bigl(\|M_{\widetilde{V}_{\mathrm{ref}}} y_1\|^2 - \|P M_{\widetilde{V}_{\mathrm{ref}}} y_1\|^2\bigr) = \langle x_1, E x_1 \rangle.$$

Part 2: The lower bound $\mu_1(K_{\mathrm{ref}}) \ge \langle v_1, K_{11} v_1 \rangle$ is the Rayleigh-Ritz principle. For the upper bound, write any nonzero $x = x_1 + x_2 \in P \oplus P^\perp$ and set $t := \mu - \mu_{\mathrm{floor}} > 0$, $a := \|x_2\|$, and $b := \|K_{21} x_1\|$. By Part 1 and Cauchy-Schwarz,
$$\langle x, (\mu I - K_{\mathrm{ref}}) x \rangle \ge \langle x_1, (\mu I - K_{11}) x_1 \rangle - 2 a b + t a^2 = \langle x_1, S(\mu) x_1 \rangle + \frac{\langle x_1, E x_1 \rangle - b^2}{t} + \frac{(t a - b)^2}{t} > 0,$$
strictly positive for every nonzero $x$ (if $x_1 = 0$ then $t a^2 > 0$; if $x_1 \neq 0$ then $\langle x_1, S(\mu) x_1 \rangle > 0$; the cleared-denominator completion of square is formalized in `schur_completion_of_square` and `schur_complement_positivity` in `lean/AbelianHiggsWall/SchurSpectral.lean`). Hence $\mu I - K_{\mathrm{ref}} > 0$, so $\mu_1(K_{\mathrm{ref}}) < \mu$.

Part 3: Restrict to the codimension-$1$ subspace $\mathcal{V}_1 := \{x = x_1 + x_2 \in L^2_e(\mathbb{D}) : \langle v_1, x_1 \rangle = 0\}$. On $\mathcal{V}_1$, $\alpha_{\mathrm{def}} |\langle v_1, x_1 \rangle|^2 = 0$ (`rank1_deflation_vanishes_on_orth` in Lean), so $S(\mu) + \alpha_{\mathrm{def}} v_1 v_1^{\mathsf{T}} > 0$ implies $\langle x_1, S(\mu) x_1 \rangle > 0$ for every nonzero $x_1 \perp v_1$ and therefore $\langle x, (\mu I - K_{\mathrm{ref}}) x \rangle > 0$ for all nonzero $x \in \mathcal{V}_1$. By the Courant-Fischer min-max theorem, $\mu_2(K_{\mathrm{ref}}) < \mu$.

Part 4: Weyl's inequality gives the perturbed eigenvalue enclosures (`weyl_enclosure` in Lean), and orthogonality of $P$ and $P^\perp$ gives $\|(K_{\mathrm{ref}} - r_1 I) v_1\|^2 = \|(K_{11} - r_1 I) v_1\|^2 + \|K_{21} v_1\|^2 \le \|K_{11} v_1 - r_1 v_1\|_2^2 + \langle v_1, E v_1 \rangle$, whence the triangle inequality yields (28). $\square$

## Hellmann-Feynman derivative and uniform strict monotonicity {#sec.monotonicity}

```{=latex}
\begin{proposition}[Hellmann-Feynman slope certification and unique crossing on {$[4/5, 8/5]$}]\label{prop:slope}
```

On every certified rational box $I_j = [(64+j)/80, (65+j)/80]$ ($j = 0, \dots, 63$) covering $[4/5, 8/5]$:

1. The map $d \mapsto K_d$ is continuously differentiable in operator norm on $[4/5, 8/5]$ with $K_d' = (-\Delta_{\mathbb{D}})^{-1/2} M_{\partial_d \widetilde{V}_d} (-\Delta_{\mathbb{D}})^{-1/2}$ and $\|K_d'\|_{\mathrm{op}} \le dK_{\mathrm{op}} := \|\partial_d \widetilde{V}_{\mathrm{ref}}\|_{L^\infty(\mathbb{D})} / j_{0,1}^2 + \Delta_{K'}$.
2. Whenever $\gamma_j := \mu_{1,\mathrm{lo}} - \mu_{2,\mathrm{hi}} > 0$, the top eigenvalue $\mu_1(d)$ is simple and $C^1$ on $I_j$, its normalized eigenvector $u_1(d)$ satisfies $\sin\theta(v_1, u_1(d)) \le \rho_1 / \gamma_j$, and the Hellmann-Feynman derivative obeys
   $$\frac{d\mu_1}{dd}(d) = \langle u_1(d), K_d' u_1(d) \rangle \le \langle v_1, dK_{11} v_1 \rangle + \Delta_{K'} + 2\,dK_{\mathrm{op}}\,\frac{\rho_1}{\gamma_j}. \tag{29}$$
3. Across all $64$ contiguous boxes, `ah_cert.c` certifies $\mu_2(d) \le 0.316581 < 1$, $\gamma_j \ge 0.634844 > 0.60$, and right-hand side of (29) $\le -0.078892 < -0.07 < 0$. Hence $\mu_1(d)$ is strictly decreasing across $[4/5, 8/5]$ and has a unique crossing $d_* \in (1.2626, 1.2628)$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.slope
label: PROVED
certificate: results/boxes_64_O2.txt
-->

*Proof.* Part 1: Because $d \mapsto w_d \in H^2(\mathbb{R}^2)$ is smooth and $v_d = \partial_d w_d$ satisfies the uniform exponential exterior decay of Proposition \ref{prop:barrier}, $d \mapsto \widetilde{V}_d \in L^2(\mathbb{D})$ is continuously differentiable with derivative $\partial_d \widetilde{V}_d = (\partial_d V_d) J$, and Proposition \ref{prop:lady} transfers $C^1$ differentiability directly to $d \mapsto K_d$ in $\mathcal{B}(L^2_e(\mathbb{D}))$. The operator-norm bound $\|K_d'\|_{\mathrm{op}} \le \|K_{\mathrm{ref}}'\|_{\mathrm{op}} + \Delta_{K'} \le \|\partial_d \widetilde{V}_{\mathrm{ref}}\|_\infty / j_{0,1}^2 + \Delta_{K'}$ follows from $\|(-\Delta_{\mathbb{D}})^{-1/2}\|_{\mathrm{op}} = j_{0,1}^{-1}$.

Part 2: Simplicity of $\mu_1(d)$ (`spectral_gap_implies_simple` in Lean) implies $C^1$ regularity of $\mu_1(d)$ and $u_1(d)$ by Kato perturbation theory [Kat95], with $\mu_1'(d) = \langle u_1(d), K_d' u_1(d) \rangle$. Decomposing $v_1 = \cos\theta\,u_1(d) + \sin\theta\,w_\perp$ (with $w_\perp \perp u_1(d)$, $\|w_\perp\| = 1$, $\theta \in [0, \pi/2]$) and projecting $(K_d - r_1 I) v_1$ orthogonally onto $u_1(d)^\perp$ yields the self-adjoint Davis-Kahan $\sin\theta$ bound [DK70]:
$$\rho_1 \ge \|P_{u_1^\perp} (K_d - r_1 I) v_1\| = \sin\theta\,\|(K_d - r_1 I) w_\perp\| \ge \sin\theta\,(r_1 - \mu_2(d)) \ge \sin\theta\,(\mu_{1,\mathrm{lo}} - \mu_{2,\mathrm{hi}}) = \gamma_j \sin\theta,$$
because $r_1 = \langle v_1, K_{11} v_1 \rangle \ge \mu_{1,\mathrm{ref}}^{\mathrm{lo}} \ge \mu_{1,\mathrm{lo}} > \mu_{2,\mathrm{hi}} \ge \mu_2(d)$ and $K_d|_{u_1^\perp} \le \mu_2(d) I$. Hence $\sin\theta \le \rho_1 / \gamma_j$ holds unconditionally. Moreover, on the two-dimensional subspace $\mathrm{span}\{u_1, w_\perp\}$, the rank-$2$ self-adjoint difference $u_1 u_1^* - v_1 v_1^*$ has trace zero and eigenvalues $\pm\sin\theta$, so its trace norm is $\|u_1 u_1^* - v_1 v_1^*\|_1 = 2\sin\theta$. Therefore, for every bounded self-adjoint operator $A$ (in particular $A = K_d'$),
$$|\langle u_1, A u_1 \rangle - \langle v_1, A v_1 \rangle| = \bigl|\mathrm{Tr}\bigl(A(u_1 u_1^* - v_1 v_1^*)\bigr)\bigr| \le \|A\|_{\mathrm{op}}\,\|u_1 u_1^* - v_1 v_1^*\|_1 = 2\,\|A\|_{\mathrm{op}}\,\sin\theta. \tag{30}$$
Combining (30) with $|\langle v_1, K_d' v_1 \rangle - \langle v_1, dK_{11} v_1 \rangle| \le \Delta_{K'}$ yields (29).

Part 3: Since the $64$ exact rational boxes cover $[4/5, 8/5]$ contiguously (`rational_cover_64_contiguous` in Lean) and $\mu_1'(d) \le -0.078892 < 0$ on every box, $\mu_1$ is strictly decreasing on every box and hence globally strictly decreasing on $[4/5, 8/5]$ (`piecewise_strictly_decreasing` in Lean). Combined with the certified signs $\mu_1(12626/10000) > 1 > \mu_1(12628/10000)$ and continuity of $\mu_1$, the intermediate value theorem gives existence of $d_* \in (1.2626, 1.2628)$. Uniqueness across $[4/5, 8/5]$ then follows from `unique_crossing_of_strictly_decreasing` in Lean, and the exact mode-count transition across $d_*$ follows from `crossing_localization_and_sign`. $\square$

![Certified Birman-Schwinger spectrum and uniform strict negative slope across all $64$ exact rational boxes covering $d \in [4/5, 8/5]$. Left: certified $64$-box enclosure band for $\mu_1(d)$ (blue) and certified upper bound envelope for $\mu_2(d) \le 0.316581$ (green), with minimum spectral gap $\ge 0.634844 > 0.60$, independent $30$-digit `mpmath` point checks (vermilion diamonds), and zoomed inset showing the unique rational crossing bracket $d_* \in (1.2626, 1.2628)$ ($2d_* \in (2.5252, 2.5256)$). Right: certified Hellmann-Feynman plus Davis-Kahan upper bound on $d\mu_1/dd$ across all $64$ boxes, remaining uniformly below $-0.078892 < -0.07 < 0$ (worst ceiling at Box $63$, with crossing Box $37 = [101/80, 102/80]$ highlighted).](figures/fig2_spectral_wall_crossing.pdf){width=98%}

<!-- audio-description
Two-panel spectral plot documenting the certified 64-box proof on d in [0.8, 1.6]. Panel (a) shows the blue certified band for mu_1(d) descending smoothly across the dashed threshold mu = 1, the green certified envelope for mu_2(d) <= 0.315627, a vertical double arrow marking the spectral gap >= 0.6370, vermilion diamond independent mpmath points, and a zoomed inset isolating the crossing inside (1.2626, 1.2628) between two strictly separated C99 error bars. Panel (b) displays the vermilion step curve of the certified box upper bound on d(mu_1)/dd remaining below the dashed ceiling -0.082218 across all 64 boxes, far below the shaded forbidden region d(mu_1)/dd >= 0.
-->

Having established the unique transverse crossing $d_* \in (1.2626, 1.2628)$ and uniform separation from $\mu_2(d)$, we turn next to the asymptotic nature of the threshold wavefunction $\psi_*$ at $d = d_*$.

# Vertical dipole moment, $y/r^2$ threshold resonance tail, and Class A lift {#sec.dipole}

## Quantitative vertical dipole certification and multipole tail {#sec.dipole-prop}

At the unique crossing $d_* \in (1.2626, 1.2628)$ where $\mu_1(d_*) = 1$, let $u_1(d_*) \in L^2_e(\mathbb{D})$ be the unique unit eigenvector of $K_{d_*}$ chosen with $\langle u_1(d_*), v_1 \rangle > 0$, set $\widetilde{\psi}_* := (-\Delta_{\mathbb{D}})^{-1/2} u_1(d_*) \in H^1_{0,e}(\mathbb{D})$, define $\psi_*(z) := \widetilde{\psi}_*(w(z))$ on $\mathbb{R}^2_+$, and extend $\psi_*$ to $\mathbb{R}^2$ by odd-$y$ reflection $\psi_*(x, -y) = -\psi_*(x, y)$. Since $K_{d_*} u_1(d_*) = u_1(d_*)$ gives $(-\Delta_{\mathbb{D}}) \widetilde{\psi}_* = \widetilde{V}_{d_*} \widetilde{\psi}_*$ weakly on $\mathbb{D}$, conformal invariance of the Laplacian and elliptic regularity yield $(-\Delta - V_{d_*})\psi_* = 0$ classically on $\mathbb{R}^2$ with $\psi_* \in C^\infty(\mathbb{R}^2) \cap \dot{H}^1(\mathbb{R}^2)$.

Define the upper half-plane vertical dipole moment along the smooth eigenvector branch $u_1(d)$ on Box $37 = [101/80, 102/80] = [1.2625, 1.2750]$ by
$$c(d) := \iint_{\mathbb{R}^2_+} y\,V_d(x, y)\,\psi_1(d; x, y)\,dx\,dy = \iint_{\mathbb{D}} z_y(w)\,\widetilde{V}_d(w)\,\bigl((-\Delta_{\mathbb{D}})^{-1/2} u_1(d)\bigr)(w)\,dA(w), \tag{31}$$
where $\psi_1(d; z) := \bigl((-\Delta_{\mathbb{D}})^{-1/2} u_1(d)\bigr)(w(z))$ on $\mathbb{R}^2_+$. Notice that by even-$x$ symmetry, $c(d)$ equals twice the first-quadrant integral $c_Q(d) := \iint_{(0,\infty)^2} y V_d \psi_1\,dx\,dy$, while by odd-$y$ symmetry the full-plane vertical dipole moment is
$$P_y(d) := \iint_{\mathbb{R}^2} y\,V_d(x, y)\,\psi_1(d; x, y)\,dx\,dy = 2\,c(d) = 4\,c_Q(d). \tag{32}$$

```{=latex}
\begin{proposition}[Nonzero vertical dipole moment, $y/r^2$ non-$L^2$ tail, and Class A lift]\label{prop:dipole}
```

At the unique certified crossing $d_* \in (1.2626, 1.2628)$, the threshold solution $\psi_*$ satisfies the following four properties:

1. **Symmetry vanishing of lower multipoles.** Because $V_{d_*}$ is even in both $x$ and $y$ while $\psi_*$ is even in $x$ and odd in $y$, both the monopole moment $\iint_{\mathbb{R}^2} V_{d_*} \psi_*\,dx\,dy$ and the horizontal ($x$) dipole moment $\iint_{\mathbb{R}^2} x V_{d_*} \psi_*\,dx\,dy$ vanish identically.
2. **Direct interval certification of $c(d) > 5.60$ across $[12626/10000, 12628/10000]$.** Running `ah_cert.c` directly in interval-parameter mode (`--crossing`) over the entire narrow crossing bracket $d \in [12626/10000, 12628/10000]$ (center $d_c = 12627/10000$, half-width $h_d = 1/10000$, $M_{\mathrm{PT}} = 45$, $N_{\mathrm{PT}} = 50$) with the single fixed normalized trial vector $v_{1,\mathrm{mid}}$ (fixing the consistent real orientation $\langle u_1(d), v_{1,\mathrm{mid}} \rangle > 0$ throughout the bracket) certifies uniformly for every $d \in [12626/10000, 12628/10000]$:
   $$c(d) \in [5.603621,\, 5.698907] \qquad (\text{exact hex } [\mathtt{0x1.66a1bbb7261cbp{+}2},\, \mathtt{0x1.6cbae1df0e5c4p{+}2}]), \tag{33}$$
   and in particular at the exact crossing $d_* \in (1.2626, 1.2628)$:
   $$c(d_*) > 5.60 > 0, \qquad c_Q(d_*) > 2.80 > 0, \qquad P_y(d_*) = 2\,c(d_*) = 4\,c_Q(d_*) > 11.20 > 0. \tag{34}$$
3. **Logarithmically non-$L^2$ threshold resonance tail.** As $r = |(x, y)| \to \infty$, the threshold solution obeys the multipole expansion
   $$\psi_*(x, y) = \frac{P_y(d_*)}{2\pi}\,\frac{y}{r^2} + O(r^{-2}), \qquad |\nabla \psi_*(x, y)| = O(r^{-2}), \tag{35}$$
   so $\iint_{\mathbb{R}^2} |\psi_*(x, y)|^2\,dx\,dy = \infty$ logarithmically ($\int_{R_0}^\infty r^{-1}\,dr = \infty$), while $\nabla \psi_* \in L^2(\mathbb{R}^2)$. Thus $\psi_*$ is a genuine finite-energy zero-energy threshold resonance, not an embedded $L^2(\mathbb{R}^2)$ eigenvalue.
4. **Preservation under the Class A supersymmetric lift.** Under the unit-frequency ($\omega^2 = 1$, shifted energy $0$) Class A supersymmetric map of [AGMM24, eq. (15)], the lifted physical gauge-Higgs fluctuation in real components is $(\delta A_1, \delta A_2, \delta\phi_1, \delta\phi_2) = (\partial_y \psi_*, -\partial_x \psi_*, \phi_{1,d_*}\psi_*, \phi_{2,d_*}\psi_*)$ (equivalently $\delta\phi = \phi_{d_*}\psi_*$ in complex notation). Since $|\phi_{d_*}(z)| \to 1$ exponentially at infinity, $|\delta\phi(z)| = |\phi_{d_*}(z)|\,|\psi_*(z)| = \frac{P_y(d_*)}{2\pi}\frac{|y|}{r^2} + O(r^{-2}) \notin L^2(\mathbb{R}^2)$, whereas $|\delta A(z)| = |\nabla \psi_*(z)| = O(r^{-2}) \in L^2(\mathbb{R}^2)$. Hence the lifted physical perturbation retains the strictly nonzero $y/r^2$ threshold resonance modulus tail.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.dipole
label: PROVED
certificate: results/points_O2.txt
-->

*Proof.* Part 1: Pairing each point $(x, y)$ with $(x, -y)$ cancels $V_{d_*}\psi_*$ identically in the monopole integral, and pairing $(x, y)$ with $(-x, y)$ cancels $x V_{d_*} \psi_*$ identically in the horizontal dipole integral (`reflection_pair_cancels` in Lean), while all four quadrants contribute identically to $y V_{d_*} \psi_*$ (`vertical_dipole_quadrant_sum` and `vertical_dipole_pos` in Lean).

Part 2: Writing $f_d(w) := z_y(w) \widetilde{V}_d(w) \in L^2_e(\mathbb{D})$ and $f_{\mathrm{ref}}(w) := z_y(w) \widetilde{V}_{\mathrm{ref}}(w)$, `ah_cert.c` computes certified interval Fourier inner products $b_a = \langle f_{\mathrm{ref}}, e_a \rangle_{L^2(\mathbb{D})}$ ($1 \le a \le 45$) and the sum $c_{\mathrm{approx}} = \sum_{a=1}^{45} b_a (v_{1,a} / j_a) = \langle f_{\mathrm{ref}}, (-\Delta_{\mathbb{D}})^{-1/2} v_1 \rangle$: the direct crossing-bracket run (`--crossing`) over $d \in [12626/10000, 12628/10000]$ uses the single normalized averaged midpoint trial vector $v_1 = v_{1,\mathrm{mid}}$ (normalized from the average of the two endpoint witness vectors in `code/ah_witness.h`), whereas the two individual endpoint runs at $d \in \{d_{\mathrm{lo}}, d_{\mathrm{hi}}\}$ use their distinct normalized endpoint trial vectors $v_{1,\mathrm{lo}}$ and $v_{1,\mathrm{hi}}$. Because `ah_cert.c` certifies $\sin\theta(v_{1,\mathrm{mid}}, u_1(d)) \le \rho_1 / \gamma < 1/4$ uniformly across all $d \in [12626/10000, 12628/10000]$, choosing the unique real unit eigenvector $u_1(d)$ with $\langle u_1(d), v_{1,\mathrm{mid}} \rangle > 0$ gives positive midpoint overlap $\langle u_1(d), v_{1,\mathrm{mid}} \rangle = \cos\theta > \sqrt{15/16}$ and fixes a consistent branch orientation across the entire bracket (including $d = d_*$) with $\|u_1(d) - v_{1,\mathrm{mid}}\| = 2\sin(\theta/2) \le \sqrt{2}\sin\theta$. Moreover, each normalized endpoint trial vector lies within $\|v_{1,\mathrm{end}} - v_{1,\mathrm{mid}}\|_2 < 2 \times 10^{-5}$ of $v_{1,\mathrm{mid}}$ (verified directly from `code/ah_witness.h`), so $\langle u_1(d), v_{1,\mathrm{end}} \rangle > \sqrt{15/16} - 2 \times 10^{-5} > 0$; thus both individual endpoint runs select the same eigenvector orientation as the crossing-bracket run. The total error satisfies
$$|c(d) - c_{\mathrm{approx}}| \le |\langle f_{\mathrm{ref}}, (-\Delta_{\mathbb{D}})^{-1/2}(u_1(d) - v_1) \rangle| + |\langle f_d - f_{\mathrm{ref}}, (-\Delta_{\mathbb{D}})^{-1/2} u_1(d) \rangle| \le \frac{\|f_{\mathrm{ref}}\|_{L^2(\mathbb{D})}}{j_{0,1}}\,\sqrt{2}\sin\theta + \frac{\|f_d - f_{\mathrm{ref}}\|_{L^2(\mathbb{D})}}{j_{0,1}}, \tag{36}$$
using $\|(-\Delta_{\mathbb{D}})^{-1/2}\|_{\mathrm{op}} = j_{0,1}^{-1}$. Decomposing $\|f_d - f_{\mathrm{ref}}\|_{L^2(\mathbb{D})}^2$ over the disjoint retained and skipped quadrature sets $\mathcal{Q}$ and $\mathcal{Q}^c$ as in Proposition \ref{prop:lady}, on $\mathcal{Q}$ we have $z_y^2 \le |z|^2 \le R_{\mathrm{split}}^2$, while on $\mathcal{Q}^c$ ($|z| \ge A_{\mathrm{tail}} \ge R_{\mathrm{boot}} = 14$, $\gamma_b = 999/1000 \ge 0.99$) the factor $z_y^2 \le r^2$ is absorbed via $r^2 e^{-2(0.999) r} \le 400\,e^{-2(0.80) r}$ (valid for all $r \ge 0$ since $\sup_{r \ge 0} r^2 e^{-0.398 r} = (2/(0.398 e))^2 < 3.42 < 400$). Evaluating (36) directly across the entire crossing bracket $d \in [12626/10000, 12628/10000]$ yields the uniform enclosure (33) and hence (34) directly at $d_*$ without any intermediate Lipschitz transfer constants.

Part 3: On the unit disk $\mathbb{D}$, $\widetilde{\psi}_* \in H^1_{0,e}(\mathbb{D})$ solves the Dirichlet elliptic PDE $-\Delta_{\mathbb{D}} \widetilde{\psi}_* = \widetilde{V}_{d_*} \widetilde{\psi}_*$ with $\widetilde{V}_{d_*} \in L^\infty(\mathbb{D})$, so the right-hand side belongs to $L^2(\mathbb{D})$. By standard elliptic $H^2$ regularity for the Dirichlet Laplacian on the smooth domain $\mathbb{D}$, $\widetilde{\psi}_* \in H^2(\mathbb{D}) \cap H^1_0(\mathbb{D})$. The two-dimensional Sobolev embedding $H^2(\mathbb{D}) \hookrightarrow C^0(\overline{\mathbb{D}})$ therefore implies that $\widetilde{\psi}_*$ is continuous up to $\partial\mathbb{D}$ and vanishes pointwise at every boundary point, in particular $\lim_{w \to -1} \widetilde{\psi}_*(w) = \widetilde{\psi}_*(-1) = 0$. Pulling back via the Cayley bijection and odd-$y$ reflection yields $\psi_* \in C^\infty(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2)$ with $\lim_{|z| \to \infty} \psi_*(z) = 0$.

Consequently, $q_* := V_{d_*} \psi_* \in C^\infty(\mathbb{R}^2)$ decays exponentially at infinity ($|q_*(x')| \le C e^{-0.85 |x'|}$) and satisfies $\iint_{\mathbb{R}^2} q_*\,dx' = 0$. Consider the Newtonian potential
$$G q_*(x) := \frac{1}{2\pi} \iint_{\mathbb{R}^2} \ln\frac{|x|}{|x - x'|}\,q_*(x')\,dx'.$$
Using the quadratic-remainder expansion $\ln\frac{|x|}{|x - x'|} = -\frac{1}{2}\ln\bigl(1 - \frac{2 x \cdot x'}{|x|^2} + \frac{|x'|^2}{|x|^2}\bigr) = \frac{x \cdot x'}{|x|^2} + O\bigl(\frac{|x'|^2}{|x|^2}\bigr)$ uniformly on $\{|x'| \le |x|/2\}$, together with exponential decay of $q_*$ on $\{|x'| > |x|/2\}$ (and local integrability of the logarithmic singularity near $x' = x$) and the moment identities $\iint q_*\,dx' = 0$, $\iint x_1' q_*\,dx' = 0$, and $\iint x_2' q_*\,dx' = P_y(d_*)$, we obtain
$$G q_*(x) = \frac{P_y(d_*)}{2\pi}\,\frac{y}{r^2} + O(r^{-2}) \qquad \text{as } r = |x| \to \infty,$$
and in particular $\lim_{|x| \to \infty} G q_*(x) = 0$. Since $-\Delta(\psi_* - G q_*) = 0$ on $\mathbb{R}^2$ and $\psi_* - G q_* \to 0$ at infinity, Liouville's theorem forces $\psi_* = G q_*$ identically on $\mathbb{R}^2$, establishing the first estimate in (35). For the gradient, differentiating under the integral sign gives
$$\nabla \psi_*(x) = -\frac{1}{2\pi} \iint_{\mathbb{R}^2} \frac{x - x'}{|x - x'|^2}\,q_*(x')\,dx'.$$
On $\{|x'| \le |x|/2\}$, expanding $\frac{x - x'}{|x - x'|^2} = \frac{x}{|x|^2} + O\bigl(\frac{|x'|}{|x|^2}\bigr)$ shows that the leading term equals $-\frac{x}{2\pi |x|^2}\iint_{|x'| \le |x|/2} q_* = \frac{x}{2\pi |x|^2}\iint_{|x'| > |x|/2} q_* = O(e^{-0.4 r})$ (by $\iint q_* = 0$) while the remainder contributes $O(r^{-2})$. On $\{|x'| > |x|/2\}$, splitting into $\{|x - x'| \le 1\}$ (where $|x - x'|^{-1}$ is locally integrable and $|q_*| \le C e^{-0.85(r - 1)}$) and $\{|x - x'| > 1, |x'| > |x|/2\}$ (where $|x - x'|^{-1} \le 1$) gives $O(e^{-0.4 r})$. Hence $|\nabla \psi_*(x)| = O(r^{-2})$ as $r \to \infty$, proving $\nabla \psi_* \in L^2(\mathbb{R}^2)$. Integrating $|\psi_*|^2$ over $\{r \ge R_0\}$ gives $\int_{R_0}^\infty \int_0^{2\pi} \frac{P_y(d_*)^2}{4\pi^2} \frac{\sin^2\theta}{r}\,d\theta\,dr = \frac{P_y(d_*)^2}{4\pi} \int_{R_0}^\infty \frac{dr}{r} = \infty$.

Part 4: In the Class A supersymmetric factorization of [AGMM24, eqs. (14)-(15)], a scalar mode $\psi_*$ of $H_{d_*} = -\Delta + |\phi_{d_*}|^2$ at unit frequency ($\omega^2 = 1$, shifted energy $\omega^2 - 1 = 0$) lifts to the gauge-Higgs threshold fluctuation $(\delta A_1, \delta A_2, \delta\phi_1, \delta\phi_2) = (\partial_y \psi_*, -\partial_x \psi_*, \phi_{1,d_*}\psi_*, \phi_{2,d_*}\psi_*)$ (preserving the background gauge condition). By (35), $|\delta A(z)| = |\nabla \psi_*(z)| = O(r^{-2}) \in L^2(\mathbb{R}^2)$, whereas $|\phi_{d_*}(z)| = e^{u_{d_*}(z)/2} = 1 - O(e^{-0.85 r})$ implies $|\delta\phi(z)| = |\phi_{d_*}(z)|\,|\psi_*(z)| = \frac{P_y(d_*)}{2\pi}\frac{|y|}{r^2} + O(r^{-2})$, which fails $L^2(\mathbb{R}^2)$ integrability logarithmically. $\square$

*Proof of Theorem \ref{thm:main}.* Propositions \ref{prop:apriori} and \ref{prop:barrier} establish the global Taubes subsolution, exterior exponential decay, and pointwise PDE and derivative barriers for all $d \in [4/5, 8/5]$. Propositions \ref{prop:cayley} and \ref{prop:lady} establish unitary equivalence of the zero-energy Birman-Schwinger operator on $L^2_{eo}(\mathbb{R}^2)$ with $K_d$ on $L^2_e(\mathbb{D})$ and transfer the PDE/derivative errors into certified operator-norm tolerances $\Delta_K$ and $\Delta_{K'}$. Proposition \ref{prop:schur} and Proposition \ref{prop:slope}, evaluated by the directed-rounding C99 certifier `code/ah_cert.c` across all $64$ contiguous exact rational boxes covering $[4/5, 8/5]$ and all $4$ exact rational points, establish Parts 1, 2, and 3. Proposition \ref{prop:dipole} establishes Part 4. Finally, the Lean 4.36.0 master theorem `AbelianHiggsWall.main_two_vortex_spectral_wall_structure` formally verifies the logical assembly of strict monotonicity, bracket localization, exact mode-count transition, and dipole-moment positivity. $\square$

# Certified numerical enclosures and independent cross-check {#sec.results}

All certified decimal inequalities reported in Theorem \ref{thm:main}, Tables 1 through 3, and the archived logs `results/points_O2.txt` and `results/boxes_64_O2.txt` are strictly outward-rounded directly by `ah_cert.c` (`fmt_lo` / `fmt_hi`) from the lossless IEEE-754 hexadecimal (`%a`) certificates (lower bounds strictly rounded down, upper bounds strictly rounded up, checked independently in exact rational arithmetic with zero inward decimals). The three per-record scientific-notation fields (`rho_w`, `d_w`, `d_K` on point and crossing records, and `rho_w`, `rho_v`, `d_Kp` on box records) and the midpoint label `%.6f` are approximate summary diagnostics printed for readability only; every certified inequality uses the outward-formatted bounds and `%a` hexadecimal values.

| Point $d$ | Certified $\mu_1(d)$ (outward) | $\mu_2(d)$ | Gap | `mpmath` $\mu_1$ |
|:------------:|:------------------------:|:----------:|:----------:|:------------------:|
| $4/5$ | $[1.098584923, 1.100437777]$ | $\le 0.310755$ | $\ge 0.787830$ | $1.099500913598$ |
| $12626/10000$ | $[1.000002138, 1.000039143]$ | $\le 0.270011$ | $\ge 0.729991$ | $1.000020340835$ |
| $12628/10000$ | $[0.999955349, 0.999992355]$ | $\le 0.270011$ | $\ge 0.729944$ | $0.999973551984$ |
| $[1.2626, 1.2628]$ | $[0.999545, 1.000456]$ | $\le 0.270389$ | $\ge 0.729156$ | $c > 5.603621$ |
| $8/5$ | $[0.920010115, 0.922205457]$ | $\le 0.270783$ | $\ge 0.649227$ | $0.921088995993$ |

: Certified exact rational point enclosures and direct narrow-bracket crossing certification ($M_{\mathrm{PT}} = 45$, $N_{\mathrm{PT}} = 50$) from `results/points_O2.txt` compared with independent $30$-digit Gauss-Legendre `mpmath` finite-dimensional projections from `results/arb_verification.txt`. At the crossing bracket endpoints, the certified upper half-plane dipole moment enclosures are $c(12626/10000) \in [5.639301, 5.663445]$ (`mpmath`: $5.651373171$) and $c(12628/10000) \in [5.639082, 5.663227]$ (`mpmath`: $5.651154874$); uniformly across the entire crossing bracket $[12626/10000, 12628/10000]$, `ah_cert --crossing` certifies $c(d) \in [5.603621, 5.698907] > 5.60$.

For lossless bit-exact reproducibility, Table 2 records the underlying IEEE-754 hexadecimal (`%a`) certificates for the four rational points, the endpoint dipole moments, and the direct narrow-bracket crossing dipole archived in `results/points_O2.txt`.

| Quantity | Exact hex lower bound | Exact hex upper bound |
|:-------------------------|:-------------------------:|:-------------------------:|
| $\mu_1(4/5)$ | `0x1.193cdc8eb92b4p+0` | `0x1.19b64a45552d3p+0` |
| $\mu_1(12626/10000)$ | `0x1.000023e1c9d2ep+0` | `0x1.000290b2938c3p+0` |
| $\mu_1(12628/10000)$ | `0x1.fffa25c37deb1p-1` | `0x1.fffeff72e591bp-1` |
| $\mu_1(8/5)$ | `0x1.d70b90dbc495fp-1` | `0x1.d82b50455335cp-1` |
| $c(12626/10000)$ | `0x1.68ea500e78ad3p+2` | `0x1.6a75e150e21a2p+2` |
| $c(12628/10000)$ | `0x1.68e6bba36849cp+2` | `0x1.6a724e84ebaebp+2` |
| $c([12626, 12628]/10^4)$ | `0x1.66a1bbb7261cbp+2` | `0x1.6cbae1df0e5c4p+2` |

: Lossless IEEE-754 hexadecimal (`%a`) point and crossing-bracket certificates from `results/points_O2.txt` underlying Theorem \ref{thm:main} and Table 1.

To certify uniform subthreshold separation, spectral gap, and strict negative slope across the entire continuum window $d \in [4/5, 8/5]$ without gaps, the C99 certifier partitions $[4/5, 8/5]$ into $64$ contiguous exact rational subintervals $I_j = [(64+j)/80, (65+j)/80]$ ($j = 0, \dots, 63$) and verifies every box using $M_{\mathrm{BOX}} = 18$ Bessel-Dirichlet modes and $N_{\mathrm{BOX}} = 32$ Chebyshev modes per quadrant axis, archiving exact `%a` hex for every bound (`mu1`, `mu2`, `gap`, `slope`, and `phi_bar`). Table 3 summarizes the boundary, crossing, and extremal boxes archived in `results/boxes_64_O2.txt` (every entry strictly outward-rounded from its archived hex literal).

| Box | Interval | Certified $\mu_1$ | $\mu_2$ | Gap | Slope | $\Phi$ |
|:----:|:-----------------:|:---------------------:|:-----------:|:-----------:|:--------------:|:---------:|
| $0$ | $[64/80, 65/80]$ | $[1.089756, 1.107528]$ | $\le 0.316513$ | $\ge 0.773244$ | $\le -0.088527$ | $\ge 0.4098$ |
| $9$ | $[73/80, 74/80]$ | $[1.067485, 1.085842]$ | $\le 0.316581$ | $\ge 0.750904$ | $\le -0.097704$ | $\ge 0.4099$ |
| $36$ | $[100/80, 101/80]$ | $[0.991823, 1.012286]$ | $\le 0.296852$ | $\ge 0.694971$ | $\le -0.102445$ | $\ge 0.4098$ |
| $37$ | $[101/80, 102/80]$ | $[0.988878, 1.009383]$ | $\le 0.296857$ | $\ge 0.692021$ | $\le -0.102156$ | $\ge 0.4104$ |
| $62$ | $[126/80, 127/80]$ | $[0.915024, 0.936857]$ | $\le 0.277253$ | $\ge 0.637772$ | $\le -0.081652$ | $\ge 0.4097$ |
| $63$ | $[127/80, 128/80]$ | $[0.912123, 0.934019]$ | $\le 0.277279$ | $\ge 0.634844$ | $\le -0.078892$ | $\ge 0.4099$ |
| All | $[4/5, 8/5]$ | $64/64$ `OK` | $\le 0.316581$ | $\ge 0.634844$ | $\le -0.078892$ | $\ge 0.4097$ |

: Representative and extremal boxes from the certified $64$-box continuum cover ($M_{\mathrm{BOX}} = 18$, $N_{\mathrm{BOX}} = 32$) in `results/boxes_64_O2.txt` (Box $9$ attains max $\mu_2$; Box $37$ encloses the crossing bracket $[1.2626, 1.2628]$; Box $62$ attains min barrier $\Phi$; Box $63$ attains min gap and max slope). Exact extremal hex certificates: $\max \mu_2 \le \mathtt{0x1.442dca9e0e308p{-}2}$ (Box $9$), $\min\mathrm{gap} \ge \mathtt{0x1.450a526c4f8e4p{-}1}$ (Box $63$), $\max (d\mu_1/dd) \le \mathtt{-0x1.4324ee0ccb2a4p{-}4}$ (Box $63$), and $\min\Phi \ge \mathtt{0x1.a39a9a5e10ac7p{-}2}$ (Box $62$).

Independently of the C99 certifier, `code/verify_arb.py` (`results/arb_verification.txt`) performs a focused arbitrary-precision spot audit using $200$-bit `python-flint` (Arb) rigorous ball arithmetic and $50$-digit `mpmath` (checking sampled residuals, three vortex-core ratios, the $46$ supplied Bessel zero pairs, four finite-dimensional spectral projections, and one local secant estimate; it does not independently verify a global barrier, uniform derivative, or membership inside C99 intervals, which is audited directly in Table 1 and Figure 3):

- **A priori tail and three core barrier ratios ($200$-bit Arb):** $t_0 = 0.397253409052 \pm 2.50 \times 10^{-13}$, $(1 - e^{-t_0})/t_0 = 0.825257432258 \pm 3.78 \times 10^{-13} > 0.7225$, and vortex-core $(-\Delta \Phi)/\Phi \in [0.4959, 0.5291] > 0.40$ at the three vortex-core points $d \in \{4/5, 12626/10000, 8/5\}$.
- **Supplied Bessel-Dirichlet pairs ($50$-digit `mpmath`):** all $46$ listed $(m, k)$ zeros ($M_{\mathrm{BOX}} = 18$, $M_{\mathrm{PT}} = 45$ plus next) match `code/ah_witness.h` with max absolute error $3.472 \times 10^{-15}$.
- **Sampled 2D Taubes PDE residuals and Dirichlet boundary accuracy ($200$-bit Arb):** on $64$ non-collocation interior sample points across $[0, \pi/2]^2$, max $|R_w| \le 3.95 \times 10^{-11}$ (and $\le 7.00 \times 10^{-12}$ at the threshold points) and boundary mismatch $|\bar{w}|_{\partial\Omega_L} \le 6.30 \times 10^{-16}$.
- **Uncertified secant confirmation ($30$-digit `mpmath`):** secant interpolation between the four finite-dimensional `mpmath` projections at $1.2626$ and $1.2628$ places the crossing near $d_* \approx 1.26268695$ ($2 d_* \approx 2.5253739$) with local slope $d\mu_1/dd \approx -0.23394$. These refined non-certified digits are reported solely as an independent numerical sanity check; only the certified bounds in Theorem \ref{thm:main} are claimed as proved.

Figure 3 summarizes the conformal disk geometry, the uniform $64$-box barrier floor, and the normalized position of every independent arbitrary-precision point projection inside its corresponding C99 interval.

![Conformal Cayley-disk architecture, global barrier certification, and multi-verifier concordance. Left: logarithmic contour map of the conformal potential $\widetilde{V}_d(w) = V_d(z(w)) J(w)$ inside the unit disk $\mathbb{D}$ ($R = 3$, $d = 1.2626$), with physical circles $|z| = 2, 6$, vortex boundary images $w(\pm d, 0)$, and spatial infinity $z = \infty$ compactified smoothly to $w = -1$. Center: certified global barrier floor $\min_{\mathbb{R}^2} (-\Delta + e^{u_d})\Phi / \Phi \ge 0.4097$ across all $64$ boxes, clearing the verifier gate $0.35$ by at least $+0.0597$. Right: normalized position $(\text{mpmath} - \text{mid})/\text{rad}$ of all six independent $30$-digit `mpmath` point projections inside the corresponding C99 certified intervals $[-1, +1]$ (annotated with C99 half-widths), summarizing concordance across C99 (`-O0 == -O2 == UBSan`, zero FMA/`libm`, $10/10$ negative-control rejections), $200$-bit Arb / $50$-digit `mpmath` spot checks, and $48$ audited Lean 4.36.0 theorems.](figures/fig3_conformal_barrier_audit.pdf){width=98%}

<!-- audio-description
Three-panel verification figure. Panel (a) shows the unit disk D under the Cayley conformal map R = 3 colored by log_10(V_d J), illustrating smooth decay to zero at w = -1 (spatial infinity) and the two vortex boundary images w(+d, 0) and w(-d, 0) marked in vermilion on the right boundary arc. Panel (b) plots the certified global barrier ratio (-Delta + e^{u_d}) Phi / Phi across all 64 boxes staying flat above 0.4097, well above the dashed vermilion verifier gate at 0.35. Panel (c) shows six horizontal C99 intervals normalized to [-1, +1] for mu_1 at all four rational points and c_* at both crossing bracket endpoints, with every independent 30-digit mpmath vermilion diamond centered cleanly near zero inside its interval, alongside a summary box listing C99, Arb/mpmath, and Lean 4 audits.
-->

Figure 3 confirms full quantitative agreement across the conformal disk compactification, the uniform $64$-box barrier floor, and the independent arbitrary-precision checks; Section \ref{sec.verification} details the underlying computational audits and Lean 4 formalization.

# Verification architecture, Lean 4 formalization, and trust boundary {#sec.verification}

## C99 directed-rounding hygiene, multi-build parity, and sabotage controls {#sec.c99-audit}

The standalone C99 interval certifier (`code/ah_cert.c`, `code/ah_interval.h`, `code/ah_witness.h`, following validated-numerics principles [Moo66; Tuc11]) compiles strictly under `gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin`, controlling IEEE-754 rounding via x86-64 `__asm__ volatile` MXCSR instructions (`RC = +inf`, explicitly clearing and checking `FTZ = 0` and `DAZ = 0`, with `I { n, h }` representing $[-n, h]$ and every lower-bound subtraction executed via `ilo(isub(...))`) and zero external math library (`libm`) calls. All elementary and special functions (`exp`, `log`, `sinh`, `cosh`, `asinh`, `sin`, `cos`, $E_1$, $g(t) = e^{-E_1(t)}$, $g'(t)$, $K_0$, $K_1$, $J_m$, $J_m'$) and interval Cholesky SPD factorizations are implemented from scratch in `code/ah_interval.h`.

The archived verification logs confirm three layers of computational hygiene:

1. **Binary instruction and linking audit (`results/binary_audit.txt`):** `objdump` and `ldd` verify `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=0` on both `ah_cert_O0` and `ah_cert_O2`, and `FMA=0`, `hwsqrt=0`, `x87=0` on the UndefinedBehaviorSanitizer build `ah_cert_ub` (`-O1 -fsanitize=undefined -fno-sanitize-recover=all`), with zero UBSan runtime alerts.
2. **Full 3-way byte-identical multi-build parity (`results/parity_summary.txt`):** `-O0 == -O2 == UBSan` produce $0$-byte-diff outputs across all $4$ exact rational points (`POINT 0` through `POINT 3`), the direct narrow crossing bracket (`CROSSING [12626/10000, 12628/10000]`), and all $16$ shards covering all $64/64$ rational boxes (including boundary boxes `0`, `63` and crossing box `37`), while `-O2 == UBSan` is also byte-identical across the full $10$-mutant sabotage suite.
3. **10-mutant paired sabotage suite (`results/sabotage_O2.txt`):** With zero bare `assert` statements, `ah_cert --sabotage` runs an unsabotaged positive control paired with $10$ negative-control tests covering every certification gate: Tests 1-4 are gate-wire status checks (`SIGN_LO`, `SIGN_HI`, `GAP`, `SLOPE`), while Tests 5-10 inject live perturbations that propagate through the full certification pipeline: Taubes PDE residual blowup (`RESIDUAL`), global barrier failure (`BARRIER`), Schur Cholesky target failure for $\mu_1$ (`CHOLESKY_MU1`), rank-1 deflated Cholesky failure for $\mu_2$ (`CHOLESKY_MU2`), Bessel spectrum completeness with one dropped mode (`BESSEL_COMPLETENESS`), and a real crossing-bracket witness perturbation (flipped trial eigenvector on $[12626/10000, 12628/10000]$) paired with a rational cover gap (`DIPOLE+COVER_GAP`). All $10/10$ pairs pass with exact expected rejection codes.

Together, these three audit layers confirm that every certified numerical inequality reported in Tables 1 through 3 reproduces bit-identically across the tested GCC build configurations (`-O0`, `-O2`, and `-O1 -fsanitize=undefined`), triggers zero UndefinedBehaviorSanitizer alerts on the executed certification paths, and fails with the expected status code under perturbations at every gate.

## Lean 4.36.0 structural formalization and explicit trust boundary {#sec.lean-audit}

The standalone zero-dependency Lean 4.36.0 project (`lean/`, `results/lean_verification.txt`) compiles cleanly (`lake build`, $12$ jobs, zero `sorry`, zero `native_decide`), passes independent kernel checking (`lake env leanchecker` exit $0$ on all $5$ modules), and passes `#print axioms` (`lean/AxiomsCheck.lean`) across all $48/48$ public theorem declarations ($24$ `OrderedRing` foundation helpers plus $24$ domain and structural assembly theorems) using standard Lean kernel axioms only (`propext`, `Classical.choice`, `Quot.sound`, with $41/48$ theorems depending on zero axioms and $7/48$ depending only on standard kernel axioms):

```text
AbelianHiggsWall.OrderedRing (24 foundation theorems):
  add_zero, neg_add, mul_one, right_distrib, mul_zero, zero_mul,
  mul_neg, neg_mul, neg_neg, neg_add_eq, sub_self,
  add_le_add_right, add_lt_add_right, add_le_add, add_nonneg,
  add_pos, add_pos_of_nonneg_of_pos, lt_trans, sub_nonneg_of_le,
  le_of_sub_nonneg, neg_nonneg_of_nonpos, sq_nonneg,
  ofNat_pos, ofNat_nonneg

AbelianHiggsWall.TaubesBarriers (4 domain theorems):
  taubes_subsolution_margin_identity, taubes_subsolution_margin_pos,
  poly_barrier_laplacian_bound, affine_min_endpoints

AbelianHiggsWall.CayleyConformal (4 domain theorems):
  cayley_radial_identity, cayley_inverse_jacobian_identity,
  ladyzhenskaya_conformal_weight_bound, cayley_reflection_symmetry

AbelianHiggsWall.SchurSpectral (6 domain theorems):
  schur_completion_of_square, schur_complement_positivity,
  rank1_deflation_vanishes_on_orth, weyl_enclosure,
  spectral_gap_implies_simple, davis_kahan_negative_slope

AbelianHiggsWall.ThresholdCrossing (9 domain theorems):
  threshold_bracket_in_window, rational_cover_32_contiguous,
  rational_cover_64_contiguous, piecewise_strictly_decreasing,
  unique_crossing_of_strictly_decreasing,
  crossing_localization_and_sign, reflection_pair_cancels,
  vertical_dipole_quadrant_sum, vertical_dipole_pos

AbelianHiggsWall (1 master theorem):
  main_two_vortex_spectral_wall_structure
```

To keep the trust boundary completely transparent: Lean 4 formalizes the self-contained ordered-ring polynomial identities, Cayley conformal coordinate/weight/symmetry identities, cleared-denominator Schur-complement and rank-1 deflation inequalities, rational cover contiguity, piecewise monotonicity, unique crossing, and dipole symmetry/positivity theorems listed above (without encoding PDE spaces, Bessel functions, or C99 intervals inside Lean); the standalone zero-`libm` C99 directed-rounding certifier proves all finite-domain Taubes residual, barrier, Bessel completeness, exact dyadic quadrature, Schur Cholesky, Davis-Kahan slope, and narrow-bracket dipole bounds (supplemented by independent $200$-bit Arb and $50$-digit `mpmath` spot checks); and the unbounded continuum bridges (elliptic maximum principles, conformal polar-decomposition unitary equivalence, Birman-Schwinger monotone limit, Ladyzhenskaya $L^4$ inequality, Kato-Hellmann-Feynman differentiation, $H^2$ disk regularity and Newtonian multipole expansion, and the unit-frequency Class A supersymmetric lift) are proved analytically in Sections \ref{sec.taubes} through \ref{sec.dipole} and inventoried individually in `PROVENANCE.md`.

# Scope and consequences {#sec.concluding}

Theorem \ref{thm:main} establishes a rigorous static spectral foundation for the separated two-vortex planar Abelian-Higgs spectral wall in the even-$x$, odd-$y$ Class A scalar partner sector across the half-separation window $d \in [4/5, 8/5] = [0.8, 1.6]$: the top Birman-Schwinger eigenvalue $\mu_1(d)$ is simple, separated uniformly from $\mu_2(d) \le 0.316581$ by a spectral gap $\ge 0.634844$, strictly decreasing with slope $d\mu_1/dd \le -0.078892 < 0$, and crosses $1$ uniquely at $d_* \in (1.2626, 1.2628)$ ($2d_* \in (2.5252, 2.5256)$), where direct narrow-bracket interval certification proves that the threshold solution carries a strictly nonzero upper half-plane vertical dipole moment $c(d_*) > 5.60 > 0$ ($P_y(d_*) = 2 c(d_*) > 11.20 > 0$), generating a logarithmically non-$L^2$ $y/r^2$ threshold resonance tail whose modulus tail persists under the unit-frequency Class A supersymmetric lift.

The exact scope boundaries of Theorem \ref{thm:main} are as follows. First, uniqueness, monotonicity, and simplicity are proved specifically in the even-$x$, odd-$y$ Class A scalar partner sector on the window $d \in [4/5, 8/5]$; global uniqueness over all $d \in (0, \infty)$ and spectral simplicity across other parity blocks or gauge-fixed coupled blocks (including the centered Class B $1/r$ threshold solution at $d = 0$ [AGMG16]) lie outside the scope of this theorem. Second, the certified slope bound $d\mu_1/dd \le -0.078892 < 0$ applies to the zero-energy Birman-Schwinger eigenvalue $\mu_1(d)$, not to the discrete squared frequency $\omega^2(d)$; establishing a small-energy logarithmic binding law near $d_*$ (analogous to [CDG24]) or certifying a dynamical trapping radius in time-dependent vortex scattering (as studied numerically in [AMRW24]) lies outside the scope of this static theorem. Third, the refined secant estimate $d_* \approx 1.26268695$ from `verify_arb.py` is an uncertified numerical confirmation; only the certified bounds stated in Theorem \ref{thm:main} are claimed as proved.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/abelian-higgs-two-vortex-spectral-wall (DOI: 10.5281/zenodo.25703960). The top-level `Makefile` provides the replay commands:

```text
make build audit    # build -O0/-O2/UBSan; check 0 FMA/hwsqrt/libm
make sabotage       # run paired 10/10 negative-control suite
make points         # certify 4 rational points + crossing dipole
make crossing       # certify narrow crossing dipole bracket
make boxes-parallel # certify all 64 rational boxes (16 shards)
make parity-spot    # 3-way parity: 4 pts, crossing, boxes 0,37,63
make parity-full    # 3-way parity across all 64 boxes
make verify-arb     # run 200-bit Arb + 50-digit mpmath checks
make verify-lean    # run Lean 4.36.0 build, leanchecker, 48 axioms
make figures        # regenerate Okabe-Ito PDF and PNG figures
make check-sums     # verify SHA-256 digests in results/SHA256SUMS
```

The C99 certifier requires only GCC on x86-64 Linux with zero external math libraries; the independent arbitrary-precision check uses Python 3 with `python-flint` and `mpmath`; the figure script uses Python 3 with `numpy`, `scipy`, and `matplotlib`; and the Lean 4 verification uses Lean v4.36.0 via `elan`.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AGMG15]** A. Alonso-Izquierdo, W. García Fuertes, J. Mateos Guilarte, *A note on BPS vortex bound states*, arXiv:1509.06632 (2015).
- **[AGMG16]** A. Alonso-Izquierdo, W. García Fuertes, J. Mateos Guilarte, *Dissecting zero modes and bound states on BPS vortices in Ginzburg-Landau superconductors*, J. High Energy Phys. **2016** (2016), no. 5, 074, doi:10.1007/JHEP05(2016)074, arXiv:1602.09084.
- **[AGMM24]** A. Alonso-Izquierdo, W. García Fuertes, N. S. Manton, J. Mateos Guilarte, *Spectral flow of vortex shape modes over the BPS 2-vortex moduli space*, J. High Energy Phys. **2024** (2024), no. 1, 020, doi:10.1007/JHEP01(2024)020, arXiv:2310.17486.
- **[AM24]** A. Alonso-Izquierdo, D. Miguélez-Caballero, *Dissecting normal modes of vibration on vortices in Ginzburg-Landau superconductors*, arXiv:2410.08705 (2024).
- **[AMMW24]** A. Alonso-Izquierdo, N. S. Manton, J. Mateos Guilarte, A. Wereszczynski, *Collective coordinate models for 2-vortex shape mode dynamics*, arXiv:2405.20249 (2024).
- **[AMRW24]** A. Alonso-Izquierdo, J. Mateos Guilarte, M. Rees, A. Wereszczynski, *Spectral wall in collisions of excited Abelian Higgs vortices*, Phys. Rev. D **110** (2024), no. 6, 065004, doi:10.1103/PhysRevD.110.065004.
- **[AORW19]** C. Adam, K. Oles, T. Romanczukiewicz, A. Wereszczynski, *Spectral walls in soliton collisions*, Phys. Rev. Lett. **122** (2019), no. 24, 241601, doi:10.1103/PhysRevLett.122.241601, arXiv:1903.12100.
- **[Bir61]** M. Sh. Birman, *On the spectrum of singular boundary-value problems*, Mat. Sb. (N.S.) **55(97)** (1961), no. 2, 125-174 (Russian; English transl. Amer. Math. Soc. Transl. (2) **53** (1966), 23-80).
- **[CDG24]** T. J. Christiansen, K. Datchev, C. Griffin, *Persistence and disappearance of negative eigenvalues in dimension two*, arXiv:2401.04622 (2024).
- **[DK70]** C. Davis, W. M. Kahan, *The rotation of eigenvectors by a perturbation. III*, SIAM J. Numer. Anal. **7** (1970), no. 1, 1-46, doi:10.1137/0707001.
- **[GH95]** M. Goodband, M. Hindmarsh, *Bound states and instabilities of vortices*, arXiv:hep-ph/9503457 (1995).
- **[GHS26]** N. Gavrea, D. Harland, M. Speight, *Shape modes of $\mathbb{C}P^1$ vortices*, arXiv:2603.21343 (2026).
- **[JT80]** A. Jaffe, C. H. Taubes, *Vortices and Monopoles: Structure of Static Gauge Theories*, Progress in Physics **2**, Birkhäuser, Boston, 1980.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, 2nd ed., Classics in Mathematics, Springer, Berlin, 1995.
- **[LO26]** Y. Li, G. Orriols, *Abelian Higgs vortices near a minimal surface with multiplicity*, arXiv:2612.13682 (2026).
- **[LPPSS26]** J. Lührmann, J. M. Palacios, F. Pusateri, W. Schlag, S. Shahshahani, *Asymptotic stability of the degree-one vortex in the abelian Yang-Mills-Higgs model: Spectral theory and numerics*, arXiv:2608.10608 (2026).
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[RS78]** M. Reed, B. Simon, *Methods of Modern Mathematical Physics. IV: Analysis of Operators*, Academic Press, New York, 1978.
- **[Sch61]** J. Schwinger, *On the bound states of a given potential*, Proc. Natl. Acad. Sci. USA **47** (1961), no. 1, 122-129.
- **[Tau80]** C. H. Taubes, *Arbitrary $N$-vortex solutions to the first order Ginzburg-Landau equations*, Comm. Math. Phys. **72** (1980), no. 3, 277-292, doi:10.1007/BF01197552.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
