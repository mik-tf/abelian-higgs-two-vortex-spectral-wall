# Certified Transverse Spectral Wall Threshold and Dipole Resonance for Two Planar Abelian-Higgs Vortices

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-28. (DOI: [10.5281/zenodo.25703960](https://doi.org/10.5281/zenodo.25703960))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25703960.svg)](https://doi.org/10.5281/zenodo.25703960)

We prove that for the critical-coupling planar two-vortex Taubes family on the half-separation window `d in [4/5, 8/5] = [0.8, 1.6]` (full vortex separation `2d in [1.6, 3.2]`), the zero-energy Birman-Schwinger operator `K_d` of the Class A scalar partner operator `H_d = -Delta + |phi_d|^2` restricted to the even-`x`, odd-`y` symmetry sector `L^2_{eo}(R^2)` has a simple top eigenvalue `mu_1(d)` uniformly separated from `mu_2(d) <= 0.316581 < 1` by spectral gap `>= 0.634844 > 0.60`, strictly decreasing with uniform slope `d(mu_1)/dd <= -0.078892 < -0.07 < 0`, and crossing `1` uniquely at `d_* in (12626/10000, 12628/10000) = (1.2626, 1.2628)` (full separation `2 d_* in (2.5252, 2.5256)`). At `d_*`, symmetry annihilates the monopole and horizontal dipole moments while direct interval certification over `[12626/10000, 12628/10000]` certifies the upper half-plane vertical dipole moment `c(d) in [5.603621, 5.698907] > 5.60 > 0` (full-plane dipole moment `P_y(d_*) = 2 c(d_*) > 11.20 > 0`), yielding a logarithmically non-`L^2` `y / r^2` threshold resonance tail whose modulus tail persists under the unit-frequency Class A supersymmetric lift.

## Main results

- **Strict uniform subthreshold separation across `[4/5, 8/5]`.** Certified across all `64` contiguous exact rational boxes `[(64+j)/80, (65+j)/80]`: `mu_2(d) <= 0.316581` (`0x1.442dca9e0e308p-2`) `< 1` and spectral gap `mu_1(d) - mu_2(d) >= 0.634844` (`0x1.450a526c4f8e4p-1`) `> 0.60`.
- **Uniform strict monotonicity and transversality.** Certified Hellmann-Feynman plus Davis-Kahan slope bound `d(mu_1)/dd <= -0.078892` (`-0x1.4324ee0ccb2a4p-4`) `< -0.07 < 0` across all `64` boxes covering `[4/5, 8/5]`.
- **Unique localized threshold crossing and exact mode count.** Exact rational point certificates `mu_1(4/5) in [1.098584923, 1.100437777] > 1`, `mu_1(8/5) in [0.920010115, 0.922205457] < 1`, `mu_1(12626/10000) in [1.000002138, 1.000039143] > 1`, and `mu_1(12628/10000) in [0.999955349, 0.999992355] < 1` localize the unique crossing to `d_* in (1.2626, 1.2628)` (`2 d_* in (2.5252, 2.5256)`), certifying exactly `1` subthreshold bound state on `[4/5, d_*)` and `0` on `[d_*, 8/5]` in this sector.
- **Nonzero `y / r^2` dipole threshold resonance and Class A lift.** Direct interval certification over the entire narrow crossing bracket `[12626/10000, 12628/10000]` certifies `c(d) in [5.603621, 5.698907] > 5.60 > 0` uniformly (with endpoint certificates `c(12626/10000) in [5.639301, 5.663445]` and `c(12628/10000) in [5.639082, 5.663227]`), proving `P_y(d_*) = 2 c(d_*) > 11.20 > 0` and a genuine finite-energy non-`L^2` `y / r^2` threshold resonance tail preserved in modulus under the unit-frequency Class A supersymmetric lift.

Global uniqueness over all `d in (0, infinity)`, other parity or gauge-fixed coupled blocks (including centered Class B `1/r` threshold solutions at `d = 0`), small-energy logarithmic binding laws for `omega^2(d)`, and dynamical trapping radii in time-dependent scattering lie outside the scope of this static theorem.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `abelian-higgs-two-vortex-spectral-wall.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | a plain-language introduction for non-specialists |
| `code/` | standalone zero-`libm` strict-C99 MXCSR interval certifier (`ah_cert.c`, `ah_interval.h`, `ah_witness.h`), witness generator, and independent 200-bit Arb / 50-digit `mpmath` spot checks (`verify_arb.py`) |
| `lean/` | standalone Lean 4.36.0 structural formalization (`TaubesBarriers`, `CayleyConformal`, `SchurSpectral`, `ThresholdCrossing`, `AbelianHiggsWall`, `AxiomsCheck` covering all 48 public theorems) |
| `figures/` | three Okabe-Ito publication figures (PDF and PNG) and `make_figures.py` |
| `results/` | archived `%a` certificates (`points_O2.txt`, `boxes_64_O2.txt`), binary/parity/sabotage audits, Arb/mpmath and Lean verification logs, and `SHA256SUMS` |
| `PROVENANCE.md` | commit log, authorship, and unformalized-prose lemma inventory |

## Verification

```text
make build audit    # build -O0/-O2/UBSan C99 certifiers and verify 0 FMA/hwsqrt/x87/libm
make sabotage       # run paired 10/10 negative-control rejection suite
make points         # certify all 4 exact rational points + narrow crossing dipole bracket
make crossing       # certify narrow crossing dipole bracket [12626/10000, 12628/10000]
make boxes-parallel # certify all 64 contiguous rational boxes on [4/5, 8/5] (16 shards)
make parity-spot    # verify -O0 == -O2 == UBSan on all 4 points, crossing, and boxes 0, 37, 63
make parity-full    # verify -O0 == -O2 == UBSan across all 64 boxes (16 shards)
make verify-arb     # run independent 200-bit Arb + 50-digit mpmath spot checks
make verify-lean    # run Lean 4.36.0 lake build, leanchecker, and 48/48 #print axioms
make figures        # regenerate Okabe-Ito PDF and PNG figures
make check-sums     # verify SHA-256 checksums in results/SHA256SUMS
```

## Cite as

Michaël Perreault, *Certified Transverse Spectral Wall Threshold and Dipole Resonance for Two Planar Abelian-Higgs Vortices*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The manuscripts, archived certificates, and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The C99 code, Python scripts, and Lean 4 formalization are licensed under the MIT License (`LICENSE`).
