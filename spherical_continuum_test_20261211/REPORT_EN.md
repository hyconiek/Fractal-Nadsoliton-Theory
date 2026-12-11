# Spherical FIN continuation: continuum kernel test

Date: 2026-12-11

## Scope and guardrails

This is an exploratory noncyclic extension on the unit two-sphere S^2. It does not replace the authoritative finite Z/12Z strict core and does not claim that the physical nadsoliton is spherical.

The strict working kernel is retained:
K_strict(d) = cos(0.18575 d + 0.1625) / (1 + d^1.8).

To define a rotationally invariant continuum kernel, this test explicitly chooses d = 6 theta/pi, with theta in [0, pi]. Antipodal separation therefore maps to finite-core distance 6. This is a modelling convention, not a derived FIN theorem.

## Method

For a zonal kernel K(theta), the Funk-Hecke formula diagonalizes the integral operator on spherical harmonics:
(Tf)(x) = integral_{S^2} K(arccos(x dot y)) f(y) dOmega_y,
mu_l = 2 pi integral_{-1}^{1} K(arccos t) P_l(t) dt.

For A = mu_0 I - T, the eigenvalues are lambda_l = mu_0 - mu_l, with multiplicity 2l+1. The included standard-library Python script evaluates the integral by Gauss-Legendre quadrature.

## Numerical result

2048-point quadrature:

| l | Multiplicity | mu_l | lambda_l | Sphere Laplacian l(l+1) |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1.95424712 | 0 | 0 |
| 1 | 3 | 1.00042908 | 0.95381804 | 2 |
| 2 | 5 | 0.43913155 | 1.51511557 | 6 |
| 3 | 7 | 0.22824128 | 1.72600584 | 12 |
| 4 | 9 | 0.11974714 | 1.83449998 | 20 |
| 5 | 11 | 0.06832141 | 1.88592571 | 30 |
| 6 | 13 | 0.03862906 | 1.91561807 | 42 |
| 7 | 15 | 0.02349350 | 1.93075362 | 56 |

Quadrature convergence:

| Nodes | lambda_1 | lambda_2 | lambda_3 |
|---:|---:|---:|---:|
| 128 | 0.953818083412 | 1.515115570250 | 1.726005890761 |
| 256 | 0.953818042710 | 1.515115570222 | 1.726005849990 |
| 512 | 0.953818037592 | 1.515115570221 | 1.726005844870 |
| 1024 | 0.953818036950 | 1.515115570221 | 1.726005844228 |
| 2048 | 0.953818036870 | 1.515115570222 | 1.726005844149 |

## Interpretation

1. Rotational invariance gives spherical-harmonic eigenspaces with multiplicities 1, 3, 5, 7, ... . This follows from the chosen zonal kernel on S^2; it is not evidence that FIN's ontology selects S^2.
2. The operator is bounded and nonlocal. Its eigenvalues approach mu_0 in the displayed range, rather than growing as l(l+1). It is not the Laplace-Beltrami operator and is not spectrally proportional to it.
3. This continuum integral operator is different from the cotangent finite-element Laplacian on an icosphere.
4. The angular map d=6 theta/pi is unproved. Other maps or a derived geodesic metric could change the spectrum. No physical radius, radial dynamics, or full 3D ball has been derived.

## Correction to the preceding exploratory message

The previously quoted 12-vertex spherical graph spectrum beginning with 3.09208012 and 4.13690955 was not supported by a reproducible construction and must not be used.

The cotangent FEM check for the regular icosahedron, using a lumped vertex-area mass matrix, gives first positive levels 2 (multiplicity 3) and 4.34164079 (multiplicity 5). Under icosphere refinement:

| Subdivision | Vertices | Faces | Polyhedral area | First positive levels |
|---:|---:|---:|---:|---|
| 0 | 12 | 20 | 9.57454138 | 2.000000 (3x), 4.341641 (5x) |
| 1 | 42 | 80 | 11.66593139 | 1.999209 (3x), 5.479913 (5x) |
| 2 | 162 | 320 | 12.32984860 | 1.999908 (3x), 5.864496 (5x) |
| 3 | 642 | 1280 | 12.50649273 | 1.999992 (3x), 5.965858 (5x) |

The sphere area limit is 4 pi = 12.56637061. The FEM table was computed numerically; the included script reproduces the continuum kernel quadrature, not the FEM table.

## Verdict and next falsifiable test

The experiment supports a mathematically coherent spherical extension of the strict kernel as a rotationally invariant nonlocal operator. It does not show that the kernel selects a sphere, that the nadsoliton is a solid ball, or that the extension preserves finite-core phase/stability claims.

The next test must compare separately: (i) the original finite cyclic Dirichlet generator, (ii) the icosphere cotangent FEM Laplace-Beltrami sequence, and (iii) the continuum zonal strict-kernel operator. A valid bridge requires a derived distance map and a convergence/intertwining statement identifying the continuum limit. Until then, the spherical model is an exploratory extension, not a replacement for the strict FIN core.
