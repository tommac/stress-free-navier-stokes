# Stress-free constitutive jet rigidity, automatic parity restoration in three dimensions, and planar odd-viscosity pressure absorption

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25179345.svg)](https://doi.org/10.5281/zenodo.25179345)

## Abstract

Classical derivations of the incompressible Navier–Stokes equations postulate the convective derivative $\partial_t u+(u\cdot\nabla)u$, the divergence of a symmetric Cauchy stress tensor $\nabla\cdot\sigma$, full orthogonal parity $O(d)$, and linear viscous stress. We classify local second-order hydrodynamic force operators $F(x,t,u,\nabla u,\nabla^2 u)$ and smooth constraint reactions $r$ on solenoidal fields $\nabla\cdot u=0$ in $\mathbb{R}^d$ ($d\in\{2,3\}$) without those four assumptions. Virtual-work orthogonality of $r$ against compactly supported solenoidal test fields uniquely characterizes $r=-\nabla p$. Imposing space-time homogeneity, proper $SO(d)$ equivariance (without reflections), Galilean boost covariance, forward scale covariance $(x,t)\mapsto(\lambda^{-1}x,\lambda^{-\beta}t)$ for some unspecified $\beta>0$ together with first-order quiescent differentiability and quadratic remainder $O(\|\nabla u\|^2+\|\nabla^2 u\|^2)$, and kinetic energy passivity (axioms proved equivalent to covariance of $C^0$-forced smooth solenoidal evolutions), we obtain a clean separation between force-operator classification and bulk velocity dynamics. At the force level, $d=3$ automatically restores $O(3)$ parity and forces $F=-\rho(u\cdot\nabla)u+\mu\nabla^2 u$ ($\mu\ge 0$, with $\beta=2$ when $\mu>0$), whereas $d=2$ admits the Navier–Stokes–Avron family $-\rho(u\cdot\nabla)u+\mu\nabla^2 u+\eta_{\mathrm{odd}}J\nabla^2 u$. However, since $J\nabla^2 u=-\nabla\omega$ ($\omega=\partial_1 u_2-\partial_2 u_1$) on solenoidal planar fields, $-\nabla p+\eta_{\mathrm{odd}}J\nabla^2 u=-\nabla(p+\eta_{\mathrm{odd}}\omega)$, so in both $d=2$ and $d=3$ the whole-space velocity PDE modulo scalar pressure reduces to standard parity-invariant Navier–Stokes. Seven three-dimensional examples isolate each hypothesis and show that no fixed quiescent remainder exponent $q<2$ suffices uniformly across $\beta>0$.

## What was done

- Constitutive jet rigidity, 3D parity restoration, and 2D pressure absorption (Theorem 1 & Lemma 3): formulates (NS2)-(NS4) directly on constrained solenoidal 2-jets (proved equivalent via Lemma 3 to covariance of C^0-forced smooth velocity evolutions), proves r = -grad p from virtual-work orthogonality (NS1), and proves that proper SO(d) equivariance, Galilean boost covariance, forward scaling beta > 0 with quiescent quadratic remainder O(||A||^2 + ||H||^2), and kinetic energy passivity force F = -rho (u . grad) u + mu nabla^2 u in d = 3 (restoring O(3) parity automatically) and F = -rho (u . grad) u + mu nabla^2 u + eta_odd J nabla^2 u in d = 2, while J nabla^2 u = -grad omega absorbs eta_odd into the scalar pressure p + eta_odd omega in the whole-space planar velocity PDE.
- Explicit 2-jet realization and auditable Lie-algebra / test-jet classifications (Lemma 2 & Section 4): realizes every solenoidal 2-jet in V_c(R^d) via Poincare vector potentials (d = 3) and streamfunctions (d = 2), gives the explicit 4x4 so(2) matrix M_J on J_2(2) solving (M_J^T)^2 k_1 = -k_1 on paper, and verifies full 24- and 45-parameter so(3) equivariance ranks alongside two rotated polynomial test jets.
- Seven 3D hypothesis-isolation and quiescent-remainder sharpness examples (Theorem 2): separates non-gradient reaction forces (dropping NS1), time-inhomogeneous viscosity mu t^2 nabla^2 u with (alpha, beta) = (-1/3, 2/3) (dropping time homogeneity in NS2), anisotropic diffusion (dropping SO(3) in NS2), cubic Forchheimer drag (dropping NS3), cubic 4-Laplacian fluids with (alpha, beta) = (-3, -2) (dropping beta > 0), shear-thickening (2 + theta)-Laplacian fluids exhibiting exact t^(1 + theta) ray scaling on an explicit nonzero-strain shear jet with beta = 2/(1 - theta) > 2 (showing no fixed remainder order q < 2 suffices uniformly across beta > 0), and chiral Beltrami-Euler curl flows (dropping NS5).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic pressure homotopy recovery across all 34 degree <= 4 polynomial potentials, all 26 3D and 9 2D solenoidal 2-jet basis realizations, full 24- and 45-parameter so(3) and 8-parameter so(2) RREF rank classifications over Q plus Q(sqrt(2)) test jets, exact rational ball helicity integrals (+-524288 pi / 15015), and symbolic Q[p] p-Laplacian scaling and shear-jet homogeneity. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026stressfreens,
  author = {Maciejewski, Tom},
  title  = {Stress-free constitutive jet rigidity, automatic parity restoration in three dimensions, and planar odd-viscosity pressure absorption},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25179345},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
