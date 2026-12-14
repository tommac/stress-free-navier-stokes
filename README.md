# Stress-free constitutive jet rigidity, automatic parity restoration in three dimensions, and planar odd-viscosity pressure absorption

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25204736.svg)](https://doi.org/10.5281/zenodo.25204736)

## Abstract

Modern continuum-mechanical derivations of the incompressible Navier–Stokes equations typically combine the material derivative $\partial_t u+(u\cdot\nabla)u$, Cauchy's stress divergence $\nabla\cdot\sigma$, full orthogonal parity $O(d)$, and linear strain-rate viscosity. Writing $Du$ and $D^2 u$ for the spatial velocity gradient and rank-$3$ Hessian and $\Delta u=\operatorname{tr}_{23}(D^2 u)$ for the vector Laplacian, we classify continuous local force maps $F(x,t,u,Du,D^2 u)$ and smooth constraint reactions $r$ on solenoidal fields $\nabla\cdot u=0$ in $\mathbb{R}^d$ ($d\in\{2,3\}$) without those four postulates. Virtual-work orthogonality \textbf{(NS1)} against compactly supported solenoidal fields characterizes $r=-\nabla p$. For continuous $F$, covariance of $C^0$-forced smooth solenoidal triples $(u,r,f)$ under translations, proper $SO(d)$ rotations (without reflections), Galilean boosts, and forward dilations $(x,t)\mapsto(\lambda^{-1}x,\lambda^{-\beta}t)$ ($\beta>0$ unspecified) is equivalent to the symmetry identities \textbf{(NS2)}, \textbf{(NS3)}, and \textbf{(NS4a)}. Adding a first-order quiescent quadratic remainder $O(\|Du\|^2+\|D^2 u\|^2)$ \textbf{(NS4b)} and kinetic energy passivity \textbf{(NS5)} separates force classification from velocity dynamics: in $d=3$, $O(3)$ parity is restored automatically and $F=-\rho(u\cdot\nabla)u+\mu\Delta u$ ($\mu\ge 0$, with $\beta=2$ if $\mu>0$); in $d=2$, $F=-\rho(u\cdot\nabla)u+\mu\Delta u+\eta_{\mathrm{odd}}J\Delta u$, while $J\Delta u=-\nabla\omega$ ($\omega=\partial_1 u_2-\partial_2 u_1$) yields $-\nabla p+\eta_{\mathrm{odd}}J\Delta u=-\nabla(p+\eta_{\mathrm{odd}}\omega)$ and reduces the whole-space velocity PDE modulo scalar pressure to parity-invariant Navier–Stokes in both dimensions. Seven three-dimensional examples isolate specific symmetry, time-homogeneity, scaling-sign, remainder-order ($q\in(0,2)$), and passivity hypotheses.

## What was done

- Constitutive jet rigidity, 3D parity restoration, and 2D pressure absorption (Theorem 1, Lemma 2, & Proposition 1): proves that for continuous constitutive laws on constrained solenoidal spatial 2-jets (u, Du, D^2 u), covariance of C^0-forced smooth solenoidal triples (u, r, f) under translations, proper SO(d) rotations, Galilean boosts, and (alpha, beta)-dilations is equivalent to the constitutive symmetry identities (NS2), (NS3), and (NS4a) (excluding the quiescent quadratic remainder (NS4b) and passivity (NS5)); proves r = -grad p from virtual-work orthogonality (NS1); and proves that adding (NS4b) and (NS5) forces F = -rho (u . grad) u + mu Delta u in d = 3 (restoring O(3) parity automatically) and F = -rho (u . grad) u + mu Delta u + eta_odd J Delta u in d = 2, where J Delta u = -grad omega merges eta_odd into effective pressure p + eta_odd omega in the whole-space planar velocity PDE.
- Explicit 2-jet realization and unreduced Lie-algebra / test-jet classifications (Lemma 1 & Section 4): realizes every solenoidal spatial 2-jet in V_c(R^d) via Poincare vector potentials (d = 3) and streamfunctions (d = 2), gives the explicit 4x4 so(2) generator M_J on J_2(2) solving (M_J^T)^2 k_1 = -k_1 alongside the unreduced 8-parameter planar intertwiner system, and verifies full 24- and 45-parameter so(3) equivariance ranks plus rotated polynomial test jets.
- Targeted 3D hypothesis-isolation and uniform quiescent-remainder sharpness examples (Definition 1 & Theorem 2): isolates seven specific hypotheses via non-gradient reactions with a smooth C_c^infty swirl witness (dropping NS1), time-modulated viscosity mu t^2 Delta u under explicitly defined time-dependent axioms (NS3_t)-(NS5_t) with (alpha, beta) = (-1/3, 2/3) (dropping time homogeneity), anisotropic diffusion (dropping SO(3)), cubic Forchheimer drag (dropping NS3), cubic 4-Laplacian fluids with (alpha, beta) = (-3, -2) (dropping beta > 0), shear-thickening (2 + theta)-Laplacian fluids proving no fixed local remainder order q in (0, 2) suffices uniformly across beta > 0, and chiral Beltrami-Euler curl flows (dropping NS5).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (14 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic pressure homotopy recovery across all 34 degree <= 4 polynomial potentials, all 26 3D and 9 2D solenoidal 2-jet basis realizations, unreduced 24- and 45-parameter so(3) and 8-parameter (plus reduced 4x4) so(2) RREF rank classifications over Q plus Q(sqrt(2)) test jets, finite-regularity C^3 polynomial virtual-work and ball helicity integrals (+-524288 pi / 15015), symbolic Q[p] p-Laplacian scaling, and nonzero-strain shear-jet divergence evaluation at even exponents. |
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
  doi    = {10.5281/zenodo.25204736},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
