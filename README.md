# Stress-free hydrodynamic rigidity and automatic parity restoration: a $C^2$ PDE characterization of the three-dimensional Navier–Stokes equations

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24908943.svg)](https://doi.org/10.5281/zenodo.24908943)

## Abstract

Classical derivations of the incompressible Navier–Stokes equations assume a priori the convective derivative $\partial_t u+(u\cdot\nabla)u$, the divergence of a Cauchy stress tensor $\nabla\cdot\sigma$, mirror symmetry $O(d)$, and linear viscous stress. We prove a stress-free PDE rigidity theorem on $\mathbb{R}^d$ ($d\in\{2,3\}$) dispensing with all four assumptions. Consider a local second-order force operator $F(x,t,u,\nabla u,\nabla^2 u)$ coupled to a constraint reaction force $r$ on divergence-free fields $\nabla\cdot u=0$. Assuming only (i) virtual-work orthogonality of $r$ against compactly supported divergence-free virtual displacements, (ii) space-time homogeneity and proper $SO(d)$ rotational covariance (without reflections), (iii) Galilean boost covariance, (iv) $C^2$ regularity of $F$ at the quiescent zero-jet together with covariance under some unspecified forward dilation $(x,t)\mapsto(\lambda^{-1}x,\lambda^{-\beta}t)$ ($\beta>0$), and (v) kinetic energy passivity, we establish a sharp dimensional dichotomy: in $d=3$, mirror parity is automatically restored, $r=-\nabla p$, and $F=-\rho(u\cdot\nabla)u+\mu\nabla^2 u$ ($\mu\ge 0$, with $\beta=2$ forced when $\mu>0$); in $d=2$, parity is not restored, yielding the Navier–Stokes–Avron odd-viscosity family $-\rho(u\cdot\nabla)u+\mu\nabla^2 u+\eta_{\mathrm{odd}}J\nabla^2 u$. Six counterexamples—including cubic and $(2+\theta)$-power-law Ladyzhenskaya fluids—show that every axiom and the $2$-jet differentiability threshold are sharp.

## What was done

- Stress-free hydrodynamic PDE rigidity and 3D parity restoration (Theorem 1): without assuming a Cauchy stress tensor, convective derivative, pressure gradient, parabolic exponent beta = 2, or mirror reflection symmetry O(d), virtual-work orthogonality, proper SO(d) covariance, Galilean boost covariance, quiescent C^2 regularity with forward scaling beta > 0, and kinetic energy passivity uniquely force r = -grad p and F = -rho (u . grad) u + mu nabla^2 u in d = 3 (automatically restoring O(3) parity and forcing beta = 2 when mu > 0), while in d = 2 they yield the Navier-Stokes-Avron odd-viscosity family -rho (u . grad) u + mu nabla^2 u + eta_odd J nabla^2 u.
- Elementary 2-jet realization and representation-free classification: constructs compactly supported divergence-free vector fields realizing arbitrary 2-jets at a point via Poincare vector potentials in d = 3 and streamfunctions in d = 2, and classifies SO(3)-equivariant 2-jet operators via two explicit polynomial test jets.
- Sharpness of every axiom and of the 2-jet differentiability threshold (Theorem 2): constructs six explicit non-Navier-Stokes PDEs in d = 3, including cubic Ladyzhenskaya 4-Laplacian fluids with backward scaling (alpha, beta) = (-3, -2) and shear-thickening Ladyzhenskaya (2 + theta)-Laplacian fluids differentiable of order 1 + theta -> 2^- at quiescence with forward scaling beta = 2/(1 - theta) > 2.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (8 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking the virtual-work pressure homotopy integral, all 26 3D and 9 2D divergence-free 2-jet basis realizations, SO(3) parity restoration and SO(2) Avron odd viscosity over Q(sqrt(2)), the helicity witness, and Ladyzhenskaya p-Laplacian scaling exponents. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026stressfreens,
  author = {Maciejewski, Tom},
  title  = {Stress-free hydrodynamic rigidity and automatic parity restoration: a $C^2$ {PDE} characterization of the three-dimensional {Navier}–Stokes equations},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24908943},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
