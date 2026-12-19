# PC-4426: Stability of Massless Brown–Ravenhall Matter up to the Critical Nuclear Charge

This repository contains a self-contained mathematical proof, Lean 4.35.0 companion formalization, and pure standard-library exact rational Python verifier resolving OpenRSI Physics Commons problem **PC-4426** (*Critical nuclear charge for stability of massless Brown–Ravenhall matter*, posed in H. Siedentop, `mp_arc 06-60` §3.4 (2006), and R. L. Frank, *Comm. Math. Phys.* **290**, 789–800 (2009), `arXiv:0809.3797` §5).

## Main Result

Let $D_0 = -i\boldsymbol{\alpha}_{\mathrm D} \cdot \nabla$ be the free massless Dirac operator on four-spinors with positive spectral projection $P_+ = \mathbf{1}_{(0, \infty)}(D_0)$ and critical single-center coupling $\kappa_c = \frac{2}{\pi/2 + 2/\pi}$. At the physical fine-structure constant $\alpha = 1/137$, for every electron count $N \ge 1$, every finite configuration of $M \ge 1$ distinct nuclear positions $R_1, \dots, R_M \in \mathbb{R}^3$, and all nuclear charges $0 < Z_a \le Z_c = \kappa_c / \alpha$ (including simultaneous equality $Z_a = Z_c$ at arbitrarily many nuclei), the restricted electrostatic Brown–Ravenhall quadratic form on $\bigwedge^N \operatorname{Ran} P_+$ is **nonnegative** (so the lower bound holds with $C = 0$):
$$\left\langle \Psi, \left(\sum_{i=1}^N D_0^{(i)} + \alpha \left[\sum_{i<j}|x_i - x_j|^{-1} - \sum_{i,a} Z_a |x_i - R_a|^{-1} + \sum_{a<b} Z_a Z_b |R_a - R_b|^{-1}\right]\right)\Psi \right\rangle \ge 0.$$

## Proof Overview

1. **Charge-box affinity and Voronoi electrostatic reduction (§1):** Separate affinity of the ground-state infimum in each nuclear charge $Z_a \in [0, Z_c]$ reduces the problem to vertices $Z_a \in \{0, Z_c\}$. Applying the Lieb–Yau / Frank–Lieb–Seiringer Voronoi decomposition leaves an available nuclear-repulsion budget of $137 \kappa_c^2 / (8 R_i) \approx 14.058 / R_i$ per active nucleus with nearest-neighbor half-distance $R_i$.
2. **Half-space Poisson extension without nonlocal spectral-cutoff loss (§§2–4):** Extending occupied positive-energy spinors $\psi_n \in \operatorname{Ran} P_+$ into $\mathbb{R}^4_+$ via the Poisson semigroup $u_n(\cdot, t) = e^{-t|\nabla|}\psi_n$ obeys a local first-order Cauchy–Riemann–Dirac system in disjoint half-cylinders around the nuclei without ever applying spatial cutoffs inside $\operatorname{Ran} P_+$. A harmonic moment identity in the lowest coupled angular channels preserves the exact critical single-center constant $\kappa_c = \frac{2}{\pi/2 + 2/\pi}$ with strictly nonnegative bulk remainder, while Pauli exclusion ($0 \le \gamma \le P_+$ with both positive-energy spin states $\operatorname{Tr}_{\mathbb C^4} P_+(\xi) = 2$ accounted for) bounds exterior and outer-arc remainder terms by at most $5(7 + 1.6)/(4 R_i) = 10.75 / R_i$, leaving a strict positive margin exceeding $3.3079 / R_i$.
3. **Full form domain and Friedrichs extension (§5):** Summing over disjoint Voronoi half-cylinders closes uniform nonnegativity on the full form domain and its closure.

## Verification Artifacts

- `PROOF.md`: Complete self-contained mathematical proof (§§1–5).
- `PC4426.lean`: Lean 4.35.0 / Mathlib formalization of 12 supporting critical-cancellation, radial-flux, exterior-obstacle, angular-trace, local-absorption, kernel-comparison, and repulsion-budget theorems (8 axiom-audited main theorems: `radial_flux`, `flux_identity`, `exterior_min`, `angular_trace`, `local_absorption`, `budget`, `denominators`, `kernel_comparison`) verified with `-DwarningAsError=true` and only standard axioms `[propext, Classical.choice, Quot.sound]`. Note that `PC4426.lean` formalizes these supporting algebraic/analytic inequalities rather than a `Challenge.lean`/`Solution.lean` comparator interface; the full many-body operator theorem rests on `PROOF.md`.
- `verify_pc4426.py`: Pure Python 3 standard-library exact rational verifier checking the quadratic identities by polarization, rational series enclosures for $\pi$ and $\log 2$, and all budget inequalities with exact `fractions.Fraction` arithmetic.
- `outputs/verification_output.txt`, `trace/session_trace.jsonl`, `AI_TRAJECTORY.md`, `SHA256SUMS.txt`.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc4426.py
shasum -a 256 -c SHA256SUMS.txt
```
