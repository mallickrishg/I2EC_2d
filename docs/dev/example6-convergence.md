# Example 6: does fmincon reach a minimum? (2026-11-30)

Branch `example6-convergence` (from `main` a949a6a). Question: do the
`fmincon` runs in `examples/example6_adjointInversion.m` reach a minimum
of the loss, or stop at the iteration limit; is there a minimum to find;
how many iterations does it take. The adjoint gradient itself was not
re-checked (verified earlier, `docs/dev/adjoint.md`). Diagnostic scripts
were run outside the repo (session scratchpad); they copy the example's
setup and local functions verbatim.

**All numbers below use one free offset per station and component over
the whole record.** The planned second (postseismic) offset group
(`docs/dev/adjoint.md`, "Next") changes the loss, so the χ²/N values, the
η_M profile and the evidence sweep must be rerun with it; the optimiser
findings (iteration cap, barrier on the cell bounds, flat valley growing
with k) come from the parameterisation and bounds and should carry over.

Loss: f = χ²/N (N = 3788 data). χ²/N at the true model = **1.0075**
(the true thermal fields are not in the span of 20 KL modes).

## 1. The example as written (MaxIterations 40, OptimalityTolerance 1e-6)

All five runs stop on the iteration limit (`exitflag` 0, "Solver stopped
prematurely"); no cell bound or box bound active at the end.

| k | unknowns | χ²/N | iter / fevals | first-order opt. | last step | time |
|---|---|---|---|---|---|---|
| 0 | 6 | 206.27 | 40 / 54 | 0.068 | 0.039 | 124 s |
| 2 | 10 | 43.46 | 40 / 72 | 0.18 (raw ‖g‖∞ 5.8) | 0.065 | 183 s |
| 5 | 16 | 12.01 | 40 / 95 | 6.7 | 0.71 | 269 s |
| 10 | 26 | 4.98 | 40 / 98 | 1.0 | 0.19 | 289 s |
| 20 | 46 | 2.78 | 40 / 110 | 1.7 | 0.14 | 315 s |

## 2. Where the minima are and how many iterations they need

Same warm-start ladder, limits raised (BFGS, the example's options
otherwise), and `fmincon` with the Gauss–Newton Hessian from the tangents
(`HessianFcn`), and Levenberg–Marquardt (LM) from the capped end points.

| k | example (40 it) | converged χ²/N | iterations to converge | active cell bounds | verdict |
|---|---|---|---|---|---|
| 0 | 206.27 | 206.24 | 67 (BFGS) | 0 | at the minimum in J; η_M on a plateau (§3) |
| 2 | 43.46 | 43.38 | 60 (BFGS, exitflag 1) | 1 | at the minimum; one bound holds it |
| 5 | 12.01 | 6.54 | 135 (BFGS), 170 (GN Hessian) | 0 | limit hit, far above the minimum |
| 10 | 4.98 | 2.90 | 189 (GN Hessian) | 4 | limit hit; minimum held by bounds |
| 20 | 2.78 | ≤ 1.17 (GN run stopped at it. 78), 1.46 by LM in 12 it. | — | ≥ 1 | limit hit |

- With the GN Hessian `fmincon` gets within ~1% of the minimum in ~60
  iterations and then crawls (steps 1e-3): the interior-point barrier on
  the 4M = 2084 linear cell-bound constraints (η_M and τ_K in every cell),
  not the curvature, sets the iteration count. A restart from a capped
  point first *raises* J (the barrier restarts), so restarts are not a
  clean continuation.
- GN Hessian condition number at the capped points: 6e5 (k = 0), 9e3
  (2), 7e4 (5), 8e5 (10), 2e8 (20); smallest eigenvalue 7e-6 at k = 20.
  The valley flattens with k; the unregularised optimiser drifts along it
  until a cell reaches a bound.
- One BFGS run (k = 5) stalled for 3 h inside one evaluation while three
  other MATLAB jobs shared the CPUs; a logged rerun from the same start
  passed the same point and finished normally (754 s). Not reproduced.

## 3. k = 0: no interior minimum in η_M

Profile of χ²/N over uniform η_M, the other five re-optimised (LM):

| log10 η_M | 17 | 18 | 19 | 19.5 | 20 | 20.5 | 21 | 22 | 23 |
|---|---|---|---|---|---|---|---|---|---|
| χ²/N | 13375* | 3301* | 227.3 | 210.3 | 206.93 | 206.36 | 206.26 | 206.24 | 206.235 |

(* τ_K pinned at its 0.01 yr bound: upper estimates.) χ²/N falls
monotonically to the 1e23 bound; from 1e21 to 1e23 it changes by 0.03
(Δχ² ≈ 110, ≈ 0.5 once scaled by χ²/N = 206). Above ~1e21 Pa s the
Maxwell dashpot does nothing in a 500-yr cycle (user: effectively
elastic, values above 1e23 irrelevant); fault η′ rises with η_M (1.3e20
→ 4.2e20 Pa s) while mantle τ_K ≈ 3.5 yr and μ_K/G ≈ 1.45 stay put. A
40-iteration run lands within 0.02% of the floor in J; the extra
iterations only slide η_M towards elastic.

## 4. Verdict

- k = 0, 2: the example reaches the minimum in J (k = 0 on a plateau that
  leaves η_M unconstrained above ~1e21 Pa s).
- k ≥ 5: the example stops at the iteration limit, at χ²/N about twice
  the minimum (5, 10) or more (20). The minima exist but are held by the
  cell bounds (unregularised, flat valley), so they are not well posed;
  reaching them takes 130–190 interior-point iterations.

## 5. Tikhonov prior on the KL amplitudes (k = 20, in progress)

Prior m_k ~ N(0, σ²λ_k) on the 40 mode amplitudes (λ_k the KL
eigenvalues, Σ λ = 1, so σ is the prior std of log η); no prior on the
uniform and fault terms; no cell bounds; LM with the GN Hessian. σ chosen
by the Laplace evidence
log Z ≈ −Φ(m̂) − ½ log det(H + C_m⁻¹) + ½ log det C_m⁻¹.

| σ | log Z | χ²/N | prior | γ (modes) | rms err log10 η_M / τ_K | fault η′, τ_K, μ_K/G | LM it. |
|---|---|---|---|---|---|---|---|
| 16 | −2341 | 1.131 | 3.5 | 39.6 | 1.53 / 1.88 | 9.5e18, 2.08 yr, 0.51 | 60 (cap) |
| 8 | −2268 | 1.099 | 21.8 | 38.3 | 2.02 / 2.84 | 9.3e18, 2.09 yr, 0.51 | 60 (cap) |
| 4, 2, 1, 0.5, 0.25 | not run (stopped 2026-11-30, user) | | | | | | |

### Rerun with two offset groups (2026-11-30)

A pre- and a post-earthquake offset per station and component (each data
row split in two; χ²/N at the truth 1.0010). All seven σ in parallel from
the σ = 16 point above; LM capped at 60 iterations (~40 min each with
seven jobs sharing the CPUs). Distance to the minimum checked afterwards
by one full GN step at each end point (Φ = ½χ² + prior).

| σ | log Z | χ²/N | prior | γ | rms err log10 η_M / τ_K | fault η′, τ_K | GN-predicted ΔΦ left | converged? |
|---|---|---|---|---|---|---|---|---|
| 16 | −2228.6 | 1.074 | 5.8 | 39.4 | 2.18 / 2.77 | 9.4e18, 2.10 yr | 47 (full step → mode stops decaying) | no |
| 8 | **−2223.5** | 1.077 | 21.7 | 38.2 | 2.06 / 2.68 | 9.4e18, 2.10 yr | 28 (full step → Inf) | no |
| 4 | −2269.6 | 1.089 | 65.8 | 36.3 | 1.68 / 2.29 | 9.3e18, 2.09 yr | 12 (full step raises Φ) | no |
| 2 | −2400.7 | 1.114 | 171 | 33.9 | 1.26 / 1.91 | 9.1e18, 2.09 yr | 11 | no |
| 1 | −2684.7 | 1.180 | 348 | 31.4 | 1.11 / 1.31 | 9.1e18, 2.09 yr | 6 | no |
| 0.5 | −3370.9 | 1.334 | 762 | 24.9 | 0.90 / 1.24 | 9.4e18, 2.14 yr | 7e-4 | yes |
| 0.25 | −5037.2 | 1.695 | 1757 | 21.8 | 0.96 / 0.92 | 1.06e19, 2.16 yr | 2e-4 | yes |

- With σ ≤ 0.5 LM converges (it ran to 60 iterations only because the
  stopping test, ΔΦ < 1e-8 Φ and ‖Δp‖∞ < 1e-4, is too strict). With
  σ ≥ 1 it does not: the full GN step makes a mode stop decaying (Φ =
  Inf) or raises Φ, so LM is held to small damped steps. Gauss–Newton is
  stable here only with a strong enough prior.
- The unconverged Φ is at most ~10–50 above the minimum, small against
  the gaps in log Z between σ ≤ 2 and σ ≥ 4, so the evidence clearly
  favours a weak prior, σ ≈ 4–16 (max at 8, not resolved from 16). The
  data ask for 2–3 decade contrasts, as in the thermal truth (not a
  sample of a 60 km Matérn prior).
- The fault is recovered at every σ (η′ within 10%, τ_K within 2%,
  μ_K/G within 2%). The mantle fields are not: rms error 0.9–2.2 decades
  over all cells, smallest at strong prior, largest at the evidence
  optimum. The data fit (χ²/N ≈ 1.08) without resolving the fields.
- Fields at σ = 0.5 (converged): a smooth version of the truth. The
  ≈1e19 Pa s mantle below the oceanic plate and under the wedge is
  recovered in place and value; the thin ≈1e22 Pa s oceanic lithosphere
  and slab top come out 1–2 decades too low (not representable by
  60 km modes under this prior); the deep mantle near x = 0–200 km is
  0.5–1 decade too low (η_M) and 1–2 decades too high (τ_K), where the
  data barely reach. 37% (η_M) and 53% (τ_K) of the area within 0.5
  decade, 65–69% within 1 decade. At σ = 8 the fields are patchy and
  saturate: the null-space modes wander.

σ = 0.75 converged in 31 LM iterations (Nielsen damping, stop at
GN-predicted ΔΦ < 1e-3; 700 s) from the σ = 0.5 point. σ = 1 was stopped
at 80 iterations, still ~2.4 above its minimum in Φ (full GN steps
overshoot, damping stays ~2e3); its comparison uses the earlier 60-
iteration point, within ~3 in Φ. Field comparison with the truth:

| σ | χ²/N | log Z | rms err η_M / τ_K | η_M within 0.5 / 1 decade | τ_K within 0.5 / 1 decade |
|---|---|---|---|---|---|
| 0.5 | 1.334 | −3371 | 0.90 / 1.24 | 37% / 65% | 53% / 69% |
| 0.75 | 1.255 | −2904 | 0.89 / 1.49 | 38% / 67% | 50% / 67% |
| 1 | 1.180 | −2685 | 1.11 / 1.31 | 34% / 58% | 45% / 68% |

σ = 0.5 and 0.75 give nearly the same smooth η_M: the low-viscosity
mantle below the oceanic plate and the wedge in place, the cold slab and
lids 1–2 decades too low. At σ = 1 the field breaks into blobs (a
≈1e21 patch at the base, low lobes at x ≈ 0 and 150 km) and the error
grows. τ_K hardly changes with σ (a high patch at the base where the
data do not reach). The fault is the same at all three.

**Answer to the question (user, 2026-11-30):** convergence is possible at
k = 20 with a prior of σ ≲ 0.75 (31 LM iterations at 0.75); from σ ≈ 1
up LM still has not converged after 80 iterations.

## 6. k = 50 modes (2026-12-01)

Same prior and LM (two offset groups), 50 KL modes (106 unknowns; the
first 20 identical to the example's), σ = 0.5 to 2, started from the
k = 20, σ = 0.75 point with the new modes at zero. Stopped at 40
iterations or convergence (GN-predicted ΔΦ < 1e-3), whichever first; six
runs in parallel, ~140 s per iteration (106 tangents), ~95 min in all.
None met the strict test by 40 iterations; σ = 0.5 was at 1.2e-3, the
others 0.5–1.8 from their minimum in Φ (Φ ≈ 2000), so their fields are
effectively final.

| σ | ΔΦ left | χ²/N | log Z | rms err η_M / τ_K | η_M within 0.5 / 1 decade | τ_K within 0.5 / 1 decade |
|---|---|---|---|---|---|---|
| 0.5 | 0.0012 | 1.054 | −2520 | 0.80 / 0.58 | 48% / 74% | 76% / 89% |
| 0.75 | 0.47 | 1.031 | −2277 | 0.79 / 0.57 | 49% / 75% | 75% / 90% |
| 1 | 1.8 | 1.022 | −2187 | 0.77 / 0.57 | 50% / 76% | 75% / 91% |
| 1.25 | 1.0 | 1.018 | −2144 | 0.75 / 0.56 | 51% / 78% | 77% / 91% |
| 1.5 | 1.1 | 1.015 | −2121 | 0.74 / 0.56 | 52% / 80% | 77% / 91% |
| 2 | 1.3 | 1.011 | −2102 | 0.72 / 0.56 | 53% / 82% | 76% / 91% |

- Unlike k = 20, a weaker prior helps: χ²/N, log Z and the field error
  all improve together up to σ = 2 (log Z still rising there). With 50
  modes the extra freedom goes into real structure, not null-space
  blobs. The fault is unchanged (η′ ≈ 9.5e18 Pa s, τ_K 2.11–2.13 yr,
  μ_K/G 0.50).
- k = 20 against k = 50 at σ = 0.5 (`figures/example6-k20-k50-fields.png`):
  τ_K improves most (rms 1.24 → 0.58 decade; the spurious high-τ_K blobs
  at the base of k = 20 are gone); η_M is sharper (0.90 → 0.80), the low-
  viscosity regions below the oceanic plate and the wedge better placed;
  the thin cold slab and lids are still 1–2 decades too low in both.

  ![fields](figures/example6-k20-k50-fields.png)

- Data fits (`figures/example6-k20-k50-postseismic.png`,
  `figures/example6-k20-k50-residuals.png`): interseismic χ²/N 0.99
  (k = 20) and 0.98 (k = 50), postseismic 1.42 and 1.07. On the
  example 6 plots the two fits look the same (signals of metres); the
  residuals show k = 20 misfitting systematically late in the
  postseismic window (1–10 yr) at the near-trench stations (10–15 mm at
  x = −40, 20 and 110 km); k = 50 residuals look like the 5 mm noise.

  ![postseismic fits](figures/example6-k20-k50-postseismic.png)
  ![postseismic residuals](figures/example6-k20-k50-residuals.png)

- Snapshots along the profile, known terms removed
  (`figures/example6-k20-k50-snapshots.png`): the late-interseismic
  velocity (5-yr fit) does not separate the models (both within
  ~0.5 mm/yr horizontally and ~1.2–1.5 mm/yr vertically of the truth
  near the trench, against ~0.8 mm/yr uncertainty). The postseismic
  displacement at 10 yr does: k = 20 is 2–3 cm too large over the
  fore-arc (x ≈ −10 to 120 km; 3.2 cm at 80 km horizontally, 2.5 cm at
  50 km vertically), k = 50 within ~1 cm everywhere (data uncertainty
  0.7 cm). The deep mantle under the fore-arc controls it.

  ![snapshots](figures/example6-k20-k50-snapshots.png)
