# Out-of-plane viscous strain (3D deviator in plane strain)

Feature notes for a future branch `out-of-plane-stress`. This is a correctness
fix to the mantle formulation, not a new capability. Plan written 2026-12-09;
nothing implemented yet.

## Status

- [x] Diagnosis and plan (this page)
- [ ] Phase 1: kernels with the third component (stress and displacement)
- [ ] Phase 2: semi-analytical solver, Maxwell (`assembleStressKernel`,
      `assembleLinearSystem`)
- [ ] Phase 3: numerical solver, power law (`odeViscoelastic` and friends)
- [ ] Phase 4: Kelvin elements (Burgers, Andrade)
- [ ] Phase 5: certification, growing-mode handling, kernel files
- [ ] Phase 6: adjoint and tangent (`inverse/`)
- [ ] Phase 7: validation against bemcs; examples, figures and docs

## The problem

I2EC subtracts the wrong pressure when it forms the deviatoric stress that
drives mantle flow. It subtracts the in-plane mean of two normal stresses, but
an isotropic Maxwell mantle needs the mean of all three. As a result the
out-of-plane stress $\sigma_{yy}$ never drives any flow. Notation on this page:
$x$ horizontal, $z$ vertical, $y$ along strike (the code's 2, 3 and 1).

What the code does now:

- Each cell has two viscous unknowns, $\epsilon^v_{22}$ and $\epsilon^v_{23}$,
  with $\epsilon^v_{zz}=-\epsilon^v_{xx}$ and $\epsilon^v_{yy}=0$. The kernels
  impose `e33 = -e22` (`computeAllStressKernelsBem`, `computeAllDisplacementKernelsBem`).
- The driving stress is $s_{22}=(\sigma_{xx}-\sigma_{zz})/2$ and $\sigma_{23}$,
  with $\tau=\sqrt{s_{22}^2+\sigma_{23}^2}$. $\sigma_{yy}$ is never computed.

Why geometry doesn't force this. An infinitely long subduction zone fixes the
*total* out-of-plane strain, $\epsilon^{el}_{yy}+\epsilon^v_{yy}=0$, not each
part. With a 3D-traceless eigenstrain, Hooke's law in plane strain gives

$$
\sigma_{yy} = \nu(\sigma_{xx}+\sigma_{zz}) - E\,\epsilon^v_{yy},
\qquad E = 2\mu(1+\nu).
$$

With $\epsilon^v_{yy}=0$ this leaves $\sigma_{yy}=\nu(\sigma_{xx}+\sigma_{zz})$,
which is not the 3D mean, so $s_{yy}\neq 0$ and an isotropic material creeps
along strike. It is a stress-relaxation test in $y$.

| | Pressure subtracted | Consequence |
|---|---|---|
| I2EC now | $p_2=(\sigma_{xx}+\sigma_{zz})/2$ | $s_{xx}=-s_{zz}$, $\sigma_{yy}$ ignored |
| Correct | $P=(\sigma_{xx}+\sigma_{yy}+\sigma_{zz})/3$ | $s_{xx}=s_{22}-\tfrac12 s_{yy}$, $s_{zz}=-s_{22}-\tfrac12 s_{yy}$ |

where $p_2-P=-\tfrac12 s_{yy}$ and $s_{yy}=\tfrac23(\sigma_{yy}-p_2)$. With
$\epsilon^v_{yy}=0$, $s_{yy}=\tfrac23(2\nu-1)\,p_2$: zero only at $\nu=0.5$.
The examples use $\nu=0.25$ (`examples/exampleModel.m`), where it is
$-p_2/3$, i.e. $\sigma'_{yy} = -(\sigma_{xx}+\sigma_{zz})/6$.

### Evidence (mantle-only periodic cycle, I2EC vs bemcs)

- Surface velocity at $t=0^+$ differs by 16% (horizontal) and 19% (vertical).
  The gap closes to 2–3% by about 15 years. Fully relaxed displacements
  differ by 7% / 16%.
- Not the mesh: I2EC's coseismic stress in each mantle cell matches the bemcs
  elastic stress to within 1%, and stress varies only about 10% inside a cell.
  The same stress gives different flow.
- Cause inferred from the stress check, the timescale and each code's
  documentation (bemcs has a pressure-relaxation layer,
  `bemcs/pressure_layer.py`). The effect has **not** been switched off in
  either code; the $\nu=0.5$ check in Phase 7 is what confirms it.

### What it costs

- **Early postseismic:** the relaxation of $s_{yy}$ is missing (about 9.5 yr in
  the test model; to be checked against the derivation, see Phase 7). This is
  the 15–20% velocity deficit in the first decade.
- **Relaxed state:** I2EC relaxes only the in-plane deviator, so it resists
  in-plane mean stress with the 2D bulk modulus $\lambda+\mu=K+\mu/3$ instead
  of $K$. At $\nu=0.25$ ($\lambda=\mu$): $2\mu$ vs $5\mu/3$, 20% too stiff.
- **Unaffected:** the long-term Stokes flow ($\dot\epsilon^\infty_{yy}=0$ and
  $s^\infty_{yy}=0$), and any model with $\nu=0.5$.

## Formulation

### State

One more viscous unknown per cell, $\epsilon^v_{yy}$. It can't be written in
terms of the 22 and 23 components because it depends on $p_2$ and on its own
history. The full viscous strain is

$$
\epsilon^v_{xx}=\epsilon^v_{22}-\tfrac12\epsilon^v_{yy},\quad
\epsilon^v_{zz}=-\epsilon^v_{22}-\tfrac12\epsilon^v_{yy},\quad
\epsilon^v_{xz}=\epsilon^v_{23},\quad
\epsilon^v_{yy},
$$

traceless in 3D. The existing state variable $\epsilon^v_{22}$ keeps its
meaning, $(\epsilon^v_{xx}-\epsilon^v_{zz})/2$.

### Flow law

With the code's convention ($\dot\epsilon = \alpha\,\tau^{n-1} s$, no factor 2):

$$
\dot\epsilon^v_{22}=\alpha\tau^{n-1}s_{22},\quad
\dot\epsilon^v_{23}=\alpha\tau^{n-1}\sigma_{23},\quad
\dot\epsilon^v_{yy}=\alpha\tau^{n-1}s_{yy},
$$

$$
\tau^2 = J_2 = s_{22}^2+\sigma_{23}^2+\tfrac34 s_{yy}^2 .
$$

The 22 and 23 equations keep their form, but **for $n>1$ they change through
$\tau$**. Only Newtonian cells leave them literally unchanged.

### Kernels: no new Green's functions

The triangle and fault kernels already return $\sigma_{xx}$, $\sigma_{zz}$ and
$\sigma_{xz}$ separately (`geometry.computeShzStressKernels`: stress
components 1 = sxx, 2 = sxz, 3 = szz; source strains 1 = exx, 2 = exz,
3 = ezz). The code collapses them to the deviatoric pair in about ten lines.

**New source (unit $\epsilon^v_{yy}$).** Two parts:

- the out-of-plane eigenstrain on its own acts in plane strain like a thermal
  strain, an in-plane isotropic eigenstrain of $\nu\,\epsilon^v_{yy}$;
- the in-plane viscous parts $-\tfrac12\epsilon^v_{yy}$ on both $xx$ and $zz$.

Together: an in-plane isotropic eigenstrain of
$c\,\epsilon^v_{yy}$ with **$c=\nu-\tfrac12=-(1-2\nu)/2$**. Use the combined
coefficient; $\nu$ alone is wrong but plausible-looking. Check: both give the
in-plane eigenstrain moment $-\mu\,\epsilon^v_{yy}\,\delta_{ij}$, and $c=0$ at
$\nu=0.5$. The kernel's own subtraction of the eigenstrain inside the source
cell then also gives the correct local in-plane stress (verified by hand:
$p_2=(\lambda+\mu)\theta+\mu\epsilon^v_{yy}$ either way).

In index form, for any 4-D kernel `K(:,:,comp,src)`:

    source yy = c * (K(:,:,:,1) + K(:,:,:,3))

**New receiver component.** Take the in-plane mean
$p_2=(\sigma_{xx}+\sigma_{zz})/2$ from the kernels, then

$$
s_{yy} = \tfrac23\bigl[(2\nu-1)\,p_2 - E\,\epsilon^v_{yy}\bigr],
$$

where the $E$ term is local (the receiver cell's own $\epsilon^v_{yy}$). Store
the third stress row as $s_{yy}$ directly: the non-local part
$\tfrac23(2\nu-1)p_2$ for every source, plus $-\tfrac23 E$ on the diagonal of
the yy–yy block. The kernels then stay a plain linear map, and nothing
downstream needs to know about the local term.

**Blocks after the change** (index 3 = yy):

| Kernel | Now | After |
| --- | --- | --- |
| `KL` | $M\times N\times 2$ | $M\times N\times 3$; row 3 = $\tfrac23(2\nu-1)(\text{LL1}+\text{LL3})/2$ |
| `LK` | $N\times M\times 2$ | $N\times M\times 3$; source 3 = $c\,$(src 1 + src 3) |
| `LL` | $M\times M\times 2\times 2$ | $M\times M\times 3\times 3$ |
| `LO` | $N_{obs}\times M\times 2\times 2$ | $N_{obs}\times M\times 2\times 3$; source 3 = $c\,$(src 1 + src 3) |

The existing deviatoric columns (`e33 = -e22`) and the existing 22/23 rows
stay valid. Each cell adds one source column and one receiver row.

### Energy pairing (for symmetry, certification and the adjoint)

$$
\sigma:\epsilon^v = 2s_{22}\epsilon^v_{22}+2\sigma_{23}\epsilon^v_{23}
+\tfrac32 s_{yy}\epsilon^v_{yy}.
$$

So the area weights become `[2a; 2a; 1.5a]`, not `[2a; 2a]` (Betti check in
`tasks.md` §0a, `certifyShzKernel` line ~63 currently uses `[area; area]`).
With these weights the 3×3 operator should be symmetric and negative
semidefinite, as before.

### Homogeneous checks (for tests)

- **Relaxation time of $s_{yy}$** in a uniform medium with the in-plane strain
  held fixed: $\dot p_2=\mu\dot\epsilon^v_{yy}$, so
  $\dot s_{yy}=\tfrac23[(2\nu-1)\mu-E]\dot\epsilon^v_{yy}=-2\mu\,\alpha\,s_{yy}$,
  i.e. $t_r=1/(2\mu\alpha)$, the Maxwell time in the code's convention. The
  9.5 yr of the test model should follow from its $\eta$, $\mu$ and the
  embedding; check it.
- **Relaxed in-plane mean-stress modulus** goes from $\lambda+\mu$ to $K$.
- **$\nu=0.5$:** $c=0$ and $2\nu-1=0$, so the yy block decouples
  ($s_{yy}=-\tfrac23E\epsilon^v_{yy}$, which just decays) and every
  displacement and in-plane stress equals today's to round-off.

## Phases

### Phase 1: kernels

- `computeAllStressKernelsBem`: build `KL`, `LK`, `LL` with the third
  component from the 3×3 kernels it already computes (fault–shz block at the
  quadrature points, shz–shz `LL`, shz–fault `LK`). Needs `nu` and `G` from
  `shz.earthModel`.
- `computeAllDisplacementKernelsBem` (and `computeShzDisplacementKernelsBem`
  comments): `LO` third source.
- Option name and default: see open questions.
- Update help text (`.KL`, `.LK`, `.LL`, `.LO` shapes and component lists).

### Phase 2: semi-analytical solver (Maxwell)

- `assembleStressKernel`: 2M → 3M mantle rows/columns.
- `assembleLinearSystem`: physical state
  $x=[v;\dot\epsilon_{22};\dot\epsilon_{23};\dot\epsilon_{yy}]$ ($n_0=N_c+3M$);
  `map`, `P`, `η_row`, `y_pl` (zeros in the yy block); `stress_change` gets a
  third mantle block from `KL`.
- `computePeriodicInitialCondition`, `solveAnalyticIvp`, `eigOperator`: generic
  in the state size; check, don't expect changes.
- `extractRatesFromLinearState`: return `eyydot`.
- `examples/newtonianCycle.m` follows.

### Phase 3: numerical solver (power law)

- `odeViscoelastic`: third stress and strain-rate block; $\tau$ with the
  $\tfrac34 s_{yy}^2$ term (line ~110).
- `runImposedEarthquakeCycles`, `integrateImposedCycles`,
  `extractRatesFromOdeState`: state layout and outputs.
- `shearZoneReceiver`: the long-term rates stay `e22pl`, `e23pl`
  ($\dot\epsilon^\infty_{yy}=0$); the effective long-term viscosity
  (`runImposedEarthquakeCycles` line ~97) is unchanged because $s^\infty_{yy}=0$.

### Phase 4: Kelvin elements

- Each Kelvin element gets its own yy component (state grows by M per
  element). `assembleLinearSystem` row maps and `odeViscoelastic` Kelvin
  block; `extractKelvinElements` unchanged.
- `TransientRheologyTest`: creep tests in yy.

### Phase 5: certification, growing modes, kernel files

- `certifyShzKernel`: weights `[2a; 2a; 1.5a]` (and recheck the factor-2
  convention it uses now).
- `modifyGrowingModes`, `negateGrowingModes`: 3×3 blocks. Recount growing
  modes on the example mesh; the yy block should add none.
- `saveKernels` / `loadKernels`: record the component count and option in the
  file; refuse (error, as the other safeguards do) to load a 2-component file
  into a 3-component run. Regenerate `examples/kernels/*.h5`.

### Phase 6: adjoint and tangent

Still within the adjoint scope (linear rheologies only); the block structure
grows from 2×2 to 3×3 per cell.

- `assembleRowPerturbation`, `extractViscosityGradient`: a cell's
  $\log\eta$ (and Burgers parameters) now act on three rows.
- `assembleStationKernels`: `LO` third source.
- `computeAdjointGradient`, `computeTangentSequence`, `solveLinearSequence`:
  generic in state size; check.
- `AdjointTest`: finite-difference gradient checks pass with the new state.
- Example 6 results change; rerun the convergence notes
  (`docs/dev/example6-convergence.md`).

### Phase 7: validation, examples, docs

Tests (new or extended):

- [ ] $\nu=0.5$: new and old kernels and solutions agree to round-off
      (displacements and in-plane stresses).
- [ ] Single strained cell: third column/row of `LL`, `LK`, `KL`, `LO` match
      direct stress/displacement from `computeStressPlaneStrainTriangleShearZone`
      with the 3D eigenstrain (extend `KernelsTest/deviatoricKernelsMatchDirectStress`).
- [ ] Betti reciprocity with weights `[2, 2, 3/2]`; certification passes.
- [ ] Homogeneous relaxation: $t_r=1/(2\mu\alpha)$ and relaxed modulus $K$.
- [ ] Semi-analytical vs numerical solver agree for $n=1$ (example 4 check).
- [ ] bemcs mantle-only periodic cycle: the $t=0^+$ gap (16% / 19%) drops to
      the level of the coseismic-stress agreement plus mesh error; relaxed
      displacements (7% / 16%) likewise. Record the numbers here.

Docs: `docs/theory/equations.md` (three unknowns per cell; kernel table),
`docs/theory/rheology.md` ($\tau$ with the $\tfrac34 s_{yy}^2$ term),
`docs/theory/kernels.md` (the combined coefficient $c$), `docs/theory/limits.md`
(what the old formulation assumed), `docs/migration.md` (kernel shapes,
regenerated kernel files, changed outputs). Rerun examples 1–6 and
`docs/figures/make_examples.m`.

## Effort

A few days for the forward model (Phases 1–3); longer with certification,
transient rheology and the adjoint (Phases 4–6). Estimates, not measured.

## Open questions (for the user)

- **Default or switch?** Make the 3D deviator the only formulation, or keep a
  legacy option (e.g. `'Deviator', '2d' | '3d'`) to reproduce old results?
- **Order relative to other features.** Gravity is shelved pending an I2EC
  redesign; this fix changes the state layout, so the redesign should start
  from three components per cell.
- **Experiments folder** (`experiments/GIA`, `experiments/exptComparisons`):
  update, or leave on old kernels?
