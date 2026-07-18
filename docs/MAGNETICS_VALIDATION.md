# Magnetics validation contract

The first magnetics target is a closed, axisymmetric volume-current loop in air,
not the diode self-field. It exists to prove the MFEM integration independently
before any semiconductor transfer is admitted.

## Frozen uniform v2 physical model

The right-handed Cartesian axis is `+z`. Cylindrical radius is
`r=sqrt(x^2+y^2)` and positive azimuthal current is
`e_phi=(-y/r,x/r,0)`. The uniform source occupies
`r in [0.2,0.3] m`, `z in [-0.05,0.05] m`, carries `1 A`, and has
`J_phi=100 A/m^2`. It is closed and is analytically and distributionally
divergence-free. Air has `mu=mu0`; the spherical boundary sets tangential
vector potential to zero. The free-space on-axis `Bz` oracle is the exact
integral of circular filament loops over the rectangular source cross-section,

```text
Bz(z) = mu0 J0/2 integral[z0,z1] integral[ri,ro]
        r^2 / (r^2 + (z-z')^2)^(3/2) dr dz'.
```

The implementation evaluates its closed boundary primitive
`c asinh(r/abs(c))`, with the `c=0` limit handled explicitly; it does not use
the MFEM field or mesh to construct the oracle.

MFEM owns `A` in Nedelec H(curl), cleaned `J` in Nedelec H(curl), `B` in
Raviart–Thomas H(div), and `B=curl(A)`. Only `B` is gauge-invariant. A field is
never accepted merely because Tesla returned or the executable exited zero.

## Required evidence

Every configuration records the input mesh and audit, solver log, MFEM mesh,
raw double-precision `A`, `B`, raw `J`, cleaned `J`, point probes, exact input
and output hashes, FE families and DOFs, and the exact command. Validation
independently checks:

- callback magnitude and analytic source-current normalization;
- solver-owned cleaned cross-section current;
- the `x-z` rectangular Ampere contour `[0.15,0.35] x [-0.1,0.1] m`,
  oriented for a `+phi` surface normal, whose `integral(B/mu0 . dl)` must recover
  `1 A` within `2%`;
- weak cleaned-current divergence and `div(B)`;
- the reported linear residual and iteration exhaustion;
- analytic on-axis `Bz` at three probes;
- mesh and surrounding-air trends without changing thresholds;
- exact H(curl)/H(div) field ownership and association.

The current thresholds are `2%` for cleaned current and `1%` for analytic,
mesh, and air-domain `Bz`; divergence and linear residual thresholds are
`1e-10`. The source callback and analytic normalization thresholds are
`1e-14`.

These are the immutable v2/v3 gates, not permission to reuse an invalid field
association. The later audit showed that their current cut sampled the normal
component of H(curl) `J`, their Ampere contour sampled tangential H(div) `B`,
and their point oracle sampled H(div) `B` on the mesh symmetry skeleton. Those
observables are retained in the rejected reports but are not admissible in a
successor.

## Rejected v0

`mfem-annular-loop-v0` is permanently rejected. Its nonconformal stock ball
mesh projected the thin source poorly, and refined upstream PCG runs exhausted
50 iterations while still returning process status zero. The later audit also
showed that Tesla's first-iteration upstream lifecycle leaves essential
H(curl) boundary true DOFs uninitialized because `Update()` has not yet run.
Those facts explain why a plausible render could not be trusted; they do not
authorize editing v0 or its report.

## Successor design

`mfem-annular-loop-v2` changes integration mechanics, not acceptance budgets:

- Gmsh OCC fragments the sphere and annular cylinder into a conforming
  tetrahedral mesh; only the spherical surface is an MFEM boundary;
- Gmsh `Mesh.RandomFactor=1e-12`, `Mesh.RandomSeed=1`, one thread, first-order
  MSH 2.2 ASCII output, and the Delaunay 3D algorithm are frozen;
- the adapter invokes Tesla's public `Update()` on the unchanged mesh before
  assembly, which populates essential H(curl) boundary true DOFs;
- the imported parallel mesh is finalized through MFEM's public
  `ParMesh::Finalize(true)` lifecycle before TeslaSolver construction;
- the primary solve is restored to pinned upstream HyprePCG with singular AMS,
  tolerance `1e-12`, and 50 iterations.

Uniform `J_phi` still jumps tangentially at the source interface and is not
exactly representable in Nedelec H(curl). The cleaned-current convergence gate
therefore remains decisive. If it fails after the lifecycle correction, the
result is retained and a separately frozen smooth, compact, exactly normalized
source may be evaluated; cleaned fields are never rescaled after the solve.

v2 is retained as rejected evidence at 68/89 gates. Its PCG, weak-current
divergence, and `div(B)` gates pass, but the cleaned-current, Ampere, analytic
`Bz`, mesh-change, and air-domain gates fail materially.

## Frozen smooth compact v3 successor

v3 changes only the source profile from v2. Its geometry, meshes, material,
boundary condition, FE spaces, Tesla lifecycle, pristine upstream PCG/AMS,
quadrature counts, probes, and every acceptance threshold are identical. The
source is

```text
J_phi(r,z) = C (r-ri) (ro-r) (z-z0) (z1-z),
C = 36 I / ((ro-ri)^3 (z1-z0)^3),
```

inside the same annular rectangular section and zero outside. It is continuous
and zero at all four source interfaces, axisymmetric, divergence-free, and
exactly normalized because each quadratic factor integrates to the cube of its
interval width divided by six. For the frozen geometry, `C=3.6e7 A/m^6` and
the midpoint magnitude is `225 A/m^2`.

The acceptance oracle is independent of MFEM and the adapter. Pinned mpmath
`1.4.0` evaluates both normalization and

```text
Bz(z) = mu0/2 integral[z0,z1] integral[ri,ro]
        J_phi(r,z') r^2 / (r^2 + (z-z')^2)^(3/2) dr dz'
```

with 80-decimal-digit two-dimensional Gauss-Legendre quadrature. The frozen
free-space values are `2.5027712837854707e-6 T` at `z=0`,
`2.0070747277013501e-6 T` at `z=0.1 m`, and
`1.1975798659707857e-6 T` at `z=0.2 m`. A deliberate mutation of the
normalization coefficient is covered by a rejecting unit test.

v3 is also retained as rejected evidence at 68/89 gates. Across its six runs,
PCG converges in 13--16 iterations at `2.25e-13`--`8.67e-13` relative
residual, weak cleaned-current divergence is `3.97e-17`--`1.02e-16`, and
relative `div(B)` is `1.46e-15`--`2.32e-15`. In contrast, cleaned-current
errors are `28.1%`--`35.1%`, Ampere errors are `52.2%`--`63.5%`, fine analytic
`Bz` errors are `48.9%`--`58.7%`, medium-to-fine change is `19.0%`, and
nominal-to-large air-domain change is `17.6%`. No threshold was changed and no
solver-owned field was renormalized.

## Association-correct coarse diagnostic

MFEM's Maxwell notes identify current density as a flux best represented in
H(div), and recommend assembling a known callback directly into a dual source
vector with `ParLinearForm` and `VectorFEDomainLFIntegrator` when a stored
current field is unnecessary. MFEM's Tesla notes place `H` in H(curl), which is
the correct owner of Ampere line integrals. The diagnostic therefore freezes:

- the v3 continuum source and all numeric budgets;
- a Gmsh `Constant` background size field restricted to the Source volume;
- direct coefficient-to-dual-vector source assembly;
- `||G^T f||/||f|| <= 1e-10` as the discrete source compatibility check;
- Ampere integration of Tesla-owned H(curl) `H`, at 128 points per side with
  non-gating 256 and 512 repeats;
- `mu0/L integral H_z dz` on a `0.01 m` axial segment centered at each former
  point probe, compared with an independent 80-digit integrated Biot--Savart
  oracle.

The single coarse result is intentionally decisive. The volume field produces
1,467 source tetrahedra instead of 114, but the direct source dual has
compatibility residual `8.9197e-4`, far above `1e-10`. PCG ends after 17
iterations at relative residual `5.99278e3`; H-Ampere gives
`1001.98`, `1020.96`, and `1017.94 A` at the three quadrature levels, and the
axial-segment errors are hundreds of times the oracle. The full v4 study is
therefore not launched. A successor must first provide an MFEM-owned discrete
source in the curl range; no threshold or failed field is rescaled.

## Frozen Riesz-source v5 diagnostic and v6 successor

The single v5 coarse diagnostic constructs callback dual `f` with MFEM
`VectorFEDomainLFIntegrator`, solves a separate MFEM H(curl) mass system
`M jr=f`, applies the existing upstream `DivergenceFreeProjector(jr,j)`, and
uses the existing upstream H(curl) mass form for curl-curl dual `M j`. Using a
separate mass form is a lifecycle requirement: an earlier captured attempt
reused Tesla's persistent form, whose `FormLinearSystem` consumed its local
matrix before the later upstream `AddMult`. That SIGSEGV bundle is preserved,
checksummed, and makes no numerical claim.

The corrected v5 diagnostic restores source compatibility to `3.9716e-16`.
Mass PCG converges in 39 iterations at `9.8004e-13`, and primary AMS/PCG in 16
iterations at `6.7902e-13`. The raw Riesz representation has `42.18%` relative
L2 error against the analytic callback; upstream projection changes it by
`2.217e-4` relative L2 and loses `2.458e-8` of its norm. H-Ampere values are
`0.91891`, `0.92127`, and `0.92107 A` at 128/256/512 points per side. The three
analytic axial-segment errors are `3.54%`, `15.07%`, and `18.56%`. Thus the
discrete algebra is admissible but coarse physical accuracy is not.

The unexecuted v6 contract keeps the v3 continuum model and every predecessor
numeric budget. It replaces only invalid observables and the defective source
representation. For each of six runs, the result schema requires mass-Riesz
iterations/residual and callback L2 error, projector difference and norm loss,
RHS gradient compatibility, primary residual, weak `J` divergence, `div(B)`,
H-Ampere at 128/256/512 samples, and 0.01 m axial H segments. The validator:

- gates both mass and primary residuals plus RHS compatibility at `1e-10`;
- retains the 2% 128-point H-Ampere current budget and uses 1% for quadrature
  repeat stability;
- gates finest-mesh and largest-air segment-oracle errors at 1%;
- gates medium-to-fine and nominal-to-large segment changes at 1%, with
  decreasing-change requirements;
- requires Riesz callback L2 error to decrease across source refinement;
- reports projector difference/loss without post-hoc rescaling; and
- does not gate the legacy normal cut of H(curl) `J` or point H(div) `B`.

The mesh sequence is `0.04/0.02/0.01 m` in the Source volume with air size
fixed at `0.10 m` and radius `1.6 m`. The air sequence is `0.8/1.2/1.6 m` with
source/air sizes fixed at `0.01/0.10 m`. No v6 mesh or solve is authorized by
the presence of this contract; `preflight` performs schema, threshold,
dependency-label, study-isolation, and source-seam checks without solving.

## Canonical command boundary

The active v6 path is explicit and separate from the bounded repository smoke
test:

```sh
make mfem-image
make mfem-v6-preflight
make mfem-v6-generate
make mfem-v6-validate
```

Preflight does not launch a mesh or solve. Generation returns nonzero and
retains a checksummed rejected bundle when execution or evidence fails;
validation reopens that exact v6 result. The immutable v3 reproducer is
available only through the clearly rejected diagnostic targets
`mfem-v3-rejected-generate` and `mfem-v3-rejected-validate`.

## Transfer stop condition

No result here is a diode magnetic field. The semiconductor contributes
`J_n+J_p`, while contacts, leads, and return conductors must carry the same
current and close the circuit. Transfer remains blocked until that complete
geometry and a conservative interface-current mapping are frozen and validated.
