# Physics and engineering scope: 3D p-n junction visualization

Status: working scope; open-source integration path accepted 2026-07-16

## 1. Non-negotiable product contract

This project is a semiconductor device simulation with a scientific visualization client. Three.js is the renderer, not the physics engine.

The displayed electron density is the mobile conduction-band electron concentration \(n(\mathbf{x})\), in an explicitly shown unit such as \(\mathrm{m^{-3}}\) or \(\mathrm{cm^{-3}}\). It is not a collection of illustrative particles and it is not the atom-scale electronic charge density of the crystal. Current through a p-n junction also requires the hole concentration \(p(\mathbf{x})\), even when only the electron density layer is visible.

Every result must carry:

- the governing model and enabled material models;
- geometry, mesh, boundary conditions, bias, and temperature;
- solver tolerances and convergence status;
- units, field association (node, face, or cell), and interpolation order;
- a declared validity envelope and any warnings.

The UI must never silently render a nonconverged result, extrapolate beyond a model's validity envelope, normalize away physical magnitude, or imply that an extruded 1D solution is a solved 3D field.

## 2. What “COMSOL/Ansys quality” means here

Full product parity with a general multiphysics/TCAD package is not a reasonable first milestone. A tightly bounded, quantitatively validated p-n diode is.

For this project, quality means:

1. a documented continuum model with explicit assumptions;
2. conservative, positivity-preserving numerical treatment suited to drift-diffusion;
3. mesh- and tolerance-convergence studies;
4. analytic, manufactured-solution, and independent-solver benchmarks;
5. local and global conservation diagnostics exposed with every solve;
6. truthful rendering of the computed data and its units;
7. no accuracy claim outside the tested material, geometry, and operating range.

COMSOL's Semiconductor interface and Ansys CHARGE both self-consistently solve Poisson and electron/hole drift-diffusion equations. COMSOL currently offers finite-volume, logarithmic finite-element, quasi-Fermi, and density-gradient formulations; its finite-volume option is specifically described as providing better current conservation in most cases. These are the appropriate reference class, not a particle or rigid-body engine.

References:

- [COMSOL 6.3 Semiconductor interface](https://doc.comsol.com/6.3/doc/com.comsol.help.semicond/semicond_ug_semiconductor.6.02.html)
- [COMSOL 6.3 discretization and formulation options](https://doc.comsol.com/6.3/doc/com.comsol.help.semicond/semicond_ug_modeling.5.05.html)
- [Ansys CHARGE solver introduction](https://optics.ansys.com/hc/en-us/articles/360034917693-CHARGE-solver-introduction)

## 3. First reference device

The first benchmark is deliberately simple enough to audit:

- silicon, isothermal at 300 K;
- rectangular device with an abrupt planar p-n junction aligned to a mesh interface;
- uniform p and n regions, initially \(N_A=N_D=10^{16}\,\mathrm{cm^{-3}}\);
- full-face ideal ohmic contacts on the two ends;
- electrically insulating semiconductor sidewalls;
- equilibrium plus a bounded DC bias sweep, initially proposed as \(-1.0\) V to \(+0.7\) V;
- no illumination;
- explicit metal contacts and a closed lead/return path when magnetic-field results are requested.

The exact dimensions, material parameter set, recombination lifetimes, contact geometry, and permitted bias envelope must be frozen in a versioned benchmark specification before numerical comparisons begin.

This geometry has an intentionally 1D transport solution when the contacts and sidewalls are ideal. We will use that symmetry to prove 1D/2D/3D agreement. The early 3D view may extrude the validated 1D result, prominently labelled **symmetry extrusion**. A later gate solves the tetrahedral 3D device directly. Finite contacts and genuinely 3D edge effects come only after the symmetric benchmark passes.

## 4. Governing semiconductor model

Let \(q>0\) be the elementary charge, \(\psi\) the electrostatic potential, and \(\mathbf{E}=-\nabla\psi\). The baseline is the coupled Poisson and bipolar drift-diffusion system:

\[
-\nabla\cdot(\epsilon\nabla\psi)
=q\left(p-n+N_D^+-N_A^-+N_{\mathrm{trap}}^+-N_{\mathrm{trap}}^-\right),
\]

\[
\mathbf{J}_n=q\mu_n n\mathbf{E}+qD_n\nabla n,
\qquad
\mathbf{J}_p=q\mu_p p\mathbf{E}-qD_p\nabla p,
\]

\[
\frac{\partial n}{\partial t}=\frac{1}{q}\nabla\cdot\mathbf{J}_n+G_n-R_n,
\qquad
\frac{\partial p}{\partial t}=-\frac{1}{q}\nabla\cdot\mathbf{J}_p+G_p-R_p.
\]

The first release is stationary DC, so the time derivatives vanish. The required outputs include \(n\), \(p\), charge density, \(\psi\), \(\mathbf{E}\), \(\mathbf{J}_n\), \(\mathbf{J}_p\), and \(\mathbf{J}=\mathbf{J}_n+\mathbf{J}_p\).

Important semantics:

- \(\mathbf{J}_n\) is conventional electron current; physical electron drift is in the opposite direction.
- Net charge is not \(-qn\); holes, ionized dopants, and enabled traps contribute.
- At equilibrium under Maxwell-Boltzmann assumptions, \(np=n_i^2\) and the Fermi level is spatially constant.
- The Einstein relation \(D=\mu k_BT/q\) is valid for the nondegenerate baseline. A generalized relation is required with Fermi-Dirac statistics.

### Material-model ladder

Each rung is separately testable and selectable; models cannot be mixed implicitly.

1. **Numerical benchmark model:** Maxwell-Boltzmann statistics, full dopant ionization, constant mobility, fixed \(\epsilon\), fixed \(n_i\), and controlled SRH recombination. This is for analytic and cross-solver verification, not a universal “real silicon” claim.
2. **Realistic moderate-doping silicon:** source-provenanced temperature- and doping-dependent mobility, consistent \(n_i(T)\), SRH plus Auger and radiative recombination where relevant, and surface recombination when the geometry needs it.
3. **Degenerate/heavily doped regime:** Fermi-Dirac statistics, incomplete ionization where relevant, band-gap narrowing, and a generalized Einstein relation.
4. **High-field/nanoscale extensions:** field-dependent mobility, impact ionization, tunnelling, density-gradient quantum correction, hydrodynamic transport, or Schrödinger-Poisson. These are out of the first release and must not be mimicked by display effects.

The drift-diffusion validity envelope excludes ballistic transport and strong quantum confinement. Reverse-breakdown, tunnelling, extreme forward injection, and significant self-heating are also excluded until their corresponding models are implemented and validated.

## 5. Electric and magnetic fields

### Electric field

The electrostatic field is derived from the solved potential using the same discrete basis/flux reconstruction as the solver. The browser must not estimate \(\mathbf{E}\) by finite-differencing rendered colors or resampled pixels.

For stationary device transport, the electrostatic solve is two-way coupled to carrier density through Poisson's equation.

### Magnetic field

For DC, the first magnetic model is a one-way magnetostatic coupling from the converged total conventional current to a magnetic vector-potential solve:

\[
\nabla\times\left(\mu^{-1}\nabla\times\mathbf{A}\right)=\mathbf{J},
\qquad
\mathbf{B}=\nabla\times\mathbf{A},
\]

with an explicit gauge condition and a sufficiently large surrounding air domain or a validated open-boundary treatment.

The source current must be divergence-free across the complete model. Consequently, a diode crop with current entering one terminal and leaving the other is not a complete magnetostatic model: contacts, leads, and the return conductor must close the circuit. The semiconductor contributes \(\mathbf{J}_n+\mathbf{J}_p\); metal regions contribute their conduction current. The magnetic solve is unavailable until this path is defined.

At DC there is no displacement-current contribution. Transient or AC work later requires a consistent quasistatic/full-Maxwell decision and displacement current. External magnetic-field feedback, Hall transport, and magnetoresistance are also later two-way couplings; the diode's self-field is initially an output only.

COMSOL's coupled magnetic/electric formulation likewise solves vector and scalar potentials with current continuity, and its vector-potential formulation obtains \(\mathbf{B}\) as \(\nabla\times\mathbf{A}\):

- [Magnetic and Electric Fields interface](https://doc.comsol.com/6.3/doc/com.comsol.help.edis/edis_ug_acdc.7.32.html)
- [Magnetic vector-potential formulation](https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_theory.05.21.html)
- [Gauge fixing and current continuity](https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_theory.05.62.html)

## 6. Numerical design

### Semiconductor discretization

Accepted integration architecture:

- DEVSIM owns the primary finite-volume semiconductor discretization, Scharfetter-Gummel currents, nonlinear solve, and its native 1D mesh;
- project code owns frozen benchmark specifications, explicit unit conversion, thin solver adapters, immutable field bundles, independent diagnostics, and the viewer;
- Gmsh supplies reproducible conformal meshes when the first 2D integration makes an external mesh seam meaningful;
- ChargeTransport.jl/VoronoiFVM.jl supplies the independent semiconductor reference path rather than sharing DEVSIM's discretization;
- MFEM supplies the later compatible magnetostatic discretization;
- Charon is an optional additional oracle only if its build can be pinned and reproduced;
- PETSc is introduced only for a future accepted integration whose owning solver does not already supply the required scalable algebra.

The project does not reimplement a PDE discretization, mesh generator, Newton method, sparse solver, or streamline integrator merely to avoid an adapter. A custom numerical core requires a demonstrated integration gap and a separate approved architecture decision.

We will not assume that a 1D Scharfetter-Gummel construction or DEVSIM integration transfers unchanged to an arbitrary tetrahedral mesh. The 3D formulation remains an evidence-driven design gate, with current conservation, positivity, convergence, reference agreement, upstream solver capability, and mesh restrictions deciding the route.

- [Gmsh reference manual](https://gmsh.info/doc/texinfo/gmsh.html)
- [PETSc SNES nonlinear solvers](https://petsc.org/main/manual/snes/)
- [DEVSIM source and documentation](https://github.com/devsim/devsim)
- [COMSOL 6.3 semiconductor meshing guidance](https://doc.comsol.com/6.3/doc/com.comsol.help.semicond/semicond_ug_modeling.5.23.html)

### Magnetic discretization

Use an edge-element vector-potential formulation, not nodal interpolation of \(\mathbf{A}\), to respect the curl/divergence structure. Include metal conductors, air, gauge handling, open-boundary/domain-size studies, and transfer of current that preserves integrated terminal current.

## 7. System architecture

```text
versioned model specification
        -> geometry and conformal mesh
        -> semiconductor solve
        -> conservation and convergence report
        -> optional closed-circuit magnetic solve
        -> immutable field bundle
        -> Three.js scientific visualization client
```

The field bundle is the contract between solver and viewer. It contains:

- mesh nodes, elements, material regions, boundaries, and contacts;
- raw scalar/vector fields with units, component names, association, and basis order;
- bias/time index and material/model provenance;
- solver residuals, iteration history, current balance, mesh metrics, and warnings;
- exact min/max and recommended display transform, without overwriting raw values.

Raw solver data remains double precision for analysis and probes. GPU buffers may use centered/scaled 32-bit coordinates and field values for rendering, with the conversion recorded and tested. Derived slices, isosurfaces, glyphs, and streamlines come from the field bundle, never from invented animation state.

Proposed client stack: TypeScript and Three.js with custom scientific shaders. Three.js's current `WebGPURenderer` uses WebGPU when available and can fall back to WebGL 2, but renderer selection will be benchmarked rather than assumed: [Three.js WebGPURenderer](https://threejs.org/docs/pages/WebGPURenderer.html).

## 8. Visualization scope

The following layers are independently selectable and can be clipped by arbitrary planes:

- sample surface, semiconductor regions, junction, contacts, leads, and doping type;
- \(n\), \(p\), net charge density, potential, recombination rate, and doping;
- \(E_x,E_y,E_z,|\mathbf{E}|\);
- \(J_{n,x/y/z}\), \(J_{p,x/y/z}\), total-current components and magnitudes;
- \(B_x,B_y,B_z,|\mathbf{B}|\).

Display modes:

- mesh-faithful surface coloring;
- scalar cut planes with numeric probe readout;
- isosurfaces;
- true volume rendering for appropriate scalar grids, with the resampling resolution and error disclosed if an unstructured field is resampled;
- vector glyphs with separate color and length scales;
- field/current streamlines integrated through the solved vector field;
- 1D plots along a user-defined line and terminal I-V plots.

Electron density defaults to a logarithmic color scale because it spans many orders of magnitude. The legend always shows physical values and units. Vector arrow scale and volume opacity are presentation controls only and are visibly marked as such. Absolute values remain available at the cursor. Any animated tracers, if added later, are labelled stream tracers and are never presented as literal electrons or as the density itself.

## 9. Verification and acceptance gates

No milestone advances solely because its image looks plausible.

### Gate A: equations and units

- automated dimensional checks and SI-only solver internals;
- tests for Bernoulli-function evaluation over small and large arguments;
- positivity of \(n\) and \(p\);
- equilibrium mass action, constant Fermi level, bulk neutrality, and zero terminal current;
- correct built-in-potential relationship for the nondegenerate abrupt junction;
- method-of-manufactured-solutions tests for Poisson and continuity operators.

### Gate B: conservation and convergence

- integrated current entering and leaving differs by less than \(10^{-6}\) relative for nonzero-current cases;
- element/dual-cell continuity residual maps show no hidden junction or contact source;
- successive mesh refinement changes terminal current by less than 0.5% in the declared operating envelope;
- key field norms and line probes converge at the expected order;
- tightening nonlinear and linear tolerances changes reported observables by less than one tenth of the mesh-error budget.

Sharp interface/contact field extrema are assessed with integral norms and probes away from mathematical singularities, not misleading pointwise maxima.

### Gate C: independent references

- reproduce the same model independently in ChargeTransport.jl/VoronoiFVM.jl with identical material functions and boundary conditions;
- add Charon comparison only if its full environment is pinned and reproducible;
- compare potential, \(\log_{10}n\), \(\log_{10}p\), current-density profiles, and terminal I-V after interpolation to a common sampling grid;
- initial acceptance targets: potential within 1 mV in the max norm, carrier density within 0.02 decades away from numerical floors, and terminal current within 1% over the nonzero-current benchmark range;
- store versioned reference inputs, outputs, comparison scripts, and reports in reproducible local run bundles.

Analytic depletion and Shockley-diode expressions are sanity checks within their own approximations; they are not treated as exact truth where those approximations fail.

### Gate D: magnetic solve

- verify \(\nabla\cdot\mathbf{B}\) and Ampère-loop residuals;
- match analytic fields for a long straight conductor and a closed current loop;
- demonstrate air-domain/open-boundary convergence;
- prove equal integrated current across semiconductor/contact/lead interfaces;
- require less than 1% change in selected \(\mathbf{B}\) probes and norms under mesh/domain refinement.

### Gate E: visualization fidelity

- probes in the viewer match raw solver values within the declared float/render tolerance;
- component selection, units, log transforms, and sign conventions have automated tests;
- slices and isosurfaces are tested on analytic scalar/vector fields;
- screenshots are secondary regression evidence, never the physics acceptance test.

The numeric thresholds above are initial engineering targets. Benchmark evidence may tighten them; relaxing them requires a documented error-budget decision.

## 10. Delivery sequence

1. **Physics contract and benchmark data:** freeze the canonical diode, conventions, material parameters, validity envelope, and independent reference-solver route.
2. **Verified 1D stationary integration:** DEVSIM equilibrium and DC sweep, diagnostics, analytic tests, mesh convergence, and independent open-source reference comparison.
3. **First Three.js viewer:** honest symmetry extrusion; selectable sample, \(n\), \(p\), charge, potential, \(\mathbf{E}\), and current; exact probes and plots.
4. **2D and 3D semiconductor solve:** cross-dimensional symmetry test first, followed by finite-contact edge effects and scalable data loading.
5. **Closed-circuit magnetostatics:** contacts/leads/return path, surrounding air, \(\mathbf{B}\) components, analytic and reference validation.
6. **Realistic silicon model pack:** mobility, recombination, statistics, band-gap/incomplete-ionization options, each with provenance and regression cases.
7. **Extensions only as demanded:** transient/AC, thermal coupling, breakdown, quantum correction, optical generation, heterojunctions, or magnetic feedback.

## 11. Explicitly out of the first release

- atomistic electronic structure or wavefunctions;
- ballistic or full-Boltzmann transport;
- avalanche breakdown and tunnelling;
- self-heating and electrothermal runaway;
- optical generation;
- traps, radiation damage, and stochastic noise beyond the benchmark's declared SRH model;
- heterojunctions and compound-semiconductor band offsets;
- arbitrary CAD and an unrestricted material library;
- visual “electrons” whose count or speed purports to represent density or drift velocity.

## 12. Accepted and open decisions

Accepted on 2026-07-16:

1. Development and acceptance use open-source solvers only; COMSOL and Ansys access is neither assumed nor required.
2. The architecture integrates established solvers rather than reimplementing their numerical cores.
3. The first tracer is the idealised 1D silicon benchmark frozen in `benchmarks/pn-junction-1d-v0.json`, solved locally by DEVSIM at equilibrium and +0.1 V.
4. Its first 3D view is explicitly labelled symmetry extrusion, and Gmsh/ChargeTransport enter subsequent mesh/reference milestones.

Still open for later milestones:

1. The first fabrication-specific parameter set and calibration data.
2. Whether eventual native solves run only locally or may run on a server.
3. Whether the requested magnetic field is self-field, applied field, or both; self-field work also requires a physical lead and return geometry.

## 13. Definition of done for the first trustworthy release

The release is done when a user can load the frozen silicon p-n diode, select an allowed DC bias, and inspect sample geometry, electron/hole densities, charge, potential, electric field, electron/hole/total current, and the closed-circuit magnetic field in 3D; every probe has units and provenance; all solves meet the recorded conservation and convergence criteria; and the complete benchmark matches the independent reference within the accepted error budget.
