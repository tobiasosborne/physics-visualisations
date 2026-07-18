# Dependency and source record

Retrieved and checked on 2026-07-16. Lockfiles are the executable version
record; this document records why each dependency exists and its boundary.

## DEVSIM

- Version: 2.10.0, released 2025-10-11.
- Source: <https://github.com/devsim/devsim> and
  <https://pypi.org/project/devsim/2.10.0/>.
- License: Apache-2.0; the official examples are explicitly covered by the
  same license.
- Role: primary 1D and bounded 2D drift-diffusion finite-volume solver,
  including Scharfetter-Gummel currents, Newton solve, SRH model, Gmsh mesh
  import, and its supported element-from-edge vector reconstruction.
- Supported contract used here: Python 3.12, stationary DC, 1D/2D, extended
  model/equation/solver precision, direct linear solve, and float64 export.
- Official source snapshot inspected: commit
  `58a9a87083db00c6cadc0b4011c801db2cec5844`.
- Packaged source hashes:
  - `simple_physics.py`:
    `c1f66b11df7d1b96f41f123b9c5841681655438fc17e13e60906274f7d99490f`
  - `simple_dd.py`:
    `a3afeeb73a00199f481608587465ad42b453c715cdcb409240d6742574d0d91d`
- Replacement boundary: `adapters/devsim` semantics are represented by the
  project field-bundle contract; another solver must implement that contract
  rather than leak its native dump into the viewer.

The tracer uses the official example's deliberately simple numerical constants
(`epsilon_r=11.1`, `n_i=1e10 cm^-3`, `mu_n=400 cm^2/(V s)`,
`mu_p=200 cm^2/(V s)`) so the model deck is auditable against the installed
package. These are numerical benchmark values, not a claim about a universal
300 K silicon parameter set.

The 2D acceptance path does not replace any DEVSIM discretisation. Gmsh owns
the fine triangular mesh; DEVSIM owns Poisson, continuity, Scharfetter-Gummel
fluxes, nonlinear algebra, terminal currents, and `element_from_edge_model`.
Project code owns SI/native conversion, content-addressed inputs, field
associations, exact overlap/integral comparisons, and fail-loud acceptance.
The recorded double-precision fine-mesh control could not satisfy the inherited
potential-solve tolerance, while extended repeat and tightened-tolerance runs
reproduced the selected observables. Extended precision therefore remains a
measured requirement rather than a convenience flag.

## Python support

- `jsonschema==4.26.0` (MIT): Draft 2020-12 contract validation.
- `pytest==9.1.1` (MIT): local tests.
- `ruff==0.15.21` (MIT): formatting/lint gate.
- `hatchling==1.31.0` (MIT): Python package build backend.
- `uv==0.9.27` is the local environment/lock runner; it is an operator tool,
  not an imported runtime dependency.

## Independent semiconductor reference

- Julia `1.12.5`, ChargeTransport.jl `1.8.0` (AGPL-3.0, release commit
  `e2148fe06dd40cee3625607ee24379c53b00d464`), and VoronoiFVM.jl `3.5.0`
  (MIT, release commit `3a6a837552919b06b3ab113de82dd4cef36bf1a4`).
- DoubleFloats.jl `1.9.4` (MIT, release commit
  `49fd89d7777eb60289a8f9ca780a40bf903770c6`, package-tree hash
  `89c7163dba73e6b165179ae817c1e6c1d4109818`). Exact direct and transitive
  versions are pinned independently in
  `references/charge_transport/v1/Manifest.toml`.
- Primary sources: the official ChargeTransport and VoronoiFVM repositories
  and releases linked from `references/charge_transport/README.md`, plus the
  [DoubleFloats repository](https://github.com/JuliaMath/DoubleFloats.jl) and
  its `v1.9.4` release.
- Role: a separate stationary 1D drift-diffusion reference, with
  ChargeTransport owning semiconductor model assembly and VoronoiFVM owning
  the finite-volume discretisation, Scharfetter-Gummel flux, sparse algebra,
  and nonlinear solve. It does not share DEVSIM discretisation code.
- Precision policy: benchmark parameters remain the frozen declared Float64
  constants, while VoronoiFVM unknowns, residual assembly, and linear algebra
  use its supported `valuetype=Double64` seam. The official VoronoiFVM
  higher-precision example exercises the same seam. On an identical 33-node
  diode, Float64 failed the `1e-6` current-uniformity gate at `2.493e-3` while
  Double64 passed at `3.215e-16`; terminal current changed by only `8.81e-6`
  relative. This makes Double64 a measured conservation requirement, not an
  unsupported accuracy claim.
- Failure semantics: nonconvergence and non-finite values abort atomically;
  local conservation, mesh stability, exact state coverage, and cross-solver
  gates determine acceptance. The first full 701-node sweep is deliberately
  rejected at `runs/2026-07-16-charge-transport-v1-rejected/`: five
  reverse-bias carrier gates exceed the unchanged `0.02`-decade limit, worst
  `0.0267254323` decades at -0.5 V.
- Licensing boundary: ChargeTransport's AGPL-3.0 implementation remains a
  separate local reference process and is not linked into the browser or the
  Apache-2.0 DEVSIM adapter. Redistribution or service deployment needs a
  specific license review.
- Replacement boundary: another reference must consume the frozen benchmark,
  retain SI/convention semantics, independently solve the same state set, and
  reproduce the machine-readable local and cross-solver report contract.

The successor v2 evidence changes only the independent mesh resolution. Its
701-to-1,341-node reverse-bias screen shows strict error reduction with zero
carrier-floor exclusions, then its full 11-state report passes 149/149 gates.
The accepted exact sources, lock, logs, samples, error profile, model audit,
report, and checksums are at
`runs/2026-07-16-charge-transport-v2-accepted/`. This supports the bounded
frozen benchmark and bias envelope; it is not a general ChargeTransport or
DEVSIM accuracy claim.

## Provenance-backed silicon model inputs

The additive `silicon-moderate-doping-v1` pack is frozen separately from the
accepted numerical benchmark. Its schema, SI evaluators, source-specific
validity envelopes, and adapter boundaries are documented in
`docs/SILICON_MODEL_PACK.md`. No accepted benchmark or field bundle loads the
pack implicitly.

Primary material sources and exact use are:

- Arora, Hauser, and Roulston (1982),
  <https://doi.org/10.1109/T-ED.1982.20698>: empirical low-field electron and
  hole mobility versus total ionised doping and temperature. The pack records
  the approximate 250--500 K, up-to-`1e20 cm^-3`, and +/-13% fit envelope; its
  combined moderate-doping contract is intentionally narrower.
- Misiakos and Tsamakis (1993), <https://doi.org/10.1063/1.354551>: the
  `78--340 K` measured intrinsic-density temperature expression. Altermatt et
  al. (2003), <https://doi.org/10.1063/1.1529297>, supplies the consistent
  `9.65e9 cm^-3` 300 K reference used for explicit shape-preserving
  normalisation.
- Shockley and Read (1952), <https://doi.org/10.1103/PhysRev.87.835>, and Hall
  (1952), <https://doi.org/10.1103/PhysRev.87.387>: the single-level SRH form.
  V1's explicit effective lifetimes and midgap trap are numerical regression
  inputs, not fabrication-calibrated defect data.
- Dziewior and Schmid (1977), <https://doi.org/10.1063/1.89694>: the traditional
  300 K Auger coefficients. Richter et al. (2012),
  <https://doi.org/10.1103/PhysRevB.86.165202>, is used to report those values
  and their limitations. Richter's advanced Coulomb-enhanced model is not a
  v1 default or fallback.
- Trupke et al. (2003), <https://doi.org/10.1063/1.1610231>: the fixed
  `4.73e-15 cm^3/s` radiative coefficient at 300 K.

DEVSIM integration uses its supported symbolic node/edge models and existing
Scharfetter--Gummel current seam; ChargeTransport integration maps the same SI
inputs to its supported region mobility and built-in SRH/Auger/radiative
parameters. Project code evaluates formulas, performs explicit unit conversion,
and rejects out-of-domain inputs. It does not implement a transport
discretisation or nonlinear solver. The current evidence is API/evaluator-level
only: there is no model-rung PDE solve or cross-solver acceptance artifact.

## Gmsh geometry support

- Version: 4.15.2, released 2026-03-24.
- Source and release material: <https://gmsh.info/>,
  <https://gmsh.info/doc/texinfo/>, and
  <https://gmsh.info/src/gmsh-4.15.2-source.tgz>.
- License: GPL-2.0-or-later with Gmsh's documented linking exception. The
  Python wheel remains an optional geometry dependency and is not vendored.
- Reproducible installation: `uv sync --group geometry --frozen`; the exact
  wheel selection and hash are recorded by `uv.lock`.
- Role: planar transfinite geometry plus bounded OpenCASCADE volume geometry,
  named physical groups, and first-order triangle/tetrahedron export for the
  2D symmetry solve and 3D topology/import control. Gmsh owns geometry and
  meshing; project code only fixes inputs, audits its exchange format, and
  probes the supported DEVSIM import.
- Used capability: two-dimensional conformal planar geometry and
  three-dimensional two-volume box fragmentation in SI metres, first-order
  lines/triangles/tetrahedra, ASCII MSH 2.2, Python 3.12, one thread. The
  asserted MSH header is `2.2 0 8`; its final field records the 8-byte
  floating-point/data size, not an integer width. The 3D artifact proves only
  positively oriented topology and DEVSIM region/contact import; it makes no
  semiconductor-solve or general unstructured-mesh acceptance claim.
- Determinism policy: fixed entity and physical tags, disabled configuration
  files, explicit options, one meshing thread, byte hashing, and a two-run
  byte-identity test. The audit retains raw coordinates and clusters only the
  nominal structured-coordinate count at the frozen `1e-17 m` tolerance,
  because transfinite interpolation introduces sub-attometre row-to-row
  roundoff.
- Failure semantics: Python API errors propagate; project validation then
  reopens the written file and rejects format, group, count, spacing, topology,
  or non-positive triangle/tetrahedron-orientation mutations before DEVSIM can
  consume it.
- Compatibility limit: DEVSIM 2.10.0 rejects Gmsh's default MSH 4.1 format.
  The adapter therefore sets and independently asserts ASCII MSH 2.2. `Bulk`,
  `Anode`, and `Cathode` are attached during each DEVSIM import probe;
  `Junction` and `Sidewalls` remain asserted physical geometry identities and
  are not misrepresented as extra solver contacts or material interfaces.
- Replacement boundary: a different geometry generator must consume the
  frozen mesh specification and reproduce the physical-group, topology,
  orientation, metric, hash, and DEVSIM import contracts. No PDE code depends
  on the Gmsh API directly.

## Viewer support

- `three==0.185.1` (MIT): 3D renderer; project code owns the scientific data
  mapping and probes.
- `vite==8.1.4` (MIT): local development/build server.
- `typescript==6.0.3` (Apache-2.0): typed client implementation. The 7.0.2
  native compiler was evaluated and rejected because it failed to terminate
  while checking the pinned Three.js declarations on this workload.
- `vitest==4.1.10` (MIT): client unit tests.
- `@playwright/test==1.61.1` (Apache-2.0): real-browser smoke gate.
- `@types/three==0.185.1` (MIT): Three.js declarations.
- `@types/node==24.13.3` (MIT): Node 24 declarations used by tests/config.

The viewer intentionally starts on Three.js `WebGLRenderer`, whose current
official contract requires WebGL 2. Renderer selection can be revisited only
with measured feature and browser evidence.

Playwright reports this host distribution as unsupported and installs its
Ubuntu 24.04 fallback Chromium build. That fallback completed the WebGL2 smoke
test; browser revision details remain in Playwright's pinned package contract.
