# Conventions

Status: frozen for the accepted 1D contracts and the bounded 2D symmetry-v2
acceptance contract, 2026-07-16.

## Coordinates and contacts

- The device axis is `x`, increasing from the p-type anode to the n-type
  cathode.
- The anode is the `x-min` contact and the cathode is the `x-max` contact.
- Applied voltage is `V_anode - V_cathode`; positive voltage is forward bias.
- DEVSIM's native 1D centimetre coordinates are converted once at the adapter
  boundary. Field bundles use metres.

## Charge, potential, and current

- `q > 0` denotes the elementary charge magnitude.
- Electrostatic field is `E_x = -d(psi)/dx` and is positive in the `+x`
  direction.
- `J_n` and `J_p` are conventional current densities. Electron drift is
  opposite to `J_n`.
- Net doping is `N_D - N_A`; p-type material therefore has negative net
  doping.
- Space charge is `rho = q * (p - n + N_D - N_A)` for this fully ionised,
  trap-free charge model.
- DEVSIM edge currents are oriented from edge node 0 to edge node 1. The
  adapter preserves that orientation and converts `A/cm^2` to `A/m^2`.
- In 2D, a raw DEVSIM edge projection is multiplied by that edge's Cartesian
  unit-vector component only when a Cartesian component is requested. Its raw
  signed tangent value and edge orientation remain available in the bundle.
- Contact currents use DEVSIM's outward-contact convention. The anode and
  cathode totals therefore have opposite signs for the same through-current.

## Field association and interpolation

- Carrier densities, doping, charge density, potential, and SRH rate are
  node-associated, first-order scalar fields.
- Electric field and carrier/total current density are edge-associated,
  piecewise-constant scalar fields in 1D.
- In 2D, carrier densities, doping, charge density, potential, and SRH rate
  remain first-order node fields. Raw electric-field and current projections
  are global-edge-associated, piecewise-constant tangent scalars. Cartesian
  `x,y` vectors produced by DEVSIM's `element_from_edge_model` are
  element-edge-associated post-processing samples in triangle-major local-edge
  order; they are not relabelled as node or cell fields.
- The browser linearly interpolates node-associated probe values in physical
  `x`. It never derives electric field or current from rendered data.
- Electron and hole density colours use `log10` only as a display transform;
  the bundle retains untransformed float64 values.

## Solver and export precision

- DEVSIM extended model, equation, and solver precision are mandatory for this
  benchmark. This removes the double-precision equilibrium-current floor that
  otherwise dominates the +0.1 V conservation check.
- The solver's extended values are deliberately rounded once to IEEE 754
  float64 at the field-bundle boundary. The viewer and validation tolerances
  are defined on those exported values.
- Relative terminal balance is not used at equilibrium, where the true current
  is zero. Equilibrium uses an absolute current-density threshold.
- The 2D transverse-potential metric is the maximum within-clustered-`x` node
  range. V1's `1e-12 V` bound is retained with its rejected tracer. Before the
  v2 solve, the refinement/repeat/tolerance controls froze a `1e-11 V` bound:
  1.8915 times the observed `5.286771020962533e-12 V` numerical floor and
  `1e8` below the unchanged `1 mV` cross-dimensional potential budget.
- Cross-dimensional 2D electric-field acceptance uses exact overlap
  integration over the union of the piecewise-constant 2D centreline and 1D
  edge partitions. Exact voltage-drop integrals over the declared off-contact
  and junction intervals are a second gate. V1's ownership-phase point probes
  remain diagnostic history and are not silently reinterpreted.

## Visualisation semantics

- The 3D slab is derived presentation geometry and must always be labelled
  **symmetry extrusion**.
- Its transverse dimensions are display context from the benchmark, not a 3D
  semiconductor solve.
- A bundle whose validation status is not `accepted` must not render.
