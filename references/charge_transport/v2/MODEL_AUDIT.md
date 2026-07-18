# ChargeTransport v2 model-equivalence audit

Audit date: 2026-07-16. This audit precedes the v2 numerical result. It checks
the frozen DEVSIM production mapping against ChargeTransport.jl 1.8.0 source at
commit `e2148fe06dd40cee3625607ee24379c53b00d464`; it does not use a visual fit
or alter a threshold.

## Constants, temperature, and units

- Both paths consume `T = 300 K`, `q = 1.6e-19 C`,
  `k_B = 1.3806503e-23 J/K`, `epsilon_r = 11.1`, and the benchmark vacuum
  permittivity. The ChargeTransport adapter constructs its `Constants` object
  from those exact values rather than accepting updated package defaults.
- ChargeTransport receives SI geometry, carrier density, mobility,
  permittivity, lifetime, current density, and potential. DEVSIM converts only
  at its declared centimetre boundary. Its explicit `V_t = k_B T / q` and
  ChargeTransport's source expressions use the same frozen `k_B`, `T`, and
  `q`; no alternate thermal voltage was found.
- Benchmark physical parameters remain Float64 by contract. `Double64` is
  confined to VoronoiFVM unknown storage, assembly, and algebra through the
  officially supported `valuetype` keyword.

## Statistics, bands, and density closure

- Both paths use Maxwell-Boltzmann statistics and the same
  `n_i = 1e16 m^-3` closure.
- The benchmark deliberately does not freeze a band gap or effective
  density-of-states pair. The reference sets `Nc = Nv = ni` and
  `Ec = Ev = 0` in both regions, which preserves `n p = ni^2` without adding
  unfrozen silicon parameters. Region parameters are otherwise identical.
- Electron and hole charge numbers are `-1` and `+1`; conventional current is
  converted once from VoronoiFVM's left-zero/right-one test-function
  orientation into repository `+x`.

## Doping and mesh association

- Both paths use complete ionisation, abrupt `Na = Nd = 1e22 m^-3`, p-type on
  the x-min side and n-type on the x-max side. The ChargeTransport mesh has
  cell regions meeting exactly at `x = 2 um`; the production adapter builds
  equivalent abrupt acceptor/donor node models in DEVSIM.
- The value assigned at the single mathematical junction node is an
  implementation association detail. The v1 reverse carrier maxima occur
  80 nm away from the junction, not at that node, so no evidence supports a
  model correction here. The v2 study instead tests the independent mesh
  trend directly.

## Contacts and voltage convention

- Both boundaries are ideal ohmic. ChargeTransport's pinned
  `OhmicContactDirichlet` source fixes electron and hole quasi-Fermi potentials
  to the applied contact voltage and electrostatic potential to its equilibrium
  value plus that voltage.
- The anode is x-min, cathode x-max, cathode remains `0 V`, and every state uses
  `V_anode - V_cathode`. Hidden continuation points are solver aids only and
  are never exported as frozen states.

## SRH recombination

- Both paths enable SRH only, with `tau_n = tau_p = 1e-5 s` and
  `n1 = p1 = ni`; Auger and radiative terms are disabled.
- ChargeTransport's pinned `addRecombination!` source reads the configured
  electron/hole lifetimes and trap densities and forms the SRH denominator
  `tau_p (n + n1) + tau_n (p + p1)`. This matches the DEVSIM parameter deck.
  No statistics/mobility/recombination rung mismatch was found.

## Audit conclusion

No genuine material, thermal-voltage, contact, sign, or SRH mapping correction
is supported by the source audit. V1's carrier mask excluded zero of 201
samples in every state, so the five reverse failures are not floor-dominated.
V2 therefore changes only the independent mesh resolution and adds the worst
reverse state to the convergence study. The full 11-state solve is authorized
only if the predeclared screen shows strict downward electron/hole error trends
and both fall below the unchanged `0.02`-decade gate.
