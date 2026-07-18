# Silicon moderate-doping model pack v1

Status: additive model-input contract; no semiconductor acceptance claim,
2026-07-16.

The versioned SI specification is
`model-packs/silicon-moderate-doping-v1.json`; its schema is
`schemas/silicon-model-pack.schema.json`. The accepted numerical benchmark and
every artifact derived from it remain unchanged. Nothing loads this pack
implicitly.

## Claim and combined envelope

This pack provides source-provenanced, pure material evaluators and explicit
adapter mappings for bulk crystalline silicon. It is not a fabrication
calibration, a new accepted benchmark, or evidence of DEVSIM/ChargeTransport
agreement with these models enabled.

The combined v1 model is deliberately narrow:

- isothermal at exactly `300 K`;
- total fully ionised dopant density
  `N = N_D + N_A <= 1e24 m^-3` (`1e18 cm^-3`);
- Maxwell-Boltzmann statistics and complete ionisation;
- low-field bulk mobility;
- explicit effective SRH lifetimes and trap energy;
- traditional Auger plus the fixed 300 K radiative coefficient.

The combined doping bound is narrower than the Arora fit because this pack does
not contain Fermi-Dirac statistics, band-gap narrowing, or incomplete
ionisation. The absence of those models must not be hidden by exercising the
wider empirical mobility range.

Surface recombination, fabrication calibration, Fermi-Dirac statistics,
band-gap narrowing, incomplete ionisation, high-field transport, impact
ionisation, breakdown, tunnelling, quantum correction, and self-heating are
excluded. Richter's advanced Coulomb-enhanced Auger model is also absent from
v1; there is no silent fallback to it.

## Mobility

The low-field Arora form uses total ionised dopant density `N = N_D + N_A`:

```text
mu(T,N) = mu_min(T) + mu_delta(T) / (1 + (N / N_ref(T))^alpha(T))
mu_min(T) = A_min (T / 300 K)^a_min
mu_delta(T) = A_delta T^a_delta
N_ref(T) = A_N (T / 300 K)^2.4
alpha(T) = 0.88 (T / 300 K)^-0.146
```

`N` is converted once from `m^-3` to `cm^-3` for this source expression;
the result is converted once from `cm^2/(V s)` to `m^2/(V s)`. The frozen
coefficients are:

| Carrier | `A_min` | `a_min` | `A_delta` | `a_delta` | `A_N` |
| --- | ---: | ---: | ---: | ---: | ---: |
| electron | 88.0 | -0.57 | 7.4e8 | -2.33 | 1.26e17 cm^-3 |
| hole | 54.3 | -0.57 | 1.36e8 | -2.23 | 2.35e17 cm^-3 |

`A_delta` carries the temperature power required for the absolute-K form.
The empirical source envelope recorded by the contract is `250--500 K`, up to
approximately `1e20 cm^-3`, with a reported fit error of approximately `+/-13%`.
That uncertainty is part of the model; mesh refinement cannot remove it.

Primary source: N. D. Arora, J. R. Hauser, and D. J. Roulston,
[doi:10.1109/T-ED.1982.20698](https://doi.org/10.1109/T-ED.1982.20698).

## Intrinsic carrier density

The measured Misiakos--Tsamakis temperature dependence is retained exactly as
an independently callable raw evaluator:

```text
ni_raw(T) = 5.29e19 (T / 300 K)^2.54 exp(-6726 K / T) cm^-3
```

It rejects extrapolation outside the measured `78--340 K` interval. At 300 K,
this expression gives `9.695570927400054e9 cm^-3`. The default pack evaluator
preserves that measured temperature shape and multiplies it by
`0.9952998201197961`, so that its 300 K value is exactly the Altermatt et al.
reference `9.65e9 cm^-3`. Both the raw value and reconciliation are explicit;
the original formula is not silently rewritten.

Primary sources:

- K. Misiakos and D. Tsamakis,
  [doi:10.1063/1.354551](https://doi.org/10.1063/1.354551).
- P. P. Altermatt et al.,
  [doi:10.1063/1.1529297](https://doi.org/10.1063/1.1529297).

## Bulk recombination

Positive net rate means recombination; negative net rate means generation.
Every term is exactly zero when `n p = ni^2`.

The single-level SRH expression is

```text
n1 = ni exp((E_t - E_i) / (k_B T))
p1 = ni exp(-(E_t - E_i) / (k_B T))
U_SRH = (n p - ni^2) / (tau_p (n + n1) + tau_n (p + p1))
```

V1 explicitly freezes `E_t - E_i = 0 J` and
`tau_n = tau_p = 1e-5 s`. Those lifetimes are numerical regression inputs, not
measured wafer properties. The source contract is the Shockley--Read--Hall
model, [doi:10.1103/PhysRev.87.835](https://doi.org/10.1103/PhysRev.87.835)
and [doi:10.1103/PhysRev.87.387](https://doi.org/10.1103/PhysRev.87.387).

The traditional Auger expression is

```text
U_Auger = (C_n n + C_p p) (n p - ni^2)
C_n = 2.8e-43 m^6/s
C_p = 9.9e-44 m^6/s
```

These are the 300 K Dziewior--Schmid coefficients
([doi:10.1063/1.89694](https://doi.org/10.1063/1.89694)), as reported and
compared with improved physics by Richter et al.
([doi:10.1103/PhysRevB.86.165202](https://doi.org/10.1103/PhysRevB.86.165202)).
Richter shows why the traditional form is not a universal intrinsic-lifetime
model, particularly below the highly doped regime. V1 exposes that limitation
instead of relabelling the traditional coefficients as the advanced model.

The fixed radiative expression is

```text
U_rad = B (n p - ni^2)
B = 4.73e-21 m^3/s at 300 K
```

The evaluator rejects other temperatures. Primary source: T. Trupke et al.,
[doi:10.1063/1.1610231](https://doi.org/10.1063/1.1610231).

## Integration boundaries

`src/physics_visualisations/silicon_models.py` owns the pure SI evaluations and
two thin mappings; it owns no PDE numerics.

For DEVSIM 2.10, `install_devsim_model_pack_models` creates native-centimetre
node expressions, arithmetic edge mobility values, and SRH/Auger/radiative
rate models. It replaces the continuity generation models only when
`replace_continuity_generation=True` is passed explicitly. The test seam
evaluates these DEVSIM expressions on a two-node region and compares them with
the pure SI evaluators. No nonlinear solve is involved.

For ChargeTransport 1.8, `charge_transport_region_mapping` produces SI values
for `Params.mobility`, `recombinationSRHLifetime`,
`recombinationSRHTrapDensity`, `recombinationAuger`,
`recombinationRadiative`, and the supported `set_bulk_recombination` flags.
This mapping is regionwise constant, matching the current two-region abrupt
junction seam. A future spatially graded mobility model would require an
explicit decision about ChargeTransport's nodal parameters and graded flux
approximation; v1 does not make that choice implicitly.

## Evidence and remaining gate

The focused local evidence is:

```sh
.venv/bin/ruff check src/physics_visualisations/silicon_models.py tests/test_silicon_models.py
.venv/bin/pytest -q tests/test_silicon_models.py
```

The tests cover schema and provenance identity, known points, SI/native unit
conversions, source envelopes, positive mobility and intrinsic density,
equilibrium-zero net rates, generation sign, non-finite/negative rejection,
DEVSIM expression agreement, ChargeTransport parameter mapping, and deliberate
coefficient/unit/sign/DOI mutations.

No device solve, model-rung mesh study, or cross-solver comparison has been
performed. Those remain required before a semiconductor result using this pack
can be accepted or shown by the normal viewer path.
