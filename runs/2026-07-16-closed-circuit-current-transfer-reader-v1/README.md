# Closed-circuit current-transfer reader/API v1

Status: **accepted at reader/API preflight only** (40/40
gates). The current transfer contract SHA-256 is
`bfe1e6f072e31174edfba6161aea8923a31f3e470aaf92767bc38a66c1272c3e` and the immutable nominal
mesh SHA-256 is `a555aedb58c45e71d3b9b5b991ddf86eebd601c68fc51fbe6ac4dc65bcde17d2`.

Pinned MFEM 4.9 loaded 13 volume attributes and 14 named-face attributes,
reopened the twelve two-owner interfaces plus conductor/air and air/outer
faces, and instantiated the declared RT(1) and L2(1) spaces. It created no
submesh, GridFunction, form, matrix, operator, assembly, or solve.

This hash-distinct run preserves the older API-preflight bytes. It refreshes
only the reader/compiler seam against the current fixture and immutable
mesh-seam-v1. It cannot activate current transfer without an accepted direct-3D
semiconductor source.

Producing command:

```sh
uv run --frozen python -m physics_visualisations.mfem_current_transfer_reader_v1 generate --benchmark benchmarks/mfem-current-transfer-reader-api-v1.json --output-dir runs/2026-07-16-closed-circuit-current-transfer-reader-v1
```
