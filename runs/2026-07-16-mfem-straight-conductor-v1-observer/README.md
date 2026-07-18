# MFEM straight-conductor v1 read-only observer image

This package records the reproducible build and container-native describe probe
for the compatible-observable postprocessor. It does not contain a mesh or a
field, and no magnetostatic equation was assembled or solved.

The first default BuildKit rebuild exposed a changing attestation-manifest ID
despite identical source, config, and layers. The canonical target therefore
uses `--provenance=false`; two consecutive network-disabled rebuilds produced
the exact image ID recorded in `observer-build.json`.

Reproduce and recheck the source-labelled image, executable bytes, and declared
no-solve capabilities with `make mfem-straight-v1-observer-image`.
