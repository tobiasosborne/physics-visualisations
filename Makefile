SHELL := /bin/bash

BENCHMARK := benchmarks/pn-junction-1d-v0.json
RUN_DIR := runs/2026-07-16-pn-junction-tracer
FIXTURE := viewer/public/data/pn-junction-1d-v0.field-bundle.json
DC_STUDY := benchmarks/pn-junction-1d-dc-study-v1.json
DC_STUDY_RUN_DIR := runs/2026-07-16-pn-junction-dc-study-v1
DC_SWEEP := benchmarks/pn-junction-1d-dc-sweep-v0.json
DC_SWEEP_RUN_DIR := runs/2026-07-16-pn-junction-dc-sweep-v0
DC_SWEEP_FIXTURE := viewer/public/data/pn-junction-1d-dc-sweep-v0.field-bundle.json
MANUFACTURED_V2 := benchmarks/semiconductor-manufactured-operators-v2.json
MANUFACTURED_V2_SHA256 := 1b16b8a9086880098f9c11ed7cc07850beee2b793a9f7ad04f703e9d2b725066
MANUFACTURED_V2_RUN_DIR := runs/2026-07-16-semiconductor-manufactured-operators-v2
MANUFACTURED_V1 := benchmarks/semiconductor-manufactured-operators-v1.json
MANUFACTURED_V1_RUN_DIR := runs/2026-07-16-semiconductor-manufactured-operators-v1
MESH_3D_SPEC := benchmarks/pn-junction-3d-symmetry-mesh-v0.json
MESH_3D_RUN_DIR := runs/2026-07-16-pn-junction-3d-mesh-seam
DIRECT_3D_STUDY := benchmarks/pn-junction-3d-symmetry-study-v1.json
DIRECT_3D_RUN_DIR := runs/2026-07-16-pn-junction-3d-symmetry-study-v1
DIRECT_3D_D0 := benchmarks/pn-junction-3d-geometry-discriminator-v2.json
DIRECT_3D_D0_RUN_DIR := runs/2026-07-16-pn-junction-3d-geometry-discriminator-v2
DIRECT_3D_V3_D0 := benchmarks/pn-junction-3d-topology-discriminator-v3.json
DIRECT_3D_V3_D0_RUN_DIR := runs/2026-07-16-pn-junction-3d-topology-discriminator-v3
DIRECT_3D_V4_D0 := benchmarks/pn-junction-3d-bcc-discriminator-v4.json
DIRECT_3D_V4_D0_RUN_DIR := runs/2026-07-16-pn-junction-3d-bcc-discriminator-v4
CHARGE_TRANSPORT_3D_V2 := benchmarks/pn-junction-charge-transport-3d-tracer-v2.json
CHARGE_TRANSPORT_3D_V2_RUN_DIR := runs/2026-07-16-charge-transport-3d-tracer-v2-rejected-timeout
CHARGE_TRANSPORT_3D_V3 := benchmarks/pn-junction-charge-transport-3d-equilibrium-v3.json
CHARGE_TRANSPORT_3D_V3_RUN_DIR := runs/2026-07-16-charge-transport-3d-equilibrium-v3-screen
CHARGE_TRANSPORT_3D_V4 := benchmarks/pn-junction-charge-transport-3d-equilibrium-v4.json
CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR := runs/2026-07-16-charge-transport-3d-equilibrium-v4-preflight
CHARGE_TRANSPORT_3D_V4_RUN_DIR := runs/2026-07-16-charge-transport-3d-equilibrium-v4-screen
CHARGE_TRANSPORT_3D_V5 := benchmarks/pn-junction-charge-transport-3d-tracer-v5.json
CHARGE_TRANSPORT_3D_V5_EVIDENCE_V1 := benchmarks/pn-junction-charge-transport-3d-tracer-v5-evidence-v1.json
CHARGE_TRANSPORT_3D_V5_RUN_DIR := runs/2026-07-18-charge-transport-3d-tracer-v5-screen
CHARGE_TRANSPORT_3D_V6 := benchmarks/pn-junction-charge-transport-3d-tracer-v6.json
CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR := runs/2026-07-18-charge-transport-3d-tracer-v6-preflight
CHARGE_TRANSPORT_3D_V6_RUN_DIR := runs/2026-07-18-charge-transport-3d-tracer-v6-screen
CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1 := benchmarks/pn-junction-charge-transport-3d-tracer-v6-evidence-v1.json
CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR := runs/2026-07-18-charge-transport-3d-tracer-v6-evidence-v1-preflight
DIRECT_3D_V0_REJECTED_STUDY := benchmarks/pn-junction-3d-symmetry-study-v0.json
DIRECT_3D_V0_REJECTED_RUN_DIR := runs/2026-07-16-pn-junction-3d-symmetry-study-v0
SYMMETRY_2D_V2 := benchmarks/pn-junction-2d-symmetry-v2.json
SYMMETRY_2D_V2_RUN_DIR := runs/2026-07-16-pn-junction-2d-symmetry-v2
CLOSED_CIRCUIT_MESH_SPEC := benchmarks/pn-junction-closed-circuit-mesh-v0.json
CLOSED_CIRCUIT_MESH_RUN_DIR := runs/2026-07-16-closed-circuit-mesh-seam-v1
CURRENT_TRANSFER_CONTRACT := benchmarks/pn-junction-closed-circuit-transfer-v0.json
CURRENT_TRANSFER_READER_V1 := benchmarks/mfem-current-transfer-reader-api-v1.json
CURRENT_TRANSFER_READER_V1_RUN_DIR := runs/2026-07-16-closed-circuit-current-transfer-reader-v1
CURRENT_TRANSFER_READER_V1_IMAGE := physics-visualisations-mfem-current-transfer-reader:v1
DIRECT_3D_INDEX ?=
DIRECT_3D_INDEX_SHA256 ?=
DIRECT_3D_STATE ?= forward-0p1V
CURRENT_TRANSFER_REPORT ?=
CURRENT_TRANSFER_REPORT_SHA256 ?=
MAGNETICS_INDEX ?=
MAGNETICS_INDEX_SHA256 ?=
MAGNETICS_VALIDATION_REPORT ?=
MAGNETICS_VALIDATION_REPORT_SHA256 ?=
COMBINED_ARTIFACT_ROOT ?=
COMBINED_OUTPUT_INDEX ?=
COMBINED_EVIDENCE_DIR ?=
COMBINED_INDEX ?=
MFEM_V6 := benchmarks/mfem-annular-loop-v6.json
MFEM_V6_RUN_DIR := runs/2026-07-16-mfem-annular-loop-v6
MFEM_V7_D0_V3_PRODUCER := benchmarks/mfem-annular-loop-v7-d0-v3-producer-audit.json
MFEM_V7_D0_V3_PRODUCER_RUN_DIR := runs/2026-07-16-mfem-annular-loop-v7-d0-v3-producer-audit
MFEM_ANNULAR_V8_D1_D0_V2 := benchmarks/mfem-annular-loop-v8-d1-topology-d0-v2.json
MFEM_ANNULAR_V8_D1_D0_V2_RUN_DIR := runs/2026-07-16-mfem-annular-loop-v8-d1-topology-d0-v2
MFEM_ANNULAR_V8_D1_D0_V3 := benchmarks/mfem-annular-loop-v8-d1-topology-d0-v3.json
MFEM_ANNULAR_V8_D1_D0_V3_RUN_DIR := runs/2026-07-16-mfem-annular-loop-v8-d1-topology-d0-v3
MFEM_STRAIGHT_V1 := benchmarks/mfem-straight-conductor-v1.json
MFEM_STRAIGHT_V1_OBSERVER_IMAGE := physics-visualisations-mfem-straight-v1-observer:contract-v0
MFEM_STRAIGHT_V1_MESH_D0 := benchmarks/mfem-straight-conductor-v1-mesh-d0.json
MFEM_STRAIGHT_V1_MESH_D0_RUN_DIR := runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0
MFEM_STRAIGHT_V1_MESH_D0_IMAGE := physics-visualisations-mfem-straight-v1-mesh-api-probe:d0
MFEM_V3_REJECTED := benchmarks/mfem-annular-loop-v3.json
MFEM_V3_REJECTED_RUN_DIR := runs/2026-07-16-mfem-annular-loop-v3
MFEM_PROBE_RUN_DIR := runs/2026-07-16-mfem-v4p9-update-probe

.PHONY: \
	help bootstrap generate validate \
	dc-study dc-study-validate dc-sweep-bundle dc-sweep-validate \
	manufactured-v2-preflight manufactured-v2-run manufactured-v2-validate \
	manufactured-v1-rejected-validate \
	symmetry-2d-v2 symmetry-2d-v2-validate mesh-3d mesh-3d-audit \
	direct3d-preflight direct3d-screen direct3d-validate direct3d-conditional-full \
	direct3d-v2-d0-preflight direct3d-v2-d0 direct3d-v2-d0-validate \
	direct3d-v3-d0-preflight direct3d-v3-d0 direct3d-v3-d0-validate \
	direct3d-v4-d0-preflight direct3d-v4-d0 direct3d-v4-d0-validate \
	charge-transport-3d-v2-preflight charge-transport-3d-v2 \
	charge-transport-3d-v2-validate charge-transport-3d-v3-validate \
	charge-transport-3d-v4-preflight charge-transport-3d-v4-preflight-validate \
	charge-transport-3d-v4-screen charge-transport-3d-v4-seal \
	charge-transport-3d-v4-validate \
	charge-transport-3d-v5-contract charge-transport-3d-v5-screen \
	charge-transport-3d-v5-seal charge-transport-3d-v5-validate \
	charge-transport-3d-v5-evidence-v1-contract \
	charge-transport-3d-v5-evidence-v1-seal \
	charge-transport-3d-v5-evidence-v1-validate \
	charge-transport-3d-v6-contract charge-transport-3d-v6-preflight \
	charge-transport-3d-v6-preflight-validate charge-transport-3d-v6-screen \
	charge-transport-3d-v6-seal charge-transport-3d-v6-validate \
	charge-transport-3d-v6-evidence-v1-contract \
	charge-transport-3d-v6-evidence-v1-preflight \
	charge-transport-3d-v6-evidence-v1-preflight-validate \
	charge-transport-3d-v6-evidence-v1-seal \
	charge-transport-3d-v6-evidence-v1-validate \
	direct3d-v0-rejected-validate \
	closed-circuit-mesh closed-circuit-mesh-audit \
	current-transfer-reader-v1-preflight current-transfer-reader-v1-image \
	current-transfer-reader-v1-generate current-transfer-reader-v1-validate \
	current-transfer-admit current-transfer-validate combined-bundle-compose \
	combined-bundle-validate \
	mfem-image mfem-probe mfem-v6-preflight mfem-v6-generate mfem-v6-validate \
	mfem-v7-d0-v3-producer-preflight mfem-v7-d0-v3-producer-validate \
	mfem-annular-v8-d1-d0-v2-api-image mfem-annular-v8-d1-d0-v2-preflight \
	mfem-annular-v8-d1-d0-v2-build mfem-annular-v8-d1-d0-v2-validate \
	mfem-annular-v8-d1-d0-v3-preflight mfem-annular-v8-d1-d0-v3-build \
	mfem-annular-v8-d1-d0-v3-validate mfem-annular-v8-d1-d0-v3-reopen \
	mfem-annular-v8-d1-d0-v1-preflight mfem-annular-v8-d1-d0-v1-build \
	mfem-annular-v8-d1-d0-v1-validate \
	mfem-straight-v1-preflight mfem-straight-v1-observer-image \
	mfem-straight-v1-mesh-d0-preflight mfem-straight-v1-mesh-d0-image \
	mfem-straight-v1-mesh-d0 mfem-straight-v1-mesh-d0-validate \
	mfem-v3-rejected-generate mfem-v3-rejected-validate \
	viewer lint test-python test-python-fast test-python-integration \
	test-viewer build-viewer fast browser smoke

help:
	@printf '%s\n' \
		'Bounded local workflow:' \
		'  make bootstrap / fast / viewer / smoke' \
		'  make test-python / test-python-fast / test-python-integration' \
		'  make generate / validate / dc-study / dc-sweep-bundle / dc-sweep-validate' \
		'  make symmetry-2d-v2 / symmetry-2d-v2-validate / mesh-3d / mesh-3d-audit' \
		'  make manufactured-v2-preflight / manufactured-v2-run / manufactured-v2-validate  # v2 accepted' \
		'  make manufactured-v1-rejected-validate  # retained rejected scientific result' \
		'' \
		'Direct 3D gated study:' \
		'  make direct3d-v2-d0-preflight / direct3d-v2-d0 / direct3d-v2-d0-validate  # no PDE solve' \
		'  make direct3d-v3-d0-preflight / direct3d-v3-d0 / direct3d-v3-d0-validate  # new topology families; no PDE solve' \
		'  make direct3d-v4-d0-preflight / direct3d-v4-d0 / direct3d-v4-d0-validate  # Gmsh-owned BCC discriminator; no PDE solve' \
		'  make charge-transport-3d-v2-preflight / charge-transport-3d-v2 / charge-transport-3d-v2-validate  # retained timeout lane' \
		'  make charge-transport-3d-v3-validate  # reopen retained adapter-contract failure; no rerun' \
		'  make charge-transport-3d-v4-preflight / charge-transport-3d-v4-preflight-validate  # corrected positive-sidewall API gate; no solve' \
		'  make charge-transport-3d-v4-screen / charge-transport-3d-v4-validate  # one bounded 3D equilibrium screen' \
		'  make charge-transport-3d-v5-contract / charge-transport-3d-v5-screen / charge-transport-3d-v5-seal / charge-transport-3d-v5-validate  # one bounded +0.1 V 3D tracer' \
		'  make charge-transport-3d-v5-evidence-v1-contract / charge-transport-3d-v5-evidence-v1-seal / charge-transport-3d-v5-evidence-v1-validate  # offline coordinate-key correction; no rerun' \
		'  make charge-transport-3d-v6-contract / charge-transport-3d-v6-preflight / charge-transport-3d-v6-preflight-validate / charge-transport-3d-v6-screen / charge-transport-3d-v6-seal / charge-transport-3d-v6-validate  # same-gate Double64 precision successor' \
		'  make charge-transport-3d-v6-evidence-v1-contract / charge-transport-3d-v6-evidence-v1-preflight / charge-transport-3d-v6-evidence-v1-preflight-validate / charge-transport-3d-v6-evidence-v1-seal / charge-transport-3d-v6-evidence-v1-validate  # complete no-solve constructor audit and raw-export seal; no PDE rerun' \
		'  make direct3d-preflight' \
		'  make direct3d-screen' \
		'  make direct3d-validate' \
		'  make direct3d-conditional-full  # reruns screen; full sweep only if it passes' \
		'  make direct3d-v0-rejected-validate  # retained 1800 s timeout evidence' \
		'' \
		'Closed-circuit and release composition:' \
		'  make closed-circuit-mesh / closed-circuit-mesh-audit' \
		'  make current-transfer-reader-v1-preflight / current-transfer-reader-v1-image / current-transfer-reader-v1-generate / current-transfer-reader-v1-validate  # exact MFEM reader/FE-space API only; no field, form, matrix, or solve' \
		'  make current-transfer-admit DIRECT_3D_INDEX=... DIRECT_3D_INDEX_SHA256=... [DIRECT_3D_STATE=...]' \
		'  make current-transfer-validate CURRENT_TRANSFER_REPORT=... DIRECT_3D_INDEX=... DIRECT_3D_INDEX_SHA256=... [DIRECT_3D_STATE=...]' \
		'  make combined-bundle-compose COMBINED_ARTIFACT_ROOT=... COMBINED_OUTPUT_INDEX=... COMBINED_EVIDENCE_DIR=... DIRECT_3D_INDEX=... DIRECT_3D_INDEX_SHA256=... CURRENT_TRANSFER_REPORT=... CURRENT_TRANSFER_REPORT_SHA256=... MAGNETICS_INDEX=... MAGNETICS_INDEX_SHA256=... MAGNETICS_VALIDATION_REPORT=... MAGNETICS_VALIDATION_REPORT_SHA256=... [DIRECT_3D_STATE=...]' \
		'  make combined-bundle-validate COMBINED_INDEX=...' \
		'' \
		'MFEM 4.9 analytic integration:' \
		'  make mfem-image / mfem-probe' \
		'  make mfem-straight-v1-preflight / mfem-straight-v1-observer-image  # no solve' \
		'  make mfem-straight-v1-mesh-d0-preflight / mfem-straight-v1-mesh-d0-image / mfem-straight-v1-mesh-d0 / mfem-straight-v1-mesh-d0-validate  # mesh/API only; no field or solve' \
		'  make mfem-v6-preflight / mfem-v6-generate / mfem-v6-validate' \
		'  make mfem-v7-d0-v3-producer-preflight / mfem-v7-d0-v3-producer-validate  # accepted producer-side D0; no producer rerun or D1' \
		'  make mfem-annular-v8-d1-d0-v2-api-image / mfem-annular-v8-d1-d0-v2-preflight / mfem-annular-v8-d1-d0-v2-build / mfem-annular-v8-d1-d0-v2-validate  # bounded topology/resource/API only; no PDE' \
		'  mfem-annular-v8-d1-d0-v1-* targets are retained fail-loud tombstones; v1 is unexecuted and rejected by audit' \
		'  make mfem-v3-rejected-generate / mfem-v3-rejected-validate  # diagnostic reproduction only' \
		'' \
		'make smoke is the bounded baseline and is not the full-release gate.'

bootstrap:
	uv sync --all-groups --frozen
	npm --prefix viewer ci
	npm --prefix viewer exec -- playwright install chromium

generate:
	uv run --frozen physics-vis generate \
		--benchmark $(BENCHMARK) \
		--output-dir $(RUN_DIR) \
		--fixture $(FIXTURE)

validate:
	uv run --frozen physics-vis validate \
		--benchmark $(BENCHMARK) \
		--input $(FIXTURE)

dc-study:
	uv run --frozen python -m physics_visualisations.dc_study generate \
		--study $(DC_STUDY) \
		--output-dir $(DC_STUDY_RUN_DIR)

dc-study-validate:
	uv run --frozen python -m physics_visualisations.dc_study validate \
		--study $(DC_STUDY) \
		--input $(DC_STUDY_RUN_DIR)/study-result.json

dc-sweep-bundle: dc-study-validate
	uv run --frozen python -m physics_visualisations.dc_sweep generate \
		--spec $(DC_SWEEP) \
		--output-dir $(DC_SWEEP_RUN_DIR) \
		--fixture $(DC_SWEEP_FIXTURE)

dc-sweep-validate:
	uv run --frozen python -m physics_visualisations.dc_sweep validate \
		--spec $(DC_SWEEP) \
		--input $(DC_SWEEP_FIXTURE)

manufactured-v2-preflight:
	uv run --frozen python -m physics_visualisations.manufactured_verification \
		preflight --spec $(MANUFACTURED_V2)
	uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
		assembly-probe --spec $(MANUFACTURED_V2) --level-id coarse >/dev/null

manufactured-v2-run:
	uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
		run --spec $(MANUFACTURED_V2) \
		--output-dir $(MANUFACTURED_V2_RUN_DIR) \
		--admit-benchmark-sha256 $(MANUFACTURED_V2_SHA256)

manufactured-v2-validate:
	uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
		validate-run --spec $(MANUFACTURED_V2) \
		--run-dir $(MANUFACTURED_V2_RUN_DIR)

manufactured-v1-rejected-validate:
	uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
		validate-run --spec $(MANUFACTURED_V1) \
		--run-dir $(MANUFACTURED_V1_RUN_DIR)

symmetry-2d-v2:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_2d_v2 generate \
		--benchmark $(SYMMETRY_2D_V2) \
		--output-dir $(SYMMETRY_2D_V2_RUN_DIR)

symmetry-2d-v2-validate:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_2d_v2 validate \
		--benchmark $(SYMMETRY_2D_V2) \
		--input $(SYMMETRY_2D_V2_RUN_DIR)/field-bundle.json

mesh-3d:
	uv run --group geometry --frozen python -m physics_visualisations.gmsh_mesh_3d build \
		--spec $(MESH_3D_SPEC) \
		--output-dir $(MESH_3D_RUN_DIR)

mesh-3d-audit:
	uv run --group geometry --frozen python -m physics_visualisations.gmsh_mesh_3d audit \
		--spec $(MESH_3D_SPEC) \
		--mesh $(MESH_3D_RUN_DIR)/pn-junction-3d-symmetry.msh

direct3d-preflight:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_3d preflight \
		--study $(DIRECT_3D_STUDY)

direct3d-v2-d0-preflight:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_geometry_discriminator preflight \
		--benchmark $(DIRECT_3D_D0)

direct3d-v2-d0:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_geometry_discriminator generate \
		--benchmark $(DIRECT_3D_D0) \
		--output-dir $(DIRECT_3D_D0_RUN_DIR)

direct3d-v2-d0-validate:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_geometry_discriminator validate \
		--benchmark $(DIRECT_3D_D0) \
		--report $(DIRECT_3D_D0_RUN_DIR)/report.json

direct3d-v3-d0-preflight:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_topology_discriminator_v3 preflight \
		--benchmark $(DIRECT_3D_V3_D0)

direct3d-v3-d0:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_topology_discriminator_v3 generate \
		--benchmark $(DIRECT_3D_V3_D0) \
		--output-dir $(DIRECT_3D_V3_D0_RUN_DIR)

direct3d-v3-d0-validate:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_topology_discriminator_v3 validate \
		--benchmark $(DIRECT_3D_V3_D0) \
		--report $(DIRECT_3D_V3_D0_RUN_DIR)/report.json

direct3d-v4-d0-preflight:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_bcc_discriminator_v4 preflight \
		--benchmark $(DIRECT_3D_V4_D0)

direct3d-v4-d0:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_bcc_discriminator_v4 generate \
		--benchmark $(DIRECT_3D_V4_D0) \
		--output-dir $(DIRECT_3D_V4_D0_RUN_DIR)

direct3d-v4-d0-validate:
	uv run --group geometry --frozen python -m physics_visualisations.direct3d_bcc_discriminator_v4 validate \
		--benchmark $(DIRECT_3D_V4_D0) \
		--report $(DIRECT_3D_V4_D0_RUN_DIR)/report.json

charge-transport-3d-v2-preflight:
	JULIA_NUM_THREADS=1 timeout --signal=TERM --kill-after=5s 180s \
		julia --startup-file=no --compile=min --optimize=0 \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/preflight_v2.jl \
		$(CHARGE_TRANSPORT_3D_V2) \
		/tmp/physics-visualisations-charge-transport-3d-v2-preflight.json

charge-transport-3d-v2:
	JULIA_NUM_THREADS=1 timeout --signal=TERM --kill-after=5s 180s \
		julia --startup-file=no --compile=min --optimize=0 \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/run_tracer_v1.jl \
		$(CHARGE_TRANSPORT_3D_V2) benchmarks/pn-junction-1d-v0.json \
		/tmp/physics-visualisations-charge-transport-3d-v2-raw.json

charge-transport-3d-v2-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_evidence \
		--benchmark $(CHARGE_TRANSPORT_3D_V2) \
		--report $(CHARGE_TRANSPORT_3D_V2_RUN_DIR)/report.json

charge-transport-3d-v3-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_equilibrium_evidence \
		--benchmark $(CHARGE_TRANSPORT_3D_V3) \
		--report $(CHARGE_TRANSPORT_3D_V3_RUN_DIR)/report.json

charge-transport-3d-v4-preflight:
	test ! -e $(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)
	mkdir -p $(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)/logs
	/usr/bin/time -v timeout --signal=TERM --kill-after=5s 180s \
		env JULIA_NUM_THREADS=1 julia --startup-file=no \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/preflight_v4.jl \
		$(CHARGE_TRANSPORT_3D_V4) benchmarks/pn-junction-1d-v0.json \
		$(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)/preflight.json \
		>$(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)/logs/preflight.stdout.log \
		2>$(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)/logs/preflight.stderr.log

charge-transport-3d-v4-preflight-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_equilibrium_v4_evidence preflight \
		--benchmark $(CHARGE_TRANSPORT_3D_V4) \
		--run-dir $(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)

charge-transport-3d-v4-screen:
	test ! -e $(CHARGE_TRANSPORT_3D_V4_RUN_DIR)
	mkdir -p $(CHARGE_TRANSPORT_3D_V4_RUN_DIR)/logs
	/usr/bin/time -v timeout --signal=TERM --kill-after=5s 180s \
		env JULIA_NUM_THREADS=1 julia --startup-file=no \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/run_equilibrium_v4.jl \
		$(CHARGE_TRANSPORT_3D_V4) benchmarks/pn-junction-1d-v0.json \
		$(CHARGE_TRANSPORT_3D_V4_RUN_DIR)/raw \
		>$(CHARGE_TRANSPORT_3D_V4_RUN_DIR)/logs/solver.stdout.log \
		2>$(CHARGE_TRANSPORT_3D_V4_RUN_DIR)/logs/solver.stderr.log

charge-transport-3d-v4-seal:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_equilibrium_v4_evidence seal-screen \
		--benchmark $(CHARGE_TRANSPORT_3D_V4) \
		--run-dir $(CHARGE_TRANSPORT_3D_V4_RUN_DIR) \
		--preflight-dir $(CHARGE_TRANSPORT_3D_V4_PREFLIGHT_DIR)

charge-transport-3d-v4-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_equilibrium_v4_evidence screen \
		--benchmark $(CHARGE_TRANSPORT_3D_V4) \
		--report $(CHARGE_TRANSPORT_3D_V4_RUN_DIR)/report.json

charge-transport-3d-v5-contract:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v5_evidence contract \
		--benchmark $(CHARGE_TRANSPORT_3D_V5)

charge-transport-3d-v5-screen:
	test ! -e $(CHARGE_TRANSPORT_3D_V5_RUN_DIR)
	mkdir -p $(CHARGE_TRANSPORT_3D_V5_RUN_DIR)/logs
	/usr/bin/time -v timeout --signal=TERM --kill-after=5s 300s \
		env JULIA_NUM_THREADS=1 julia --startup-file=no \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/run_tracer_v5.jl \
		$(CHARGE_TRANSPORT_3D_V5) benchmarks/pn-junction-1d-v0.json \
		$(CHARGE_TRANSPORT_3D_V5_RUN_DIR)/raw \
		>$(CHARGE_TRANSPORT_3D_V5_RUN_DIR)/logs/solver.stdout.log \
		2>$(CHARGE_TRANSPORT_3D_V5_RUN_DIR)/logs/solver.stderr.log

charge-transport-3d-v5-seal:
	@echo 'v5 original sealer is fail-loud tombstoned after its binary64 coordinate-key blocker; use charge-transport-3d-v5-evidence-v1-seal' >&2
	@exit 1

charge-transport-3d-v5-validate:
	@echo 'v5 original validator is fail-loud tombstoned after its binary64 coordinate-key blocker; use charge-transport-3d-v5-evidence-v1-validate' >&2
	@exit 1

charge-transport-3d-v5-evidence-v1-contract:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v5_evidence_v1 contract \
		--correction $(CHARGE_TRANSPORT_3D_V5_EVIDENCE_V1)

charge-transport-3d-v5-evidence-v1-seal:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v5_evidence_v1 seal-screen \
		--correction $(CHARGE_TRANSPORT_3D_V5_EVIDENCE_V1) \
		--run-dir $(CHARGE_TRANSPORT_3D_V5_RUN_DIR)

charge-transport-3d-v5-evidence-v1-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v5_evidence_v1 screen \
		--correction $(CHARGE_TRANSPORT_3D_V5_EVIDENCE_V1) \
		--report $(CHARGE_TRANSPORT_3D_V5_RUN_DIR)/report.json

charge-transport-3d-v6-contract:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence contract \
		--benchmark $(CHARGE_TRANSPORT_3D_V6)

charge-transport-3d-v6-preflight: charge-transport-3d-v6-contract
	test ! -e $(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)
	mkdir -p $(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)/logs
	/usr/bin/time -v prlimit --as=12884901888 -- \
		timeout --signal=TERM --kill-after=5s 180s \
		env JULIA_NUM_THREADS=1 julia --startup-file=no \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/preflight_v6.jl \
		$(CHARGE_TRANSPORT_3D_V6) benchmarks/pn-junction-1d-v0.json \
		$(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)/preflight.json \
		>$(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)/logs/preflight.stdout.log \
		2>$(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)/logs/preflight.stderr.log

charge-transport-3d-v6-preflight-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence preflight \
		--benchmark $(CHARGE_TRANSPORT_3D_V6) \
		--run-dir $(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)

charge-transport-3d-v6-screen: charge-transport-3d-v6-preflight-validate
	test ! -e $(CHARGE_TRANSPORT_3D_V6_RUN_DIR)
	mkdir -p $(CHARGE_TRANSPORT_3D_V6_RUN_DIR)/logs
	/usr/bin/time -v prlimit --as=12884901888 -- \
		timeout --signal=TERM --kill-after=5s 600s \
		env JULIA_NUM_THREADS=1 julia --startup-file=no \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/run_tracer_v6.jl \
		$(CHARGE_TRANSPORT_3D_V6) benchmarks/pn-junction-1d-v0.json \
		$(CHARGE_TRANSPORT_3D_V6_RUN_DIR)/raw \
		>$(CHARGE_TRANSPORT_3D_V6_RUN_DIR)/logs/solver.stdout.log \
		2>$(CHARGE_TRANSPORT_3D_V6_RUN_DIR)/logs/solver.stderr.log

charge-transport-3d-v6-seal:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence seal-screen \
		--benchmark $(CHARGE_TRANSPORT_3D_V6) \
		--run-dir $(CHARGE_TRANSPORT_3D_V6_RUN_DIR) \
		--preflight-dir $(CHARGE_TRANSPORT_3D_V6_PREFLIGHT_DIR)

charge-transport-3d-v6-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence screen \
		--benchmark $(CHARGE_TRANSPORT_3D_V6) \
		--report $(CHARGE_TRANSPORT_3D_V6_RUN_DIR)/report.json

charge-transport-3d-v6-evidence-v1-contract:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence_v1 contract \
		--correction $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1)

charge-transport-3d-v6-evidence-v1-preflight: charge-transport-3d-v6-evidence-v1-contract
	test ! -e $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)
	mkdir -p $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)/logs
	/usr/bin/time -v prlimit --as=12884901888 -- \
		timeout --signal=TERM --kill-after=5s 180s \
		env JULIA_NUM_THREADS=1 julia --startup-file=no \
		--project=references/charge_transport/v2 \
		references/charge_transport/direct3d_tracer/preflight_v6_evidence_v1.jl \
		$(CHARGE_TRANSPORT_3D_V6) benchmarks/pn-junction-1d-v0.json \
		$(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)/preflight.json \
		>$(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)/logs/preflight.stdout.log \
		2>$(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)/logs/preflight.stderr.log

charge-transport-3d-v6-evidence-v1-preflight-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence_v1 preflight \
		--correction $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1) \
		--run-dir $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)

charge-transport-3d-v6-evidence-v1-seal: charge-transport-3d-v6-evidence-v1-preflight-validate
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence_v1 seal-screen \
		--correction $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1) \
		--run-dir $(CHARGE_TRANSPORT_3D_V6_RUN_DIR) \
		--audit-dir $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1_PREFLIGHT_DIR)

charge-transport-3d-v6-evidence-v1-validate:
	uv run --frozen python -m physics_visualisations.charge_transport_3d_tracer_v6_evidence_v1 screen \
		--correction $(CHARGE_TRANSPORT_3D_V6_EVIDENCE_V1) \
		--report $(CHARGE_TRANSPORT_3D_V6_RUN_DIR)/report.json

direct3d-screen:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_3d screen \
		--study $(DIRECT_3D_STUDY) \
		--output-dir $(DIRECT_3D_RUN_DIR)

direct3d-validate:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_3d validate \
		--study $(DIRECT_3D_STUDY) \
		--output-dir $(DIRECT_3D_RUN_DIR)

direct3d-conditional-full:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_3d generate \
		--study $(DIRECT_3D_STUDY) \
		--output-dir $(DIRECT_3D_RUN_DIR)

direct3d-v0-rejected-validate:
	uv run --group geometry --frozen python -m physics_visualisations.symmetry_3d validate \
		--study $(DIRECT_3D_V0_REJECTED_STUDY) \
		--output-dir $(DIRECT_3D_V0_REJECTED_RUN_DIR)

closed-circuit-mesh:
	uv run --group geometry --frozen python -m physics_visualisations.current_transfer_mesh build \
		--spec $(CLOSED_CIRCUIT_MESH_SPEC) \
		--output-dir $(CLOSED_CIRCUIT_MESH_RUN_DIR) \
		--domain nominal

closed-circuit-mesh-audit:
	uv run --group geometry --frozen python -m physics_visualisations.current_transfer_mesh audit \
		--spec $(CLOSED_CIRCUIT_MESH_SPEC) \
		--mesh $(CLOSED_CIRCUIT_MESH_RUN_DIR)/closed-circuit-nominal.msh \
		--domain nominal

current-transfer-reader-v1-preflight:
	uv run --frozen python -m physics_visualisations.mfem_current_transfer_reader_v1 \
		preflight --benchmark $(CURRENT_TRANSFER_READER_V1)

current-transfer-reader-v1-image:
	test "$$(docker image inspect physics-visualisations-mfem:4.9 --format '{{.Id}}')" = "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
	docker build --network none --provenance=false \
		--file magnetics/Dockerfile.mfem-current-transfer-reader-v1 \
		--build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
		--build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
		--build-arg MFEM_COMMIT=d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec \
		--build-arg READER_SOURCE_SHA256=11853e8b9fa3bae5fefdf6f1c467f43e3af6e6767260fdffd17148b227329d19 \
		--tag $(CURRENT_TRANSFER_READER_V1_IMAGE) .
	test "$$(docker image inspect $(CURRENT_TRANSFER_READER_V1_IMAGE) --format '{{.Id}}')" = "sha256:08e1d1736c5b3f878aaa1121626b3ed7efbe67d4386d845fbee7c90abf41e276"
	test "$$(docker run --rm --network none --read-only \
		$(CURRENT_TRANSFER_READER_V1_IMAGE) \
		sha256sum /opt/mfem-v4.9/bin/mfem-current-transfer-reader-v1)" = "3742d07e41cbd6c6db610c84c35bba1c5e5555182fa3f79d30c3b7bd620ec89a  /opt/mfem-v4.9/bin/mfem-current-transfer-reader-v1"
	docker run --rm --network none --read-only \
		--tmpfs /tmp:rw,noexec,nosuid,size=16m \
		$(CURRENT_TRANSFER_READER_V1_IMAGE) \
		/opt/mfem-v4.9/bin/mfem-current-transfer-reader-v1 --mode describe

current-transfer-reader-v1-generate:
	uv run --frozen python -m physics_visualisations.mfem_current_transfer_reader_v1 \
		generate --benchmark $(CURRENT_TRANSFER_READER_V1) \
		--output-dir $(CURRENT_TRANSFER_READER_V1_RUN_DIR)

current-transfer-reader-v1-validate:
	uv run --frozen python -m physics_visualisations.mfem_current_transfer_reader_v1 \
		validate --benchmark $(CURRENT_TRANSFER_READER_V1) \
		--output-dir $(CURRENT_TRANSFER_READER_V1_RUN_DIR)

current-transfer-admit:
	$(if $(strip $(DIRECT_3D_INDEX)),,$(error DIRECT_3D_INDEX is required for $@))
	$(if $(strip $(DIRECT_3D_INDEX_SHA256)),,$(error DIRECT_3D_INDEX_SHA256 is required for $@))
	uv run --frozen python -c 'from pathlib import Path; import sys; from physics_visualisations.current_transfer import admit_direct_3d_source, load_current_transfer_contract; contract = load_current_transfer_contract(Path(sys.argv[1])); admission = admit_direct_3d_source(contract, Path(sys.argv[2]), sys.argv[3], sys.argv[4]); print(admission)' \
		"$(CURRENT_TRANSFER_CONTRACT)" "$(DIRECT_3D_INDEX)" "$(DIRECT_3D_INDEX_SHA256)" "$(DIRECT_3D_STATE)"

current-transfer-validate:
	$(if $(strip $(CURRENT_TRANSFER_REPORT)),,$(error CURRENT_TRANSFER_REPORT is required for $@))
	$(if $(strip $(DIRECT_3D_INDEX)),,$(error DIRECT_3D_INDEX is required for $@))
	$(if $(strip $(DIRECT_3D_INDEX_SHA256)),,$(error DIRECT_3D_INDEX_SHA256 is required for $@))
	uv run --frozen python -c 'from pathlib import Path; import sys; from physics_visualisations.current_transfer import admit_direct_3d_source, load_current_transfer_contract, validate_current_transfer_report; from physics_visualisations.io import load_json; contract = load_current_transfer_contract(Path(sys.argv[1])); admission = admit_direct_3d_source(contract, Path(sys.argv[3]), sys.argv[4], sys.argv[5]); validate_current_transfer_report(contract, load_json(Path(sys.argv[2])), source_admission=admission); print("accepted current-transfer report")' \
		"$(CURRENT_TRANSFER_CONTRACT)" "$(CURRENT_TRANSFER_REPORT)" "$(DIRECT_3D_INDEX)" "$(DIRECT_3D_INDEX_SHA256)" "$(DIRECT_3D_STATE)"

combined-bundle-compose:
	$(if $(strip $(COMBINED_ARTIFACT_ROOT)),,$(error COMBINED_ARTIFACT_ROOT is required for $@))
	$(if $(strip $(COMBINED_OUTPUT_INDEX)),,$(error COMBINED_OUTPUT_INDEX is required for $@))
	$(if $(strip $(COMBINED_EVIDENCE_DIR)),,$(error COMBINED_EVIDENCE_DIR is required for $@))
	$(if $(strip $(DIRECT_3D_INDEX)),,$(error DIRECT_3D_INDEX is required for $@))
	$(if $(strip $(DIRECT_3D_INDEX_SHA256)),,$(error DIRECT_3D_INDEX_SHA256 is required for $@))
	$(if $(strip $(CURRENT_TRANSFER_REPORT)),,$(error CURRENT_TRANSFER_REPORT is required for $@))
	$(if $(strip $(CURRENT_TRANSFER_REPORT_SHA256)),,$(error CURRENT_TRANSFER_REPORT_SHA256 is required for $@))
	$(if $(strip $(MAGNETICS_INDEX)),,$(error MAGNETICS_INDEX is required for $@))
	$(if $(strip $(MAGNETICS_INDEX_SHA256)),,$(error MAGNETICS_INDEX_SHA256 is required for $@))
	$(if $(strip $(MAGNETICS_VALIDATION_REPORT)),,$(error MAGNETICS_VALIDATION_REPORT is required for $@))
	$(if $(strip $(MAGNETICS_VALIDATION_REPORT_SHA256)),,$(error MAGNETICS_VALIDATION_REPORT_SHA256 is required for $@))
	uv run --frozen python -m physics_visualisations.combined_bundle compose \
		--artifact-root "$(COMBINED_ARTIFACT_ROOT)" \
		--output-index "$(COMBINED_OUTPUT_INDEX)" \
		--evidence-dir "$(COMBINED_EVIDENCE_DIR)" \
		--semiconductor-index "$(DIRECT_3D_INDEX)" \
		--semiconductor-index-sha256 "$(DIRECT_3D_INDEX_SHA256)" \
		--current-transfer-report "$(CURRENT_TRANSFER_REPORT)" \
		--current-transfer-report-sha256 "$(CURRENT_TRANSFER_REPORT_SHA256)" \
		--magnetics-index "$(MAGNETICS_INDEX)" \
		--magnetics-index-sha256 "$(MAGNETICS_INDEX_SHA256)" \
		--magnetics-validation-report "$(MAGNETICS_VALIDATION_REPORT)" \
		--magnetics-validation-report-sha256 "$(MAGNETICS_VALIDATION_REPORT_SHA256)" \
		--state "$(DIRECT_3D_STATE)"

combined-bundle-validate:
	$(if $(strip $(COMBINED_INDEX)),,$(error COMBINED_INDEX is required for $@))
	uv run --frozen python -m physics_visualisations.combined_bundle validate \
		--input "$(COMBINED_INDEX)"

mfem-image:
	docker build --file magnetics/Dockerfile.mfem \
		--tag physics-visualisations-mfem:4.9 .

mfem-probe: mfem-image
	uv run --group geometry --frozen python -m physics_visualisations.magnetics \
		probe-environment \
		--output-dir $(MFEM_PROBE_RUN_DIR)

mfem-v6-preflight:
	uv run --group geometry --frozen python -m physics_visualisations.magnetics \
		preflight \
		--benchmark $(MFEM_V6)

mfem-v6-generate:
	uv run --group geometry --frozen python -m physics_visualisations.magnetics \
		generate \
		--benchmark $(MFEM_V6) \
		--output-dir $(MFEM_V6_RUN_DIR)

mfem-v6-validate:
	uv run --group geometry --frozen python -m physics_visualisations.magnetics \
		validate \
		--benchmark $(MFEM_V6) \
		--input $(MFEM_V6_RUN_DIR)/study-result.json

mfem-v7-d0-v3-producer-preflight:
	uv run --frozen python -m physics_visualisations.mfem_annular_v7_d0_v3 \
		preflight \
		--benchmark $(MFEM_V7_D0_V3_PRODUCER)

mfem-v7-d0-v3-producer-validate:
	@tmp="$$(mktemp -d)"; \
	trap 'rm -rf "$$tmp"' EXIT; \
	cp -a -- "$(MFEM_V7_D0_V3_PRODUCER_RUN_DIR)" "$$tmp/bundle"; \
	uv run --frozen python -m physics_visualisations.mfem_annular_v7_d0_v3 \
		validate-bundle \
		--bundle "$$tmp/bundle"

mfem-annular-v8-d1-d0-v2-api-image:
	bash magnetics/build_mfem_annular_v8_d1_api_probe_v2.sh

mfem-annular-v8-d1-d0-v2-preflight: mfem-annular-v8-d1-d0-v2-api-image
	uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v2 \
		preflight --benchmark $(MFEM_ANNULAR_V8_D1_D0_V2)

mfem-annular-v8-d1-d0-v2-build: mfem-annular-v8-d1-d0-v2-preflight
	timeout --signal=TERM --kill-after=10s 610s \
		prlimit --as=12884901888 -- \
		uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v2 \
		build --benchmark $(MFEM_ANNULAR_V8_D1_D0_V2) \
		--output-dir $(MFEM_ANNULAR_V8_D1_D0_V2_RUN_DIR)

mfem-annular-v8-d1-d0-v2-validate: mfem-annular-v8-d1-d0-v2-preflight
	timeout --signal=TERM --kill-after=10s 610s \
		prlimit --as=12884901888 -- \
		uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v2 \
		validate --benchmark $(MFEM_ANNULAR_V8_D1_D0_V2) \
		--output-dir $(MFEM_ANNULAR_V8_D1_D0_V2_RUN_DIR)

mfem-annular-v8-d1-d0-v3-preflight: mfem-annular-v8-d1-d0-v2-api-image
	uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v3 \
		preflight --benchmark $(MFEM_ANNULAR_V8_D1_D0_V3)

mfem-annular-v8-d1-d0-v3-build: mfem-annular-v8-d1-d0-v3-preflight
	timeout --signal=TERM --kill-after=10s 610s \
		prlimit --as=12884901888 -- \
		uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v3 \
		build --benchmark $(MFEM_ANNULAR_V8_D1_D0_V3) \
		--output-dir $(MFEM_ANNULAR_V8_D1_D0_V3_RUN_DIR)

mfem-annular-v8-d1-d0-v3-validate: mfem-annular-v8-d1-d0-v3-preflight
	timeout --signal=TERM --kill-after=10s 610s \
		prlimit --as=12884901888 -- \
		uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v3 \
		validate --benchmark $(MFEM_ANNULAR_V8_D1_D0_V3) \
		--output-dir $(MFEM_ANNULAR_V8_D1_D0_V3_RUN_DIR)

mfem-annular-v8-d1-d0-v3-reopen:
	uv run --group geometry --frozen python -m \
		physics_visualisations.mfem_annular_v8_d1_topology_d0_v3 \
		reopen --benchmark $(MFEM_ANNULAR_V8_D1_D0_V3) \
		--output-dir $(MFEM_ANNULAR_V8_D1_D0_V3_RUN_DIR)

mfem-annular-v8-d1-d0-v1-preflight: mfem-annular-v8-d1-d0-v1-rejected

mfem-annular-v8-d1-d0-v1-build: mfem-annular-v8-d1-d0-v1-rejected

mfem-annular-v8-d1-d0-v1-validate: mfem-annular-v8-d1-d0-v1-rejected

mfem-annular-v8-d1-d0-v1-rejected:
	@printf '%s\n' 'Rejected immutable v1: execution is disabled; use the hash-distinct v2 workflow.'
	@false

mfem-straight-v1-preflight:
	uv run --frozen python -m physics_visualisations.mfem_straight_conductor_v1 \
		preflight \
		--benchmark $(MFEM_STRAIGHT_V1)

mfem-straight-v1-observer-image:
	test "$$(docker image inspect physics-visualisations-mfem:4.9 --format '{{.Id}}')" = "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
	docker build --network none --provenance=false \
		--file magnetics/Dockerfile.mfem-straight-v1-observer \
		--build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
		--build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
		--build-arg MFEM_COMMIT=d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec \
		--build-arg OBSERVER_SOURCE_SHA256=b34cf115f5e7fef896c8c4ecd62b3b608f4c3fc0352c7bf76087b53f10162df8 \
		--tag $(MFEM_STRAIGHT_V1_OBSERVER_IMAGE) .
	test "$$(docker image inspect $(MFEM_STRAIGHT_V1_OBSERVER_IMAGE) --format '{{.Id}}')" = "sha256:b8be2efac6d8f9349266082f3e0346128542021e12a3c1e8f927de0d016fddc8"
	test "$$(docker run --rm --network none --read-only \
		sha256:b8be2efac6d8f9349266082f3e0346128542021e12a3c1e8f927de0d016fddc8 \
		sha256sum /opt/mfem-v4.9/bin/mfem-straight-v1-observer)" = "4a42dd957591238684c15156c990bd3cdf9074d4112544d693e42560250a0a2f  /opt/mfem-v4.9/bin/mfem-straight-v1-observer"
	docker run --rm --network none --read-only \
		sha256:b8be2efac6d8f9349266082f3e0346128542021e12a3c1e8f927de0d016fddc8 \
		/opt/mfem-v4.9/bin/mfem-straight-v1-observer --describe

mfem-straight-v1-mesh-d0-preflight:
	uv run --group geometry --frozen python -m physics_visualisations.mfem_straight_conductor_mesh_d0 \
		preflight \
		--benchmark $(MFEM_STRAIGHT_V1_MESH_D0)

mfem-straight-v1-mesh-d0-image:
	test "$$(docker image inspect physics-visualisations-mfem:4.9 --format '{{.Id}}')" = "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
	docker build --network none --provenance=false \
		--file magnetics/Dockerfile.mfem-straight-v1-mesh-api-probe \
		--build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
		--build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
		--build-arg MFEM_COMMIT=d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec \
		--build-arg PROBE_SOURCE_SHA256=f469af943d8269d1d64a60a67a40501d5ba644879f465f189caf9d9c22ea68fc \
		--tag $(MFEM_STRAIGHT_V1_MESH_D0_IMAGE) .
	test "$$(docker image inspect $(MFEM_STRAIGHT_V1_MESH_D0_IMAGE) --format '{{.Id}}')" = "sha256:3e2f6fb27d3fbfa38d0650dab6df26464b142e7d42a04405dc333c3b094f294f"
	test "$$(docker run --rm --network none --read-only \
		$(MFEM_STRAIGHT_V1_MESH_D0_IMAGE) \
		sha256sum /opt/mfem-v4.9/bin/mfem-straight-v1-mesh-api-probe)" = "51fd382949e4b708f4f78219e5f5d558f439c225f88974321489471225969ea6  /opt/mfem-v4.9/bin/mfem-straight-v1-mesh-api-probe"
	docker run --rm --network none --read-only \
		$(MFEM_STRAIGHT_V1_MESH_D0_IMAGE) \
		/opt/mfem-v4.9/bin/mfem-straight-v1-mesh-api-probe --mode describe

mfem-straight-v1-mesh-d0:
	uv run --group geometry --frozen python -m physics_visualisations.mfem_straight_conductor_mesh_d0 \
		generate \
		--benchmark $(MFEM_STRAIGHT_V1_MESH_D0) \
		--output-dir $(MFEM_STRAIGHT_V1_MESH_D0_RUN_DIR)

mfem-straight-v1-mesh-d0-validate:
	uv run --group geometry --frozen python -m physics_visualisations.mfem_straight_conductor_mesh_d0 \
		validate \
		--benchmark $(MFEM_STRAIGHT_V1_MESH_D0) \
		--output-dir $(MFEM_STRAIGHT_V1_MESH_D0_RUN_DIR)

mfem-v3-rejected-generate:
	uv run --group geometry --frozen python -m physics_visualisations.magnetics \
		generate \
		--benchmark $(MFEM_V3_REJECTED) \
		--output-dir $(MFEM_V3_REJECTED_RUN_DIR)

mfem-v3-rejected-validate:
	uv run --group geometry --frozen python -m physics_visualisations.magnetics \
		validate \
		--benchmark $(MFEM_V3_REJECTED) \
		--input $(MFEM_V3_REJECTED_RUN_DIR)/study-result.json

viewer:
	npm --prefix viewer run dev -- --host 127.0.0.1

# This adapter is content-addressed by the retained direct-3D v2/v3/v4
# evidence. Keep linting it, but fail on byte drift instead of reformatting it.
IMMUTABLE_DEVSIM_3D_ADAPTER := src/physics_visualisations/devsim_3d_adapter.py
IMMUTABLE_DEVSIM_3D_ADAPTER_SHA256 := 525f2e5be2b80c743bf207a8adc9c38cd4fdedefcb91b8ab0af2382ed99131be
IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER := src/physics_visualisations/mfem_annular_v8_d1_topology_d0.py
IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER_SHA256 := f2c87389112abc20398bf055a84ecec941fdef32dd271f5dbc1b9635d9bac0bf
IMMUTABLE_ANNULAR_V8_D0_V1_RUNNER := src/physics_visualisations/mfem_annular_v8_d1_topology_d0_v1.py
IMMUTABLE_ANNULAR_V8_D0_V1_RUNNER_SHA256 := 1bc4b8c6feac5bffa39df70280f9e8552a1716aefeaacf944226da74de1dfb85

lint:
	test "$$(sha256sum $(IMMUTABLE_DEVSIM_3D_ADAPTER))" = "$(IMMUTABLE_DEVSIM_3D_ADAPTER_SHA256)  $(IMMUTABLE_DEVSIM_3D_ADAPTER)"
	test "$$(sha256sum $(IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER))" = "$(IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER_SHA256)  $(IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER)"
	test "$$(sha256sum $(IMMUTABLE_ANNULAR_V8_D0_V1_RUNNER))" = "$(IMMUTABLE_ANNULAR_V8_D0_V1_RUNNER_SHA256)  $(IMMUTABLE_ANNULAR_V8_D0_V1_RUNNER)"
	uv run --frozen ruff check src tests \
		--exclude $(IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER)
	uv run --frozen ruff format --check src tests \
		--exclude $(IMMUTABLE_DEVSIM_3D_ADAPTER) \
		--exclude $(IMMUTABLE_ANNULAR_V8_D0_V0_RUNNER)

test-python:
	uv run --frozen pytest -q

test-python-fast:
	uv run --frozen pytest -q -m "not integration"

test-python-integration:
	uv run --frozen pytest -q -m integration

test-viewer:
	npm --prefix viewer test

build-viewer:
	npm --prefix viewer run build

fast: lint test-python-fast test-viewer build-viewer

browser:
	npm --prefix viewer run test:e2e

smoke:
	$(MAKE) generate
	$(MAKE) validate
	$(MAKE) dc-study
	$(MAKE) dc-sweep-bundle
	$(MAKE) dc-sweep-validate
	$(MAKE) symmetry-2d-v2
	$(MAKE) symmetry-2d-v2-validate
	$(MAKE) mesh-3d
	$(MAKE) mesh-3d-audit
	$(MAKE) closed-circuit-mesh-audit
	$(MAKE) fast
	$(MAKE) test-python-integration
	$(MAKE) browser
