#!/usr/bin/env bash
set -euo pipefail

base_tag=physics-visualisations-mfem:4.9
base_id=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5
image_tag=physics-visualisations-mfem-annular-v8-d1-api-probe:d0-v2
image_id=sha256:78e0e4cf1eaed4094b04e130103803a35ad97e5cf2a4a43db954d3f4746024c7
source_sha256=989c10e8918d446d03df8a549ea04f844ec88f6b35f077b15365b15215fcba6e
executable_sha256=70895d400ac311ec16a537d43f717a93a531574601154ee6619b20be68d5ec9b
executable=/opt/mfem-v4.9/bin/mfem-annular-v8-d1-api-probe

test "$(docker image inspect "${base_tag}" --format '{{.Id}}')" = "${base_id}"
docker build --network none --provenance=false \
  --file magnetics/Dockerfile.mfem-annular-v8-d1-api-probe-v2 \
  --build-arg MFEM_BASE_IMAGE="${base_tag}" \
  --build-arg MFEM_COMMIT=d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec \
  --build-arg PROBE_SOURCE_SHA256="${source_sha256}" \
  --tag "${image_tag}" .
test "$(docker image inspect "${image_tag}" --format '{{.Id}}')" = "${image_id}"
test "$(docker run --rm --memory 12g --memory-swap 12g --cpus 1 --pids-limit 64 \
  --network none --read-only --entrypoint sha256sum \
  "${image_id}" "${executable}")" = "${executable_sha256}  ${executable}"
docker run --rm --memory 12g --memory-swap 12g --cpus 1 --pids-limit 64 \
  --network none --read-only \
  --tmpfs /tmp:rw,nosuid,nodev,noexec,size=16m \
  "${image_id}" "${executable}"
