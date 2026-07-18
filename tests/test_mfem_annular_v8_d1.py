from __future__ import annotations

from pathlib import Path

import pytest

from physics_visualisations import mfem_annular_v8_d1 as d1


def _solver_log(*, iterations: int = 17, residual: str = "3.25928e-13") -> str:
    return f"""Updating ...
Number of H1      unknowns: 35727
Number of H(Curl) unknowns: 242382
Number of H(Div)  unknowns: 409435
Running solver ...
PCG Iterations = {iterations}
Final PCG Relative Residual Norm = {residual}
Computing H ... done. Solver done.
"""


def test_primary_parser_requires_exact_pinned_summary() -> None:
    parsed = d1._parse_primary(_solver_log())
    assert parsed["iterations"] == 17
    assert parsed["final_relative_residual"] == pytest.approx(3.25928e-13)
    assert parsed["configured_tolerance_satisfied"] is True
    assert parsed["dofs"] == {
        "H1": 35727,
        "H(curl)": 242382,
        "H(div)": 409435,
    }


@pytest.mark.parametrize(
    "log",
    [
        "",
        _solver_log() + _solver_log(),
        _solver_log().replace("PCG Iterations", "GMRES Iterations"),
        _solver_log(residual="nan"),
        _solver_log().replace("242382", "242381"),
        _solver_log().replace("Computing H ... done. Solver done.\n", ""),
    ],
)
def test_primary_parser_rejects_ambiguous_or_incomplete_logs(log: str) -> None:
    with pytest.raises(d1.D1Error):
        d1._parse_primary(log)


def test_commands_pin_containment_and_identical_input(tmp_path: Path) -> None:
    contract = d1.load_contract()
    mesh = tmp_path / "input.msh"
    output = tmp_path / "output"
    preflight = d1._preflight_command(contract, mesh, output)
    solver = d1._solver_command(contract, mesh, output)
    for command in (preflight, solver):
        assert contract["execution"]["image_id"] in command
        assert command[command.index("--network") + 1] == "none"
        assert "--read-only" in command
        assert command[command.index("--memory") + 1] == "12884901888"
        assert command[command.index("--memory-swap") + 1] == "12884901888"
        assert command[command.index("--cpus") + 1] == "1"
        assert command[command.index("--pids-limit") + 1] == "64"
        assert d1._mesh_mount(mesh) in command
    assert preflight[-4:] == [
        "--mesh",
        str(d1.CONTAINER_INPUT),
        "--output",
        str(d1.CONTAINER_OUTPUT / "preflight.json"),
    ]
    wrapper = solver[-1]
    assert "mpirun -np 1" in wrapper
    assert "--riesz-projected-source-rhs" in wrapper
    assert "--projected-source-rhs" in wrapper
    assert "--direct-source-rhs" not in wrapper
    assert "/sys/fs/cgroup/memory.peak" in wrapper


def test_manifest_reader_rejects_duplicate_and_parent_paths(tmp_path: Path) -> None:
    manifest = tmp_path / "SHA256SUMS"
    digest = "0" * 64
    manifest.write_text(
        f"{digest}  evidence.json\n{digest}  evidence.json\n", encoding="utf-8"
    )
    with pytest.raises(d1.D1Error):
        d1._read_manifest(manifest)
    manifest.write_text(f"{digest}  ../evidence.json\n", encoding="utf-8")
    with pytest.raises(d1.D1Error):
        d1._read_manifest(manifest)
