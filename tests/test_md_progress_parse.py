"""Tests for streaming MD log parsing (_parse_md_progress / _scan_md_lines)
and the head-bounded md_dt / md_dumpfreq readers."""

from pathlib import Path

import numpy as np
import pytest

from abacuscopilot.postprocessing.md_tasks import (
    _mdstep_spacing,
    _read_frame_stride,
    _read_md_dt,
    _read_md_dumpfreq,
    _resolve_frame_dt,
)
from abacuscopilot.preprocessing.system_tasks import _parse_md_progress, _scan_md_lines


def _step_block(step, energy=-123.456789, potential=-120.0, kinetic=3.456789, temp=300.5):
    return (
        f"STEP OF MOLECULAR DYNAMICS : {step}\n"
        " --------------------------------------------\n"
        " Energy (Ry)     Potential (Ry)   Kinetic (Ry)   Temperature (K)\n"
        f" {energy:.6f}    {potential:.6f}     {kinetic:.6f}     {temp:.4f}\n"
        " --------------------------------------------\n"
    )


class TestScanMdLines:
    def test_basic_three_steps(self):
        log = _step_block(1) + _step_block(2, temp=310.0) + _step_block(3, energy=-99.0)
        out = _scan_md_lines(log.split("\n"))
        assert [d["step"] for d in out] == [1, 2, 3]
        assert out[0]["energy_ry"] == pytest.approx(-123.456789)
        assert out[1]["temperature_k"] == pytest.approx(310.0)
        assert out[2]["energy_ry"] == pytest.approx(-99.0)

    def test_step_without_header_yields_nothing(self):
        log = "STEP OF MOLECULAR DYNAMICS : 5\n some noise\n" + _step_block(6)
        out = _scan_md_lines(log.split("\n"))
        assert [d["step"] for d in out] == [6]

    def test_header_without_data_row(self):
        log = (
            "STEP OF MOLECULAR DYNAMICS : 7\n"
            " Energy (Ry)     Potential (Ry)   Kinetic (Ry)   Temperature (K)\n"
            "not-a-number-line\n\n\n\n\n" + _step_block(8)
        )
        out = _scan_md_lines(log.split("\n"))
        assert [d["step"] for d in out] == [8]

    def test_step_line_right_after_header(self):
        log = (
            "STEP OF MOLECULAR DYNAMICS : 1\n"
            " Energy (Ry)     Potential (Ry)   Kinetic (Ry)   Temperature (K)\n"
            "STEP OF MOLECULAR DYNAMICS : 2\n" + _step_block(2)
        )
        out = _scan_md_lines(log.split("\n"))
        # step 1 has no data row; step 2 parses once
        assert [d["step"] for d in out] == [2]

    def test_extra_numbers_on_data_row(self):
        log = (
            "STEP OF MOLECULAR DYNAMICS : 3\n"
            " Energy (Ry)     Potential (Ry)   Kinetic (Ry)   Temperature (K)\n"
            " -1.5 -2.0 -0.5 450.0 999 888\n"
        )
        out = _scan_md_lines(log.split("\n"))
        assert len(out) == 1
        assert out[0]["temperature_k"] == pytest.approx(450.0)

    def test_case_insensitive(self):
        log = (
            "Step of Molecular Dynamics : 4\n"
            " energy (Ry)     potential (Ry)   kinetic (Ry)   temperature (K)\n"
            " -1.0 -0.5 -0.5 100.0\n"
        )
        out = _scan_md_lines(log.split("\n"))
        assert len(out) == 1 and out[0]["step"] == 4


class TestParseMdProgress:
    def test_tail_and_full_agree(self, tmp_path):
        log = tmp_path / "running_md.log"
        log.write_text("".join(_step_block(s) for s in range(1, 11)))
        full = _parse_md_progress(log, tail=0)
        tail = _parse_md_progress(log, tail=3)
        assert [d["step"] for d in full] == list(range(1, 11))
        # Small file: the tail chunk covers the whole file.
        assert tail == full

    def test_full_streaming_on_large_log(self, tmp_path):
        # 500 steps x ~400 filler lines ≈ 200k lines: the old read_text()
        # path built one giant string + line list; streaming must handle it.
        log = tmp_path / "running_md.log"
        filler = "  0.123456789012 0.987654321098 0.555555555555\n" * 400
        with open(log, "w") as f:
            for s in range(1, 501):
                f.write(_step_block(s, energy=-100.0 - s * 1e-3, temp=300.0 + s))
                f.write(filler)
        out = _parse_md_progress(log, tail=0)
        assert len(out) == 500
        assert out[-1]["step"] == 500
        assert out[-1]["energy_ry"] == pytest.approx(-100.5)
        assert out[-1]["temperature_k"] == pytest.approx(800.0)

    def test_tail_on_large_log(self, tmp_path):
        log = tmp_path / "running_md.log"
        # ~121 bytes/line so the file exceeds the seek threshold (120 B/line est.)
        filler = ("  0.123456789012" * 8 + "\n") * 400
        with open(log, "w") as f:
            for s in range(1, 501):
                f.write(_step_block(s, temp=300.0 + s))
                f.write(filler)
        out = _parse_md_progress(log, tail=2)
        # tail reads a chunk from the end: the last steps are present, the
        # early ones are not (chunk = tail x 30000 lines).
        assert out[-2:] == _parse_md_progress(log, tail=0)[-2:]
        assert out[0]["step"] > 1

    def test_3109_consumers_get_arrays(self, tmp_path):
        # 3109 builds np arrays from the dicts — keep the keys stable.
        log = tmp_path / "running_md.log"
        log.write_text(_step_block(10))
        d = _parse_md_progress(log, tail=0)[0]
        assert set(d) == {"step", "energy_ry", "potential_ry", "kinetic_ry", "temperature_k"}
        np.array([d["step"], d["energy_ry"], d["temperature_k"]], dtype=float)


class TestMdDtReaders:
    def _layout(self, tmp_path):
        out = tmp_path / "OUT.ABACUS"
        out.mkdir()
        (out / "MD_dump").write_text("MDSTEP: 1\n")
        return out

    def test_from_parent_input(self, tmp_path):
        out = self._layout(tmp_path)
        (tmp_path / "INPUT").write_text("md_dt 0.5\nmd_dumpfreq 10\n")
        assert _read_md_dt(str(out / "MD_dump")) == 0.5
        assert _read_md_dumpfreq(str(out / "MD_dump")) == 10

    def test_from_input_info(self, tmp_path):
        out = self._layout(tmp_path)
        (out / "INPUT.info").write_text(
            "md_dt                          1 #time step\nmd_dumpfreq                    200 #period\n"
        )
        assert _read_md_dt(str(out / "MD_dump")) == 1.0
        assert _read_md_dumpfreq(str(out / "MD_dump")) == 200

    def test_input_info_preferred_over_input(self, tmp_path):
        out = self._layout(tmp_path)
        (tmp_path / "INPUT").write_text("md_dt 9.9\nmd_dumpfreq 999\n")
        (out / "INPUT.info").write_text("md_dt 2.0\nmd_dumpfreq 50\n")
        assert _read_md_dt(str(out / "MD_dump")) == 2.0
        assert _read_md_dumpfreq(str(out / "MD_dump")) == 50

    def test_log_is_never_read(self, tmp_path):
        # Even a log with an md_dt echo must not be used (v3.11 logs have
        # no echo; the 80 GB read is the bug being fixed).
        out = self._layout(tmp_path)
        (out / "running_md.log").write_text(" md_dt 2.0\n md_dumpfreq 5\n")
        with pytest.raises(FileNotFoundError):
            _read_md_dt(str(out / "MD_dump"))
        assert _read_md_dumpfreq(str(out / "MD_dump")) == 1

    def test_default_dumpfreq(self, tmp_path):
        out = self._layout(tmp_path)
        assert _read_md_dumpfreq(str(out / "MD_dump")) == 1


class TestMdstepSpacing:
    def test_spacing_from_sampled_trajectory(self, tmp_path):
        # dumpfreq 200 x stride 10: frames at MDSTEP 0, 2000, 4000, ...
        traj = tmp_path / "MD_sampled.dump"
        traj.write_text(
            "".join(
                f"MDSTEP:  {s}\nLATTICE_CONSTANT: 1.0 Angstrom\n" for s in range(0, 20001, 2000)
            )
        )
        assert _mdstep_spacing(traj) == 2000.0

    def test_spacing_unsampled(self, tmp_path):
        traj = tmp_path / "MD_dump"
        traj.write_text("".join(f"MDSTEP:  {s}\n" for s in range(0, 2001, 200)))
        assert _mdstep_spacing(traj) == 200.0

    def test_spacing_single_frame(self, tmp_path):
        traj = tmp_path / "MD_dump"
        traj.write_text("MDSTEP:  0\n")
        assert _mdstep_spacing(traj) is None

    def test_resolve_prefers_mdstep_over_dumpfreq(self, tmp_path):
        # INPUT.info says dumpfreq 200, but the sampled trajectory's
        # MDSTEP spacing (2000) is the truth.
        from rich.console import Console

        out = tmp_path / "OUT.ABACUS"
        out.mkdir()
        (out / "INPUT.info").write_text("md_dt 1\nmd_dumpfreq 200\n")
        traj = out / "MD_sampled.dump"
        traj.write_text("".join(f"MDSTEP:  {s}\n" for s in range(0, 20001, 2000)))
        fd = _resolve_frame_dt(traj, Console(quiet=True), interactive=False)
        assert fd == 2000.0


class TestSampledStride:
    def _layout(self, tmp_path, stride=None):
        out = tmp_path / "OUT.ABACUS"
        out.mkdir(exist_ok=True)
        sampled = out / "MD_sampled.dump"
        sampled.write_text("MDSTEP: 1\n")
        meta = Path(str(sampled) + ".meta")
        meta.unlink(missing_ok=True)
        if stride is not None:
            import json

            meta.write_text(json.dumps({"stride": stride}))
        (out / "INPUT.info").write_text("md_dt 1\nmd_dumpfreq 200\n")
        return sampled

    def test_read_frame_stride(self, tmp_path):
        assert _read_frame_stride(self._layout(tmp_path, stride=10)) == 10
        assert _read_frame_stride(self._layout(tmp_path)) == 1

    def test_resolve_frame_dt_multiplies_stride(self, tmp_path):
        from rich.console import Console

        sampled = self._layout(tmp_path, stride=10)
        fd = _resolve_frame_dt(sampled, Console(quiet=True), interactive=False)
        assert fd == 1.0 * 200 * 10

    def test_resolve_frame_dt_without_meta(self, tmp_path):
        from rich.console import Console

        sampled = self._layout(tmp_path)
        fd = _resolve_frame_dt(sampled, Console(quiet=True), interactive=False)
        assert fd == 200.0
