"""Regression tests for bugs fixed after 1.1.0 whose fix changes behaviour on purpose,
so the byte-identity gate (tests/test_golden.py) cannot cover them.

    pytest tests/test_fixes.py
"""
import os
import subprocess
import sys

import numpy as np
import pytest

from sagaconf._utils import mp_inplace_binning

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HEADER = "chr\tstart\tend\tposterior0\tposterior1\n"


def _parsed(path, value):
    rows = ["chr21\t%d\t%d\t%s\t%s\n" % (s, s + 200, value, value) for s in range(0, 2000, 200)]
    with open(path, "w") as f:
        f.write(HEADER + "".join(rows))
    return str(path)


def test_full_mode_exits_nonzero_when_a_step_fails(tmp_path):
    # A verification file that cannot be read as numbers makes every full-mode step fail.
    base = _parsed(tmp_path / "base.bed", "0.5")
    verif = _parsed(tmp_path / "verif.bed", "x")
    for cmd in ([sys.executable, "-m", "sagaconf", "run"], [sys.executable, os.path.join(REPO, "SAGAconf.py")]):
        out = tmp_path / ("out_%d" % len(cmd))
        r = subprocess.run(cmd + [base, verif, str(out)], capture_output=True, text=True, cwd=REPO)
        assert r.returncode == 1, r.stderr
        assert "analysis step(s) failed" in r.stderr
        assert "r-values" in r.stderr


def _segway_dir(tmp_path, files):
    for i, text in enumerate(files):
        (tmp_path / ("posterior%d.bedGraph" % i)).write_text("track type=bedGraph\n" + text)
    return str(tmp_path)


def test_segway_last_line_without_newline(tmp_path):
    d = _segway_dir(tmp_path, ["chr1\t0\t100\t63\nchr1\t100\t200\t37\n",
                               "chr1\t0\t100\t37\nchr1\t100\t200\t63"])
    parsed = mp_inplace_binning(d, 100)
    assert list(parsed["posterior1"]) == [0.37, 0.63]


def test_segway_misaligned_states_raise(tmp_path):
    # posterior1 lacks the bin chr1:100-200, so its 0.9 would shift onto chr1:100-200.
    d = _segway_dir(tmp_path, ["chr1\t0\t100\t40\nchr1\t100\t200\t90\nchr1\t200\t300\t10\n",
                               "chr1\t0\t100\t60\nchr1\t200\t300\t90\n"])
    with pytest.raises(ValueError) as e:
        mp_inplace_binning(d, 100)
    msg = str(e.value)
    assert "posterior0.bedGraph has 3 bins and posterior1.bedGraph has 2 bins" in msg
    assert "bin 1: chr1:100-200 in posterior0.bedGraph, but chr1:200-300 in posterior1.bedGraph" in msg


def test_segway_aligned_states_with_wide_intervals_pass(tmp_path):
    # The same bins, reached through a wide interval in one file and narrow ones in the other.
    d = _segway_dir(tmp_path, ["chr1\t0\t300\t50\n", "chr1\t0\t100\t50\nchr1\t100\t300\t50\n"])
    parsed = mp_inplace_binning(d, 100)
    assert list(parsed["posterior1"]) == [0.5, 0.5, 0.5]


def test_processes_caps_the_parallel_processes(monkeypatch):
    # Issue #9: -p N caps the processes of a run at N; -p 1 runs no children.
    from sagaconf import _fork
    monkeypatch.setattr(_fork, "MAX_PROCESSES", None)
    cpus = _fork._cpus()
    monkeypatch.setattr(_fork, "MAX_PROCESSES", 1)
    assert _fork._cpus() == 1 and not _fork.usable()
    monkeypatch.setattr(_fork, "MAX_PROCESSES", cpus + 8)
    assert _fork._cpus() == cpus


def test_processes_option_parses_and_rejects_zero():
    from sagaconf.cli import build_parser
    args = build_parser().parse_args(["run", "b.bed", "v.bed", "out", "-p", "3"])
    assert args.processes == 3
    assert build_parser().parse_args(["run", "b.bed", "v.bed", "out"]).processes is None
    for bad in ("0", "-1", "x"):
        with pytest.raises(SystemExit) as e:
            build_parser().parse_args(["run", "b.bed", "v.bed", "out", "--processes", bad])
        assert e.value.code == 2


def test_frame_bytes_counts_extension_dtypes():
    # pandas 3 reads string columns as StringDtype, which has no itemsize; full mode's memory
    # estimate then raised AttributeError in the sample and genome-wide steps.
    import pandas as pd
    from sagaconf._fork import frame_bytes
    df = pd.DataFrame({"chr": pd.array(["chr1", "chr2", "chr3"], dtype="string"),
                       "start": np.array([0, 200, 400], dtype=np.int64),
                       "p": np.array([0.5, 0.25, 0.125], dtype=np.float32)})
    assert frame_bytes(df) == 3 * (8 + 8 + 4)
    assert frame_bytes(df, df.astype({"chr": object})) == 2 * 3 * (8 + 8 + 4)
