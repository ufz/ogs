# SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
# SPDX-License-Identifier: BSD-3-Clause

from pathlib import Path

import ogs
import pytest
from ogs.OGSSimulator import OGSSimulation


@pytest.mark.skipif(
    ogs.OGS_USE_PETSC == "ON",
    reason="MPI cannot be initialised again in the same pytest process",
)
def test_log_and_python_output_in_order(capfd, tmp_path):
    """OGS buffers its log if stdout is not a terminal, as under capfd, and
    must flush it before returning to Python."""
    prj = (
        Path(__file__).parent.parent / "Data/Parabolic/T/1D_dirichlet/line_60_heat.prj"
    )
    print("PY: before init", flush=True)
    sim = OGSSimulation(["", str(prj), "-o", str(tmp_path)])
    print("PY: after init", flush=True)
    sim.execute_time_step()
    print("PY: after step", flush=True)
    sim.close()
    print("PY: after close", flush=True)

    out = capfd.readouterr().out
    order = [
        "PY: before init",
        "Reading project file",
        "Output of timestep 0 took",
        "PY: after init",
        "Time step #1 took",
        "PY: after step",
        "The whole computation of the time stepping took",
        "PY: after close",
    ]
    positions = [out.find(text) for text in order]
    assert -1 not in positions, dict(zip(order, positions, strict=True))
    assert positions == sorted(positions), dict(zip(order, positions, strict=True))
