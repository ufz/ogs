# SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
# SPDX-License-Identifier: BSD-3-Clause

"""Verify Plate2D mechanics."""

import argparse
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

E, NU, EA, EI = 1000.0, 0.25, 1e5, 1e3
DISPLACEMENT_TOL = 1e-10  # m
FORCE_TOL = 1e-7  # N/m


def write_mesh(path, points, cells, cell_type, bulk_ids=None):
    grid = vtk.vtkUnstructuredGrid()
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(np.asarray(points, dtype=float), deep=True))
    grid.SetPoints(pts)
    for cell in cells:
        ids = vtk.vtkIdList()
        for node in cell:
            ids.InsertNextId(int(node))
        grid.InsertNextCell(cell_type, ids)
    if bulk_ids is not None:
        data = numpy_to_vtk(np.asarray(bulk_ids, dtype=np.uint64), deep=True)
        data.SetName("bulk_node_ids")
        grid.GetPointData().AddArray(data)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(grid)
    writer.SetDataModeToBinary()
    assert writer.Write() == 1


def full_reference(points, quads, top, force, beam):
    """Integrate strain energies independently; retain all beam rotations."""
    n = len(points)
    matrix = np.zeros((2 * n + len(top), 2 * n + len(top)))
    lam = E * NU / ((1 + NU) * (1 - 2 * NU))
    mu = E / (2 * (1 + NU))
    elastic = np.array([[lam + 2 * mu, lam, 0], [lam, lam + 2 * mu, 0], [0, 0, mu]])
    signs = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
    for cell in quads:
        xy = points[cell, :2]
        dofs = np.array([[2 * j, 2 * j + 1] for j in cell]).ravel()
        stiffness = np.zeros((8, 8))
        for r in [-1 / np.sqrt(3), 1 / np.sqrt(3)]:
            for s in [-1 / np.sqrt(3), 1 / np.sqrt(3)]:
                gradients = (
                    np.column_stack(
                        (
                            signs[:, 0] * (1 + signs[:, 1] * s),
                            signs[:, 1] * (1 + signs[:, 0] * r),
                        )
                    )
                    / 4
                )
                jac = xy.T @ gradients
                physical = gradients @ np.linalg.inv(jac)
                strain = np.zeros((3, 8))
                strain[0, 0::2] = physical[:, 0]
                strain[1, 1::2] = physical[:, 1]
                strain[2, 0::2] = physical[:, 1]
                strain[2, 1::2] = physical[:, 0]
                stiffness += strain.T @ elastic @ strain * np.linalg.det(jac)
        matrix[np.ix_(dofs, dofs)] += stiffness
    if beam:
        # Integrate Hermite curvature at Gauss points, rather than copy the
        # closed-form stiffness entries or condensation used in the C++ source.
        for j in range(len(top) - 1):
            a, b = top[j : j + 2]
            direction = points[b, :2] - points[a, :2]
            length = np.linalg.norm(direction)
            tangent = direction / length
            normal = np.array([-tangent[1], tangent[0]])
            dofs = [2 * a, 2 * a + 1, 2 * n + j, 2 * b, 2 * b + 1, 2 * n + j + 1]
            axial = np.r_[-tangent / length, 0, tangent / length, 0]
            stiffness = EA * length * np.outer(axial, axial)
            for xi in [0.5 - 1 / (2 * np.sqrt(3)), 0.5 + 1 / (2 * np.sqrt(3))]:
                derivatives = np.array(
                    [
                        (-6 + 12 * xi) / length**2,
                        (-4 + 6 * xi) / length,
                        (6 - 12 * xi) / length**2,
                        (-2 + 6 * xi) / length,
                    ]
                )
                curvature = np.r_[
                    normal * derivatives[0],
                    derivatives[1],
                    normal * derivatives[2],
                    derivatives[3],
                ]
                stiffness += EI * length / 2 * np.outer(curvature, curvature)
            matrix[np.ix_(dofs, dofs)] += stiffness
    rhs = np.zeros(len(matrix))
    rhs[2 * top[len(top) // 2] : 2 * top[len(top) // 2] + 2] = force
    fixed = np.arange(2 * len(top))  # all bottom translations
    if not beam:
        fixed = np.r_[fixed, np.arange(2 * n, len(matrix))]
    free = np.setdiff1d(np.arange(len(matrix)), fixed)
    state = np.zeros(len(matrix))
    state[free] = np.linalg.solve(matrix[np.ix_(free, free)], rhs[free])
    return state, matrix, rhs, free


def make_case(project, folder, nx=2, beam=True, reverse=False, angle=0.0):
    folder.mkdir(parents=True, exist_ok=False)
    xy = np.array([[x, y, 0] for y in [0.0, 1.0] for x in np.linspace(0, 2, nx + 1)])
    theta = np.deg2rad(angle)
    rotation = np.array(
        [[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]]
    )
    xy[:, :2] = xy[:, :2] @ rotation.T
    top = np.arange(nx + 1, 2 * (nx + 1))
    quads = np.array([[i, i + 1, i + nx + 2, i + nx + 1] for i in range(nx)])
    force = rotation @ np.array([0.0, -1.0])
    write_mesh(folder / "domain.vtu", xy, quads, vtk.VTK_QUAD)
    write_mesh(
        folder / "bottom.vtu",
        xy[: nx + 1],
        [[i] for i in range(nx + 1)],
        vtk.VTK_VERTEX,
        np.arange(nx + 1),
    )
    middle = top[nx // 2]
    write_mesh(folder / "load.vtu", xy[[middle]], [[0]], vtk.VTK_VERTEX, [middle])
    members = np.array([[i, i + 1] for i in range(nx)])
    if reverse:
        members = members[:, ::-1]
    write_mesh(folder / "plate.vtu", xy[top], members, vtk.VTK_LINE, top)
    tree = ET.parse(project)
    root = tree.getroot()
    params = {p.findtext("name"): p for p in root.findall("./parameters/parameter")}
    params["Fx"].find("value").text = str(force[0])
    params["Fy"].find("value").text = str(force[1])
    if not beam:
        source_term = root.find('.//source_term[type="Plate2D"]')
        root.find(".//source_terms").remove(source_term)
    reference, _, _, _ = full_reference(xy, quads, top, force, beam)
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(folder / "domain.vtu"))
    reader.Update()
    field = numpy_to_vtk(reference[: 2 * len(xy)].reshape(-1, 2), deep=True)
    field.SetName("displacement")
    reader.GetOutput().GetPointData().AddArray(field)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(folder / "reference.vtu"))
    writer.SetInputData(reader.GetOutput())
    writer.SetDataModeToBinary()
    assert writer.Write() == 1
    tree.write(folder / "case.prj", encoding="utf-8", xml_declaration=True)
    return xy, quads, top, force


# Valid cases (bare continuum, bonded beam, reversed connectivity, rotated problem,
# two refinements) must match the independent reference in displacement, free force
# and total reaction.
parser = argparse.ArgumentParser(
    description="Verify bonded beam against independent energy integration."
)
parser.add_argument("--ogs", type=Path, required=True)
parser.add_argument("--vtkdiff", type=Path, required=True)
parser.add_argument("--project", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
executable = args.ogs.resolve()
# Fixed folder, emptied first: no stale results, nothing piles up across runs.
out = args.output.resolve() / "run"
shutil.rmtree(out, ignore_errors=True)
out.mkdir(parents=True)
results = []
for name, options in [
    ("bare", {"beam": False}),
    ("bonded", {}),
    ("reversed", {"reverse": True}),
    ("rotated", {"angle": 37}),
    ("refined4", {"nx": 4}),
    ("refined8", {"nx": 8}),
]:
    case = out / name
    points, cells, top, force = make_case(args.project, case, **options)
    command = [
        str(executable),
        str(case / "case.prj"),
        "-o",
        str(case / "results"),
    ]
    run = subprocess.run(
        command,
        capture_output=True,
        text=True,
        check=False,
    )
    (case / "ogs.log").write_text(run.stdout + run.stderr)
    assert run.returncode == 0, f"{name}:\n{run.stdout}\n{run.stderr}"
    saved = sorted((case / "results").glob("*_t_1.000000.vtu"))
    assert len(saved) == 1, saved
    diff = subprocess.run(
        [
            str(args.vtkdiff.resolve()),
            str(case / "reference.vtu"),
            str(saved[0]),
            "-a",
            "displacement",
            "-b",
            "displacement",
            "--abs",
            str(DISPLACEMENT_TOL),
            "--rel",
            "0",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert diff.returncode == 0, f"{name}: vtkdiff\n{diff.stdout}\n{diff.stderr}"
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(saved[0]))
    reader.Update()
    actual = vtk_to_numpy(reader.GetOutput().GetPointData().GetArray("displacement"))[
        :, :2
    ].ravel()
    state, matrix, rhs, free = full_reference(
        points, cells, top, force, options.get("beam", True)
    )
    error = float(np.max(np.abs(actual - state[: 2 * len(points)])))
    assert error < DISPLACEMENT_TOL, (name, error)
    # Substitute OGS translations and independently solve only the rotations.
    state[: len(actual)] = actual
    if options.get("beam", True):
        rot = np.arange(2 * len(points), len(state))
        state[rot] = np.linalg.solve(
            matrix[np.ix_(rot, rot)],
            -matrix[np.ix_(rot, np.arange(len(actual)))] @ actual,
        )
    residual = matrix @ state - rhs
    weak_error = float(np.max(np.abs(residual[free])))
    assert weak_error < FORCE_TOL, (name, weak_error)
    reaction = residual[: 2 * len(points)].reshape(-1, 2)[: len(top)].sum(axis=0)
    assert np.linalg.norm(reaction + force) < FORCE_TOL
    results.append(
        {
            "case": name,
            "max_displacement_error_m": error,
            "free_force_error_N_per_m": weak_error,
            "mid_displacement_m": actual.reshape(-1, 2)[top[len(top) // 2]].tolist(),
        }
    )

print(json.dumps(results, indent=2))
