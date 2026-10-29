# SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
# SPDX-License-Identifier: BSD-3-Clause

"""Verify Plate2D mechanics and the rejection of invalid inputs."""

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


def make_case(project, folder, nx=2, beam=True, reverse=False, angle=0.0, invalid=None):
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
    if invalid == "bulk_3d":
        write_mesh(
            folder / "domain.vtu",
            np.vstack([xy, xy + [0, 0, 1]]),
            np.hstack([quads, quads + len(xy)]),
            vtk.VTK_HEXAHEDRON,
        )
    else:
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
    plate_xy, plate_ids, plate_type = xy[top].copy(), top, vtk.VTK_LINE
    if invalid == "unused_node":
        members = members[:-1]
    elif invalid == "off_plane":
        plate_xy[1, 2] = 0.5
    elif invalid == "zero_length":
        plate_xy[1] = plate_xy[0]
    elif invalid == "nan_node":
        plate_xy[1, 0] = np.nan
    elif invalid == "quadratic":
        members, plate_type = [[0, nx, 1]], vtk.VTK_QUADRATIC_EDGE
    elif invalid == "stale_map":
        plate_ids = np.r_[top[:-1], 999]  # no such bulk node
    elif invalid == "single_node":
        plate_xy, plate_ids, members, plate_type = (
            plate_xy[:1],
            top[:1],
            [[0]],
            vtk.VTK_VERTEX,
        )
    write_mesh(
        folder / "plate.vtu",
        plate_xy,
        members,
        plate_type,
        None if invalid == "missing_map" else plate_ids,
    )
    tree = ET.parse(project)
    root = tree.getroot()
    params = {p.findtext("name"): p for p in root.findall("./parameters/parameter")}
    params["Fx"].find("value").text = str(force[0])
    params["Fy"].find("value").text = str(force[1])
    source_term = root.find('.//source_term[type="Plate2D"]')
    if not beam:
        root.find(".//source_terms").remove(source_term)
    if invalid == "zero_ea":
        source_term.find("axial_stiffness").text = "0"
    if invalid == "negative_ei":
        source_term.find("bending_stiffness").text = "-1"
    if invalid == "component":
        source_term.find("component").text = "1"
    if invalid == "axisymmetric":
        for mesh in root.findall("./meshes/mesh"):
            mesh.set("axially_symmetric", "true")
    if invalid == "axisymmetric_plate":
        root.find('./meshes/mesh[.="plate.vtu"]').set("axially_symmetric", "true")
    if invalid == "bulk_3d":
        root.find(".//specific_body_force").text = "0 0 0"
        root.find("./process_variables/process_variable/components").text = "3"
        params["u0"].find("values").text = "0 0 0"
    if invalid is None:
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
# and total reaction. Invalid configurations must fail with their diagnostic.
parser = argparse.ArgumentParser(
    description="Verify bonded beam against independent energy integration."
)
parser.add_argument("--ogs", type=Path, required=True)
parser.add_argument("--vtkdiff", type=Path, required=True)
parser.add_argument("--project", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument(
    "--skip-richards-mechanics",
    action="store_true",
    help="Skip the checks that need RichardsMechanics, for builds without it.",
)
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


def expect_failure(command, case, message):
    run = subprocess.run(command, capture_output=True, text=True, check=False)
    log = run.stdout + run.stderr
    (case / "ogs.log").write_text(log)
    assert run.returncode != 0, case.name
    assert message in log, case.name


for invalid, message in [
    ("zero_ea", "positive finite"),
    ("negative_ei", "positive finite"),
    ("component", "component 0"),
    ("axisymmetric", "axially symmetric true"),
    ("axisymmetric_plate", "requires a planar mesh"),
    ("bulk_3d", "bulk mesh dimension 3"),
    ("missing_map", "bulk node ids map"),
    ("stale_map", "expected 4; check that its bulk_node_ids"),
    ("unused_node", "mesh 'plate' contains unused node 2"),
    ("off_plane", "in the xy plane; element 0 of mesh 'plate' spans"),
    ("zero_length", "spans (0, 0, 0)"),
    ("nan_node", "spans (nan, 0, 0)"),
    ("quadratic", "two-node line elements; element 0 of mesh 'plate' has 3"),
    ("single_node", "at least two nodes"),
]:
    case = out / ("invalid_" + invalid)
    make_case(args.project, case, invalid=invalid)
    expect_failure(
        [str(executable), str(case / "case.prj"), "-o", str(case / "results")],
        case,
        message,
    )

if not args.skip_richards_mechanics:
    # RichardsMechanics reaches Plate2D assembly without a Jacobian under Picard.
    case = out / "invalid_picard"
    case.mkdir()
    nx = 2
    lattice = {}
    points = []
    for j in range(3):
        for i in range(2 * nx + 1):
            if i % 2 == 0 or j != 1:
                lattice[i, j] = len(points)
                points.append([i / 2, j / 2, 0.0])
    quad8 = [
        [lattice[i, 0], lattice[i + 2, 0], lattice[i + 2, 2], lattice[i, 2]]
        + [lattice[i + 1, 0], lattice[i + 2, 1], lattice[i + 1, 2], lattice[i, 1]]
        for i in range(0, 2 * nx, 2)
    ]
    write_mesh(case / "domain.vtu", points, quad8, vtk.VTK_QUADRATIC_QUAD)
    top = [lattice[i, 2] for i in range(0, 2 * nx + 1, 2)]
    write_mesh(
        case / "plate.vtu",
        np.asarray(points)[top],
        [[k, k + 1] for k in range(nx)],
        vtk.VTK_LINE,
        top,
    )
    project = args.project.with_name("picard_richards_mechanics.prj")
    expect_failure(
        [str(executable), str(project), "-m", str(case), "-o", str(case / "results")],
        case,
        "requires the Newton nonlinear solver",
    )
    # The same term on the scalar pressure must be rejected by the factory.
    tree = ET.parse(project)
    displacement, pressure = tree.findall("./process_variables/process_variable")
    source_terms = displacement.find("source_terms")
    displacement.remove(source_terms)
    pressure.append(source_terms)
    meshes, case = case, out / "invalid_scalar_variable"
    case.mkdir()
    project = case / "case.prj"
    tree.write(project, encoding="utf-8", xml_declaration=True)
    expect_failure(
        [str(executable), str(project), "-m", str(meshes), "-o", str(case / "results")],
        case,
        "1 variable components",
    )

print(json.dumps(results, indent=2))
