# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.1
#   kernelspec:
#     display_name: .venv (3.12.3)
#     language: python
#     name: python3
# ---

# %% [raw]
# +++
# title = "Geostatic initialisation of layered ground with Modified Cam-Clay"
# date = "2026-10-06"
# author = "Pavan Kumar Bhukya and Thomas Nagel"
# web_subsection = "small-deformations"
# weight = 4
# +++

# %% [markdown]
# | <div style="width:330px"><img src="https://www.ufz.de/static/custom/weblayout/DefaultInternetLayout/img/logos/ufz_transparent_de_blue.png" width="300" alt="UFZ"/></div> | <div style="width:290px"><img src="https://discourse.opengeosys.org/uploads/default/original/1X/a288c27cc8f73e6830ad98b8729637a260ce3490.png" width="290" alt="OpenGeoSys"/></div> | <div style="width:330px"><img src="https://github.com/nagelt/Teaching_Scripts/raw/9d9e29ecca4b04eaf7397938eacbf116d37ddc93/Images/TUBAF_Logo_blau.png" width="300" alt="TU Bergakademie Freiberg"/></div> |
# |---|---|--:|
#
#
# # Geostatic Initialisation of Layered Ground Using the Modified Cam-Clay Model
#
# ### Problem Description
#
# In geotechnical modelling, predicting the stability and deformation response
# of earthen structures begins by establishing a ground state in equilibrium
# with its existing loads.
# For hardening plasticity models, mechanical equilibrium alone is insufficient,
# as inconsistent initialisation can lead to unintended plastic straining and
# evolution of the yield surface.
# In the Modified Cam-Clay (MCC) model, the initial effective stresses,
# preconsolidation pressure $p_c$ and specific volume $v$ must therefore define
# a compatible material state [1].
# This benchmark constructs such states for different overconsolidation ratios
# (OCRs) and verifies their preservation under sustained gravity and surcharge
# with hardening enabled.

# %% jupyter={"source_hidden": true} tags=["hide-input"]
import os
from itertools import pairwise
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import ogstools as ot
import pandas as pd
import pyvista as pv
from IPython.display import display
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, Rectangle

out_dir = Path(os.environ.get("OGS_TESTRUNNER_OUT_DIR", "_out"))
out_dir.mkdir(parents=True, exist_ok=True)

source_dir = Path.cwd()

# Plot styling
plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 10,
        "legend.fontsize": 8,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
    }
)

# %% [markdown]
# ## 1. Ground model and loading
#
# The dry, layered ground is modelled under plane-strain conditions using
# `SmallDeformation`.
# Dry conditions with zero pore pressure are assumed; effective and total
# stresses therefore coincide.
# The layer thicknesses and unit weights defined below produce a
# piecewise-linear vertical effective stress profile.
# A uniform surface surcharge $q_s$ represents a sustained physical load and
# also avoids the zero-pressure limit of the MCC model [1,2].
# Geometry, mesh, material properties and loading are identical across OCR cases
# to isolate the influence of stress history.

# %%
layers = pd.DataFrame(
    [
        {"Layer": "Upper soil", "Thickness / (m)": 2.0, "Unit weight / (kN/m³)": 18.0},
        {"Layer": "Middle soil", "Thickness / (m)": 2.0, "Unit weight / (kN/m³)": 17.0},
        {"Layer": "Lower soil", "Thickness / (m)": 4.0, "Unit weight / (kN/m³)": 20.0},
    ]
)

width = 12.0  # m
surface_pressure = 10.0  # kPa; held constant
mesh_size = 0.5  # m; suitable for this equilibrium demonstration

assert len(layers) > 0
assert np.all(layers.iloc[:, 1:].to_numpy(dtype=float) > 0)
assert width > 0
assert surface_pressure > 0
assert mesh_size > 0

thickness = layers["Thickness / (m)"].to_numpy()
gamma = layers["Unit weight / (kN/m³)"].to_numpy() * 1000
edges = np.r_[0, np.cumsum(thickness)]
depth = edges[-1]
layer_colours = ["#deedef", "#e5edda", "#f0e4d2"]

# A horizontal bar for each layer gives its true thickness and depth.
fig, (ax, aw) = plt.subplots(1, 2, figsize=(10, 4.8), constrained_layout=True)

centres = (edges[:-1] + edges[1:]) / 2

ax.barh(
    centres,
    width,
    height=thickness,
    color=layer_colours,
    edgecolor="0.4",
)

for i, row in layers.iterrows():
    ax.text(
        width / 2,
        centres[i],
        f"{row['Layer']}\n{row['Unit weight / (kN/m³)']:g} kN/m³",
        ha="center",
        va="center",
    )

# Ground surface
ax.hlines(0, 0, width, color="0.2", linewidth=1.5)

# Draw downward arrows to indicate uniform surcharge
n_arrows = 7
x_arrows = np.linspace(0.07 * width, 0.93 * width, n_arrows)

for x in x_arrows:
    ax.annotate(
        "",
        xy=(x, 0),
        xytext=(x, -0.08 * depth),
        arrowprops={"arrowstyle": "-|>", "lw": 1.2, "color": "tab:red"},
        annotation_clip=False,
    )

ax.text(
    width / 2,
    -0.105 * depth,
    rf"Uniform surcharge, $q_s = {surface_pressure:g}\ \mathrm{{kPa}}$",
    ha="center",
    va="center",
)

aw.stairs(
    gamma / 1000,
    edges,
    orientation="horizontal",
    baseline=None,
    color="tab:blue",
    linewidth=2,
)

ax.set(
    xlim=(0, width),
    ylim=(depth, -0.14 * depth),  # extend above the ground surface to show arrows
    xlabel="Width / m",
    ylabel="Depth / m",
)

aw.set(
    ylim=(depth, 0),
    xlabel="Unit weight / (kN/m³)",
    ylabel="Depth / m",
)

# Remove the box around the surcharge region
ax.spines["top"].set_visible(False)
ax.spines["left"].set_bounds(0, depth)
ax.spines["right"].set_visible(False)

plt.show()


# %% [markdown]
# ### Constitutive properties and stress history
#
# All soil layers follow the MCC model implemented as `ModCamClay_semiExpl` in
# OGS [1].
# The parameters $M$, $\lambda$, $\kappa$ and $\xi$ denote the critical-state
# stress ratio, virgin compression slope, unloading/reloading slope and
# Poisson's ratio, respectively.
# The slopes are defined in the $v$–$\ln p$ plane.
# The invariants $p$ and $q$ denote the mean and deviatoric effective stresses,
# respectively; primes identify effective normal stress components.
# The reference specific volume $v_{\mathrm{ref}}$ corresponds to the isotropic
# normal compression line at $p_{\mathrm{ref}}=1\,\mathrm{kPa}$.
#
# To establish the current effective stress state and the size of the MCC yield
# surface, stress history is prescribed through the vertical overconsolidation
# ratio (OCR):
#
# $$
# \mathrm{OCR}=\frac{\sigma'_{v,\max}}{\sigma'_{v,0}}.
# \tag{1}
# $$
#
# Here, $\sigma'_{v,\max}$ and $\sigma'_{v,0}$ are the maximum historical and
# current vertical effective stresses, respectively.
# Subscripts $0$ and $\max$ identify the initial and historical maximum states.
# Vertical OCR is generally distinct from the MCC cap-pressure ratio
# $p_{c0}/p_0$.
#
# The assumed stress history starts from a normally consolidated (NC) reference
# state at the maximum past vertical effective stress.
# This reference state precedes the elastic unloading used to define the current
# overconsolidated cases.
# Its at-rest coefficient $K_{0,\mathrm{NC}}$ is estimated using Jaky's
# relation, with $\phi'$ obtained from $M$ using the triaxial-compression
# relation [2]:
#
# $$
# K_{0,\mathrm{NC}}=1-\sin\phi',
# \qquad
# \sin\phi'=\frac{3M}{6+M}.
# \tag{2}
# $$
#
# To determine the current at-rest earth pressure coefficient $K_0$, elastic
# unloading under zero lateral strain is assumed [3]:
#
# $$
# d\sigma'_h=\frac{\xi}{1-\xi}\,d\sigma'_v,
# \tag{3}
# $$
#
# where $\sigma'_h$ and $\sigma'_v$ are the horizontal and vertical effective
# stresses.
# Starting from the historical horizontal effective stress
# $\sigma'_{h,\max}=K_{0,\mathrm{NC}}\,\sigma'_{v,\max}$, integration of Eq. (3)
# using Eq. (1) gives
#
# $$
# K_0=K_{0,\mathrm{NC}}\,\mathrm{OCR}
# -\frac{\xi}{1-\xi}(\mathrm{OCR}-1).
# \tag{4}
# $$
#
# The parameters and reconstructed stress history are verification inputs, not a
# soil calibration or a simulated historical loading path.

# %%
M = 1.2  # Critical-state slope
lam = 0.15  # Virgin compression index
kappa = 0.03  # Swelling index
xi = 0.3  # Poisson's ratio
v_ref = 3.2  # Specific volume on the isotropic normal compression line

OCR_values = [1, 2, 5]  # Compare these histories on the SAME ground and mesh.
reference_pressure = 1_000.0  # Pa

assert 0 < M < 3
assert 0 < kappa < lam
assert 0 <= xi < 0.5
assert all(np.isfinite(value) and value >= 1 for value in OCR_values)
K0_nc = 1 - 3 * M / (6 + M)


def lateral_ratio(ocr):
    # Elastic-unloading estimate of K0.
    return K0_nc * ocr - xi / (1 - xi) * (ocr - 1)


assert all(np.isfinite(lateral_ratio(o)) and lateral_ratio(o) > 0 for o in OCR_values)
display(
    pd.DataFrame(
        {"OCR": OCR_values, "K₀": [lateral_ratio(o) for o in OCR_values]}
    ).style.hide(axis="index")
)


# %% [markdown]
# ## 2. Compatible initial state
#
# ### Current effective stress state
#
# Taking depth $z$ as positive downward and compressive effective stresses as
# positive (opposite to the OGS stress convention), self-weight and surface
# surcharge $q_s$ determine the vertical effective stress.
# The horizontal effective stress follows from the OCR-dependent $K_0$ in
# Eq. (4):
#
# $$
# \sigma'_{v,0}(z)=q_s+\int_0^z\gamma(\zeta)\,d\zeta,
# \qquad
# \sigma'_{h,0}(z)=K_0\,\sigma'_{v,0}(z).
# \tag{5}
# $$
#
# Here, $\gamma$ is the depth-dependent unit weight and $\zeta$ is the
# integration depth.
# For the prescribed equal horizontal effective stresses and zero shear stress,
# the current mean effective stress $p_0$ and deviatoric effective stress $q_0$
# are
#
# $$
# p_0=\frac{\sigma'_{v,0}+2\sigma'_{h,0}}{3},
# \qquad
# q_0=|\sigma'_{v,0}-\sigma'_{h,0}|.
# \tag{6}
# $$
#
# ### Preconsolidation pressure
#
# Having established the current effective stress state in Eq. (6), the
# historical effective stress state is reconstructed to determine the size of
# the MCC yield surface.
# Using $\sigma'_{v,\max}=\mathrm{OCR}\,\sigma'_{v,0}$ from Eq. (1) and
# $K_{0,\mathrm{NC}}$ from Eq. (2), the historical effective stress invariants
# are
#
# $$
# p_{\max}=\frac{1+2K_{0,\mathrm{NC}}}{3}\,\sigma'_{v,\max},
# \qquad
# q_{\max}=|1-K_{0,\mathrm{NC}}|\,\sigma'_{v,\max}.
# \tag{7}
# $$
#
# The historical effective stress state is assumed to lie on the MCC yield
# surface [1,2]:
#
# $$
# f(p,q,p_c)=q^2+M^2p(p-p_c)=0,
# \tag{8}
# $$
#
# Substituting Eq. (7) into Eq. (8) and introducing a small numerical margin
# $\delta p_c$ gives the initial preconsolidation pressure, which is preserved
# during elastic unloading:
#
# $$
# p_{c0}=p_{\max}+\frac{q_{\max}^2}{M^2p_{\max}}+\delta p_c,
# \qquad
# \delta p_c=1\,\mathrm{Pa}.
# \tag{9}
# $$
#
# The numerical margin places the historical effective stress point slightly
# inside the yield surface to avoid exact yielding.
#
# ### Specific volume
#
# With the current mean effective stress $p_0$ from Eq. (6) and the
# preconsolidation pressure $p_{c0}$ from Eq. (9), the compatible initial
# specific volume $v_0$ follows from the isotropic normal compression and
# elastic unloading relations [1,2]:
#
# $$
# v_0=v_{\mathrm{ref}}
# -\lambda\ln\left(\frac{p_{c0}}{p_{\mathrm{ref}}}\right)
# +\kappa\ln\left(\frac{p_{c0}}{p_0}\right).
# \tag{10}
# $$
#
# The resulting initial state must satisfy physical and constitutive
# admissibility:
#
# $$
# p_0>0,
# \qquad
# v_0=1+e_0>1,
# \qquad
# f(p_0,q_0,p_{c0})\leq0,
# \tag{11}
# $$
#
# where $e_0$ is the initial void ratio.


# %% jupyter={"source_hidden": true} tags=["hide-input"]
def expected(z, ocr):
    # Integrate each layer's weight, then compute the current and historical states.
    sv = np.full_like(np.asarray(z, dtype=float), surface_pressure * 1000)
    for top, h, g in zip(edges[:-1], thickness, gamma, strict=False):
        sv += g * np.clip(np.asarray(z) - top, 0, h)
    sh = lateral_ratio(ocr) * sv
    p, q = (sv + 2 * sh) / 3, abs(sv - sh)
    p_max, q_max = ocr * sv * (1 + 2 * K0_nc) / 3, ocr * sv * abs(1 - K0_nc)
    pc = p_max + q_max * q_max / (M * M * p_max) + 1.0
    v = v_ref - lam * np.log(pc / reference_pressure) + kappa * np.log(pc / p)
    assert np.all(v > 1), "Incompatible MCC volume."
    assert np.all(
        (q * q + M * M * p * (p - pc)) / pc**2 <= 1e-10
    ), "Incompatible MCC inputs."
    return sv, sh, pc, v


# This checks all three proposed states before any simulation is started.
for ocr in OCR_values:
    expected(np.linspace(0, depth, 101), ocr)

# %% [markdown]
# ## 3. Numerical model
#
# A layer-aligned six-node triangular (T6) mesh is used for all three OCR cases.

# %% jupyter={"source_hidden": true} tags=["hide-input"]
# The committed OCR1 mesh defines the common geometry and quadrature.
soil = pv.read(source_dir / "soil_OCR1.vtu")
print(f"{soil.n_cells} T6 elements; {len(layers)} layers.")

# %% [markdown]
# ### 3.1. Mesh and boundary conditions
#
# Side rollers constrain horizontal displacement; the fixed base constrains both
# displacement components.
# The comparisons and verification checks use every integration point in the
# full domain.

# %% jupyter={"source_hidden": true} tags=["hide-input"]

# Reflect only a plotting copy so depth is positive downward.
plot_mesh = soil.copy()
plot_mesh.points[:, 1] *= -1
fig, ax = plt.subplots(figsize=(9, 6.8), constrained_layout=True)
ot.plot.contourf(
    plot_mesh,
    "density",
    fig=fig,
    ax=ax,
    show_edges=True,
    cbar=False,
    alpha=0,
    fontsize=10,
)
for i, (top, bottom) in enumerate(pairwise(edges)):
    ax.add_patch(
        Rectangle(
            (0, top),
            width,
            bottom - top,
            facecolor=layer_colours[i],
            edgecolor="none",
            zorder=-1,
        )
    )
    ax.text(
        width - 0.35,
        (top + bottom) / 2,
        layers.iloc[i]["Layer"],
        ha="right",
        va="center",
        fontsize=11,
        color="#173e55",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 3},
        zorder=5,
    )
for boundary in edges[1:-1]:
    ax.hlines(boundary, 0, width, color="#40788a", linewidth=1.6)

# Side rollers prevent horizontal motion and permit vertical movement.
support_colour = "#173e55"
for side, direction in [(0, -1), (width, 1)]:
    for z in np.linspace(0.6, depth - 0.6, 6):
        ax.add_patch(
            Polygon(
                [
                    (side, z),
                    (side + direction * 0.27, z - 0.17),
                    (side + direction * 0.27, z + 0.17),
                ],
                facecolor="white",
                edgecolor=support_colour,
                linewidth=1.2,
            )
        )
        for dz in [-0.11, 0.11]:
            ax.add_patch(
                Circle(
                    (side + direction * 0.34, z + dz),
                    0.055,
                    facecolor="white",
                    edgecolor=support_colour,
                    linewidth=1.1,
                )
            )
    wall = side + direction * 0.43
    ax.plot([wall, wall], [0, depth], color=support_colour, linewidth=1)
    ax.text(
        side + direction * 0.75,
        depth / 2,
        r"Roller: $u_x=0$",
        rotation=90,
        ha="center",
        va="center",
        color=support_colour,
        fontsize=10,
    )

# Both displacement components are constrained along the base.
ax.add_patch(
    Rectangle(
        (0, depth),
        width,
        0.23,
        facecolor="#e6ebee",
        edgecolor=support_colour,
        hatch="////",
        linewidth=1.2,
    )
)
ax.text(
    width / 2,
    depth + 0.52,
    r"Fixed base: $u_x=u_y=0$",
    ha="center",
    va="center",
    color=support_colour,
    fontsize=10,
)
for x in np.linspace(0.5, width - 0.5, 10):
    ax.annotate(
        "",
        xy=(x, 0),
        xytext=(x, -0.65),
        arrowprops={"arrowstyle": "-|>", "color": "#bd4a36", "lw": 1.4},
    )
ax.text(
    width / 2,
    -0.95,
    rf"Uniform surcharge $q_s={surface_pressure:g}$ kPa",
    ha="center",
    va="center",
    color="#a83e2c",
    fontsize=11,
)
ax.annotate(
    "Gravity",
    xy=(width + 1.05, 1.9),
    xytext=(width + 1.05, 0.65),
    ha="center",
    color=support_colour,
    fontsize=10,
    arrowprops={"arrowstyle": "-|>", "color": support_colour, "lw": 1.5},
)
ax.set(
    xlim=(-1.4, width + 1.7),
    ylim=(depth + 0.9, -1.35),
    xlabel="Horizontal position / m",
    ylabel="Depth / m",
    title="Layered ground and boundary conditions",
    xticks=np.arange(0, width + 1, 2),
    yticks=edges,
)
ax.spines[["top", "right"]].set_visible(False)
ax.set_aspect("equal")
plt.show()


# %% [markdown]
# ### 3.2. Initial-state input meshes
#
# A common PRJ file and small XML patches select the initial states for OCR 1, 2
# and 5, allowing their stress histories to be compared consistently.
# Each input mesh `soil_OCR*.vtu` stores the analytical effective stresses
# (Eq. 5) in `sigma_ip`, preconsolidation pressure (Eq. 9) in
# `material_state_variable_PreConsolidationPressure_ip`, and specific volume
# (Eq. 10) in `material_state_variable_VolumeRatio_ip`.
# OGS imports these integration-point fields automatically during
# initialisation.
#
# The PRJ explicitly maps `density` and `InitialVolumeRatio` as cell-based
# parameters.
# `InitialVolumeRatio` provides the fixed reference specific volume $v_0$ used
# by the constitutive law, while the integration-point `VolumeRatio` field
# initialises the evolving specific-volume state $v$, serving distinct roles.
#
# The cell below rebuilds these input meshes from Eqs. (5), (9) and (10), writes
# them to the output directory and checks that they match the committed inputs.

# %%
integration_order = 4  # As in the PRJ; seven points per T6 element.
ip_depth = -ot.mesh.to_ip_point_cloud(soil).points[:, 1]
cell_depth = -soil.cell_centers().points[:, 1]
layer_ids = np.clip(np.searchsorted(edges[1:], cell_depth), 0, len(layers) - 1)
for ocr in OCR_values:
    sv, sh, pc, v = expected(ip_depth, ocr)
    initial = soil.copy()
    initial.clear_field_data()
    initial.cell_data["density"] = gamma[layer_ids] / 9.81
    initial.cell_data["InitialVolumeRatio"] = expected(cell_depth, ocr)[3]
    # IPdata also writes the IntegrationPointMetaData required by the OGS reader.
    ip_fields = ot.mesh.IPdata(initial)
    ip_fields.set(
        "sigma_ip",
        integration_order,
        4,
        np.column_stack([-sh, -sv, -sh, np.zeros_like(sv)]),
    )
    ip_fields.set(
        "material_state_variable_PreConsolidationPressure_ip", integration_order, 1, pc
    )
    ip_fields.set("material_state_variable_VolumeRatio_ip", integration_order, 1, v)
    initial.save(out_dir / f"soil_OCR{ocr}.vtu")

    committed = pv.read(source_dir / f"soil_OCR{ocr}.vtu")
    for name in ["density", "InitialVolumeRatio"]:
        assert np.allclose(initial.cell_data[name], committed.cell_data[name]), name
    for name in ot.mesh.IPdata(committed):
        assert np.allclose(
            initial.field_data[name], committed.field_data[name], rtol=0, atol=1e-6
        ), name

# %% [markdown]
# ### 3.3. Computation
#
# Each OCR case is simulated under sustained gravity and surcharge with the
# projects `ground_OCR1.prj`, `ground_OCR2.xml` and `ground_OCR5.xml`. They are
# registered as CTests, which compare the final state with the committed
# results `final_OCR*.vtu`.
#
# Run from the test suite, where the `OGS_TESTRUNNER` environment variable is
# set, the notebook reads these committed results. Run interactively, for
# example in Jupyter or on Binder, it runs the three simulations itself.

# %% jupyter={"source_hidden": true} tags=["hide-input"]
project_files = {1: "ground_OCR1.prj", 2: "ground_OCR2.xml", 5: "ground_OCR5.xml"}


def final_state(ocr):
    if "OGS_TESTRUNNER" in os.environ:
        return pv.read(source_dir / f"final_OCR{ocr}.vtu")
    out = out_dir / f"OCR{ocr}"
    out.mkdir(exist_ok=True)
    process = ot.Project(input_file=source_dir / project_files[ocr]).run_model(
        logfile=out / "ogs.log", args=f'--log-level error -o "{out}"', write_logs=True
    )
    assert process.returncode == 0, f"OGS failed; inspect {out / 'ogs.log'}"
    # The output prefix is the mesh name, which identifies the OCR case.
    return pv.read(out / f"soil_OCR{ocr}_t_1.000000.vtu")


finals, points = {}, {}
for ocr in OCR_values:
    finals[ocr] = final_state(ocr)
    # The assigned IP state must survive initialisation and the hold unchanged.
    assigned = pv.read(source_dir / f"soil_OCR{ocr}.vtu")
    for field in ot.mesh.IPdata(assigned):
        assert np.allclose(
            finals[ocr].field_data[field].ravel(),
            assigned.field_data[field].ravel(),
            rtol=0,
            atol=1e-9,
        ), f"Hold changed {field}"
    # Actual material-point values.
    points[ocr] = ot.mesh.to_ip_point_cloud(finals[ocr])

# %% [markdown]
# ## 4. Results and verification
#
# ### 4.1. Effective stress profiles and analytical differences
#
# Top row: analytical profiles (lines) and final OGS values (points).
# Bottom row: OGS minus analytical values.
# Both rows include every integration point in the domain.
# Each point is plotted at its depth, regardless of its horizontal position;
# points at the same depth may overlap.
# The differences are neither averaged nor reduced to ranges.
# Zero indicates equality at stored precision.

# %%
colours = dict(zip(OCR_values, plt.colormaps["tab10"].colors, strict=False))
quantities = {
    "Vertical effective stress": r"$\sigma'_v$",
    "Horizontal effective stress": r"$\sigma'_h$",
    "Preconsolidation pressure": r"$p_c$",
}
error_rows = []
fig, axes = plt.subplots(2, 3, figsize=(12, 6.5), sharex=True, constrained_layout=True)
profile_depth = np.unique(np.r_[np.linspace(0, depth, 300), edges])
for ocr, ip in points.items():
    z = -ip.points[:, 1]
    sv, sh, pc, _ = expected(z, ocr)
    analytical_values = np.column_stack([sv, sh, pc])
    numerical_values = np.column_stack(
        [
            -ip["sigma_ip"][:, 1],
            -ip["sigma_ip"][:, 0],
            ip["material_state_variable_PreConsolidationPressure_ip"].ravel(),
        ]
    )
    errors = numerical_values - analytical_values
    assert np.all(
        np.isfinite(errors)
    ), f"Non-finite analytical difference for OCR {ocr}"
    error_rows.append([ocr, *np.max(np.abs(errors), axis=0)])
    analytical_profiles = expected(profile_depth, ocr)[:3]
    for col in range(3):
        axes[0, col].plot(
            profile_depth,
            analytical_profiles[col] / 1000,
            color=colours[ocr],
            linewidth=1.2,
        )
        axes[0, col].scatter(
            z,
            numerical_values[:, col] / 1000,
            s=5,
            alpha=0.35,
            color=colours[ocr],
            rasterized=True,
        )
        axes[1, col].scatter(
            z, errors[:, col], s=5, alpha=0.45, color=colours[ocr], rasterized=True
        )
for col, (name, symbol) in enumerate(quantities.items()):
    axes[0, col].set(
        title=f"{name} {symbol}",
        ylabel="Effective stress / kPa" if col < 2 else "Pressure / kPa",
    )
    axes[1, col].axhline(0, color="0.5", linewidth=0.5)
    axes[1, col].set(
        xlabel="Depth / m", ylabel="OGS - analytical / Pa", xlim=(0, depth)
    )
    axes[1, col].ticklabel_format(
        axis="y", style="sci", scilimits=(0, 0), useOffset=False
    )
    for row in range(2):
        axes[row, col].grid(True, alpha=0.2)
handles = [
    Line2D([], [], color=colours[ocr], label=f"OCR {ocr:g}") for ocr in OCR_values
]
handles += [
    Line2D([], [], color="black", label="Analytical profile"),
    Line2D(
        [],
        [],
        color="black",
        linestyle="none",
        marker="o",
        markerfacecolor="black",
        label="OGS: all integration points",
    ),
]
fig.legend(
    handles=handles, loc="outside lower center", ncol=len(handles), frameon=False
)
plt.show()
error_table = pd.DataFrame(
    error_rows,
    columns=[
        "OCR",
        *[f"Max |{name.lower()} difference| / Pa" for name in quantities],
    ],
)
display(
    error_table.style.format(dict.fromkeys(error_table.columns[1:], "{:.3e}")).hide(
        axis="index"
    )
)

# %% [markdown]
# ### 4.2. Equilibrium and state preservation
#
# The bottom reaction must balance self-weight and surcharge, with negligible
# displacement, strain and plastic evolution.
# These checks complement the effective-stress comparison; their tolerances are
# numerical acceptance criteria, not parameter uncertainty.
# Residuals are reported here separately from the stored-stress differences of
# Section 4.1: unchanged stored stresses do not imply zero displacement, strain
# or reaction residuals, i.e. zero physical or discretisation error.

# %% jupyter={"source_hidden": true} tags=["hide-input"]
checks = []
for ocr, ip in points.items():
    mesh = finals[ocr]
    sv, sh, pc, v = expected(-ip.points[:, 1], ocr)
    target = np.column_stack([-sh, -sv, -sh, np.zeros_like(sv)])
    stress_error = abs(ip["sigma_ip"] - target).max()
    movement = abs(mesh["displacement"]).max()
    strain = abs(mesh.field_data["epsilon_ip"]).max()
    reaction = mesh["NodalForces"][np.isclose(mesh.points[:, 1], -depth), 1].sum()
    load = width * expected(depth, ocr)[0]
    cap_error = abs(
        ip["material_state_variable_PreConsolidationPressure_ip"].ravel() - pc
    ).max()
    volume_error = abs(ip["material_state_variable_VolumeRatio_ip"].ravel() - v).max()
    plastic = abs(ip["material_state_variable_EquivalentPlasticStrain_ip"]).max()
    passed = [
        stress_error < 0.1,
        movement < 1e-8 and abs(reaction - load) < 0.01,
        cap_error < 0.1 and volume_error < 1e-9 and plastic < 1e-9,
    ]
    assert all(passed), f"Review OCR {ocr} before proceeding."
    checks.append([ocr, movement, strain, abs(reaction - load), plastic, volume_error])
residual_columns = [
    "Max displacement component / m",
    "Max |ε| / 1",
    "Reaction imbalance / (N/m)",
    "Equivalent plastic strain / 1",
    "Max specific volume error / 1",
]
display(
    pd.DataFrame(checks, columns=["OCR", *residual_columns])
    .style.format(dict.fromkeys(residual_columns, "{:.3e}"))
    .hide(axis="index")
)


# %% [markdown]
# ### 4.3. Yield admissibility
#
# The MCC yield surfaces and the integration points with maximum mean effective
# compression in each OCR case are compared on common axes.
# Admissibility is checked throughout the domain using the dimensionless yield
# function $\widehat f=f/p_c^2$, where $\widehat f\leq0$ denotes a state on or
# inside the yield surface.
#
# For these initial states, the normally consolidated soil (OCR 1) lies close to
# yielding, whereas the overconsolidated soils (OCR 2 and 5) lie inside their
# yield surfaces and can undergo further elastic stress changes before reaching
# yield.

# %% jupyter={"source_hidden": true} tags=["hide-input"]
# Evaluate full effective stress invariants at every IP;
# select maximum p separately for each OCR.
yield_rows = []
fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
for ocr in OCR_values:
    ip = points[ocr]
    stress = ip["sigma_ip"]
    p_eff = -stress[:, :3].sum(axis=1) / 3
    dev = stress[:, :3] + p_eff[:, None]
    q_eff = np.sqrt(1.5 * ((dev**2).sum(axis=1) + 2 * stress[:, 3] ** 2))
    cap = ip["material_state_variable_PreConsolidationPressure_ip"].ravel()
    fhat = (q_eff**2 + M * M * p_eff * (p_eff - cap)) / cap**2
    assert np.all(np.isfinite(fhat)), "Non-finite yield function."
    assert fhat.max() <= 1e-10, "State outside the MCC cap."
    idx = int(np.argmax(p_eff))  # Highest mean compression, not largest yield residual.
    yield_rows.append([ocr, cap[idx] / 1000, fhat.max()])
    p_curve = np.linspace(0, cap[idx], 200)
    ax.plot(
        p_curve / 1000,
        M * np.sqrt(p_curve * (cap[idx] - p_curve)) / 1000,
        color=colours[ocr],
        label=f"OCR {ocr:g}",
    )
    ax.plot(
        p_eff[idx] / 1000,
        q_eff[idx] / 1000,
        "o",
        color=colours[ocr],
        markersize=5,
    )
# Include the largest selected cap and its maximum q=M*pc/2.
maximum_cap = max(row[1] for row in yield_rows)
ax.set(
    title="MCC yield surfaces and selected states",
    xlabel="Mean effective stress p' / kPa",
    ylabel="Deviatoric effective stress q / kPa",
    xlim=(0, 1.05 * maximum_cap),
    ylim=(0, 1.05 * M * maximum_cap / 2),
)
handles, labels = ax.get_legend_handles_labels()
handles.append(Line2D([], [], color="black", marker="o", linestyle="none"))
labels.append("Selected material point")
fig.legend(handles, labels, loc="outside lower center", ncol=4, frameon=False)
plt.show()
display(
    pd.DataFrame(
        {
            "OCR": [row[0] for row in yield_rows],
            "Maximum f / pc² in domain": [row[-1] for row in yield_rows],
        }
    )
    .style.format({"Maximum f / pc² in domain": "{:.3e}"})
    .hide(axis="index")
)


# %% [markdown]
# ## 5. Conclusions and outlook
#
# This benchmark verifies the preservation of a compatible geostatic state in
# layered ground with different stress histories and MCC hardening enabled.
# It provides a checked starting point for subsequent geotechnical loading;
# element deactivation [4–6] is available in OGS for excavation, but is not
# exercised here.
# At identical present-day vertical stress, the three OCR cases differ in
# lateral stress and preconsolidation pressure, so equal vertical loading does
# not imply equal stress or constitutive history.
# Newly placed soil requires its own compatible material state and placement
# reference; a general staged-placement workflow is beyond the scope of this
# benchmark.
#
# ## References
#
#
# [1] Silbermann, C., and Nagel, T. (2023).
# [Implementation of the Modified Cam Clay Model in MFront/OpenGeoSys](https://www.opengeosys.org/docs/benchmarks/small-deformations/modifiedcamclay/ModifiedCamClay_report.pdf).
# OpenGeoSys technical report describing the MCC formulation, MFront
# implementation, state variables, pressure-dependent elasticity, and numerical
# integration.
#
# [2] Itasca.
# [Modified Cam-Clay Model](https://docs.itascacg.com/3dec700/common/models/camclay/doc/modelcamclay.html).
# Model documentation covering the MCC yield surface, hardening,
# preconsolidation pressure, specific volume, and initial-state relations.
#
# [3] Bentley Systems / Seequent.
# [PLAXIS 2D Reference Manual, Version 2025.1](https://files.seequent.com/PLAXIS/Manuals/PLAXIS_2D/English/PLAXIS_2D_2_Reference%20Manual.pdf),
# Section 6.1.8.1, Eq. 6–42.
# Automatic initial lateral stress estimation using $K_0$, OCR, POP, and
# unloading/reloading elasticity.
#
# [4] OpenGeoSys.
# [Linear; Element deactivation](https://www.opengeosys.org/6.5.9/docs/benchmarks/small-deformations/mechanics-linear-element_deactivation/).
# Benchmark demonstrating time-dependent element deactivation in the
# `SmallDeformation` process.
#
# [5] OpenGeoSys.
# [Solving Kirsch's problem using the release nodal force approach](https://www.opengeosys.org/stable/docs/benchmarks/small-deformations/kirsch/).
# Mechanics benchmark including an element-deactivation representation of cavity
# excavation.
#
# [6] OpenGeoSys.
# [DeactivatedSubdomain documentation](https://doxygen.opengeosys.org/6.5.9/d0/d63/structProcessLib_1_1DeactivatedSubdomain.html).
# Documentation of space- and time-dependent subdomain deactivation.
#
