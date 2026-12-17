# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: -all
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.16.4
#   kernelspec:
#     display_name: .venv (3.12.13)
#     language: python
#     name: python3
# ---

# %% [raw]
# +++
# title = "Ideal Gas Compressed by an Elastic Piston"
# date = "2018-08-16"
# author = "Christoph Lehmann, Noor Hasan & Linus Walter"
# image = "figures/piston_chamber.png"
# weight = 2
# web_subsection = "python-bc"
# +++


# %% [markdown]
# ## Overview
#
# This benchmark demonstrates coupling a linear elastic solid with a
# nonlinear pressure boundary condition defined in Python, including correct
# Jacobian computation for Newton-Raphson nonlinear solver convergence.
#
# **Motivation**
#
# The aims of this test case are:
#
# * to show that it is possible to prescribe boundary conditions only on parts
#   of a given geometry
# * to assert that the computation of fluxes (in this case mechanical
#   stresses) that depend nonlinearly on the primary variables is implemented
#   correctly.

# %% [markdown]
# ## Problem Description
#
# This benchmark aims to model an elastic piston that is sealing a
# chamber filled with an ideal gas. For the model, the symmetry axis
# ($x = 0$) and the outer wall ($x = R$) are assumed to be fixed in normal
# direction. The piston's top face is compressed by a prescribed displacement
# applied in load steps. The piston's bottom face can displace in normal
# direction depending on the gas pressure in the chamber, which subjects the
# piston to compression (see Figure 1).
#
# The simulation runs from $t = 0$ to $t = 10$ with a fixed time step
# $\Delta t = 1$, i.e. 10 load steps, each solved with a Newton-Raphson
# solver.
#
# ### Governing Process
#
# The **Small Deformation** process in OGS solves the mechanical behaviour
# of solids under small deformations and is suitable for stress and
# deformation analyses. The governing partial differential equation is:
#
# $$
# \nabla \cdot \boldsymbol{\sigma} + \boldsymbol{b} = 0 \, , \tag{1}
# $$
#
# where $\boldsymbol{\sigma}$ is the Cauchy stress tensor and $\boldsymbol{b}$
# is the body force. The strain-displacement relationship for small
# deformations is:
#
# $$
# \boldsymbol{\varepsilon} = \frac{1}{2}(\nabla
# \mathbf{u} + (\nabla \mathbf{u})^T) \, , \tag{2}
# $$
#
# where $\mathbf{u}$ is the displacement vector. The piston is linear
# elastic and isotropic,
#
# $$
# \boldsymbol{\sigma} = \mathbb{C} : \boldsymbol{\varepsilon} \, ,
# $$
#
# with the elasticity tensor $\mathbb{C}$ given by Young's modulus $E$ and
# Poisson's ratio $\nu$ (Table 1). Body forces are neglected,
# $\boldsymbol{b} = \boldsymbol{0}$. For details, see the documentation page of
# [Small Deformation](https://www.opengeosys.org/docs/processes/small-deformation/smalldeformation/).
#
# ### Assumptions
#
# - 2D axisymmetric domain (see radial cross-section in Figure 1); $x$ is the
#   radial and $y$ the axial coordinate
# - Small deformations; the axial strain reaches about 13 % at $t = 10$,
#   which is accepted because the benchmark verifies the Python boundary
#   condition and its Jacobian rather than predicting real piston behaviour
# - Linear elastic isotropic material
# - Initially unstressed elastic piston
# - Frictionless piston (no friction between piston and chamber wall)
# - Isothermal ideal gas behaviour
#
# <figure style="text-align:center;">
#    <img src="./figures/piston_chamber.png" alt="Elastic Piston Chamber">
#    <figcaption>Figure 1: Elastic piston chamber</figcaption>
# </figure>
#
# ### Domain and Geometry
#
# The domain mesh consists of 500 quadrilateral cells (25 radial $\times$ 20
# axial).
#
# **Table 1: Model parameters and material properties.**
#
# | Category | Variable | Value | SI Unit |
# |----------|----------|-------|---------|
# | **Geometry** | Radius $R$ | $0.05$ | $\mathrm{m}$ |
# | | Initial chamber height $h_0$ | $0.1$ | $\mathrm{m}$ |
# | | Piston thickness $d$ | $0.04$ | $\mathrm{m}$ |
# | | Initial volume $V_0$ | $7.854 \times 10^{-4}$ | $\mathrm{m}^3$ |
# | **Material** | Young's modulus $E$ | $1.0 \times 10^6$ | $\mathrm{Pa}$ |
# | | Poisson's ratio $\nu$ | $0.3$ | - |
# | **Gas** | Initial pressure $p_0$ | $1.0 \times 10^5$ | $\mathrm{Pa}$ |
#
#
# ### Boundary Conditions
#
# The boundary conditions are implemented in the Python script
# [piston_bc.py](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/Tests/Data/Mechanics/Linear/PythonPiston/piston_bc.py?ref_type=heads)
# which is referred to under the tag `<python_script>` in
# [piston.prj](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/Tests/Data/Mechanics/Linear/PythonPiston/piston.prj?ref_type=heads).
#
# - **X-displacement (class `BC_X`, object `bc_x`):** $u_x = 0$ at $x = 0$
#   (symmetry axis) and $x = R$ (outer wall). Nodes on these boundaries are
#   fixed in the radial direction (Dirichlet condition).
#
# - **Y-displacement (class `BC_Y`, object `bc_y`):**
#   - **Top boundary** ($y = 0.04$ m): prescribed compression
#     $u_y = -t \cdot h_0 / 20$, where $t$ is the simulation time
#     (Dirichlet condition). At $t = 10$ the top has moved by
#     $-h_0/2 = -0.05$ m, more than the piston thickness $d$.
#   - **Bottom boundary** ($y = 0$): gas pressure from the chamber, applied as a
#     Neumann (flux) condition through `getFlux`: a normal traction
#     $t_y = p_{\text{chamber}}(u_y)$ pushing the bottom face upwards ($+y$),
#     which also returns $\partial p / \partial u_y$ as its Jacobian. No
#     Dirichlet condition is set there. This condition is set through the
#     ideal gas law defined in
#     [chamber.py](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/Tests/Data/Mechanics/Linear/PythonPiston/chamber.py?ref_type=heads)
#     based on the relationship
#     $$ pV = \text{constant} \quad \Rightarrow \quad
#     p(u_y) = \frac{p_0 V_0}{V(u_y)} \, , \tag{3} $$
#     where $p_0 = 10^5$ $\mathrm{Pa}$ is the initial pressure,
#     $V_0 = \pi R^2 h_0$ is the initial volume,
#     and $V(u_y) = \pi R^2 (h_0 + u_y)$ is the current volume. $u_y$ is
#     evaluated pointwise; it equals the displacement of the whole bottom face
#     because that face stays flat (uniform compression). The nonlinear
#     Jacobian for the Newton solver is:
#     $$ \frac{\partial p}{\partial u_y} = -\frac{p_0 h_0}{(h_0 + u_y)^2}
#     \, . \tag{4} $$
#     See
#     [Defining boundary conditions with Python](https://www.opengeosys.org/docs/userguide/features/python_bc/)
#     page for more information.
#
#   - **Side boundaries** ($x = 0$, $x = R$): no condition on $u_y$, i.e.
#     zero shear traction (frictionless).
#
# - The remaining components are traction-free as well: $u_x$ is free on the
#   top and bottom faces.

# %% [markdown]
# ## Model Execution
#
# ### Prerequisites
#
# You need to have a working OGS installation accessible via OGSTools
# on your local machine to run this notebook. Creating a virtual environment
# is recommended. A detailed installation guide can be found in the OGS
# [documentation](https://www.opengeosys.org/docs/userguide/basics/introduction/#install-via-pip)
# page.

# %% [markdown]
# ### Run OGS simulation

# %%
import os
from pathlib import Path

import chamber
import matplotlib.pyplot as plt
import numpy as np
import ogstools as ot

# %%
# Make local modules accessible by the OGS subprocesses.
os.environ["PYTHONPATH"] = (
    str(Path.cwd()) + os.pathsep + os.environ.get("PYTHONPATH", "")
)

# %%
out_dir = Path(os.environ.get("OGS_TESTRUNNER_OUT_DIR", "_out"))
out_dir.mkdir(parents=True, exist_ok=True)

model = ot.Model(project=Path("piston.prj"))
sim = model.run(out_dir, overwrite=True)

assert sim.status == sim.Status.done, sim.status_str

ms = sim.meshseries
print(
    f"Simulation completed: {len(ms.timesteps)} timesteps, final time = {ms.timevalues[-1]}"
)

# %% [markdown]
# ### Extract results at the centre point
# We probe at the centre of the piston's bottom face (0,0,0), which is
# located at the bottom left corner of the modelling domain (see Figure 1).
# Since the chamber itself is not part of the modelling domain, we use
# mechanical equilibrium at the piston's bottom face. The gas
# pressure acts there as a normal traction, so the chamber
# pressure equals the normal stress applied on that face. OGS
# uses a tension-positive sign convention, so the compressive
# stress $\sigma_{yy}$ is negative; negating it gives the
# (positive) gas pressure, $p = -\sigma_{yy}$.

# %%
uys = ms.probe_values([0, 0, 0], "displacement")[:, 1]
# Gas pressure p = -sigma_yy in Pa
ps = -ms.probe_values([0, 0, 0], "sigma")[:, 1]

print(f"Displacement range: {uys.min():.6f} to {uys.max():.6f} m")
print(f"Pressure range: {ps.min():.2f} to {ps.max():.2f} Pa")

uys_ana = np.linspace(uys.min(), uys.max(), 100)
ps_ana = chamber.p_chamber(uys_ana)

# %% [markdown]
# ## Results
#
# ### Vertical Displacement Profiles
#
# The piston is laterally confined ($u_x = 0$ at $x = 0$ and $x = R$),
# frictionless at the walls and loaded uniformly on its top and bottom
# faces. The piston is therefore in a uniaxial strain state: $u_x = 0$
# everywhere and $u_y$ is constant in $x$ and linear in $y$. A contour
# plot of $u_y$ thus only shows horizontal bands; instead, the profile
# $u_y(y)$ along the symmetry axis $x = 0$ is plotted for all load steps.

# %%
fig_profiles, ax = plt.subplots(figsize=(9, 6))
colors = plt.cm.viridis(np.linspace(0, 1, len(ms.timevalues) - 1))
for i, color in zip(range(1, len(ms.timevalues)), colors, strict=True):
    mesh = ms.mesh(i)
    on_axis = np.isclose(mesh.points[:, 0], 0.0)
    y = mesh.points[on_axis, 1]
    order = np.argsort(y)
    ax.plot(
        mesh["displacement"][on_axis, 1][order],
        y[order],
        marker="o",
        markersize=3,
        color=color,
        label=f"t = {ms.timevalues[i]:g}",
    )
ax.set_xlabel("Vertical displacement $u_y$ / m", fontsize=12)
ax.set_ylabel("$y$ / m", fontsize=12)
ax.set_title("Vertical displacement along the symmetry axis", fontsize=14)
ax.legend(fontsize=9, loc="center left", bbox_to_anchor=(1.0, 0.5))
ax.grid(True, alpha=0.3)
fig_profiles.tight_layout()
plt.show()

# %% [markdown]
# The profiles are straight lines: the strain $\varepsilon_{yy}$ is uniform
# in the piston. The top end of each line is the prescribed displacement
# $u_y = -t \cdot h_0 / 20$; the bottom end is the displacement at which the
# gas pressure balances the elastic stress of the piston.
#
# The uniaxial strain state and the limits of $u_y$ are asserted. With the
# constrained (oedometric) modulus $M = E (1 - \nu) / ((1 + \nu)(1 - 2\nu))$
# and the uniform strain $\varepsilon_{yy} = (u_\text{top} - u_\text{bot}) / d$,
# equilibrium at the bottom face, $M \varepsilon_{yy} = -p(u_\text{bot})$,
# gives a quadratic equation for $u_\text{bot}$:
#
# $$
# u_\text{bot}^2 + (h_0 - u_\text{top})\, u_\text{bot} - h_0 u_\text{top}
#   = \frac{p_0 h_0 d}{M} \, .
# $$
#
# Its root with $u_\text{bot} > -h_0$ is the analytical bottom displacement.

# %%
E = 1.0e6
nu = 0.3
d = 0.04
M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
p_0 = 1.0e5
h_0 = 0.1
for i in range(1, len(ms.timevalues)):
    mesh = ms.mesh(i)
    t = ms.timevalues[i]
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    u_x, u_y = mesh["displacement"][:, 0], mesh["displacement"][:, 1]
    # Uniaxial strain: no radial displacement, u_y independent of x.
    np.testing.assert_allclose(u_x, 0.0, rtol=0, atol=1e-15)
    for y_level in np.unique(y):
        np.testing.assert_allclose(
            u_y[y == y_level], u_y[y == y_level][0], rtol=0, atol=1e-15
        )
    # Upper limit of u_y: the prescribed displacement of the top face.
    u_top = -t * h_0 / 20
    np.testing.assert_allclose(u_y.min(), u_top, rtol=1e-14, atol=0)
    np.testing.assert_allclose(u_y[y == d], u_top, rtol=1e-14, atol=0)
    # Lower limit of u_y: the bottom face, from the quadratic equation above.
    b = h_0 - u_top
    c = -h_0 * u_top - p_0 * h_0 * d / M
    u_bot = (-b + np.sqrt(b**2 - 4 * c)) / 2
    np.testing.assert_allclose(u_y.max(), u_bot, rtol=1e-12, atol=0)
    np.testing.assert_allclose(u_y[y == 0], u_bot, rtol=1e-12, atol=0)
print("Assertion passed: uniaxial strain state and limits of u_y")

# %% [markdown]
# ### Pressure-Displacement Curve on the Bottom Boundary of the Piston

# %%
fig_comparison, ax = plt.subplots(figsize=(10, 6))

ax.scatter(uys[1:], ps[1:], color="red", label="OGS (numerical)", zorder=5, s=80)
ax.plot(
    uys_ana, ps_ana, color="blue", linestyle="--", label="Ideal gas law (analytical)"
)

ax.set_xlabel("Displacement of the piston $u_y$ / m", fontsize=12)
ax.set_ylabel("Pressure inside the chamber $p$ / Pa", fontsize=12)
ax.set_title(
    "Pressure-Displacement Curve for Ideal Gas Compressed by Elastic Piston",
    fontsize=14,
)
ax.legend(fontsize=10)
ax.grid(True, alpha=0.3)
fig_comparison.tight_layout()
plt.show()

# %% [markdown]
# The plot shows that the relation between the stress in the piston
# and its displacement coincides with the pressure-volume relation of
# the chamber demonstrating the correct implementation of Python BCs
# depending nonlinearly on primary variables in OGS.

# %% [markdown]
# ### Verification of Pressure and Jacobian
#
# Validate the numerical pressure against the analytical ideal gas law at the
# centre point. The Newton iterations are converged to $10^{-16}$ m in the
# displacement, so the remaining error comes from floating-point round-off in
# the stress, about $10^{-14}$ relative. A relative tolerance of $10^{-12}$
# leaves a safety margin of more than an order of magnitude:

# %%
# Ideal gas law written out with the values of Table 1, independent of
# chamber.py, which the boundary condition itself uses; p_0 and h_0 are
# defined above.
ps_analytical = p_0 * h_0 / (h_0 + uys)
# The first output (t=0) is the unstressed initial state and is skipped.
# piston.prj: t = 0 to 10 with fixed dt = 1, output at every step.
assert len(ps) == 11, len(ps)
assert ms.timevalues[-1] == 10, ms.timevalues[-1]
np.testing.assert_allclose(ps[1:], ps_analytical[1:], rtol=1e-12, atol=0)
print(
    "Assertion passed: numerical pressure matches analytical ideal gas law within rtol=1e-12"
)

# %% [markdown]
# A correct Jacobian $\partial p / \partial u_y$ gives quadratic Newton
# convergence: every load step converges in 4 iterations. Without the
# Jacobian the solver still converges, but needs 10 to 15 iterations per step,
# so the iteration count verifies the Jacobian:

# %%
newton = sim.log.convergence_newton_iteration().reset_index()
iterations = newton.groupby("time_step")["iteration_number"].max()
assert len(iterations) == 10, iterations
assert iterations.max() <= 5, iterations
print(f"Newton iterations per load step: {iterations.astype(int).tolist()}")
