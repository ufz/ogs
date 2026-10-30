+++
author = "Wenqing Wang, Feliks Kiszkurno"
date = "2026-10-23"
title = "Thermo-Hydro-Mechanics Process (THM)"
weight = 1
+++

## Introduction

The Thermo-Hydro-Mechanics (THM) process models heat transport, liquid flow and
deformation in a fully saturated porous medium. The pore space may additionally
contain a frozen liquid phase (ice), which makes the process suitable for
freezing and thawing problems.

### Key features

- Monolithic and staggered coupling schemes. The staggered scheme uses the
  fixed stress split, extended by a thermal term.
- Mass or volume balance form of the liquid flow equation.
- Any solid constitutive model available for the small deformation processes,
  e.g. linear elastic, `Lubby2`, `CreepBGRa` or `MFront`.
- Optional frozen liquid phase with its own constitutive relation, latent heat
  and phase change expansion.
- Optional thermo-osmosis.
- Numerical stabilisation of the heat advection.
- Initial stress, given either as effective or as total stress.

### Physical variables

- **Primary variables**: temperature $T$, liquid pressure $p$ and displacement
  $\mathbf{u}$.
- **Secondary variables**: among others the effective stress $\mathbf\sigma'$,
  the strains $\mathbf\varepsilon$ and $\mathbf\varepsilon_m$, the Darcy
  velocity $\mathbf{q}$, the liquid density and viscosity, and, with a frozen
  liquid phase, the ice stress and the ice volume fraction.

Temperature and pressure must be interpolated with linear shape functions
(`<order>1</order>`). The displacement can use any order supported by the mesh,
typically quadratic.

## Theoretical background

### Notation

| Symbol | Meaning |
| --- | --- |
| $\phi$ | Porosity; it cannot depend on the strain |
| $\alpha$ | Biot coefficient |
| $\phi_{fr} = S_{fr}(T)\,\phi$ | Ice volume fraction, $S_{fr}$ the frozen liquid saturation |
| $\alpha' = \alpha\left[1 + \frac{\phi_{fr}}{\phi}\left(\frac{\rho_{fr}}{\rho_L} - 1\right)\right]$ | Ice-modified Biot coefficient, $\alpha' = \alpha$ without ice |
| $K$, $c_s = 1/K$ | Drained bulk modulus of the solid skeleton (from the elastic tangent of the solid constitutive model) and its compressibility |
| $\beta_{SR} = (1-\alpha)\,c_s$ | Compressibility of the solid grains |
| $c_f = \frac{1}{\rho_L}\frac{\partial\rho_L}{\partial p}$ | Liquid compressibility |
| $\beta_f = -\frac{1}{\rho_L}\frac{\partial\rho_L}{\partial T}$ | Volumetric thermal expansivity of the liquid |
| $\mathbf\alpha_T$, $\alpha_T = \mathrm{tr}\,\mathbf\alpha_T$ | Linear thermal expansivity of the solid (as a Kelvin vector) and its volumetric counterpart |
| $\rho_S$, $\rho_L$, $\rho_{fr}$ | Densities of solid, liquid and ice |
| $c_S$, $c_L$, $c_{fr}$ | Specific heat capacities of solid, liquid and ice |
| $\mathbf K$, $\mu$, $k_{rel}$ | Intrinsic permeability, liquid viscosity, relative permeability ($k_{rel} = 1$ without ice) |
| $\mathbf K_{pT}$ | Thermo-osmotic coefficient (zero if thermo-osmosis is not defined) |
| $\mathbf b$ | Specific body force |
| $s$ | Scaling of the flow equation: $\rho_L$ for the mass balance, $1$ for the volume balance |

The time derivative $\dot{(\cdot)}$ is discretised with the backward Euler
method.

### Momentum balance

$$
\nabla\cdot\left(\mathbf\sigma' + \phi_{fr}\mathbf\sigma'_{I} - \alpha' p\,\mathbf I\right) + \rho\,\mathbf b = \mathbf 0,
$$
with $ \rho = (1-\phi)\rho_S + \phi\rho_L + \phi_{fr}(\rho_{fr} - \rho_L)$.

The effective stress $\mathbf\sigma'$ is computed by the solid constitutive
model from the mechanical strain

$$
\mathbf\varepsilon_m = \mathbf\varepsilon_{m,n-1} + \Delta\mathbf\varepsilon - \mathbf\alpha_T\,\Delta T,
$$

i.e. the total strain increment minus the thermal strain increment. The ice
stress $\mathbf\sigma'_I$ is computed by the ice constitutive relation from a
strain that contains the thermal expansion of the ice and its phase change
expansion. All ice terms vanish if the medium has no `FrozenLiquid` phase.

### Mass (or volume) balance of the pore liquid

$$
s\left[S_p\,\dot p - S_T\,\dot T + \alpha'\,\dot\varepsilon_v\right] + \nabla\cdot\left(s\,\mathbf q\right) = 0,
$$

with $\varepsilon_v = \mathrm{tr}\,\mathbf\varepsilon$ the volumetric strain and
the Darcy velocity

$$
\mathbf q = -k_{rel}\frac{\mathbf K}{\mu}\left(\nabla p - \rho_L\mathbf b\right) - \mathbf K_{pT}\nabla T .
$$

The storage coefficients are

$$
\begin{cases}
S_p = \phi\,c_f + (\alpha - \phi)\,\beta_{SR} + \Delta S_p^{fr},\\
S_T = \phi\,\beta_f + (\alpha - \phi)\,\alpha_T + \Delta S_T^{fr},
\end{cases}
$$

where $\Delta S_p^{fr}$ and $\Delta S_T^{fr}$ are the contributions of the
frozen liquid phase. Note that $S_p$ and $S_T$ use the plain Biot coefficient
$\alpha$, while the strain coupling term uses $\alpha'$.

The liquid thermal expansion $\beta_f$ is always computed from the temperature
derivative of the liquid density. A `thermal_expansivity` property given on the
`AqueousLiquid` phase is rejected with an error, because it would be silently
ignored otherwise.

With `<equation_balance_type>volume</equation_balance_type>` the equation is
divided by the liquid density ($s=1$). This requires a liquid density of type
`Constant`, see [below](#balance-equation-type-mass-or-volume).

### Energy balance

$$
\left(C_{\mathrm{sens}} - C_{\mathrm{lat}}\right)\dot T  + \rho_L c_L\,\mathbf q \cdot\nabla T - \nabla\cdot\left(\mathbf\lambda\nabla T\right)  - \nabla\cdot\left(T\,\mathbf K_{pT}\nabla p\right) = 0,
$$

with the sensible and the latent heat capacities

$$
\begin{cases}
C_{\mathrm{sens}} = \phi\rho_L c_L + (1-\phi)\rho_S c_S + \phi_{fr}\left(\rho_{fr}c_{fr} - \rho_L c_L\right),\\
C_{\mathrm{lat}} = L_{fr}\,\rho_{fr}\,\frac{\partial\phi_{fr}}{\partial T},
\end{cases}
$$

where $L_{fr}$ is the specific latent heat of the frozen liquid phase. The
tensor $\mathbf\lambda$ is the effective thermal conductivity of the medium
plus the artificial diffusion of the numerical stabilisation, if configured.
Hydrodynamic thermal dispersion is not part of THM; the dispersivities are
not read.

The energy balance contains no $\nabla\cdot\dot{\mathbf u}$ term, i.e.
thermoelastic or structural heating is neglected. Temperature affects the
deformation through the thermal strain, but the deformation does not feed back
into the energy balance directly.

### Finite element discretisation

$T$ and $p$ are approximated with the linear shape functions $N$, and
$\mathbf u$ with the shape functions $N_u$ and the strain-displacement matrix
$B$. The process is solved with the Newton Raphson method using the analytical
Jacobian; the numerical Jacobian assemblers (`CentralDifferences`,
`ForwardDifferences`, `CompareJacobians`) are rejected with an error. The
discrete residuals are

$$
\begin{align*}
\mathbf r_u &= \int_\Omega B^{\mathsf T}\left(\mathbf\sigma' + \phi_{fr}\mathbf\sigma'_I - \alpha' p\,\mathbf I\right)\mathrm d\Omega
      - \int_\Omega N_u^{\mathsf T}\rho\,\mathbf b\,\mathrm d\Omega, \\
\mathbf r_p &= \int_\Omega N^{\mathsf T} s\left[S_p\dot p - S_T\dot T + \alpha'\dot\varepsilon_v\right]\mathrm d\Omega
      + \mathbf L_p\,\mathbf p + \mathbf L_T\,\mathbf T
      - \int_\Omega\nabla N^{\mathsf T} s\,\rho_L k_{rel}\frac{\mathbf K}{\mu}\mathbf b\,\mathrm d\Omega, \\
\mathbf r_T &= \mathbf M_{TT}\,\frac{\mathbf T - \mathbf T_{n-1}}{\Delta t} + \mathbf K_{TT}\,\mathbf T + \mathbf K_{Tp}\,\mathbf p,
\end{align*}
$$

with

$$
\begin{align*}
\mathbf L_p &= \int_\Omega\nabla N^{\mathsf T} s\,k_{rel}\frac{\mathbf K}{\mu}\nabla N\,\mathrm d\Omega,
&\mathbf L_T &= \int_\Omega\nabla N^{\mathsf T} s\,\mathbf K_{pT}\nabla N\,\mathrm d\Omega, \\
\mathbf M_{TT} &= \int_\Omega N^{\mathsf T}\left(C_{\mathrm{sens}} - C_{\mathrm{lat}}\right)N\,\mathrm d\Omega,
&\mathbf K_{Tp} &= \int_\Omega\nabla N^{\mathsf T}\,T\,\mathbf K_{pT}\nabla N\,\mathrm d\Omega,
\end{align*}
$$

and $\mathbf K_{TT}$ the sum of the conduction matrix and the
advection matrix. Boundary flux terms are omitted here, and they enter through
Neumann type boundary conditions.

The monolithic Jacobian has the following blocks:

| Block | Content |
| --- | --- |
| $J_{uu}$ | $\int B^{\mathsf T}(\mathbb C + \phi_{fr}\mathbb C_I)B$, with the tangent stiffnesses $\mathbb C$ of the solid and $\mathbb C_I$ of the ice |
| $J_{uT}$ | $-\int B^{\mathsf T}(\mathbb C\mathbf\alpha_T + \phi_{fr}\mathbb C_I\mathbf\alpha_{T,I})N$ |
| $J_{up}$ | $-\int B^{\mathsf T}\alpha'\mathbf I N$ |
| $J_{pp}$ | $\mathbf L_p + \int N^{\mathsf T}N\,s S_p/\Delta t$, plus the $\partial\rho_L/\partial p$ terms for the mass balance |
| $J_{pT}$ | $\mathbf L_T - \int N^{\mathsf T}N\,sS_T/\Delta t$, plus the $\partial k_{rel}/\partial T$, ice and $\partial\rho_L/\partial T$ terms |
| $J_{pu}$ | $\int N^{\mathsf T} s\,\alpha'\mathbf I^{\mathsf T}B/\Delta t$ |
| $J_{TT}$ | $\mathbf K_{TT} + \mathbf M_{TT}/\Delta t$, plus the temperature derivatives of $\mathbf K_{TT}$ and of the heat capacity |
| $J_{Tp}$ | $\mathbf K_{Tp}$ plus the linearised Darcy advection |
| $J_{Tu}$ | none, since the energy balance does not depend on $\mathbf u$ directly |

Second derivatives of the liquid density are not assembled.

## Staggered scheme

### Splitting

In the staggered scheme each balance equation is a separate process, solved one
after another in every coupling iteration:

| Process ID | Equation | Primary variable | Frozen variables |
| --- | --- | --- | --- |
| 0 | Energy balance | $T$ | $p$, $\mathbf u$ |
| 1 | Mass (volume) balance | $p$ | $T$, $\mathbf u$ |
| 2 | Momentum balance | $\mathbf u$ | $T$, $p$ |

Every solve keeps all residual terms of its equation and only the diagonal
Jacobian block. The terms in the frozen variables are evaluated with their
latest available values and enter the residual as known quantities:

| Monolithic term | T solve | H solve | M solve |
| --- | --- | --- | --- |
| $\mathbf M_{TT}\dot{\mathbf T}$, $\mathbf K_{TT}\mathbf T$ | residual and Jacobian | — | — |
| $\mathbf K_{Tp}\mathbf p$ | residual only | — | — |
| $S_p\dot p$, $\mathbf L_p\mathbf p$, gravity | — | residual and Jacobian | — |
| $S_T\dot T$, $\mathbf L_T\mathbf T$ | — | residual only | — |
| $\alpha'\dot\varepsilon_v$ | — | **replaced** by the fixed-stress terms | — |
| $B^{\mathsf T}\mathbf\sigma'$, $-\alpha' p$ term, body force, ice stress | — | — | residual |
| $J_{uu}$ | — | — | Jacobian |

The Darcy velocity used in the heat advection is recomputed in the T solve from
the frozen $p$ and the current $T$. Only the mechanics solve integrates the
solid constitutive model and advances its internal state. Since the mechanics
is solved last, it fixes the state the next coupling iteration starts from.

### Fixed stress split

In the staggered scheme, simply lagging the volumetric strain
 rate $\dot\varepsilon_v$ in the flow equation can cause
  instability in strongly coupled problems. THM therefore uses
 the classical fixed-stress split (Kim et al., 2011), extended here to include a thermal term.
More generalised fixed-stress split algorithms for THM problems, known as the
L-scheme, are described by Brun et al. (2020).

Assuming the effective stress follows
$\mathbf\sigma' = \mathbb C\,\mathbf\varepsilon_m$ incrementally, the rate of
the mean total stress is

$$
\dot\sigma_v = K\left(\dot\varepsilon_v - \alpha_T\dot T\right) - \alpha'\dot p
\quad\Longrightarrow\quad
\dot\varepsilon_v = \frac{\dot\sigma_v}{K} + \frac{\alpha'}{K}\dot p + \alpha_T\dot T .
$$

Keeping $\dot\sigma_v$ at its value from the previous coupling iteration
(superscript "lag") and scaling the correction with the stabilisation
parameter $\beta_{FS}$ gives

$$
\begin{align*}
\dot{\varepsilon}_v \approx \dot\varepsilon_v^{\mathrm{lag}} + \beta_{FS}\left[{\alpha'} c_s\left(\dot p - \dot p^{\mathrm{lag}}\right) + \alpha_T\left(\dot T - \dot T^{\mathrm{lag}}\right)\right].
\end{align*}
$$

$\beta_{FS} = 1$ is the exact fixed-stress prediction. Inserting this into the
flow equation, the H solve assembles

$$
\begin{align*}
\mathbf r_p =& \int_\Omega N^{\mathsf T}s\left[\hat S_p\,\dot p - \hat S_T\,\dot T + \alpha'\,\dot e_{FS}\right]\mathrm d\Omega\\
      & + \mathbf L_p\,\mathbf p + \mathbf L_T\,\mathbf T
      - \int_\Omega\nabla N^{\mathsf T}s\,\rho_L k_{rel}\frac{\mathbf K}{\mu}\mathbf b\,\mathrm d\Omega,
\end{align*}
$$

with the modified storage coefficients

$$
\hat S_p = S_p + \beta_{FS}\,\alpha'^2 c_s,\qquad
\hat S_T = S_T - \beta_{FS}\,\alpha'\alpha_T,
$$

and the known strain rate source

$$
\dot e_{FS} = \dot\varepsilon_v^{\mathrm{lag}} - \beta_{FS}\,\alpha' c_s\,\dot p^{\mathrm{lag}} - \beta_{FS}\,\alpha_T\,\dot T^{\mathrm{lag}},
$$

which is evaluated at each integration point after the mechanics solve of the
previous coupling iteration. It is zero at the start of the simulation, and it
is written to the integration point output `strain_rate_variable_ip` so that a
restart continues with the stored value.

At convergence the lagged and the current iterates coincide, the fixed stress
terms cancel, and $\mathbf r_p$ becomes exactly the monolithic residual. The
parameter $\beta_{FS}$ therefore affects only the convergence rate of the
coupling iterations, not the converged solution. This holds for any
$\beta_{FS}$, including $0$, which turns the split into a plainly lagged
strain coupling.

As a check of the thermal term: without ice and with $\beta_{FS} = 1$,

$$
\hat S_T = \phi\beta_f + (\alpha-\phi)\alpha_T - \alpha\alpha_T = \phi\left(\beta_f - \alpha_T\right),
$$

which is the numerator of the thermal pressurisation coefficient
$\Lambda = \hat S_T/\hat S_p$ of an undrained porous medium under constant
stress (Ghabezloo and Sulem, 2009). The denominator is then
$\hat S_p = \phi c_f + \alpha c_s - \phi\beta_{SR}$.

### Choice of the stabilisation parameter

- $\beta_{FS}=1$ adds the storage $\alpha^2/K$, as proposed by Kim et al. (2011).
 Under the assumptions of Mikelić and Wheeler (2013), the split is a contraction
  for $\beta_{FS}\ge0.5$.
- The optimal storage lies in $[\alpha^2/(2K_{dr}), \alpha^2/K_{dr}]$ and
  depends also on the flow parameters: the lower end is optimal for highly
  compressible fluids, highly permeable media or large time steps, the upper
  end for the opposite cases (Storvik et al., 2019). Here $K_{dr}$ is an
  effective modulus between the bulk modulus $K = 2G/3 + \lambda$ and the
  constrained modulus $2G + \lambda$ of one-dimensional compression, with the
  shear modulus $G$ and the first Lamé parameter $\lambda$.
- Since THM always uses the bulk modulus $K$, the optimum is
  $\beta_{FS} \in [0.5, 1]$ for $K_{dr} = K$, and it can be as low as
  $K/(2(2G+\lambda))$ for one-dimensional compression. The latter is $1/6$
  for a Poisson ratio $\nu = 0$ and tends to $1/2$ for $\nu \to 0.5$.
- The default value is $0.5$. A value outside $[1/6, 1]$ triggers a warning.
- On laterally confined problems the constrained modulus would be the better
  choice, so there the practical optimum moves below $1$. For example, in the
  staggered consolidation benchmark of the HM process $\beta_{FS} = 0.5$
  needs 7 coupling iterations in the worst time step, while
  $\beta_{FS} = 1$ needs 40.
- Problems without significant hydro-mechanical coupling, e.g. a T–H problem
  or a freezing problem, can use $\beta_{FS} = 0$. The out-of-range warning
  mentioned above is then printed and can be ignored.
- The prediction ignores the ice stress, plasticity and creep. These affect the
  convergence rate only.

## Definition in the project file

### Monolithic scheme (default)

```xml
<process>
    <name>THM</name>
    <type>THERMO_HYDRO_MECHANICS</type>
    <integration_order>3</integration_order>
    <constitutive_relation>
        <type>LinearElasticIsotropic</type>
        <youngs_modulus>E</youngs_modulus>
        <poissons_ratio>nu</poissons_ratio>
    </constitutive_relation>
    <process_variables>
        <temperature>temperature</temperature>
        <pressure>pressure</pressure>
        <displacement>displacement</displacement>
    </process_variables>
    <specific_body_force>0 -9.81</specific_body_force>
    <secondary_variables>
        <secondary_variable name="sigma"/>
        <secondary_variable name="epsilon"/>
        <secondary_variable name="velocity"/>
    </secondary_variables>
</process>
```

### Process variables

The THM process requires three process variables: `temperature` and
`pressure` with one component and linear shape functions, and `displacement`
with as many components as the spatial dimension. For more details, see
[Process variables]({{< ref "process_variables" >}}).

### Balance equation type: mass or volume

The optional tag `<equation_balance_type>` selects the mass (`mass`) or the
volume (`volume`) balance form of the flow equation:

```xml
<equation_balance_type>mass</equation_balance_type>
```

The default is `volume`, which requires a liquid `density` of type `Constant`.
With any other density type OGS stops with an error stating that the density
must be `Constant` for the volume balance; use `mass` in that case.
With the mass balance, the Neumann boundary conditions and the source terms of
the flow equation are mass rates instead of volume rates:

- Neumann condition: from volume rate per area ($\mathrm{m\cdot s^{-1}}$) to
  mass rate per area ($\mathrm{kg\cdot m^{-2}s^{-1}}$);
- source/sink: from volume rate ($\mathrm{m^3s^{-1}}$) to mass rate
  ($\mathrm{kg\cdot s^{-1}}$).

### Staggered scheme

The staggered scheme is selected by

```xml
<coupling_scheme>
    <type>staggered</type>
    <fixed_stress_stabilization_parameter>0.5</fixed_stress_stabilization_parameter>
</coupling_scheme>
```

`fixed_stress_stabilization_parameter` is optional and defaults to $0.5$.

The `<time_loop>` then needs a `<global_process_coupling>` block with the
coupling convergence criteria, one per process, and three `<process>` entries
referring to the same process, in the order of the process IDs: temperature,
pressure, displacement. Each entry has its own nonlinear solver, convergence
criterion and time stepping. All three must have the same start and end time;
this is checked. The time step size is the smallest one requested by the three
time steppers, so identical time stepping is recommended.

```xml
<time_loop>
    <global_process_coupling>
        <max_iter>100</max_iter>
        <convergence_criteria>
            <!-- T -->
            <convergence_criterion>
                <type>DeltaX</type>
                <norm_type>NORM2</norm_type>
                <reltol>1e-10</reltol>
            </convergence_criterion>
            <!-- p -->
            <convergence_criterion> ... </convergence_criterion>
            <!-- u -->
            <convergence_criterion> ... </convergence_criterion>
        </convergence_criteria>
    </global_process_coupling>
    <processes>
        <process ref="THM"> <!-- T --> ... </process>
        <process ref="THM"> <!-- p --> ... </process>
        <process ref="THM"> <!-- u --> ... </process>
    </processes>
    ...
</time_loop>
```

Boundary conditions and source terms are defined on the process variables as
usual; each one is applied in the solve of its variable.

### Frozen liquid phase

The frozen liquid phase, which is **optional**, is activated by a phase of type
`FrozenLiquid` in the medium (see [below](#frozen-liquid-phase-properties))
together with the constitutive relation of the ice:

```xml
<ice_constitutive_relation>
    <type>LinearElasticIsotropic</type>
    <youngs_modulus>E_ice</youngs_modulus>
    <poissons_ratio>nu_ice</poissons_ratio>
</ice_constitutive_relation>
```

### Thermo-osmosis

Thermo-osmosis, which is **optional**, is activated by one of two mutually
exclusive medium properties that give the thermo-osmotic coefficient
$\mathbf K_{pT}$:

- `thermal_osmosis_coefficient` sets $\mathbf K_{pT}$
  ($\mathrm{m^2/(K\cdot s)}$) directly, as a scalar or a tensor;
- `thermal_osmosis_permeability` sets the scalar $\epsilon_T$
  ($\mathrm{Pa/K}$), from which $\mathbf K_{pT} = \epsilon_T\,\mathbf K/\mu$
  is formed with the intrinsic permeability of the medium and the viscosity of
  the `AqueousLiquid` phase. Despite its name, it is not a permeability.

```xml
<medium>
    <properties>
        <property>
            <name>thermal_osmosis_permeability</name>
            <type>Constant</type>
            <value>1e-12</value>
        </property>
    </properties>
</medium>
```

Defining both properties on the same medium, or either one on the solid phase,
is an error. Older project files with `thermal_osmosis_coefficient` on the
solid phase can be updated with
[`scripts/dev/move_thermal_osmosis.py`](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/scripts/dev/move_thermal_osmosis.py),
which moves it to the medium level and, with `--convert`, rewrites it as
`thermal_osmosis_permeability`.

### Initial stress

An initial stress can be given by a parameter:

```xml
<initial_stress type="total">sigma0</initial_stress>
```

The attribute `type` is either `effective` (default) or `total`. A total
initial stress is converted to an effective stress using the initial pressure.

## Media properties

### Medium properties

| Property name | Units | SI | Notes |
| --- | --- | --- | --- |
| `permeability` | [L$^2$] | [m$^2$] | Intrinsic permeability tensor; may depend on the total stress, the volumetric and the mechanical strain, and the equivalent plastic strain |
| `porosity` | [-] | [-] | |
| `biot_coefficient` | [-] | [-] | |
| `thermal_conductivity` | [M$\cdot$L/(T$^3\cdot\Theta$)] | [W/(m$\cdot$K)] | Effective thermal conductivity, e.g. `EffectiveThermalConductivityPorosityMixing`, or `VolumeFractionAverage` with a frozen liquid phase |
| `thermal_osmosis_coefficient` | [L$^2$/(T$\cdot\Theta$)] | [m$^2$/(K$\cdot$s)] | Optional, see [Thermo-osmosis](#thermo-osmosis) |
| `thermal_osmosis_permeability` | [M/(L$\cdot$T$^2\cdot\Theta$)] | [Pa/K] | Optional, see [Thermo-osmosis](#thermo-osmosis) |
| `frozen_liquid_saturation` | [-] | [-] | Only with a frozen liquid phase |

### Liquid phase properties (`AqueousLiquid`)

| Property name | Units | SI | Notes |
| --- | --- | --- | --- |
| `density` | [M/L$^3$] | [kg/m$^3$] | Its pressure and temperature derivatives give $c_f$ and $\beta_f$ |
| `viscosity` | [M/(L$\cdot$T)] | [Pa$\cdot$s] | |
| `specific_heat_capacity` | [L$^2$/(T$^2\cdot\Theta$)] | [J/(kg$\cdot$K)] | |
| `thermal_conductivity` | [M$\cdot$L/(T$^3\cdot\Theta$)] | [W/(m$\cdot$K)] | If used by the medium's effective thermal conductivity |
| `relative_permeability` | [-] | [-] | Only with a frozen liquid phase |

A `thermal_expansivity` property on the liquid phase is not allowed, see
[above](#mass-or-volume-balance-of-the-pore-liquid).

### Solid phase properties

| Property name | Units | SI | Notes |
| --- | --- | --- | --- |
| `density` | [M/L$^3$] | [kg/m$^3$] | |
| `specific_heat_capacity` | [L$^2$/(T$^2\cdot\Theta$)] | [J/(kg$\cdot$K)] | |
| `thermal_conductivity` | [M$\cdot$L/(T$^3\cdot\Theta$)] | [W/(m$\cdot$K)] | If used by the medium's effective thermal conductivity |
| `thermal_expansivity` | [1/$\Theta$] | [1/K] | Linear thermal expansivity, scalar or anisotropic |

The elastic and inelastic properties of the solid are given in the
`<constitutive_relation>` of the process.

### Frozen liquid phase properties

| Property name | Units | SI | Notes |
| --- | --- | --- | --- |
| `density` | [M/L$^3$] | [kg/m$^3$] | |
| `specific_heat_capacity` | [L$^2$/(T$^2\cdot\Theta$)] | [J/(kg$\cdot$K)] | |
| `specific_latent_heat` | [L$^2$/T$^2$] | [J/kg] | |
| `thermal_expansivity` | [1/$\Theta$] | [1/K] | Linear thermal expansivity of the ice |
| `phase_change_expansivity` | [-] | [-] | Linear strain of the water-to-ice phase change per unit change of the frozen liquid saturation $S_{fr}$ (scalar or anisotropic) |
| `thermal_conductivity` | [M$\cdot$L/(T$^3\cdot\Theta$)] | [W/(m$\cdot$K)] | If used by the medium's effective thermal conductivity, i.e. by `VolumeFractionAverage` |

`EffectiveThermalConductivityPorosityMixing` does not account for the frozen
liquid phase; it mixes the liquid and the solid conductivities only.

## Features

### Specific body force

The gravity vector is specified as

```xml
<specific_body_force>0 -9.81</specific_body_force>
```

Its size must equal the spatial dimension.

### Thermal porosity mixing

THM can obtain the thermal conductivity of the medium from the thermal
conductivities of the phases and the porosity. See
[Thermal conductivity: effective porosity mixing]({{% ref "effective-porosity-mixing" %}})
for more information.

### Numerical stabilisation

The heat advection can be stabilised for advection-dominated problems with the
optional `<numerical_stabilization>` block, e.g. by isotropic diffusion or by
full upwinding. The same stabilisation is used in the monolithic and in the
staggered scheme. The type `FluxCorrectedTransport` is accepted in the project
file but has no effect in THM: the heat advection is then assembled without
stabilisation.

### Output

Besides the primary variables the following data are available:

| Kind | Names |
| --- | --- |
| Secondary variables (extrapolated to nodes) | `sigma` (effective stress), `sigma_ice`, `epsilon`, `epsilon_m`, `epsilon_0`, `ice_volume_fraction`, `velocity`, `fluid_density`, `viscosity`, and the internal variables of the solid constitutive model |
| Integration point data | `sigma_ip`, `sigma_ice_ip`, `ice_volume_fraction_ip`, `epsilon_ip`, `epsilon_m_ip`, `material_state_variable_*_ip`, and `strain_rate_variable_ip` for the staggered scheme |
| Cell data | `stress_avg`, `sigma_ice_avg`, `ice_volume_fraction_avg`, `fluid_density_avg`, `viscosity_avg`, `sensible_heat` |
| Node data | `pressure_interpolated`, `temperature_interpolated` (linear fields interpolated to the higher order nodes) |
| Residuals | `HeatFlowRate`, `VolumetricFlowRate` (volume balance) or `MassFlowRate` (mass balance), `NodalForces` |

The ice related fields are always written, also without a frozen liquid phase.

### Restart

On a restart the integration point data `sigma_ip`, `epsilon_ip`,
`epsilon_m_ip`, `material_state_variable_*_ip` and `strain_rate_variable_ip`
are read from the mesh. The ice stress and the ice related strains are not
restored. Giving `sigma_ip` in the mesh together with an `<initial_stress>`
parameter is an error.

## Benchmarks

See the OGS benchmark gallery for
[THM examples]({{< ref "thermo-hydro-mechanics" >}}).

The staggered scheme is tested with the following benchmarks in
`Tests/Data/ThermoHydroMechanics`:

| Benchmark | $\beta_{FS}$ | Coupling tested |
| --- | --- | --- |
| `1D_freezing_column_Stefan/Stefan_problem_staggered.xml` | 0 | Freezing front, T–H |
| `9percentWaterFreezingExpansion/UnitSquare_staggered.xml` | 0 | Ice expansion under confinement |
| `9percentWaterFreezingExpansion/UnitSquare_fixed_stress_staggered.xml` | 0.5 | As above, with the thermal fixed-stress term |
| `StaggeredSchemeClonedFromHydroMechanics/ConsolidationBenchmark` | 0.5 | H–M, undrained limit |
| `StaggeredSchemeClonedFromHydroMechanics/InjectionProduction1D` | 0.5 | H–M |
| `StaggeredSchemeClonedFromHydroMechanics/MandelCryer` | 0.7774 | H–M, Mandel–Cryer effect |
| `StaggeredSchemeClonedFromHT/ADecovalexTHMCBasedHTExample` | 0 | T–H |
| `StaggeredSchemeClonedFromHT/HeatTransportInStationaryFlow` | 0 | T–H, heat advection |
| `BGRaCreepAndInitialStressAtIP_AREHS/arehs-salt-THM01_0_staggered.xml` | 0.8 | Creep, initial stress at integration points |
| `TotalInitialStress/total_initial_stress_HM_staggered.xml` | 0.5 (default) | Total initial stress |

## References

- J. Kim, H. A. Tchelepi, R. Juanes (2011): [Stability and convergence of
  sequential methods for coupled flow and geomechanics: Fixed-stress and
  fixed-strain splits](https://doi.org/10.1016/j.cma.2010.12.022).
  Computer Methods in Applied Mechanics and Engineering 200 (13–16),
  1591–1606.
- M. K. Brun, E. Ahmed, I. Berre, J. M. Nordbotten, F. A. Radu (2020):
  [Monolithic and splitting solution schemes for fully coupled quasi-static
  thermo-poroelasticity with nonlinear convective transport](https://doi.org/10.1016/j.camwa.2020.08.022).
  Computers & Mathematics with Applications 80, 1964–1984.
- S. Ghabezloo, J. Sulem (2009): [Stress dependent thermal pressurization of a
  fluid-saturated rock](https://doi.org/10.1007/s00603-008-0165-z).
  Rock Mechanics and Rock Engineering 42, 1–24.
- A. Mikelić, M. F. Wheeler (2013): [Convergence of iterative coupling for
  coupled flow and geomechanics](https://doi.org/10.1007/s10596-012-9318-y).
  Computational Geosciences 17, 455–461.
- E. Storvik, J. W. Both, K. Kumar, J. M. Nordbotten, F. A. Radu (2019): [On the
  optimization of the fixed-stress splitting for Biot's equations](https://doi.org/10.1002/nme.6130).
  International Journal for Numerical Methods in Engineering 120, 179–194.
