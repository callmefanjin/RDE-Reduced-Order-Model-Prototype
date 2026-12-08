# RDE solver documentation

## Contents

- [RDE wave structure](#rde-wave-structure)
- [Reduced-order RDE algorithm](#reduced-order-rde-algorithm)
- [Rankine–Hugoniot solver](#rankinehugoniot-solver)
  - [Theory](#theory)
  - [Application in this code](#application-in-this-code)
  - [Notes](#notes)
- [Steady Euler solver](#steady-euler-solver)
  - [Theory](#theory-1)
  - [Application in this code](#application-in-this-code-1)
  - [Notes](#notes-1)
- [Prandtl–Meyer expansion solver](#prandtlmeyer-expansion-solver)
  - [Theory](#theory-2)
    - [Origin of the Prandtl–Meyer function](#origin-of-the-prandtlmeyer-function)
    - [Constant-specific-heat solution](#constant-specific-heat-solution)
  - [Application in this code](#application-in-this-code-2)
- [Zel’dovich–von Neumann–Döring (ZND) solver](#zeldovichvon-neumanndöring-znd-solver)
  - [Theory](#theory-3)
  - [Application in this code](#application-in-this-code-3)
  - [Notes](#notes-2)
    - [Shooting with trial wave speeds](#shooting-with-trial-wave-speeds)
- [Two-phase extension](#two-phase-extension)
  - [Theory](#theory-4)
    - [Steady Euler–Euler equations](#steady-eulereuler-equations)
    - [Source terms](#source-terms)
    - [One-dimensional steady ODEs](#one-dimensional-steady-odes)
    - [Two-phase Rankine–Hugoniot relations](#two-phase-rankinehugoniot-relations)
- [Directions for improving the reduced-order RDE model](#directions-for-improving-the-reduced-order-rde-model)
  - [Limitations of the Sousa et al. model](#limitations-of-the-sousa-et-al-model)

## RDE wave structure

![RDE wave structure in the wave-fixed frame, showing the central triple point, detonation front, oblique shock, refill interface, and slip line.](figures/rde_wave_schematic.svg)

*Figure 1. RDE wave structure and triple point in the wave-fixed frame.*

## Reduced-order RDE algorithm

The reduced-order model couples a ZND detonation solution with triple-point matching and a periodic method-of-characteristics (MOC) calculation. The refill pressure and upstream Mach residuals close the outer iteration.

![Flowchart of the RDE solver, including the state reconstruction, triple-point match, and periodic MOC solve.](figures/rde_solver_workflow.svg)

*Figure 2. Workflow of the reduced-order RDE algorithm.*

## Rankine–Hugoniot solver

### Theory

In the frame of a stationary shock, the Rankine–Hugoniot relations follow by applying conservation of mass, momentum, and energy to a thin control volume across the discontinuity. The subscripts identify the upstream and downstream states. The velocities in the jump equations are normal to the shock. At an inviscid oblique shock the tangential velocity is continuous, so its kinetic energy cancels from the energy balance.

![A vertical shock separates upstream state 1 and downstream state 2. Both normal velocity arrows point downstream.](figures/rh_shock_states.svg)

<!-- LaTeX source
\begin{aligned}
\rho_1 u_1 &= \rho_2 u_2,\\
p_1 + \rho_1 u_1^2 &= p_2 + \rho_2 u_2^2,\\
h_1 + \tfrac{1}{2}u_1^2 &= h_2 + \tfrac{1}{2}u_2^2.
\end{aligned}
-->

![Conservation of mass, normal momentum, and total enthalpy.](figures/rh_conservation.svg)

Here, enthalpy is static and mass-specific. The balances are closed with an equation of state and a model for downstream composition. For a nonreactive shock, species mass fractions are frozen across the jump. A physical compression shock increases entropy.

### Application in this code

`Rankine_Hugoniot_solver` takes a Cantera gas object and the upstream static temperature, pressure, species mass fractions, and normal velocity. It solves for the downstream normal velocity. For each trial velocity, it reconstructs density and pressure from mass and momentum conservation. It sets `gas.DPY` to those values and the upstream composition, then evaluates the downstream enthalpy. Brent’s method finds the velocity at which the energy residual vanishes.

<!-- LaTeX source
\rho_2 = \frac{\rho_1 u_1}{u_2},
\qquad
p_2 = p_1 + \rho_1 u_1 (u_1-u_2).

F(u_2)=h_1+\tfrac{1}{2}u_1^2-h_2-\tfrac{1}{2}u_2^2=0.
-->

![Downstream state reconstruction and the scalar energy residual.](figures/rh_residual.svg)

The root bracket selects the compression branch for supersonic normal inflow and the formal expansion branch for subsonic normal inflow. The function rejects roots on the same side of Mach 1 as the upstream state and returns the upstream state directly for a sonic inlet. On success, it returns downstream static temperature, pressure, upstream mass fractions, and downstream normal velocity in that order.

The ZND solver uses the CJ speed as the upstream normal velocity and takes the returned frozen jump state as the von Neumann state. The oblique-shock solver supplies the normal component of the incoming flow and adds back the tangential component afterward.

### Notes

The upstream and downstream velocities in the jump relations are normal components measured relative to the shock. If the upstream velocity is given in the laboratory frame, the shock velocity in that frame is also required. Subtract the shock velocity from the gas velocity and project the difference onto the unit normal pointing from upstream to downstream.

<!-- LaTeX source
u_i = \left(\mathbf{V}_{i,\mathrm{lab}}-\mathbf{V}_{\mathrm{shock},\mathrm{lab}}\right)\cdot\mathbf{n},\qquad i=1,2
-->

![Shock-frame normal velocities from the laboratory-frame velocities of the gas and the shock.](figures/rh_wave_frame.svg)

## Steady Euler solver

### Theory

The steady Euler equations follow by dropping the time derivatives from the compressible Euler equations. For inviscid reacting flow without diffusion, body forces, or external heat input, the flux balances take the following form. Total specific energy includes static internal energy and kinetic energy.

<!-- LaTeX source
\nabla \cdot (\rho\mathbf{u}) = 0
\nabla \cdot \left(\rho\mathbf{u}\otimes\mathbf{u}+p\mathbf{I}\right) = \mathbf{0}
\nabla \cdot \left[(\rho E+p)\mathbf{u}\right] = 0
\nabla \cdot (\rho Y_k\mathbf{u}) = W_k\dot{\omega}_k
E = e + \frac{\left|\mathbf{u}\right|^2}{2}
-->

![Steady reacting Euler balances for mass, momentum, total energy, and species.](figures/euler_balances.svg)

For one-dimensional flow in a constant-area duct, the balances reduce to derivatives along the streamwise coordinate. With nonzero mass flow, the energy balance makes static enthalpy plus kinetic energy constant. For an ideal-gas mixture, the equation of state gives the pressure and the mixture enthalpy is the mass-fraction-weighted sum of the species enthalpies.

<!-- LaTeX source
\frac{\mathrm{d}}{\mathrm{d}x}(\rho V)=0
\frac{\mathrm{d}}{\mathrm{d}x}(p+\rho V^2)=0
\frac{\mathrm{d}}{\mathrm{d}x}\left(h+\frac{V^2}{2}\right)=0
p=\frac{\rho R_u T}{\overline{W}},\qquad h=\sum_k Y_k h_k(T)
-->

![One-dimensional constant-area balances and ideal-gas mixture relations.](figures/euler_1d_balances.svg)

The species gradient follows from the net molar production rate divided by the mass flux, after multiplication by the species molar mass. To obtain the velocity gradient, differentiate the equation of state and the mixture enthalpy. Use the mass and momentum balances to eliminate the density and pressure gradients, then use the energy balance to eliminate the temperature gradient.

<!-- LaTeX source
\frac{\mathrm{d}Y_k}{\mathrm{d}x} = \frac{W_k\,\dot{\omega}_k}{\rho V}
\frac{\mathrm{d}V}{\mathrm{d}x} = \frac{V}{1-M^2}\sum_k \left(\frac{\overline{W}}{W_k}-\frac{h_k}{c_p T}\right)\frac{\mathrm{d}Y_k}{\mathrm{d}x}
-->

![Species and velocity differential equations with local mixture properties.](figures/euler_derivatives.svg)

The velocity gradient depends on the mixture molar mass, species molar masses and mass-specific enthalpies, and local mixture heat capacity. The Mach number is based on the local sound speed at fixed composition. At a frozen sonic point, the velocity denominator vanishes. A smooth crossing requires the numerator to vanish there as well.

### Application in this code

`steady_euler_solver` starts from a Cantera gas object, initial static temperature and pressure, species mass fractions, and positive streamwise velocity. The caller sets a fixed spatial step and step count. The ZND driver supplies the von Neumann state and uses this solver to march through the post-shock reaction zone.

At each station, the solver reconstructs density and pressure from the conserved mass and momentum fluxes. It sets `gas.DPY` with the current composition to recover the static temperature. Cantera then supplies the reaction rates and thermodynamic properties needed for the derivatives.

<!-- LaTeX source
\rho = \frac{\rho_{\mathrm{ini}} V_{\mathrm{ini}}}{V}
p = p_{\mathrm{ini}} + \rho_{\mathrm{ini}} V_{\mathrm{ini}} (V_{\mathrm{ini}}-V)
M = \frac{V}{a}
-->

![Density, pressure, and frozen Mach number at a marching station.](figures/euler_state.svg)

Both derivatives are evaluated at the same station before a fixed-step explicit Euler update advances velocity and composition. The implementation rejects nonpositive pressure and a frozen Mach number at or above one.

<!-- LaTeX source
V_{i+1} = V_i + \Delta x\left.\frac{\mathrm{d}V}{\mathrm{d}x}\right|_i
Y_{k,i+1} = Y_{k,i} + \Delta x\left.\frac{\mathrm{d}Y_k}{\mathrm{d}x}\right|_i
-->

![Explicit Euler updates for velocity and species mass fractions.](figures/euler_updates.svg)

The returned profile contains the initial station and one row per step. It stores distance, velocity, composition, pressure, density, temperature, and frozen Mach number. The columns of `Y` follow the mechanism’s species order. The `h0_error` field records the local total enthalpy minus its initial value in joules per kilogram.

### Notes

1. **Energy and chemical heat release.** The energy equation uses absolute enthalpy, including species enthalpies of formation. As the composition changes, the mixture enthalpy accounts for the chemical energy released. The energy equation therefore has no separate combustion heat source term.
2. **Mach number and heat release.** In classical Rayleigh flow, heat addition to a steady, inviscid, constant-area flow of a calorically perfect gas increases an initially subsonic Mach number toward one and decreases an initially supersonic Mach number toward one. Each branch approaches the sonic limit from its own side. Sufficient heat addition brings the flow to that limit, where it is thermally choked. This gives a reference for interpreting the effect of heat release in reacting flow, where composition and frozen sound speed also vary.

## Prandtl–Meyer expansion solver

### Theory

#### Origin of the Prandtl–Meyer function

Consider steady, two-dimensional, inviscid supersonic flow turning around a convex corner. The turn spreads over a centered fan of infinitesimal Mach waves. The flow accelerates isentropically and its static pressure falls. In the figure, the turning angle is positive clockwise, and each Mach angle is measured from the corresponding local flow direction.

![Centered expansion fan at a convex corner with upstream and downstream states, head and tail Mach waves, and the total turn.](figures/pm_expansion_fan.svg)

Across one infinitesimal wave, tangential momentum conservation keeps the velocity component parallel to that wave unchanged. A positive turn increases the angle between the velocity and the fixed wave. Linearizing the parallel component gives the differential relation between turn and speed.

<!-- LaTeX source
\sin\mu=\frac{1}{M},\qquad \cos\mu\,\mathrm{d}V - V\sin\mu\,\mathrm{d}\theta=0
\mathrm{d}\theta=\cot\mu\,\frac{\mathrm{d}V}{V}=\sqrt{M^2-1}\,\frac{\mathrm{d}V}{V}
-->

![Mach angle and differential turning relation from tangential velocity continuity.](figures/pm_wave_compatibility.svg)

For a gas with constant specific heats, the adiabatic energy balance and the sound-speed relation convert the speed differential to a Mach-number differential.

<!-- LaTeX source
c_p\,\mathrm{d}T+V\,\mathrm{d}V=0,\qquad a^2=(\gamma-1)c_pT,\qquad M=\frac{V}{a}
\frac{\mathrm{d}M}{M}=\frac{\mathrm{d}V}{V}-\frac{\mathrm{d}a}{a}=\left(1+\frac{\gamma-1}{2}M^2\right)\frac{\mathrm{d}V}{V}
-->

![Energy balance, sound speed, and the corresponding change in Mach number.](figures/pm_mach_differential.svg)

Substitute the Mach-number differential into the turning relation and integrate from the sonic state. The integral defines the Prandtl–Meyer function. It measures the turn required to expand from Mach one to the specified Mach number.

<!-- LaTeX source
\nu(M,\gamma)=\int_1^M\frac{\sqrt{m^2-1}}{1+\frac{\gamma-1}{2}m^2}\,\frac{\mathrm{d}m}{m},\qquad \nu(1,\gamma)=0
-->

![Integral definition and sonic reference of the Prandtl–Meyer function.](figures/pm_nu_definition.svg)

Using the square root of Mach number squared minus one as the integration variable splits the integrand into two arctangent terms.

<!-- LaTeX source
q=\sqrt{M^2-1},\qquad b=\sqrt{\frac{\gamma-1}{\gamma+1}}
\nu(M,\gamma)=\int_0^q\left(\frac{1}{1+b^2t^2}-\frac{1}{1+t^2}\right)\mathrm{d}t=\frac{\arctan(bq)}{b}-\arctan q
-->

![Change of variable and closed form of the Prandtl–Meyer function.](figures/pm_nu_closed_form.svg)

#### Constant-specific-heat solution

Given the upstream state and the corner turn, solve a scalar equation for the downstream Mach number. The Prandtl–Meyer function increases monotonically on the supersonic branch, so a finite downstream state is unique when the prescribed turn is below the remaining turn to the infinite-Mach limit. For a prescribed downstream Mach number, evaluate the difference directly to obtain the turn.

<!-- LaTeX source
\Delta\theta=\nu(M_2,\gamma)-\nu(M_1,\gamma)
-->

![Total turn as the difference in Prandtl–Meyer angles.](figures/pm_turn.svg)

After obtaining the downstream Mach number, use conservation of total enthalpy and the isentropic pressure relation to recover its static temperature, pressure, and speed. The specific gas constant is fixed by the gas composition.

<!-- LaTeX source
\frac{T_2}{T_1}=\frac{1+\frac{\gamma-1}{2}M_1^2}{1+\frac{\gamma-1}{2}M_2^2},\qquad\frac{p_2}{p_1}=\left(\frac{T_2}{T_1}\right)^{\frac{\gamma}{\gamma-1}},\qquadV_2=M_2\sqrt{\gamma RT_2}
-->

![Constant-specific-heat relations for the downstream temperature, pressure, and speed.](figures/pm_static_ratios.svg)

### Application in this code

`Prandtl_Mayer_solver` takes an upstream static state, species mass fractions, and a pair of Mach numbers. It returns the accumulated turn in radians and the static temperature, pressure, and speed at the target Mach number. The expansion keeps the upstream composition fixed. From the upstream state, the code computes a reference stagnation state. At each specified Mach number, Cantera supplies enthalpy, entropy, and sound speed for the static-state solve.

<!-- LaTeX source
\mathbf{Y}=\mathbf{Y}_1,\qquad s=s_1,\qquad h+\frac{V^2}{2}=h_1+\frac{V_1^2}{2},\qquad V=M a
-->

![Constraints for reconstructing a frozen static state at a prescribed Mach number.](figures/pm_frozen_state.svg)

The solver evaluates the specific-heat ratio at the start of each step and holds it fixed in the Prandtl–Meyer function for that step. For a full step, Brent's method finds the next Mach number for a turn of 0.001 rad. When the target Mach number is within one step at the current ratio, the solver adds the remaining turn directly. After each full step, it reconstructs the static state and updates the specific-heat ratio.

<!-- LaTeX source
\gamma_i=\frac{c_{p,i}}{c_{v,i}},\qquad\delta\theta_i=\nu(M_{i+1},\gamma_i)-\nu(M_i,\gamma_i)
-->

![Local specific-heat ratio and incremental turn used by the solver.](figures/pm_local_turn.svg)

The variable-property compatibility relation integrates along the frozen isentrope in speed. The code approximates the turning integral by local constant-specific-heat increments while reconstructing the states with temperature-dependent properties.

<!-- LaTeX source
\Delta\theta=\int_{V_1}^{V_2}\sqrt{M(V)^2-1}\,\frac{\mathrm{d}V}{V}
-->

![Continuous turning integral along the frozen isentrope.](figures/pm_variable_property_integral.svg)

In the RDE driver, the expansion starts at Mach one in state 2. The triple-point match uses the turn and pressure at state 3. The optional profile records turn, Mach number, temperature, and pressure from the inlet to the matched endpoint for the method of characteristics.

## Zel’dovich–von Neumann–Döring (ZND) solver

### Theory

The planar ZND model describes a steady detonation in a frame attached to its leading shock. The streamwise coordinate starts at the shock and increases into the post-shock gas. The inlet speed in this frame is the detonation speed relative to the unburned mixture.

![Schematic ZND pressure profile from the unburned mixture through the leading shock and reaction zone to the equilibrium limit.](figures/znd_structure.svg)

1. **Leading shock.** Apply the Rankine–Hugoniot relations across the shock with composition frozen at its upstream value. The resulting compressed state immediately behind the shock is the von Neumann state.
2. **Reaction zone.** Use the von Neumann state as the inlet for the one-dimensional steady reacting Euler equations. Integrate velocity and species mass fractions in space. Recover density, pressure, and temperature from the conservation relations and the equation of state.

<!-- LaTeX source
\mathbf{q}=(V,\mathbf{Y}),\qquad\frac{\mathrm{d}\mathbf{q}}{\mathrm{d}x}=\mathbf{F}(\mathbf{q},D),\qquad\mathbf{q}(0^+)=\mathbf{q}_{\mathrm{vN}}(D)
-->

![The steady Euler system in the reaction zone with its initial state supplied by the frozen jump.](figures/znd_spatial_ivp.svg)

### Application in this code

`ZND_solver` first calls `CJ_solver` to determine the detonation speed from the equilibrium Chapman–Jouguet condition. The equilibrium products satisfy the reactive jump relations and move at their equilibrium sound speed in the wave frame. The mass balance then gives the CJ wave speed.

<!-- LaTeX source
V_{\mathrm{eq}}=a_{\mathrm{eq}},\qquadD_{\mathrm{CJ}}=\frac{\rho_{\mathrm{eq}}}{\rho_1}a_{\mathrm{eq}}
-->

![Equilibrium sonic condition and CJ speed from the mass balance.](figures/znd_cj_closure.svg)

The solver passes that speed to `Rankine_Hugoniot_solver` to obtain the frozen von Neumann state. `steady_euler_solver` then advances that state using explicit Euler with the specified spatial step and number of steps. The return values are the CJ speed, the von Neumann state, and the computed spatial profile. The last row is set by the marching distance, which can end inside the reaction zone.

### Notes

The wave speed and ZND profile can be found together. For each trial speed, compute the frozen shock jump and integrate from the von Neumann state. Adjust the speed to satisfy the regular sonic-point conditions. The velocity ODE is

<!-- LaTeX source
\frac{\mathrm{d}V}{\mathrm{d}x} = \frac{V}{1-M^2}\sum_k \left(\frac{\overline{W}}{W_k}-\frac{h_k}{c_p T}\right)\frac{\mathrm{d}Y_k}{\mathrm{d}x}
-->

![Velocity equation in the ZND reaction zone.](figures/znd_velocity_ode.svg)

A finite velocity gradient at the sonic point requires the denominator and the species-rate sum in the numerator to vanish at the same location.

<!-- LaTeX source
1-M^2=0,\qquad \sum_k \left(\frac{\overline{W}}{W_k}-\frac{h_k}{c_p T}\right)\frac{\mathrm{d}Y_k}{\mathrm{d}x}=0
-->

![Sonic condition and vanishing species-rate sum.](figures/znd_sonic_conditions.svg)

The coefficient vector and the species gradient, in the same species order, are orthogonal at the sonic point.

<!-- LaTeX source
b_k=\frac{\overline{W}}{W_k}-\frac{h_k}{c_pT},\qquad\sum_k b_k\,\frac{\mathrm{d}Y_k}{\mathrm{d}x} = \mathbf{b}\cdot\frac{\mathrm{d}\mathbf{Y}}{\mathrm{d}x}=0
-->

![The sonic numerator written as the dot product of the coefficient and species-gradient vectors.](figures/znd_sonic_orthogonality.svg)

The shock jump and sonic regularity condition define a nonlinear eigenvalue problem with the wave speed as the unknown parameter. Once the speed is fixed, the downstream march is an initial-value problem.

#### Shooting with trial wave speeds

Each trial speed sets the frozen shock jump and the initial state for the downstream march.

Shooting selects the speed and the corresponding ZND profile by matching the specified downstream condition. Use the equilibrium sound speed for the equilibrium CJ target. For a regular frozen sonic point, enforce both sonic conditions above.

**ZND WITHOUT A PRESCRIBED WAVE SPEED IS BEST FORMULATED AS A CONSTRAINED OPTIMIZATION PROBLEM.**

## Two-phase extension

### Theory

#### Steady Euler–Euler equations

The balances are steady in the frame translating with the leading shock at constant velocity. Subscripts g and l denote gas and liquid. The phase velocities and specific kinetic energies are measured in that frame. The subscript I denotes the interface pressure and velocity.

<!-- LaTeX source
\mathbf{u}_I\cdot\nabla\alpha_g=0,\qquad \alpha_g+\alpha_l=1
-->

![Source-free steady volume-fraction transport and volume constraint.](figures/two_phase_states.svg)

##### Mass

<!-- LaTeX source
\nabla\cdot(\alpha_g\rho_g\mathbf{u}_g)=\dot{m},\qquad\nabla\cdot(\alpha_l\rho_l\mathbf{u}_l)=-\dot{m}
-->

![Steady gas and liquid mass balances.](figures/two_phase_steady_mass.svg)

##### Momentum

<!-- LaTeX source
\nabla\cdot(\alpha_g\rho_g\mathbf{u}_g\otimes\mathbf{u}_g+\alpha_g p_g\mathbf{I})=p_I\nabla\alpha_g-\mathbf{F}_D+\dot{m}\mathbf{u}_l
\nabla\cdot(\alpha_l\rho_l\mathbf{u}_l\otimes\mathbf{u}_l+\alpha_l p_l\mathbf{I})=-p_I\nabla\alpha_g+\mathbf{F}_D-\dot{m}\mathbf{u}_l
-->

![Steady gas and liquid momentum balances.](figures/two_phase_steady_momentum.svg)

##### Total energy

<!-- LaTeX source
\nabla\cdot[\alpha_g(\rho_g E_g+p_g)\mathbf{u}_g]=p_I\mathbf{u}_I\cdot\nabla\alpha_g-\mathbf{F}_D\cdot\mathbf{u}_l-Q+\dot{m}E_l
\nabla\cdot[\alpha_l(\rho_l E_l+p_l)\mathbf{u}_l]=-p_I\mathbf{u}_I\cdot\nabla\alpha_g+\mathbf{F}_D\cdot\mathbf{u}_l+Q-\dot{m}E_l
-->

![Steady gas and liquid total-energy balances.](figures/two_phase_steady_energy.svg)

##### Gas species

<!-- LaTeX source
\nabla\cdot(\alpha_g\rho_g Y_i\mathbf{u}_g)=\dot{m}_i+\dot{\omega}_i
-->

![Conservative steady gas species balance.](figures/two_phase_steady_species.svg)

##### Droplet number density

<!-- LaTeX source
\nabla\cdot(N_p\mathbf{u}_l)=\dot{f}
-->

![Steady droplet number density balance.](figures/two_phase_steady_droplet_number.svg)

#### Source terms

<!-- LaTeX source
\dot{m},\ \dot{m}_i
-->

**Evaporation** (![Total and species evaporation rates](figures/two_phase_source_symbol_evaporation.svg)). The total rate is positive for liquid-to-gas transfer. The species rates give the vapor mass supplied to each gas species per unit mixture volume and time. The transferred mass carries the liquid velocity and specific total energy.

<!-- LaTeX source
\mathbf{F}_D
-->

**Drag** (![Drag force](figures/two_phase_source_symbol_drag.svg)). The drag force per unit mixture volume acts on the liquid, with an equal and opposite force on the gas. The drag work is the dot product of the drag force and the liquid velocity.

<!-- LaTeX source
Q
-->

**Heat transfer** (![Heat-transfer rate](figures/two_phase_source_symbol_heat.svg)). The heat-transfer rate per unit mixture volume is positive from gas to liquid.

<!-- LaTeX source
\dot{\omega}_i
-->

**Gas-phase chemistry** (![Net chemical species mass production](figures/two_phase_source_symbol_chemistry.svg)). The net chemical production rates are expressed as species mass sources per unit mixture volume. Their sum is zero.

<!-- LaTeX source
\sum_i\dot{m}_i=\dot{m},\qquad \sum_i\dot{\omega}_i=0
-->

![Evaporation and chemical species-source mass balances.](figures/two_phase_source_mass_consistency.svg)

<!-- LaTeX source
\dot{f}
-->

**Breakup** (![Droplet number source](figures/two_phase_source_symbol_breakup.svg)). The droplet number source is the rate of increase in the number of droplets per unit mixture volume due to breakup.

Summing the phase balances gives zero divergence of the total mass, momentum, and energy fluxes.

#### One-dimensional steady ODEs

Consider the one-dimensional case.

<!-- LaTeX source
\begin{array}{cc}
\displaystyle \frac{\mathrm{d}(\alpha_g\rho_g u_g)}{\mathrm{d}x}=S_{\rho,g} & \displaystyle \frac{\mathrm{d}(\alpha_l\rho_l u_l)}{\mathrm{d}x}=S_{\rho,l} \\
\displaystyle \frac{\mathrm{d}(\alpha_g\rho_g u_g^2+\alpha_g p_g)}{\mathrm{d}x}=S_{\mathrm{mom},g} & \displaystyle \frac{\mathrm{d}(\alpha_l\rho_l u_l^2+\alpha_l p_l)}{\mathrm{d}x}=S_{\mathrm{mom},l} \\
\displaystyle \frac{\mathrm{d}[\alpha_g(\rho_g E_g+p_g)u_g]}{\mathrm{d}x}=S_{E,g} & \displaystyle \frac{\mathrm{d}[\alpha_l(\rho_l E_l+p_l)u_l]}{\mathrm{d}x}=S_{E,l} \\
\displaystyle \frac{\mathrm{d}(\alpha_g\rho_g u_gY_i)}{\mathrm{d}x}=S_{i,g} & \displaystyle \frac{\mathrm{d}(N_p u_l)}{\mathrm{d}x}=S_{N_p,l}
\end{array}
-->

![One-dimensional gas and liquid equations in a four-row, two-column array.](figures/two_phase_ode_system.svg)

#### Two-phase Rankine–Hugoniot relations

Integrate each of the one-dimensional ODEs above across the leading shock, from upstream state 1 to downstream state 2. In the zero-thickness limit, the integration interval shrinks to zero. The source terms are assumed bounded, so their integrals vanish.

<!-- LaTeX source
[F]=F_2-F_1=\lim_{\delta\to 0^+}\int_{-\delta}^{+\delta}S\,\mathrm{d}x=0
-->

![Flux jump obtained by integrating the source over a shrinking interval.](figures/two_phase_rh_flux_jump.svg)

The steady ODEs thus reduce to algebraic equations across the shock.

##### Gas phase

<!-- LaTeX source
\begin{aligned}
\alpha_{g,1}\rho_{g,1}u_{g,1}&=\alpha_{g,2}\rho_{g,2}u_{g,2} \\
\alpha_{g,1}\rho_{g,1}u_{g,1}^{2}+\alpha_{g,1}p_{g,1}&=\alpha_{g,2}\rho_{g,2}u_{g,2}^{2}+\alpha_{g,2}p_{g,2} \\
\alpha_{g,1}(\rho_{g,1}E_{g,1}+p_{g,1})u_{g,1}&=\alpha_{g,2}(\rho_{g,2}E_{g,2}+p_{g,2})u_{g,2} \\
\alpha_{g,1}\rho_{g,1}u_{g,1}Y_{i,1}&=\alpha_{g,2}\rho_{g,2}u_{g,2}Y_{i,2}
\end{aligned}
-->

![Gas mass, momentum, total energy, and species fluxes upstream and downstream.](figures/two_phase_rh_gas.svg)

##### Liquid phase

<!-- LaTeX source
\begin{aligned}
\alpha_{l,1}\rho_{l,1}u_{l,1}&=\alpha_{l,2}\rho_{l,2}u_{l,2} \\
\alpha_{l,1}\rho_{l,1}u_{l,1}^{2}+\alpha_{l,1}p_{l,1}&=\alpha_{l,2}\rho_{l,2}u_{l,2}^{2}+\alpha_{l,2}p_{l,2} \\
\alpha_{l,1}(\rho_{l,1}E_{l,1}+p_{l,1})u_{l,1}&=\alpha_{l,2}(\rho_{l,2}E_{l,2}+p_{l,2})u_{l,2} \\
N_{p,1}u_{l,1}&=N_{p,2}u_{l,2}
\end{aligned}
-->

![Liquid mass, momentum, total energy, and droplet number fluxes upstream and downstream.](figures/two_phase_rh_liquid.svg)

Assume a nonzero normal interface velocity throughout the leading shock in the shock-fixed frame. The steady source-free transport equation and the volume constraint then give

<!-- LaTeX source
u_I\,\frac{\mathrm{d}\alpha_g}{\mathrm{d}x}=0\quad\Longrightarrow\quad\frac{\mathrm{d}\alpha_g}{\mathrm{d}x}=0\quad\Longrightarrow\quad\alpha_{g,2}=\alpha_{g,1},\qquad\alpha_{l,2}=\alpha_{l,1}
-->

![The gas and liquid volume fractions are continuous across the leading shock.](figures/two_phase_rh_volume_fraction.svg)

A liquid state model is required to close the algebraic system.

<!-- LaTeX source
\mathcal{F}_l(\rho_l,p_l,e_l)=0
-->

![General liquid state relation.](figures/two_phase_rh_liquid_eos.svg)

A constant-density incompressible model or another liquid equation of state can provide this closure.

For each phase, the mass, momentum, and total energy balances, together with its state model, determine the post-shock thermodynamic state and velocity.

**ALL VELOCITIES ARE MEASURED IN THE SHOCK-FIXED FRAME.**

## Directions for improving the reduced-order RDE model

### Limitations of the Sousa et al. model

The reference model has five limitations in how it determines the wave height and treats the refill interface and slip line. [Sousa et al. (2017), Sections 2.1, 2.2 and 3.2](https://doi.org/10.1016/j.apm.2017.07.019)

1. **Prescribed detonation-wave height.** Each periodic flow solution takes the detonation-wave height as an input and iterates on the injection velocity.
2. **Refill-interface pressure balance.** The model matches the wall pressure to the static pressure of the injected mixture at the refill point. The pressure balance between the fresh mixture and the combustion products remains unresolved along the interface.
3. **Straight refill interface.** The model prescribes a straight refill interface at a constant inclination.
4. **Slip-line pressure balance.** The model matches static pressure and flow direction across the slip line at the triple point. The pressure balance along the rest of the slip line remains unresolved.
5. **Straight slip line.** The flow direction at the triple point defines a straight slip line for the method of characteristics.
