"""RDE helpers from rde_cantera.py and shapiro_euler.py."""


import numpy as np
from scipy import optimize


def variable_from_z(z, u_min, u_max):
    return u_min + 0.5 * (u_max - u_min) * (1.0 + np.tanh(z))


def z_from_variable(u, u_min, u_max):
    return np.arctanh(2.0 * (u - u_min) / (u_max - u_min) - 1.0)


def Tratio_of_total_state(M,gamma):
    factor = 1 + 0.5*(gamma - 1)*M**2
    return factor


def Pratio_of_total_state(M,gamma):
    factor = 1 + 0.5*(gamma - 1)*M**2
    Pratio = factor**(gamma/(gamma-1))
    return Pratio


def S_from_HPY(gas, h, P, Y):
    """
    Calculate the entropy from enthalpy and pressure.
    """
    gas.HPY = h, P, Y
    S = gas.entropy_mass
    return S


def S_from_TPY(gas, T, P, Y):
    gas.TPY = T, P, Y
    S = gas.entropy_mass
    return S


def total_enthalpy_function(gas, T, P, Y, V):
    """
    Calculate the total enthalpy function(considering the formation enthalpy).
    """
    gas.TPY = T, P, Y
    h = gas.enthalpy_mass
    return h + V**2/2


def total_TP_function(gas,T,P,Y,V):
    """Return stagnation temperature [K] and pressure [Pa] for frozen composition.

    At V == 0 m/s, the stagnation state equals the input static state (T, P).
    """
    gas.TPY = T,P,Y
    if V == 0:
        return T, P
    M = V/gas.sound_speed
    S = gas.entropy_mass
    H = total_enthalpy_function(gas, T, P, Y, V)
    def equations(x):
        T0 = variable_from_z(x[0],T,10000)
        P0 = variable_from_z(x[1],P,120*P)
        gas.TPY = T0,P0,Y
        eq1 = S - gas.entropy_mass
        eq2 = H - gas.enthalpy_mass
        return [eq1, eq2]

    T0_guess = T*Tratio_of_total_state(M,1.4)
    P0_guess = P*Pratio_of_total_state(M,1.4)

    (z1, z2), _, ier, message = optimize.fsolve(equations,
                                                [z_from_variable(T0_guess,T,10000),
                                                 z_from_variable(P0_guess,P,120*P)],
                                                full_output=True)
    if ier != 1:
        raise RuntimeError(f"total_TP_function: fsolve failed (ier={ier}): {message}")
    T0 = variable_from_z(z1,T,10000)
    P0 = variable_from_z(z2,P,120*P)
    return T0,P0


def from_total_PT_to_static_velocity(gas, T0, P0, Y, V):
    """
    Convert total pressure and temperature to static pressure and temperature.
    """
    gas.TPY = T0, P0, Y
    S0 = gas.entropy_mass
    H0 = gas.enthalpy_mass
    h_static = H0 - V**2/2

    def equation(P):
        return S_from_HPY(gas, h_static, P, Y) - S0

    P_static = optimize.brentq(equation, 10, P0)
    gas.HPY = h_static, P_static, Y
    T_static = gas.T
    a_static = gas.sound_speed
    M_static = V/a_static

    return T_static, P_static, M_static

def from_total_PT_to_static_pressure(gas, T0, P0, Y, P_static):
 
    gas.TPY = T0, P0, Y
    S0 = gas.entropy_mass
    H0 = gas.enthalpy_mass

    gas.SPY = S0, P_static, Y
    T_static = gas.T
    v_static = np.sqrt(2*(H0 - gas.enthalpy_mass))
    return T_static, P_static, v_static

def from_total_PT_to_static_Mach(gas, T0, P0, Y, Ma):
    """Return static temperature [K], pressure [Pa], and speed [m/s] at the given Mach number."""
    gas.TPY = T0, P0, Y
    if Ma == 0:
        return T0, P0, 0.0
    S0 = gas.entropy_mass
    H0 = gas.enthalpy_mass

    # Constant-gamma relations supply the initial guess for the frozen-gas solve.
    T_guess = T0 / Tratio_of_total_state(Ma, 1.4)
    P_guess = P0 / Pratio_of_total_state(Ma, 1.4)
    gas.TPY = T_guess, P_guess, Y
    V_guess = Ma * gas.sound_speed

    def equations(state):
        T, P, V = state
        gas.TPY = T, P, Y
        return [
            (gas.entropy_mass - S0) / S0,
            (gas.enthalpy_mass + 0.5 * V**2 - H0) / H0,
            V / gas.sound_speed - Ma,
        ]

    (T, P, V), _, ier, message = optimize.fsolve(
        equations, (T_guess, P_guess, V_guess), full_output=True
    )
    if ier != 1:
        raise RuntimeError(f"from_total_PT_to_static_Mach: fsolve failed (ier={ier}): {message}")
    return T, P, V


def from_total_PT_to_static_Mach_mapped(gas, T0, P0, Y, Ma):
    """
    Convert total pressure and temperature to static pressure and temperature.
    At Ma == 0, return the input temperature and pressure with zero speed.
    """
    gas.TPY = T0, P0, Y
    if Ma == 0:
        return T0, P0, 0.0
    S0 = gas.entropy_mass
    H0 = gas.enthalpy_mass

    gas.TPY = 275,101325,Y
    min_h = gas.enthalpy_mass

    def equations(x):
        T = variable_from_z(x[0], 100, min(gas.max_temp,T0))
        P = variable_from_z(x[1], 1, P0)
        v = variable_from_z(x[2], 1, np.sqrt(2*(H0- min_h)))
        gas.TPY = T,P,Y
        eq1 = (gas.entropy_mass - S0) / S0
        eq2 = (gas.enthalpy_mass + 0.5*v**2 - H0) / H0
        eq3 = v/gas.sound_speed - Ma
        return [eq1, eq2, eq3]

    T_guess = T0/Tratio_of_total_state(Ma,1.4)
    P_guess = P0/Pratio_of_total_state(Ma,1.4)
    gas.TPY = T_guess,P_guess,Y
    V_guess = Ma*gas.sound_speed

    (z1, z2, z3), _, ier, message = optimize.fsolve(equations,
                                                    [z_from_variable(T_guess, 100, min(gas.max_temp,T0)),
                                                    z_from_variable(P_guess, 1, P0),
                                                    z_from_variable(V_guess, 1, np.sqrt(2*(H0- min_h)))],
                                                    full_output=True)
    if ier != 1:
        raise RuntimeError(f"from_total_PT_to_static_Mach: fsolve failed (ier={ier}): {message}")
    T_static = variable_from_z(z1, 100, min(gas.max_temp,T0))
    P_static = variable_from_z(z2, 1, P0)
    v_static = variable_from_z(z3,1, np.sqrt(2*(H0- min_h)))
    return T_static, P_static, v_static


def Rankine_Hugoniot_solver(gas,T1,P1,Y1,u1):
    """
    Solve the Rankine-Hugoniot equations while considering frozen reaction.
    u1 is the relative velocity to shock wave
    if M1 < 1, return supersonic solution
    if M1 > 1, return subsonic solution
    """
    gas.TPY = T1, P1, Y1
    rho1 = gas.density
    a1 = gas.sound_speed
    M1 = u1/a1

    if M1 == 1:
        return T1, P1, Y1, u1

    C1 = rho1 * u1
    C2 = P1 + rho1 * u1**2
    C3 = total_enthalpy_function(gas, T1, P1, Y1, u1)

    def equation(u2):
        rho2 = C1/u2 # mass conversation
        P2 = C2 - rho2*u2**2  # momentum conversation
        gas.DPY = rho2, P2, Y1
        T2 = gas.T
        h2 = gas.enthalpy_mass
        return C3 - h2 - 0.5*u2**2  # energy conversation

    if M1 > 1:
        u2 = optimize.brentq(equation, 1, u1-1)
    elif M1 < 1:
        u2 = optimize.brentq(equation, u1+1, C2/C1-1) # the upper bondary ensure P2 > 0

    rho2 = C1/u2 # mass conversation
    P2 = C2 - rho2*u2**2  # momentum conversation
    gas.DPY = rho2, P2, Y1
    T2 = gas.T
    a2 = gas.sound_speed
    M2 = u2/a2
    if (M2 - 1) * (M1 - 1) > 0:
        raise RuntimeError(
            f"Frozen RH solver found a root on the same Mach branch: "
            f"M1={M1:.12g}, M2={M2:.12g}, T2={T2:.9g} K"
        )
    return T2, P2, Y1, u2


def CJ_solver(gas, T1, P1, Y1):
    """Return the planar equilibrium CJ speed [m/s] relative to the reactants.

    T1 is in K, P1 in Pa, and Y1 is the unburned mass composition.
    Restore gas on exit.
    """
    original_state = gas.state
    try:
        gas.TPY = T1, P1, Y1
        reactants = gas.Y
        rho1 = gas.density_mass
        h1 = gas.enthalpy_mass
        a1 = gas.sound_speed

        # Constant-pressure combustion supplies only an initial guess.
        gas.equilibrate("HP")
        T_guess = gas.T
        P_guess = P1 * max(1.1, 2.0 * rho1 / gas.density_mass)

        def product_state(log_ratios):
            T2, P2 = np.exp(log_ratios) * (T1, P1)
            gas.TPY = T2, P2, reactants
            gas.equilibrate("TP", rtol=1e-11)
            rho2 = gas.density_mass
            h2 = gas.enthalpy_mass
            s2 = gas.s
            equilibrium_state = gas.state

            # Equilibrium sound speed squared = (dP/drho) at constant entropy.
            dP = 1e-4 * P2
            gas.SP = s2, P2 - dP
            gas.equilibrate("SP", rtol=1e-11)
            rho_minus = gas.density_mass
            gas.state = equilibrium_state
            gas.SP = s2, P2 + dP
            gas.equilibrate("SP", rtol=1e-11)
            drho = gas.density_mass - rho_minus
            if not drho > 0:
                raise RuntimeError("Invalid equilibrium sound speed at the trial state.")
            a2 = np.sqrt(2.0 * dP / drho)
            return P2, rho2, h2, a2

        def residual(log_ratios):
            P2, rho2, h2, w2 = product_state(log_ratios)  # CJ condition: w2 = a2
            w1 = rho2 / rho1 * w2                         # mass conservation
            momentum = (P2 - P1) - rho1 * w1 * (w1 - w2)
            energy = (h2 - h1) - 0.5 * (w1 - w2) * (w1 + w2)
            return np.array([momentum / P_guess, energy * rho1 / P_guess])

        result = optimize.least_squares(
            residual, np.log([T_guess / T1, P_guess / P1]),
            bounds=([-np.inf, 0.0], [np.inf, np.inf]), diff_step=1e-4,
            gtol=1e-11, ftol=1e-11, xtol=1e-11,
        )
        max_residual = np.max(np.abs(result.fun))
        if not result.success or not max_residual < 1e-7:
            raise RuntimeError(f"CJ solve failed: scaled residual {max_residual:.3g}.")
        P2, rho2, _, a2 = product_state(result.x)
        D_CJ = rho2 / rho1 * a2
        if not (P2 > P1 and rho2 > rho1 and D_CJ > a1):
            raise RuntimeError("CJ root is outside the compressive detonation branch.")
        return D_CJ
    finally:
        gas.state = original_state


def nu(gamma, M):
    """
    Prandtl_Mayer_function
    """
    factor = M**2 - 1
    part1 = np.sqrt((gamma - 1)/(gamma + 1) * factor)
    a = np.sqrt((gamma + 1)/(gamma - 1)) * np.arctan(part1) - np.arctan(np.sqrt(factor))
    return a


# def main_iterative(T0_inj,P0_inj,V_inj):
    """Draft inlet and triple-point iteration."""
    # Original draft
    #     # Compute state 1 from inlet totals and Vinj.
    #     # Compute CJ speed and state 2 from state 1.
    #     # Compute wave speed U and refill angle beta.
    #     # Initialize state 1 prime from state 2 totals and p1_p = p1.
    #     # Match states 1 prime and 2 at the triple point.
    #     # Run MOC after matching.
    #
    #
    #
    # # state1:T, P1, Y1, M1,
    # # state2:T2, P2, Y2, M2,
    # # state1_p:T1_p, P1_p, Y1_p, M1_p,
    #
    #     def triple_match(M3, theta_shock):
    #         PM_angle, T3, P3, V3 = Prandtl_Mayer_solver(T2, P2, Y2, M2, M3)
    #         T2_p, P2_p, Y2_p, V2_p, M2_p, deflection = oblique_shock_wave_solver(gas, T1_p, P1_p, Y1_p, M1_p,theta_shock)
    #         eq1 = PM_angle - deflection
    #         eq2 = (P3 - P2_p)/P3
    #         return [eq1, eq2]
