"""Explicit Euler marching for 1D adiabatic, inviscid reacting flow."""

import operator

import numpy as np


def steady_euler_solver(gas, T_ini, p_ini, Y_ini, V_ini, dx, n_steps):
    """March from the inlet state in a constant-area duct using SI units.

    Updates the ideal-gas Cantera Solution. V_ini is positive and dx is fixed.
    Requires frozen Mach below 1.
    Returns n_steps + 1 rows, with Y in gas.species_names order.
    h0_error is the signed total enthalpy error from the inlet [J/kg].
    """
    n_steps = operator.index(n_steps)

    gas.TPY = T_ini, p_ini, Y_ini
    C1 = gas.density_mass * V_ini
    C2 = p_ini + C1 * V_ini
    C3 = gas.enthalpy_mass + 0.5 * V_ini**2
    W = gas.molecular_weights  # kg/kmol

    n = n_steps + 1
    x = dx * np.arange(n)
    V = np.empty(n)
    Y = np.empty((n, gas.n_species))
    p = np.empty(n)
    rho = np.empty(n)
    T = np.empty(n)
    M = np.empty(n)
    h0_error = np.empty(n)
    V[0], Y[0] = V_ini, gas.Y

    for i in range(n):
        rho[i] = C1 / V[i]
        p[i] = C2 - C1 * V[i]
        if p[i] <= 0:
            raise ValueError(f"Nonpositive pressure at x={x[i]:.9g} m. Check the step size.")
        gas.DPY = rho[i], p[i], Y[i]
        T[i] = gas.T
        M[i] = V[i] / gas.sound_speed  # Local frozen sound speed
        h0_error[i] = gas.enthalpy_mass + 0.5 * V[i]**2 - C3

        eta = 1.0 - M[i]**2
        if eta <= 0:
            raise ValueError(f"Reached or passed the frozen sonic point at x={x[i]:.9g} m.")
        if i == n_steps:
            break

        # Evaluate all derivatives at state i.
        dY_dx = W * gas.net_production_rates / C1
        h_species = gas.partial_molar_enthalpies / W  # J/kg
        weights = gas.mean_molecular_weight / W - h_species / (gas.cp_mass * T[i])
        dV_dx = V[i] * np.dot(weights, dY_dx) / eta

        V[i + 1] = V[i] + dx * dV_dx
        Y[i + 1] = Y[i] + dx * dY_dx

    return {"x": x, "V": V, "Y": Y, "p": p, "rho": rho, "T": T,
            "M_f": M, "h0_error": h0_error}
