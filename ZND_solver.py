"""1D ZND with equilibrium CJ, frozen RH, and explicit Euler marching."""

from math import isfinite
from operator import index

if __package__:
    from . import backup_functions
    from .steady_euler_solver import steady_euler_solver
else:
    import backup_functions
    from steady_euler_solver import steady_euler_solver


def ZND_solver(gas, T1, P1, Y1, dx, n_steps):
    """Return (D_CJ, vn_state, profile) for the specified upstream state.

    gas is a mass-based ideal-gas Cantera Solution.
    T1 [K], P1 [Pa], and Y1 describe the unburned mixture. dx is in metres.

    D_CJ is relative to the reactants. vn_state is (T_vn, p_vn, Y_vn, V_vn),
    with positive wave-frame V_vn. The Shapiro profile has n_steps + 1 points.
    On success, gas holds the last state.
    """
    if not isfinite(dx) or dx <= 0:
        raise ValueError("dx must be finite and positive.")
    n_steps = index(n_steps)
    if n_steps < 0:
        raise ValueError("n_steps must be a nonnegative integer.")

    D_CJ = backup_functions.CJ_solver(gas, T1, P1, Y1)
    vn_state = backup_functions.Rankine_Hugoniot_solver(gas, T1, P1, Y1, D_CJ)
    profile = steady_euler_solver(gas, *vn_state, dx, n_steps)
    return D_CJ, vn_state, profile
