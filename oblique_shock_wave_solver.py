"""Oblique shock solver with frozen composition."""

import numpy as np

if __package__:
    from .backup_functions import Rankine_Hugoniot_solver
else:
    from backup_functions import Rankine_Hugoniot_solver


def oblique_shock_wave_solver(gas,T1,P1,Y1,M1,theta_shock):
    """Solve a frozen oblique shock. Both shock angle and deflection are in radians.

    theta_shock is measured between the upstream velocity and the shock surface.
    Return downstream static T, P, composition, speed, Mach number and deflection.
    """
    if not np.isfinite(M1) or M1 < 1:
        raise ValueError("A stationary compression shock requires M1 >= 1.")
    if not 0 < theta_shock <= np.pi / 2:
        raise ValueError("theta_shock must lie in (0, pi/2] radians.")

    gas.TPY = T1, P1, Y1
    V1 = M1 * gas.sound_speed
    mach_angle = np.arcsin(1.0 / M1)
    angle_tol = 4 * np.finfo(float).eps * mach_angle
    if theta_shock < mach_angle - angle_tol:
        raise ValueError("Shock angle below the upstream Mach angle.")
    if abs(theta_shock - mach_angle) <= angle_tol:
        return T1, P1, Y1, V1, M1, 0.0

    Vn1 = V1 * np.sin(theta_shock)
    Vt = 0.0 if theta_shock == np.pi / 2 else V1 * np.cos(theta_shock)
    T2, P2, Y2, Vn2 = Rankine_Hugoniot_solver(gas, T1, P1, Y1, Vn1)
    # RH leaves gas at the downstream state; tangential velocity is conserved.
    V2 = np.hypot(Vt, Vn2)
    M2 = V2 / gas.sound_speed
    deflection = theta_shock - np.arctan2(Vn2, Vt)
    return T2, P2, Y2, V2, M2, deflection
