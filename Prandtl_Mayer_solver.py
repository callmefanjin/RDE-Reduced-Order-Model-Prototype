"""Prandtl–Meyer expansion with frozen composition and variable heat capacity."""

from scipy import optimize

if __package__:
    from .backup_functions import from_total_PT_to_static_Mach, nu, total_TP_function
else:
    from backup_functions import from_total_PT_to_static_Mach, nu, total_TP_function


def Prandtl_Mayer_solver(gas, T1, P1, Y1, M1, M_final, *, return_profile=False):
    """Return turn [rad], static T and p, and speed at the target Mach.

    With return_profile=True, append (turn, Mach, T, p) samples for MOC.
    """
    if M_final < M1:
        raise ValueError("M_final must be greater than M1")

    dtheta = 1e-3 # rad angle
    expansion_theta = 0
    M_up = M1
    profile = [(0.0, M1, T1, P1)] if return_profile else None
    gas.TPY = T1,P1,Y1
    gamma_up = gas.cp/gas.cv
    V1 = M1*gas.sound_speed
    
    T0, P0 = total_TP_function(gas,T1,P1,Y1,V1)

    T_final,P_final,V_final = from_total_PT_to_static_Mach(gas, T0, P0, Y1, M_final)

    while M_up < M_final:
        nu_up = nu(gamma_up,M_up)
        remaining_angle = nu(gamma_up,M_final) - nu_up
        if remaining_angle <= dtheta:
            expansion_theta = expansion_theta + remaining_angle
            break
        
        def equation(M_down):
            return nu(gamma_up,M_down) - nu_up - dtheta
        
        M_down = optimize.brentq(equation, M_up, M_final)

        T_down, P_down, _ = from_total_PT_to_static_Mach(gas, T0, P0, Y1, M_down)

        gas.TPY = T_down,P_down,Y1
        gamma_up = gas.cp/gas.cv
        expansion_theta = expansion_theta + dtheta
        M_up = M_down

        if profile is not None and M_down < M_final:
            profile.append((expansion_theta, M_up, T_down, P_down))

    result = (expansion_theta, T_final, P_final, V_final)
    if profile is not None:
        end = (expansion_theta, M_final, T_final, P_final)
        if M_final > M1:
            profile.append(end)
        else:
            profile[0] = end
        return (*result, profile)
    return result
