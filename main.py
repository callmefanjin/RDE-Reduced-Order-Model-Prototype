import numpy as np
from scipy import optimize
import cantera as ct

if __package__:
    from .backup_functions import (
        from_total_PT_to_static_Mach,
        from_total_PT_to_static_pressure,
        from_total_PT_to_static_velocity,
        total_TP_function,
    )
    from .MOC_solver import MOC_solver
    from .oblique_shock_wave_solver import oblique_shock_wave_solver
    from .Prandtl_Mayer_solver import Prandtl_Mayer_solver
    from .ZND_solver import ZND_solver
else:
    from backup_functions import (
        from_total_PT_to_static_Mach,
        from_total_PT_to_static_pressure,
        from_total_PT_to_static_velocity,
        total_TP_function,
    )
    from MOC_solver import MOC_solver
    from oblique_shock_wave_solver import oblique_shock_wave_solver
    from Prandtl_Mayer_solver import Prandtl_Mayer_solver
    from ZND_solver import ZND_solver

# state1:T, P1, Y1, M1, 
# state2:T2, P2, Y2, M2, 
# state1_p:T1_p, P1_p, Y1_p, M1_p, 

def _detonation_state2(gas, T1, P1, Y1, dx, n_steps):
    D_CJ, _, profile = ZND_solver(gas, T1, P1, Y1, dx, n_steps)
    return D_CJ, profile["T"][-1], profile["p"][-1], profile["Y"][-1].copy(), profile["V"][-1]


def main_iterative(gas, T0_inj, P0_inj, V_inj, Y1, *, dx, n_steps, h,
                   x_refilling=None, n_rays=24, R=None, L_chamber=None,
                   M1_prime_guess=None, znd_end=None):
    """Use the ZND endpoint as state 2, optionally via znd_end."""
    periodic = M1_prime_guess is not None or L_chamber is not None
    if periodic and (M1_prime_guess is None or L_chamber is None or R is None):
        raise ValueError("Periodic iteration requires R, L_chamber, and M1_prime_guess.")

    # Convert inlet totals to state 1.
    T1, P1, _ = from_total_PT_to_static_velocity(gas, T0_inj, P0_inj, Y1, V_inj)
    # Reuse state 2 at the same injection speed.
    if znd_end is None:
        D_CJ, T2, P2, Y2, V2 = _detonation_state2(gas, T1, P1, Y1, dx, n_steps)
    else:
        D_CJ, T2, P2, Y2, V2 = znd_end(T1, P1)
    gas.TPY = T2, P2, Y2
    # Compute wave speed and refill angle.
    if not 0.0 < V_inj < D_CJ:
        raise ValueError("Injection velocity must satisfy 0 < V_inj < D_CJ.")
    U = np.sqrt(D_CJ**2 - V_inj**2)
    beta = np.arcsin(V_inj / D_CJ)
    if R is not None:
        tan_beta = np.tan(beta)
        x_triple_next = 2.0 * np.pi * R - h * tan_beta
        x_refilling = x_triple_next - h / tan_beta
    if x_refilling is None or x_refilling <= 0.0:
        raise ValueError("The refill point must lie downstream of the detonation foot.")

    # Reconstruct state 1 prime on the same isentrope.
    Y1_p = Y2
    if periodic:
        M1_p = float(M1_prime_guess)
        if not np.isfinite(M1_p) or M1_p <= 1.0:
            raise ValueError("Trial Mach number upstream of the oblique shock must exceed 1.")
        T2_0, P2_0 = total_TP_function(gas, T2, P2, Y2, gas.sound_speed)
        T1_p, P1_p, V1_p = from_total_PT_to_static_Mach(gas, T2_0, P2_0, Y1_p, M1_p)
    else:
        T2_0, P2_0 = total_TP_function(gas, T2, P2, Y2, V2)
        T1_p, P1_p, V1_p = from_total_PT_to_static_pressure(gas, T2_0, P2_0, Y2, P1)
        gas.TPY = T1_p, P1_p, Y1_p
        M1_p = V1_p/gas.sound_speed

    # Match pressure and flow direction across the slip line.
    def triple_match(q):
        M3 = q[0]
        theta_shock = q[1]
        PM_angle, _, P3, _ = Prandtl_Mayer_solver(gas, T2, P2, Y2, 1, M3)
        _, P2_p, _, _, _, deflection = oblique_shock_wave_solver(gas, T1_p, P1_p, Y1_p, M1_p, theta_shock)
        eq1 = PM_angle - deflection
        eq2 = (P3 - P2_p)/P3
        return [eq1, eq2]
    if periodic:
        mach_angle = np.arcsin(1.0 / M1_p)
        theta_initial = np.clip(2.0 * beta, mach_angle + 0.02, np.pi / 2.0 - 0.02)
        triple = optimize.least_squares(
            triple_match, [1.2, theta_initial],
            bounds=([1.0, mach_angle], [np.inf, np.pi / 2.0]),
            xtol=1e-9, ftol=1e-9, gtol=1e-9,
        )
        if not triple.success or np.linalg.norm(triple.fun, ord=np.inf) > 1e-7:
            raise RuntimeError(f"Triple-point matching failed with residuals {triple.fun}.")
        M3, theta_shock = triple.x
    else:
        M3, theta_shock = optimize.fsolve(triple_match, [1.2, 2*beta])

    # Pass the matched PM profile to MOC.
    PM_angle, _, P3, _, pm_profile = Prandtl_Mayer_solver(
        gas, T2, P2, Y2, 1, M3, return_profile=True,
    )
    moc_options = {}
    if periodic:
        moc_options.update(L_chamber=L_chamber, x_triple_next=x_triple_next, theta_shock=theta_shock)
    moc = MOC_solver(beta, PM_angle, h, x_refilling, n_rays=n_rays,
                     gas=gas, Y2=Y2, pm_profile=pm_profile, P3=P3, **moc_options)
    p_wall_at_refilling = moc["p_wall_end"]
    pressure_residual = p_wall_at_refilling - P1
    result = {
        "moc": moc,
        "p_wall_at_refilling": p_wall_at_refilling,
        "pressure_residual": pressure_residual,
        "P3": P3,
    }
    if periodic:
        mach_residual = moc["M1_prime"] - M1_p
        result.update(
            residuals=np.array([pressure_residual / P1, mach_residual]),
            mach_residual=mach_residual,
            state1_prime_guess={"T": T1_p, "p": P1_p, "Y": Y1_p, "V": V1_p, "M": M1_p},
            state1_prime_moc=moc["state1_prime"],
            x_refilling=x_refilling,
            x_triple_next=x_triple_next,
            theta_shock=theta_shock,
            PM_angle=PM_angle,
            U=U,
            slip_angle=beta + PM_angle,
        )
    return result



if __name__ == "__main__":
    from argparse import ArgumentParser
    from functools import lru_cache
    from pathlib import Path

    parser = ArgumentParser()
    parser.add_argument("--mechanism", type=Path, default=Path(__file__).with_name("Li.yaml"), help="Cantera mechanism file")
    args = parser.parse_args()

    gas = ct.Solution(str(args.mechanism))
    T0_inj = 330.0
    P0_inj = 8.0e5
    Oxidizer = "O2:1.0,N2:3.76"
    Fuel = "H2:1.0"
    phi = 1.0
    gas.set_equivalence_ratio(phi, fuel=Fuel, oxidizer=Oxidizer)
    Y1 = gas.Y

    V_inj_guess = 450.0
    R = 0.153  # radius
    h = 0.092  # Axial detonation height [m]
    L_chamber = 0.200  # Inlet-to-outlet length [m]
    M1_prime_guess = 3.1
    dx = 5.0e-9
    n_steps = 1_000_000
    n_rays = 24

    @lru_cache(maxsize=8)
    def cached_state2(T1, P1):
        return _detonation_state2(gas, T1, P1, Y1, dx, n_steps)

    @lru_cache(maxsize=8)
    def residuals(V_inj, M1_prime):
        result = main_iterative(
            gas, T0_inj, P0_inj, V_inj, Y1, dx=dx, n_steps=n_steps,
            R=R, h=h, L_chamber=L_chamber, M1_prime_guess=M1_prime,
            n_rays=n_rays, znd_end=cached_state2,
        )
        print(
            f"V_inj={V_inj:.6f} m/s, M1_prime={M1_prime:.7f}, "
            f"P_wall-P1={result['pressure_residual']:.3f} Pa, "
            f"M_MOC-M_guess={result['mach_residual']:.7f}",
            flush=True,
        )
        return result["residuals"], result["pressure_residual"]

    root, _, ier, message = optimize.fsolve(
        lambda q: residuals(float(q[0]), float(q[1]))[0],
        [V_inj_guess, M1_prime_guess],
        diag=[1.0 / V_inj_guess, 1.0 / M1_prime_guess],
        factor=0.15,
        epsfcn=1e-8,
        maxfev=35,
        full_output=True,
    )
    vector, pressure_error = residuals(float(root[0]), float(root[1]))
    if ier != 1 or abs(pressure_error) > 1.0 or abs(vector[1]) > 1e-5:
        raise RuntimeError(
            f"Periodic iteration failed with pressure residual {pressure_error:.3f} Pa "
            f"and Mach residual {vector[1]:.7f}. {message}"
        )
    print(f"Converged at V_inj={root[0]:.6f} m/s, M1_prime={root[1]:.7f}.")

    # Evaluate the converged MOC field.
    V_inj, M1_prime = map(float, root)
    result = main_iterative(
        gas, T0_inj, P0_inj, V_inj, Y1, dx=dx, n_steps=n_steps,
        R=R, h=h, L_chamber=L_chamber, M1_prime_guess=M1_prime,
        n_rays=n_rays, znd_end=cached_state2,
    )
