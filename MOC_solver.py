"""Post-detonation MOC with frozen composition and variable heat capacity."""

from dataclasses import dataclass
from functools import lru_cache
from math import asin, cos, isfinite, pi, sin, tan
from operator import index

import cantera as ct
import numpy as np
from scipy.integrate import cumulative_trapezoid

@dataclass(frozen=True)
class _ExpansionTable:
    """Isentropic turn, Mach, and static states from the PM profile."""

    turning: np.ndarray
    mach: np.ndarray
    T: np.ndarray
    p: np.ndarray

    def mach_at_turn(self, target):
        if not 0 <= target <= self.turning[-1]:
            raise RuntimeError("Expansion angle is outside the variable-property MOC table.")
        return np.interp(target, self.turning, self.mach)

    def turn_at_mach(self, mach):
        return np.interp(mach, self.mach, self.turning)

    def static(self, mach):
        return (np.interp(mach, self.mach, self.T), np.interp(mach, self.mach, self.p))


def _expansion_table(gas, Y2, pm_profile, P3):
    # Anchor at P3 and extend along the same isentrope.
    table = np.array(pm_profile, dtype=float, copy=True)
    if table.ndim != 2 or table.shape[1] != 4 or len(table) < 2:
        raise ValueError("The PM profile must include the sonic point and matched endpoint.")
    table[-1, 3] = P3
    turn, M3, T3, _ = table[-1]
    if not np.all(np.isfinite(table)) or np.any(table[:, 2:] <= 0):
        raise ValueError("Invalid PM profile or matched pressure.")

    saved = gas.state
    try:
        gas.TPY = T3, P3, Y2
        R_mix = ct.gas_constant / gas.mean_molecular_weight
        total_h = gas.enthalpy_mass + 0.5 * (M3 * gas.sound_speed)**2
        entropy_3 = gas.entropy_mass
        # Extend to higher Mach at frozen composition.
        T = np.geomspace(T3, T3 / 16.0, 16385)
        products = ct.SolutionArray(gas, shape=len(T))
        products.TPY = T, P3, Y2
        gamma = products.cp_mass / products.cv_mass
        mach = np.sqrt(2.0 * (total_h - products.enthalpy_mass) / (gamma * R_mix * T))
        mach[0] = M3
        pressure = P3 * np.exp((products.entropy_mass - entropy_3) / R_mix)
    finally:
        gas.state = saved

    # Integrate the turn using local gamma.
    dturn_dmach = np.sqrt(mach**2 - 1.0) / (mach * (1.0 + 0.5 * (gamma - 1.0) * mach**2))
    turning = turn + cumulative_trapezoid(dturn_dmach, mach, initial=0.0)
    combined = np.concatenate((table, np.column_stack((turning[1:], mach[1:], T[1:], pressure[1:]))))
    if np.any(np.diff(combined[:, :2], axis=0) <= 0) or not np.all(np.isfinite(combined)):
        raise RuntimeError("Expansion table must be finite with strictly increasing Mach number and turning angle.")
    return _ExpansionTable(*combined.T)


@dataclass(frozen=True)
class _Point:
    position: np.ndarray
    theta: float
    mach: float
    mach_angle: float


def _turn_label(number, n_rays, first_turn, second_turn):
    """Return the fan or reflection turn label."""
    cycles, offset = divmod(number, 2 * n_rays)
    turn = cycles * (first_turn + second_turn)
    if offset < n_rays:
        return turn + first_turn * offset / n_rays
    return turn + first_turn + second_turn * (offset - n_rays) / n_rays


def _intersection(origin_a, angle_a, origin_b, angle_b):
    """Intersect two forward rays, including vertical rays."""
    delta = origin_b - origin_a
    ax, ay = cos(angle_a), sin(angle_a)
    bx, by = cos(angle_b), sin(angle_b)
    denominator = ax * by - ay * bx
    if abs(denominator) <= 32 * np.finfo(float).eps:
        raise RuntimeError("Characteristics are nearly parallel to each other or to the boundary.")

    distance_a = (delta[0] * by - delta[1] * bx) / denominator
    distance_b = (delta[0] * ay - delta[1] * ax) / denominator
    scale = max(np.linalg.norm(origin_a), np.linalg.norm(origin_b), np.linalg.norm(delta))
    tolerance = 128 * np.finfo(float).eps * scale
    if distance_a < -tolerance or distance_b < -tolerance:
        raise RuntimeError("Characteristic intersection lies upstream of a parent node.")
    return origin_b + max(0.0, distance_b) * np.array([bx, by])


def _wall_moc(beta, slip_turn, h, x_wall_end, n_rays=24, *,
              expansion, max_columns=2048, initial_s=None):
    """March from the sonic front to the target wall point.

    x is circumferential and y is axial, measured from the detonation foot.
    Angles are in radians and lengths in metres. h is the triple-point height.
    n_rays counts rays per fan. max_columns caps the march.
    Edges store parent and child indices. p_wall_end is interpolated.
    The first wall pressure is the downstream limit at the foot.
    """
    n_rays = index(n_rays)
    max_columns = index(max_columns)
    if not all(map(isfinite, (beta, slip_turn, h, x_wall_end))):
        raise ValueError("MOC inputs must be finite.")
    if min(h, x_wall_end) <= 0:
        raise ValueError("h and x_wall_end must be positive.")
    if beta <= 0 or slip_turn <= 0 or beta + slip_turn >= pi / 2:
        raise ValueError("beta and slip_turn must be positive and sum to less than pi/2.")
    if n_rays < 1 or max_columns < 1:
        raise ValueError("n_rays and max_columns must be positive integers.")

    # Use state 2 axes. Both fans start on the sonic line.
    bottom_corner = np.array([0.0, 0.0])
    top_corner = np.array([0.0, h / cos(beta)])
    wall_angle = -beta
    slip_angle = slip_turn
    wall_slope = tan(wall_angle)
    slip_slope = tan(slip_angle)
    mach_from_nu = lru_cache(maxsize=None)(expansion.mach_at_turn)

    points = []
    plus_edges = []
    minus_edges = []
    previous = {}
    slip_indices = []

    # C+: theta - nu = -2*lower_turn. C-: theta + nu = 2*upper_turn.
    # Wall: lower_turn = beta + upper_turn.
    # Slip line: upper_turn = slip_turn + lower_turn.
    for i in range(1, n_rays + 1):
        lower_turn = _turn_label(i, n_rays, beta, slip_turn)
        mach = mach_from_nu(lower_turn)
        previous[i] = len(points)
        points.append(_Point(bottom_corner, -lower_turn, mach, asin(1.0 / mach)))

    wall_indices = [previous[n_rays]]
    wall_x = [0.0]
    cos_beta = cos(beta)
    sin_beta = sin(beta)
    for j in range(1, max_columns + 1):
        column = {}
        upper_turn = _turn_label(j, n_rays, slip_turn, beta)
        for i in range(max(0, j - n_rays), j + n_rays + 1):
            lower_turn = _turn_label(i, n_rays, beta, slip_turn)
            theta = upper_turn - lower_turn
            mach = mach_from_nu(upper_turn + lower_turn)
            mu = asin(1.0 / mach)
            point_id = len(points)
            if i == 0:
                position = top_corner
            elif i == j + n_rays:
                theta = wall_angle
                minus_id = column[i - 1]
                parent = points[minus_id]
                direction = 0.5 * (parent.theta - parent.mach_angle + theta - mu)
                position = _intersection(parent.position, direction, bottom_corner, wall_angle)
                minus_edges.append((minus_id, point_id))
            elif j == i + n_rays:
                theta = slip_angle
                plus_id = previous[i]
                parent = points[plus_id]
                direction = 0.5 * (parent.theta + parent.mach_angle + theta + mu)
                position = _intersection(parent.position, direction, top_corner, slip_angle)
                plus_edges.append((plus_id, point_id))
            else:
                plus_id = previous[i]
                minus_id = column[i - 1]
                plus_parent, minus_parent = points[plus_id], points[minus_id]
                plus_direction = 0.5 * (plus_parent.theta + plus_parent.mach_angle + theta + mu)
                minus_direction = 0.5 * (minus_parent.theta - minus_parent.mach_angle + theta - mu)
                position = _intersection(plus_parent.position, plus_direction,
                                         minus_parent.position, minus_direction)
                plus_edges.append((plus_id, point_id))
                minus_edges.append((minus_id, point_id))

            streamwise, normal = position
            tolerance = 1e-10 * max(h, abs(streamwise), abs(normal))
            if (streamwise < -tolerance or normal < streamwise * wall_slope - tolerance
                    or normal > top_corner[1] + streamwise * slip_slope + tolerance):
                raise RuntimeError("Characteristic node lies outside the domain bounded by the inlet wall and slip line.")
            column[i] = point_id
            points.append(_Point(position, theta, mach, mu))

        wall_id = column[j + n_rays]
        streamwise, normal = points[wall_id].position
        current_x = streamwise * cos_beta - normal * sin_beta
        if current_x <= wall_x[-1]:
            raise RuntimeError("Inlet-wall intersection did not advance downstream.")
        wall_x.append(current_x)
        wall_indices.append(wall_id)
        if j >= n_rays:
            slip_indices.append(column[j - n_rays])
        if initial_s is None:
            reached_target = current_x >= x_wall_end
        else:
            reached_target = j >= n_rays and points[slip_indices[-1]].position[0] >= initial_s
        if reached_target:
            break
        previous = column
    else:
        raise RuntimeError("Reached max_columns before the target wall position.")

    positions = np.array([point.position for point in points])
    x = positions[:, 0] * cos_beta - positions[:, 1] * sin_beta
    y = positions[:, 0] * sin_beta + positions[:, 1] * cos_beta
    theta = np.array([point.theta for point in points]) + beta
    mach = np.array([point.mach for point in points])
    temperature, pressure = expansion.static(mach)

    wall_indices = np.asarray(wall_indices, dtype=int)
    x_wall = np.asarray(wall_x)
    p_wall = pressure[wall_indices]
    return {
        "x": x, "y": y, "theta": theta, "M": mach, "T": temperature, "p": pressure,
        "C_plus": np.asarray(plus_edges, dtype=int).reshape(-1, 2),
        "C_minus": np.asarray(minus_edges, dtype=int).reshape(-1, 2),
        "wall_indices": wall_indices,
        "slip_indices": np.asarray(slip_indices, dtype=int),
        "x_wall": x_wall,
        "p_wall": p_wall,
        "T_wall": temperature[wall_indices],
        "M_wall": mach[wall_indices],
        "p_wall_end": float(np.interp(x_wall_end, x_wall, p_wall)),
    }


def _initial_profile(field, beta, s_start, positions, expansion):
    """Interpolate the first section along the initial characteristic edges."""
    c, s = cos(beta), sin(beta)
    streamwise = c * field["x"] + s * field["y"]
    normal = -s * field["x"] + c * field["y"]
    turning = expansion.turn_at_mach(field["M"])
    theta = field["theta"] - beta
    wall = field["wall_indices"]
    slip = field["slip_indices"]
    edges = np.concatenate((
        field["C_plus"], field["C_minus"],
        np.column_stack((wall[:-1], wall[1:])),
        np.column_stack((slip[:-1], slip[1:])),
    ))
    a, b = edges.T
    mask = (streamwise[a] < s_start) & (streamwise[b] >= s_start)
    a, b = a[mask], b[mask]
    if len(a) == 0:
        raise RuntimeError("Initial characteristic mesh does not reach the first marching section.")
    fraction = (s_start - streamwise[a]) / (streamwise[b] - streamwise[a])
    crossing = normal[a] + fraction * (normal[b] - normal[a])
    order = np.argsort(crossing)
    if crossing[order[0]] > positions[0] + 1e-9 or crossing[order[-1]] < positions[-1] - 1e-9:
        raise RuntimeError("Initial characteristic mesh does not span the section boundaries.")
    invariants = np.stack((theta - turning, theta + turning))
    return np.stack([
        np.interp(positions, crossing[order], (values[a] + fraction * (values[b] - values[a]))[order])
        for values in invariants
    ])


def _periodic_moc(beta, slip_turn, h, x_refilling, n_rays, max_columns,
                  L_chamber, x_triple_next, theta_shock, expansion):
    """March both characteristic invariants in rotated coordinates."""
    if not all(map(isfinite, (beta, slip_turn, h, x_refilling, L_chamber, x_triple_next))):
        raise ValueError("MOC inputs must be finite.")
    if not 0 < h < L_chamber or not 0 < x_refilling < x_triple_next:
        raise ValueError("Geometry must satisfy 0 < h < L_chamber and 0 < x_refilling < x_triple_next.")
    if not 0 < beta < pi / 2 or not 0 < slip_turn < pi / 2 - beta:
        raise ValueError("beta and slip_turn must be positive and sum to less than pi/2.")
    if not np.isclose((x_triple_next - x_refilling) * tan(beta), h, rtol=1e-9, atol=1e-12):
        raise ValueError("The refill line must pass through the next triple point.")
    n_rays, max_columns = index(n_rays), index(max_columns)
    if min(n_rays, max_columns) < 1:
        raise ValueError("n_rays and max_columns must be positive integers.")

    c, s = cos(beta), sin(beta)
    wall_slope, slip_slope = -tan(beta), tan(slip_turn)
    s_refilling = c * x_refilling
    s_triple = c * x_triple_next + s * h
    s_exit = (L_chamber - h) / (s + c * slip_slope)
    s_stop = s_triple
    shock_closes_section = False
    if theta_shock is not None:
        if not isfinite(theta_shock) or not 0 < theta_shock <= pi / 2:
            raise ValueError("Shock angle relative to the rotated marching direction must be in (0, pi/2].")
        # Locate the shock-outlet intersection in streamwise coordinates.
        shock_dy = L_chamber - h
        shock_distance = shock_dy / sin(beta + theta_shock)
        shock_ds = shock_distance * cos(theta_shock)
        s_stop = s_triple + shock_ds
        shock_closes_section = shock_ds > 1e-12 * L_chamber
        if not shock_closes_section:
            s_stop = s_triple
        if s_stop <= s_exit:
            raise ValueError("The slip line must reach the outlet before the next oblique shock.")
    s_start = min(0.1 * h, 0.5 * s_refilling, 0.5 * s_exit)
    section_fractions = np.linspace(0, 1, 2 * n_rays + 1)

    def section(streamwise):
        lower = wall_slope * min(streamwise, s_refilling)
        slip = h / c + streamwise * slip_slope
        outlet = (L_chamber - streamwise * s) / c
        if shock_closes_section and streamwise >= s_stop:
            return np.full_like(section_fractions, outlet)
        if streamwise > s_triple:
            # Beyond the triple point, the lower edge follows the shock.
            shock_fraction = (streamwise - s_triple) / shock_ds
            lower += shock_fraction * shock_distance * sin(theta_shock)
        return lower + section_fractions * (min(slip, outlet) - lower)

    initial = _wall_moc(
        beta, slip_turn, h, x_refilling, n_rays=n_rays, max_columns=max_columns,
        initial_s=s_start, expansion=expansion,
    )
    normal = section(s_start)
    invariants = _initial_profile(initial, beta, s_start, normal, expansion)
    mach_grid, nu_grid = expansion.mach, expansion.turning

    def state(values):
        theta = 0.5 * (values[0] + values[1])
        turning = 0.5 * (values[1] - values[0])
        if np.any(turning <= 0.0) or np.any(turning > nu_grid[-1]):
            raise RuntimeError("Marching state lies outside the supersonic characteristic range.")
        return theta, np.interp(turning, nu_grid, mach_grid)

    columns = []
    streamwise = s_start
    outlet_columns = []
    outlet_incoming_count = 0
    # Hit the refill point, triple point, and outlet exactly.
    targets = sorted({k for k in (s_refilling, s_exit, s_triple, s_stop) if s_start < k <= s_stop})
    target_index = 0
    wall_pressure_index = None
    prime_column = None
    foot_indices = []
    for _ in range(max_columns):
        theta, mach = state(invariants)
        columns.append((streamwise, normal, theta, mach))
        if streamwise >= s_exit:
            outlet_columns.append(len(columns) - 1)
        if streamwise == s_refilling:
            wall_pressure_index = len(columns) - 1
        if streamwise == s_triple:
            prime_column = len(columns) - 1
        if theta_shock is not None and streamwise >= s_triple:
            shock_nodes = 0 if shock_closes_section else slice(None)
            normal_mach = mach[shock_nodes] * np.sin(theta_shock - theta[shock_nodes])
            if np.any(normal_mach <= 1.0):
                raise RuntimeError(
                    f"Upstream normal Mach number {np.min(normal_mach):.6f} is at most 1. "
                    f"The fixed shock angle cannot close the mesh at s={streamwise:.6g} m."
                )
        if streamwise == s_stop:
            break

        mu = np.arcsin(1.0 / mach)
        char_angles = np.stack((theta + mu, theta - mu))
        if np.any(np.abs(char_angles) >= pi / 2):
            raise RuntimeError("A characteristic cannot advance in the marching direction.")
        slopes = np.tan(char_angles)
        # Limit transverse travel per step near the refill corner.
        slope_bound = max(np.max(np.abs(slopes)), abs(wall_slope), slip_slope)
        spacing = normal[1] - normal[0]
        if shock_closes_section and streamwise >= s_triple:
            # Floor the spacing as the section closes.
            spacing = max(spacing, (L_chamber - h) / (20 * c * (len(normal) - 1)))
        step = 0.6 * spacing / max(slope_bound, 1e-12)
        next_s = min(streamwise + step, targets[target_index])
        if next_s == targets[target_index]:
            target_index += 1
        next_normal = section(next_s)
        ds = next_s - streamwise
        departure = np.stack([
            next_normal - ds * np.interp(next_normal, normal, direction)
            for direction in slopes
        ])
        new_values = np.stack([
            np.interp(positions, normal, values)
            for positions, values in zip(departure, invariants)
        ])
        if next_s <= s_triple:
            lower_theta = -beta if next_s <= s_refilling else 0.0
            new_values[0, 0] = 2.0 * lower_theta - new_values[1, 0]
        elif np.any(departure[:, 0] < normal[0] - 1e-10):
            raise RuntimeError("A characteristic enters the upstream domain from behind the shock.")
        if next_s <= s_exit:
            new_values[1, -1] = 2.0 * slip_turn - new_values[0, -1]
        elif np.any(departure[:, -1] > normal[-1] + 1e-10):
            # np.interp extrapolates incoming outlet invariants with zero slope.
            outlet_incoming_count += 1

        n = len(normal)
        feet = np.clip(np.searchsorted(normal, departure), 1, n - 1)
        nearest_left = abs(departure - normal[feet - 1]) < abs(departure - normal[feet])
        foot_indices.append(feet - nearest_left)
        streamwise, normal, invariants = next_s, next_normal, new_values
    else:
        raise RuntimeError("Reached max_columns before the target boundary.")

    if wall_pressure_index is None or prime_column is None:
        raise RuntimeError("Missing refill-point wall pressure or upstream state at the next triple point.")

    streamwise = np.array([col[0] for col in columns])[:, None]
    normal, theta, mach = (np.stack([col[k] for col in columns]) for k in (1, 2, 3))
    x = c * streamwise - s * normal
    y = s * streamwise + c * normal
    theta = theta + beta
    temperature, pressure = expansion.static(mach)
    node_ids = np.arange(mach.size).reshape(mach.shape)
    feet = np.stack(foot_indices)
    sources = feet + node_ids[:-1, :1][:, None, :]
    destination = node_ids[1:].ravel()
    keep_nodes = np.ones_like(node_ids, dtype=bool)
    if shock_closes_section:
        # Store the shared outlet vertex once.
        keep_nodes[-1, 1:] = False
        node_ids[-1, 1:] = node_ids[-1, 0]
    keep_edges = keep_nodes[1:].ravel()

    # Keep the upstream net and append the marched nodes.
    initial_s_positions = initial["x"] * c + initial["y"] * s
    keep = initial_s_positions < s_start - 1e-10
    offset = int(np.count_nonzero(keep))
    old_ids = np.cumsum(keep) - 1
    initial_wall = initial["wall_indices"]
    initial_wall = initial_wall[keep[initial_wall]]
    wall_indices = np.r_[old_ids[initial_wall], offset + node_ids[:wall_pressure_index + 1, 0]]
    slip_indices = np.r_[old_ids[initial["slip_indices"][keep[initial["slip_indices"]]]],
                        offset + node_ids[streamwise[:, 0] <= s_exit, -1]]
    result = {
        key: np.r_[initial[key][keep], array[keep_nodes]]
        for key, array in (("x", x), ("y", y), ("theta", theta), ("M", mach),
                           ("T", temperature), ("p", pressure))
    }
    for family, key in enumerate(("C_plus", "C_minus")):
        original = initial[key]
        original = original[np.all(keep[original], axis=1)]
        result[key] = np.concatenate((
            old_ids[original],
            offset + np.column_stack((sources[:, family].ravel(), destination))[keep_edges],
        ))
    outlet_ids = offset + node_ids[outlet_columns, -1]
    result.update(
        wall_indices=wall_indices,
        slip_indices=slip_indices,
        refilling_indices=offset + node_ids[wall_pressure_index + 1:prime_column + 1, 0],
        section_indices=offset + (node_ids[:-1] if shock_closes_section else node_ids),
        outlet_indices=outlet_ids,
        outlet_incoming_count=outlet_incoming_count,
        x_wall=result["x"][wall_indices],
        p_wall=result["p"][wall_indices],
        T_wall=result["T"][wall_indices],
        M_wall=result["M"][wall_indices],
        p_wall_end=float(pressure[wall_pressure_index, 0]),
        M1_prime=float(mach[prime_column, 0]),
        state1_prime={"x": float(x[prime_column, 0]), "y": float(y[prime_column, 0]),
                      "M": float(mach[prime_column, 0]), "theta": float(theta[prime_column, 0]),
                      "T": float(temperature[prime_column, 0]), "p": float(pressure[prime_column, 0])},
    )
    if theta_shock is not None:
        shock_nodes = node_ids[prime_column:, 0] if shock_closes_section else node_ids[-1]
        result["shock_indices"] = offset + shock_nodes
        result["shock_outlet_index"] = int(outlet_ids[-1])
    return result


def MOC_solver(beta, slip_turn, h, x_wall_end, n_rays=24, *,
               gas, Y2, pm_profile, P3, max_columns=2048, L_chamber=None,
               x_triple_next=None, theta_shock=None):
    """Solve the post-detonation expansion.

    For periodic marching, pass L_chamber and x_triple_next [m].
    theta_shock [rad] is relative to the local inflow and extends the grid to the outlet.
    shock_indices orders upstream shock nodes axially. shock_outlet_index is the shared vertex.
    section_indices lists march sections. Edges use the nearest departure nodes.
    x_wall_end is the refill position. Unspecified outlet data use interior extrapolation.
    P3 [Pa] anchors the variable-property table built from pm_profile, gas, and Y2.
    """
    expansion = _expansion_table(gas, Y2, pm_profile, P3)
    if not np.isclose(expansion.turning[len(pm_profile) - 1], slip_turn, rtol=0, atol=1e-12):
        raise ValueError("PM endpoint and slip-line turning angles must match at the triple point.")
    if L_chamber is None and x_triple_next is None and theta_shock is None:
        return _wall_moc(beta, slip_turn, h, x_wall_end, n_rays=n_rays,
                         max_columns=max_columns, expansion=expansion)
    if L_chamber is None or x_triple_next is None:
        raise ValueError("Specify L_chamber and x_triple_next together.")
    return _periodic_moc(beta, slip_turn, h, x_wall_end, n_rays, max_columns,
                         L_chamber, x_triple_next, theta_shock, expansion)

