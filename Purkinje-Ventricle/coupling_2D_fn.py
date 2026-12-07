"""
2D Purkinje--ventricular bidomain coupling.

The two tissues occupy adjacent rectangular regions:
Purkinje on the left and ventricle on the right.

Cell ordering is row-major (y rows, x columns), matching
Bidomain_functions_2D.variable_conductivity_matrix_2D.
"""

import numpy as np
from pathlib import Path
import sys

sys.path.append(str(Path(__file__).resolve().parent.parent))

import Bidomain_functions_2D as bd
from Trovato import Purkinje_functions_tissues as purk
from TWorld import Ventricle_func_tissues as vent


def _two_values(name, values, dtype=float):
    """Convert a two-region input [Purkinje, ventricle] to a 1D pair."""
    arr = np.asarray(values, dtype=dtype).ravel()
    if arr.size != 2:
        raise ValueError(f"{name} must contain exactly two values: Purkinje, ventricle.")
    return arr


def _conductivity_dictionary(values, name):
    """
    Convert conductivity input into the dictionary expected by bd.

    Accepted forms:
      [sigma_P, sigma_V]                 isotropic in each tissue
      [[sigma_LP, sigma_TP],
       [sigma_LV, sigma_TV]]             anisotropic in each tissue
      {"Purkinje": (...), "Ventricle": (...)}
    A scalar conductivity for a tissue is interpreted as isotropic.
    """
    if isinstance(values, dict):
        raw_p = values["Purkinje"]
        raw_v = values["Ventricle"]
    else:
        arr = np.asarray(values, dtype=float)
        if arr.shape == (2,):
            raw_p, raw_v = arr[0], arr[1]
        elif arr.shape == (2, 1):
            raw_p, raw_v = arr[0, 0], arr[1, 0]
        elif arr.shape == (2, 2):
            raw_p, raw_v = arr[0, :], arr[1, :]
        else:
            raise ValueError(
                f"{name} must be shape (2,), (2,1), (2,2), "
                "or a dictionary keyed by 'Purkinje' and 'Ventricle'."
            )

    def as_pair(value, tissue):
        a = np.asarray(value, dtype=float).ravel()
        if a.size == 1:
            pair = (float(a[0]), float(a[0]))
        elif a.size == 2:
            pair = (float(a[0]), float(a[1]))
        else:
            raise ValueError(
                f"{name}[{tissue}] must be a scalar or (sigma_L, sigma_T)."
            )
        if not np.all(np.isfinite(pair)) or min(pair) <= 0:
            raise ValueError(f"{name} values must be finite and positive.")
        return pair

    return {
        "Purkinje": as_pair(raw_p, "Purkinje"),
        "Ventricle": as_pair(raw_v, "Ventricle"),
    }


def _build_combined_grid(
    no_cells_width,
    no_cells_length,
    cell_length,
    cell_width,
):
    """
    Build adjacent rectangular regions on one conforming Cartesian grid.

    Both tissues must have the same number of rows and the same y-cell
    widths. The number and widths of x-columns may differ by tissue.
    """
    ny_p, ny_v = _two_values("no_cells_width", no_cells_width, dtype=int)
    nx_p, nx_v = _two_values("no_cells_length", no_cells_length, dtype=int)
    dx_p, dx_v = _two_values("cell_length", cell_length, dtype=float)
    dy_p, dy_v = _two_values("cell_width", cell_width, dtype=float)

    if min(ny_p, ny_v, nx_p, nx_v) < 1:
        raise ValueError("Each tissue must contain at least one cell in each direction.")
    if ny_p != ny_v:
        raise ValueError(
            "The two regions must have the same number of y-rows "
            "for this structured-grid implementation."
        )
    if not np.isclose(dy_p, dy_v, rtol=1e-10, atol=0.0):
        raise ValueError(
            "The two regions must use the same cell_width in the y-direction."
        )
    if min(dx_p, dx_v, dy_p) <= 0:
        raise ValueError("Cell dimensions must be positive.")

    ny = ny_p
    nx = nx_p + nx_v

    cell_widths_x = np.concatenate((
        np.full(nx_p, dx_p),
        np.full(nx_v, dx_v),
    ))
    cell_widths_y = np.full(ny, dy_p)

    cell_types = np.empty((ny, nx), dtype=object)
    cell_types[:, :nx_p] = "Purkinje"
    cell_types[:, nx_p:] = "Ventricle"

    # Matrix/grid indices: index = row * Nx + column.
    grid_indices = np.arange(ny * nx).reshape(ny, nx)
    purkinje_indices = grid_indices[:, :nx_p].ravel()
    ventricle_indices = grid_indices[:, nx_p:].ravel()

    x_edges = np.concatenate(([0.0], np.cumsum(cell_widths_x)))
    y_edges = np.concatenate(([0.0], np.cumsum(cell_widths_y)))
    x_centres = 0.5 * (x_edges[:-1] + x_edges[1:])
    y_centres = 0.5 * (y_edges[:-1] + y_edges[1:])
    X, Y = np.meshgrid(x_centres, y_centres, indexing="xy")
    positions = np.column_stack((X.ravel(), Y.ravel()))

    return {
        "cell_types": cell_types,
        "cell_widths_x": cell_widths_x,
        "cell_widths_y": cell_widths_y,
        "purkinje_indices": purkinje_indices,
        "ventricle_indices": ventricle_indices,
        "x_centres": x_centres,
        "y_centres": y_centres,
        "positions": positions,
        "nx_p": nx_p,
        "nx_v": nx_v,
        "ny": ny,
        "nx": nx,
    }


def coupling_2D_fn(
    total_time,
    dt,
    Purkinje_initial_states,
    Ventricle_initial_states,
    no_cells_width,
    no_cells_length,
    cell_length,
    cell_width,
    sigma_i,
    sigma_e,
    beta,
    Cm,
    purkinje_duration=1.0,
    purkinje_radius_cm=0.00175,
    purkinje_geometry_length_cm=None,
    ventricle_geometry_length_um=None,
    ventricle_geometry_radius_um=10.25,
    ventricle_parameters=None,
    stimulus_start=0.0,
    stimulus_period=600.0,
    stimulus_duration=2.2,
    stimulus_amp=40.0,
    stimulus_cells=1,
    current_scale_p=1.0,
    current_scale_v=1.0,
    return_diagnostics=False,
    print_progress=True,
):
    """
    Simulate adjacent 2D Purkinje and ventricular tissue using a bidomain model.

    Parameters
    ----------
    Purkinje_initial_states : ndarray, shape (Ny*Nx_P, n_states_P)
        Initial Purkinje states in purk.STATE_NAMES order. Cells must be
        ordered row-major: x varies fastest within each y-row.
    Ventricle_initial_states : ndarray, shape (Ny*Nx_V, n_states_V)
        Initial ventricular states in vent.STATE_NAMES order, with the same
        row-major convention.
    no_cells_width : pair (Ny_P, Ny_V)
        Number of cells across the y-direction in each tissue. Must be equal.
    no_cells_length : pair (Nx_P, Nx_V)
        Number of cells along x in Purkinje and ventricular regions.
    cell_length : pair (dx_P, dx_V)
        x-direction cell dimensions in metres.
    cell_width : pair (dy_P, dy_V)
        y-direction cell dimensions in metres. Must be equal for both tissues.
    sigma_i, sigma_e : pair or dictionaries
        Intracellular/extracellular conductivities. A pair [P, V] means
        isotropic conductivities. A 2x2 array gives [(sigma_L, sigma_T)_P,
        (sigma_L, sigma_T)_V]. Dictionaries may use "Purkinje" and
        "Ventricle" keys with scalar or (longitudinal, transverse) values.
    beta, Cm : pair (value_P, value_V)
        Surface-to-volume ratio and specific membrane capacitance.
    stimulus_amp : float
        Positive inward stimulus amplitude, consistent with the 1D coupling
        convention. Applied to stimulus_cells cells in the leftmost column,
        starting at the lowest-y row.
    current_scale_p, current_scale_v : float
        Multipliers on ionic currents returned by the respective cell models.

    Returns
    -------
    By default:
        times, voltage_history
    If return_diagnostics=True:
        times, voltage_history, p_history, v_history, diagnostics

    voltage_history has shape (n_steps+1, Ny*Nx), flattened row-major.
    """
    p_states = np.asarray(Purkinje_initial_states, dtype=float).copy()
    v_states = np.asarray(Ventricle_initial_states, dtype=float).copy()

    if total_time <= 0 or dt <= 0:
        raise ValueError("total_time and dt must be positive.")
    n_steps_float = total_time / dt
    n_steps = int(round(n_steps_float))
    if not np.isclose(n_steps_float, n_steps):
        raise ValueError("total_time must be an integer multiple of dt.")
    if stimulus_period <= 0 or stimulus_duration <= 0:
        raise ValueError("stimulus_period and stimulus_duration must be positive.")
    if stimulus_start < 0:
        raise ValueError("stimulus_start must be non-negative.")
    if current_scale_p <= 0 or current_scale_v <= 0:
        raise ValueError("Current scale factors must be positive.")

    grid = _build_combined_grid(
        no_cells_width, no_cells_length, cell_length, cell_width
    )
    n_p = grid["purkinje_indices"].size
    n_v = grid["ventricle_indices"].size
    n_total = grid["nx"] * grid["ny"]

    if p_states.ndim != 2 or p_states.shape != (n_p, len(purk.STATE_NAMES)):
        raise ValueError(
            f"Purkinje_initial_states must have shape "
            f"({n_p}, {len(purk.STATE_NAMES)}); got {p_states.shape}."
        )
    if v_states.ndim != 2 or v_states.shape != (n_v, len(vent.STATE_NAMES)):
        raise ValueError(
            f"Ventricle_initial_states must have shape "
            f"({n_v}, {len(vent.STATE_NAMES)}); got {v_states.shape}."
        )
    if not 1 <= int(stimulus_cells) <= grid["ny"]:
        raise ValueError(
            "stimulus_cells must be between 1 and Ny; it specifies how many "
            "cells in the leftmost column, starting at the lowest-y row, are stimulated."
        )
    if int(stimulus_cells) != stimulus_cells:
        raise ValueError("stimulus_cells must be an integer.")

    beta_p, beta_v = _two_values("beta", beta)
    Cm_p, Cm_v = _two_values("Cm", Cm)
    if min(beta_p, beta_v, Cm_p, Cm_v) <= 0:
        raise ValueError("beta and Cm values must be positive.")

    conductivities_i = _conductivity_dictionary(sigma_i, "sigma_i")
    conductivities_e = _conductivity_dictionary(sigma_e, "sigma_e")

    # Construct 2D conductivity matrices once, before time integration.
    Ki = bd.variable_conductivity_matrix_2D(
        grid["cell_types"],
        grid["cell_widths_x"],
        grid["cell_widths_y"],
        conductivities_i,
    )
    Ke = bd.variable_conductivity_matrix_2D(
        grid["cell_types"],
        grid["cell_widths_x"],
        grid["cell_widths_y"],
        conductivities_e,
    )

    # Cell-wise membrane properties in the same flattened order as Ki and Ke.
    flat_types = grid["cell_types"].ravel()
    beta_profile = np.where(flat_types == "Purkinje", beta_p, beta_v)
    Cm_profile = np.where(flat_types == "Purkinje", Cm_p, Cm_v)

    p_idx = grid["purkinje_indices"]
    v_idx = grid["ventricle_indices"]
    p_v_idx = purk.STATE_NAMES.index("v")
    v_v_idx = vent.STATE_NAMES.index("v")

    # Geometry passed to the single-cell ionic models.
    dx_p, dx_v = _two_values("cell_length", cell_length)
    if purkinje_geometry_length_cm is None:
        purkinje_geometry_length_cm = dx_p * 100.0
    if ventricle_geometry_length_um is None:
        ventricle_geometry_length_um = dx_v * 1e6

    v_parameters = (
        {} if ventricle_parameters is None
        else dict(ventricle_parameters)
    )
    v_parameters.setdefault("cellLength", float(ventricle_geometry_length_um))
    v_parameters.setdefault("cellRadius", float(ventricle_geometry_radius_um))

    # Assemble the common transmembrane-voltage vector from the two state arrays.
    Vm = np.empty(n_total, dtype=float)
    Vm[p_idx] = p_states[:, p_v_idx]
    Vm[v_idx] = v_states[:, v_v_idx]

    times = np.arange(n_steps + 1, dtype=float) * dt
    voltage_history = np.empty((n_steps + 1, n_total), dtype=float)
    voltage_history[0] = Vm

    if return_diagnostics:
        p_history = np.empty(
            (n_steps + 1, n_p, p_states.shape[1]), dtype=float
        )
        v_history = np.empty(
            (n_steps + 1, n_v, v_states.shape[1]), dtype=float
        )
        p_history[0] = p_states
        v_history[0] = v_states
        ionic_history = np.empty((n_steps, n_total), dtype=float)
        stimulus_history = np.zeros((n_steps, n_total), dtype=float)
        phi_e_history = np.empty((n_steps, n_total), dtype=float)
        dVm_history = np.empty((n_steps, n_total), dtype=float)

    # The first column contains the left-edge stimulus patch.
    stimulus_indices = np.arange(int(stimulus_cells)) * grid["nx"]

    for step, t in enumerate(times[:-1]):
        if print_progress and (
            step == 0 or step % max(1, int(round(10.0 / dt))) == 0
        ):
            print(f"Time: {t:.3f} ms")

        d_p = np.zeros_like(p_states)
        d_v = np.zeros_like(v_states)
        I_ion = np.zeros(n_total, dtype=float)

        # Evaluate each Purkinje cell's ionic model.
        for j in range(n_p):
            d_p[j], i_ion_p, _, _ = purk.Trovato_Purkinje_Model(
                t,
                p_states[j],
                Cm_p,
                amp=0.0,
                duration=purkinje_duration,
                L=purkinje_geometry_length_cm,
                radius=purkinje_radius_cm,
            )
            I_ion[p_idx[j]] = current_scale_p * float(i_ion_p)

        # Evaluate each ventricular cell's ionic model.
        for j in range(n_v):
            d_v[j], i_tot_v = vent.evaluate(t, v_states[j], v_parameters)
            I_ion[v_idx[j]] = current_scale_v * float(i_tot_v)

        # Match the 1D coupling convention: positive stimulus is inward.
        I_stim = np.zeros(n_total, dtype=float)
        if t >= stimulus_start:
            phase = (t - stimulus_start) % stimulus_period
            if phase < stimulus_duration:
                I_stim[stimulus_indices] = stimulus_amp

        # Solve the extracellular field and calculate the common voltage update.
        phi_e = bd.solve_extracellular_potential_2D(
            Ki, Ke, Vm,
            grid["cell_widths_x"],
            grid["cell_widths_y"],
        )
        dVm = bd.calculate_dVm(
            Ki, Vm, phi_e,
            beta_profile, Cm_profile,
            I_ion, I_stim,
        )
        Vm_new = Vm + dt * dVm

        # Explicit-Euler update of ionic states; replace their voltage entries
        # with the shared bidomain voltage solution.
        p_new = p_states + dt * d_p
        v_new = v_states + dt * d_v
        p_new[:, p_v_idx] = Vm_new[p_idx]
        v_new[:, v_v_idx] = Vm_new[v_idx]

        if not (
            np.all(np.isfinite(Vm_new))
            and np.all(np.isfinite(p_new))
            and np.all(np.isfinite(v_new))
            and np.all(np.isfinite(phi_e))
        ):
            raise FloatingPointError(
                f"Non-finite state encountered at t={t:.6g}. "
                "Try a smaller dt and inspect the cell-model states/currents."
            )

        p_states, v_states, Vm = p_new, v_new, Vm_new
        voltage_history[step + 1] = Vm

        if return_diagnostics:
            p_history[step + 1] = p_states
            v_history[step + 1] = v_states
            ionic_history[step] = I_ion
            stimulus_history[step] = I_stim
            phi_e_history[step] = phi_e
            dVm_history[step] = dVm

    if not return_diagnostics:
        return times, voltage_history

    diagnostics = {
        "cell_types_2D": grid["cell_types"],
        "cell_widths_x_m": grid["cell_widths_x"],
        "cell_widths_y_m": grid["cell_widths_y"],
        "x_centres_m": grid["x_centres"],
        "y_centres_m": grid["y_centres"],
        "positions_xy_m": grid["positions"],
        "purkinje_indices": p_idx,
        "ventricle_indices": v_idx,
        "I_ion": ionic_history,
        "I_stim": stimulus_history,
        "phi_e": phi_e_history,
        "dVm_dt": dVm_history,
        "beta_profile": beta_profile,
        "Cm_profile": Cm_profile,
        "intracellular_conductivities": conductivities_i,
        "extracellular_conductivities": conductivities_e,
        "ventricle_parameters_used": v_parameters,
        "purkinje_geometry_length_cm": purkinje_geometry_length_cm,
        "ventricle_geometry_length_um": ventricle_geometry_length_um,
        "grid_shape": (grid["ny"], grid["nx"]),
    }
    return times, voltage_history, p_history, v_history, diagnostics

 