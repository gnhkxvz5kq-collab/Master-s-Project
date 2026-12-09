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
import matplotlib.pyplot as plt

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

    #if min(ny_p, ny_v, nx_p, nx_v) < 1:
    #    raise ValueError("Each tissue must contain at least one cell in each direction.")
    #if ny_p != ny_v:
     #   raise ValueError(
      #      "The two regions must have the same number of y-rows "
      #      "for this structured-grid implementation."
      #  )
    #if not np.isclose(dy_p, dy_v, rtol=1e-10, atol=0.0):
    #    raise ValueError(
    #       "The two regions must use the same cell_width in the y-direction."
    #   )
    #if min(dx_p, dx_v, dy_p) <= 0:
    #    raise ValueError("Cell dimensions must be positive.")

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
    stimulus_locations=None,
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
        convention. Applied to stimulus_locations cells in the leftmost column,
        starting at the lowest-y row. if None then the cell at (0,0) is stimulated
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
    extracellular_solver = (
    bd.prepare_extracellular_solver_2D(
        Ki,
        Ke,
        grid["cell_widths_x"],
        grid["cell_widths_y"]
    )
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
    # Specify stimulus locations as (row, column) coordinates.
    if stimulus_locations is None:
        stimulus_locations = [(0, 0)]  # Default: bottom-left Purkinje cell

    stimulus_locations = np.asarray(stimulus_locations)

    if stimulus_locations.ndim != 2 or stimulus_locations.shape[1] != 2:
        raise ValueError(
            "stimulus_locations must be a list of (row, column) coordinates."
        )

    if not np.issubdtype(stimulus_locations.dtype, np.integer):
        if not np.all(np.isfinite(stimulus_locations)) or not np.all(
        stimulus_locations == np.floor(stimulus_locations)
        ):
            raise ValueError("Stimulus row and column indices must be integers.")

    stimulus_locations = stimulus_locations.astype(int)

    rows = stimulus_locations[:, 0]
    cols = stimulus_locations[:, 1]

    if (
        np.any(rows < 0) or np.any(rows >= grid["ny"])
        or np.any(cols < 0) or np.any(cols >= grid["nx"])
    ):
        raise ValueError(
            f"Stimulus locations must lie within the grid "
            f"(Ny={grid['ny']}, Nx={grid['nx']})."
        )

    # Convert (row, column) coordinates into flattened matrix indices.
    stimulus_indices = rows * grid["nx"] + cols

    # Remove duplicate locations, if any.
    stimulus_indices = np.unique(stimulus_indices)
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
        phi_e = bd.solve_extracellular_potential_2D_fast(
            extracellular_solver, Ki, Vm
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

def run_and_plot_2D(
    total_time, dt, no_cells_width, no_cells_length,
    cell_length, cell_width, sigma_i, sigma_e, beta, Cm,
    stimulus_amp=40.0, stimulus_duration=2.2,
    stimulus_period=600.0, stimulus_start=0.0,
    stimulus_locations=None, threshold=-30.0, trace_row=None,
    trace_every=1, snapshot_times=None,
    current_scale_p=1.0, current_scale_v=1.0,
    purkinje_duration=1.0, purkinje_radius_cm=0.00175,
    purkinje_geometry_length_cm=None,
    ventricle_geometry_length_um=None,
    ventricle_geometry_radius_um=10.25,
    ventricle_parameters=None, return_diagnostics=False,
    print_progress=True,
):
    """
    Initialise both cell populations, run coupling_2D_fn, and plot:
    voltage traces along a selected row, 2D voltage snapshots, a 2D
    activation-time map, and separate longitudinal CV fits.

    no_cells_width = [Ny_P, Ny_V] (must be equal)
    no_cells_length = [Nx_P, Nx_V]
    cell_length = [dx_P, dx_V] in metres
    cell_width = [dy_P, dy_V] in metres (must be equal)
    sigma_i/e accept the same isotropic/anisotropic formats as coupling_2D_fn.

    Returns (times, voltage_history) by default, where voltage_history
    has shape (n_times, Ny, Nx). With return_diagnostics=True, also
    returns the diagnostics dictionary.
    """

    # 1. Grid dimensions
    ny_p, ny_v = np.asarray(no_cells_width, dtype=int).ravel()
    nx_p, nx_v = np.asarray(no_cells_length, dtype=int).ravel()
    #if ny_p != ny_v:
     #   raise ValueError("Purkinje and ventricular regions must have the same Ny.")
    #if min(ny_p, ny_v, nx_p, nx_v) < 1:
     #   raise ValueError("Each tissue must contain at least one cell in each direction.")
    if int(trace_every) != trace_every or trace_every < 1:
        raise ValueError("trace_every must be a positive integer.")

    ny, nx = int(ny_p), int(nx_p + nx_v)
    n_p, n_v = ny * int(nx_p), ny * int(nx_v)
    if trace_row is None:
        trace_row = ny // 2
    #if int(trace_row) != trace_row or not 0 <= trace_row < ny:
        #raise ValueError("trace_row must be a valid zero-based grid row.")
    trace_row = int(trace_row)

    # 2. Initialise cell states
    purkinje_states = np.tile(purk.initial_state(), (n_p, 1))
    ventricle_states = np.tile(vent.initial_state(), (n_v, 1))

    # 3. Run coupled bidomain simulation
    result = coupling_2D_fn(
        total_time=total_time, dt=dt,
        Purkinje_initial_states=purkinje_states,
        Ventricle_initial_states=ventricle_states,
        no_cells_width=no_cells_width,
        no_cells_length=no_cells_length,
        cell_length=cell_length, cell_width=cell_width,
        sigma_i=sigma_i, sigma_e=sigma_e, beta=beta, Cm=Cm,
        purkinje_duration=purkinje_duration,
        purkinje_radius_cm=purkinje_radius_cm,
        purkinje_geometry_length_cm=purkinje_geometry_length_cm,
        ventricle_geometry_length_um=ventricle_geometry_length_um,
        ventricle_geometry_radius_um=ventricle_geometry_radius_um,
        ventricle_parameters=ventricle_parameters,
        stimulus_start=stimulus_start,
        stimulus_period=stimulus_period,
        stimulus_duration=stimulus_duration,
        stimulus_amp=stimulus_amp, stimulus_locations=stimulus_locations,
        current_scale_p=current_scale_p, current_scale_v=current_scale_v,
        return_diagnostics=return_diagnostics,
        print_progress=print_progress,
    )

    if return_diagnostics:
        times, voltage_flat, _, _, diagnostics = result
    else:
        times, voltage_flat = result
        diagnostics = None

    # Coupling output is flattened in row-major (y-row, x-column) order.
    voltage_history = voltage_flat.reshape(len(times), ny, nx)

    # 4. Cell-centre coordinates and tissue masks
    dx_p, dx_v = np.asarray(cell_length, dtype=float).ravel()
    dy_p, dy_v = np.asarray(cell_width, dtype=float).ravel()
    #if not np.isclose(dy_p, dy_v, rtol=1e-10, atol=0.0):
    #    raise ValueError("The two tissues must have the same cell_width in y.")

    x_widths = np.r_[np.full(int(nx_p), dx_p), np.full(int(nx_v), dx_v)]
    y_widths = np.full(ny, dy_p)
    x_edges = np.r_[0.0, np.cumsum(x_widths)]
    y_edges = np.r_[0.0, np.cumsum(y_widths)]
    x_centres_mm = 0.5 * (x_edges[:-1] + x_edges[1:]) * 1e3
    y_centres_mm = 0.5 * (y_edges[:-1] + y_edges[1:]) * 1e3
    X_mm, Y_mm = np.meshgrid(x_centres_mm, y_centres_mm, indexing="xy")
    interface_x_mm = x_edges[int(nx_p)] * 1e3

    purkinje_mask = np.zeros((ny, nx), dtype=bool)
    purkinje_mask[:, :int(nx_p)] = True
    ventricle_mask = ~purkinje_mask

    # 5. Voltage traces along a representative row
    plt.figure(figsize=(11, 6))
    for j in np.arange(0, nx, int(trace_every)):
        tissue = "Purkinje" if j < nx_p else "Ventricle"
        plt.plot(times, voltage_history[:, trace_row, j],
                 label=f"{tissue} (row {trace_row}, col {j})")
    plt.xlabel("Time (ms)")
    plt.ylabel("Membrane potential (mV)")
    plt.title(f"2D coupled tissue: voltage traces along row {trace_row}")
    plt.legend(fontsize="small", ncol=2)
    plt.grid(True)
    plt.tight_layout()
    plt.show()
    # Use the same colour scale for every voltage snapshot.
    vmin = np.nanmin(voltage_history)
    vmax = np.nanmax(voltage_history)
    # 6. 2D voltage snapshots
    if snapshot_times is None:
        snapshot_times = [0.5, 1,2,3,5,10]
            #0.1 * total_time, 0.2 * total_time,
                        #  0.3 * total_time, 0.4 * total_time, 0.5 * total_time, 0.6 * total_time, 0.7 * total_time, 0.8 * total_time, 0.9 * total_time, total_time]
    snapshot_times = np.asarray(snapshot_times, dtype=float).ravel()
    if (not np.all(np.isfinite(snapshot_times))
            or np.any(snapshot_times < times[0])
            or np.any(snapshot_times > times[-1])):
        raise ValueError("snapshot_times must be finite and within the simulation.")

    if snapshot_times.size:
        fig, axes = plt.subplots(
            1, snapshot_times.size,
            figsize=(5 * snapshot_times.size, 4.5), squeeze=False
        )
        for ax, requested_time in zip(axes.ravel(), snapshot_times):
            k = int(np.argmin(np.abs(times - requested_time)))
            mesh = ax.pcolormesh(
                x_edges * 1e3,
                y_edges * 1e3,
                voltage_history[k],
                shading="flat",
                cmap="viridis",
                vmin=vmin,
                vmax=vmax
            )
            ax.axvline(interface_x_mm, color="white", linestyle="--",
                       linewidth=1.5)
            ax.set_title(f"t = {times[k]:.2f} ms")
            ax.set_xlabel("x (mm)")
            ax.set_ylabel("y (mm)")
            #fig.colorbar(mesh, ax=ax, label="Membrane potential (mV)")
        fig.colorbar(
            mesh,
            ax=axes.ravel().tolist(),
            label="Membrane potential (mV)",
            shrink=0.85
        )
        fig.suptitle("Action-potential propagation through 2D coupled tissue")
        fig.tight_layout()
        plt.show()

    # 7. First upward threshold crossing at each cell
    activation_times = np.full((ny, nx), np.nan)
    for i in range(ny):
        for j in range(nx):
            trace = voltage_history[:, i, j]
            crossings = np.flatnonzero(
                (trace[:-1] < threshold) & (trace[1:] >= threshold)
            )
            if crossings.size:
                k = crossings[0]
                v1, v2 = trace[k], trace[k + 1]
                if v2 != v1:
                    activation_times[i, j] = (
                        times[k] + (threshold - v1)
                        * (times[k + 1] - times[k]) / (v2 - v1)
                    )

    activated = np.isfinite(activation_times)

    # 8. Activation-time map
    fig, ax = plt.subplots(figsize=(9, 5.5))
    mesh = ax.pcolormesh(
        x_edges * 1e3, y_edges * 1e3,
        np.ma.masked_invalid(activation_times), shading="flat"
    )
    ax.axvline(interface_x_mm, color="white", linestyle="--",
               linewidth=1.5, label="Purkinje–ventricular interface")
    fig.colorbar(mesh, ax=ax, label="Activation time (ms)")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(f"2D activation times (threshold = {threshold} mV)")
    ax.legend()
    fig.tight_layout()
    plt.show()

    # 9. Identify all stimulated cells for the conduction velocity calculation.
    stimulated_mask = np.zeros((ny, nx), dtype=bool)

    if stimulus_locations is None:
        locations_for_mask = [(0, 0)]
    else:
        locations_for_mask = stimulus_locations

    locations_for_mask = np.asarray(locations_for_mask, dtype=int)

    stimulated_mask[
        locations_for_mask[:, 0],
        locations_for_mask[:, 1]
    ] = True

    def estimate_longitudinal_velocity(tissue_mask, tissue_name):
        fit_mask = tissue_mask & activated & ~stimulated_mask
        if np.count_nonzero(fit_mask) < 2:
            print(f"Insufficient activated {tissue_name} cells to estimate CV.")
            return None

        x_fit = X_mm[fit_mask]
        t_fit = activation_times[fit_mask]
        slope, intercept = np.polyfit(x_fit, t_fit, 1)
        if not np.isfinite(slope) or slope <= 0:
            print(f"{tissue_name}: invalid/non-positive activation-time slope.")
            return None

        # 1 mm/ms = 1 m/s.
        cv = 1.0 / slope
        print(f"{tissue_name} longitudinal conduction velocity: {cv:.3f} m/s")

        order = np.argsort(x_fit)
        plt.figure(figsize=(8, 5))
        plt.scatter(x_fit, t_fit, s=18, label="Cell activation times")
        plt.plot(x_fit[order], (slope * x_fit + intercept)[order],
                 label="Linear fit")
        plt.xlabel("x (mm)")
        plt.ylabel("Activation time (ms)")
        plt.title(f"{tissue_name}: longitudinal activation-time fit")
        plt.legend()
        plt.grid(True)
        plt.tight_layout()
        plt.show()
        return cv

    cv_p = estimate_longitudinal_velocity(purkinje_mask, "Purkinje")
    cv_v = estimate_longitudinal_velocity(ventricle_mask, "Ventricular")

    # 10. Return results
    if return_diagnostics:
        diagnostics["activation_times"] = activation_times
        diagnostics["conduction_velocity_purkinje_m_s"] = cv_p
        diagnostics["conduction_velocity_ventricle_m_s"] = cv_v
        diagnostics["x_centres_mm"] = x_centres_mm
        diagnostics["y_centres_mm"] = y_centres_mm
        return times, voltage_history, diagnostics

    return times, voltage_history
