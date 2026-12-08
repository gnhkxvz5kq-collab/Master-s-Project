'''
Initial implementation for coupling of 1D fibres of each
Pass AP from one cell type to next
- Trial with no gap junction properties or effective resistance just connect in a long strand 
- Spatial parallelisation of code to run each cell calculation for time step at same time 


File Structure:
- import bidomain function 
- import Trovato functions that are copmatible with bidomain 
- import TWorld functions that are compatible with bidomain (will be inside the 1D fibre files but not the final function)
- connect the Purkinje-Ventricles into array of cells like before 
- link the two cell types using the bidomain function
- will need to specify conductivities and membrane capacitance for each cell type 

'''

import numpy as np

from scipy.integrate import solve_ivp
from scipy.sparse import diags
from scipy.sparse import diags, bmat, csr_matrix
from scipy.sparse.linalg import spsolve
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))

import Bidomain_functions_1D as bd
from Trovato import Purkinje_functions_tissues as purk
from TWorld import Ventricle_func_tissues as vent

def variable_conductivity_matrix_old(sigma, cell_widths):
    """Build a conservative cell-centred 1D conductivity operator.

    The returned matrix is the positive stiffness form corresponding to
    ``-div(sigma * grad(phi))``. Conductivity at each cell face is the
    harmonic mean of the neighbouring cell conductivities. End boundaries
    have zero normal current (sealed ends).

    Parameters
    ----------
    sigma : array_like, shape (N,)
        Cell-centred conductivity profile, S/m.
    cell_widths : array_like, shape (N,)
        Width of each control volume, m.
    """
    sigma = np.asarray(sigma, dtype=float)
    h = np.asarray(cell_widths, dtype=float)

    if sigma.ndim != 1 or h.ndim != 1 or sigma.shape != h.shape:
        raise ValueError("sigma and cell_widths must be 1D arrays of equal length.")
    if sigma.size == 0:
        raise ValueError("At least one cell is required.")
    if np.any(~np.isfinite(sigma)) or np.any(sigma <= 0):
        raise ValueError("All conductivities must be finite and positive.")
    if np.any(~np.isfinite(h)) or np.any(h <= 0):
        raise ValueError("All cell widths must be finite and positive.")

    n = sigma.size
    if n == 1:
        return csr_matrix((1, 1), dtype=float)

    sigma_face = 2.0 * sigma[:-1] * sigma[1:] / (sigma[:-1] + sigma[1:])
    centre_distance = 0.5 * (h[:-1] + h[1:])
    face_conductance = sigma_face / centre_distance

    main = np.zeros(n, dtype=float)
    upper = -face_conductance / h[:-1]
    lower = -face_conductance / h[1:]

    main[:-1] += face_conductance / h[:-1]
    main[1:] += face_conductance / h[1:]

    return diags((lower, main, upper), offsets=(-1, 0, 1),
                 shape=(n, n), format="csr")


def variable_conductivity_matrix(sigma, cell_widths):
    """
    Build a conservative cell-centred 1D conductivity operator.

    Uses a resistance-weighted face conductance, accounting for
    unequal cell widths and different conductivities.

    Parameters
    ----------
    sigma : array_like, shape (N,)
        Cell-centred conductivity profile (S/m).

    cell_widths : array_like, shape (N,)
        Width of each control volume (m).

    Returns
    -------
    K : scipy.sparse.csr_matrix
        Positive conductivity stiffness matrix.
    """

    sigma = np.asarray(sigma, dtype=float)
    h = np.asarray(cell_widths, dtype=float)

    if sigma.ndim != 1 or h.ndim != 1 or sigma.shape != h.shape:
        raise ValueError(
            "sigma and cell_widths must be 1D arrays of equal length."
        )

    if sigma.size == 0:
        raise ValueError("At least one cell is required.")

    if np.any(~np.isfinite(sigma)) or np.any(sigma <= 0):
        raise ValueError("Conductivities must be finite and positive.")

    if np.any(~np.isfinite(h)) or np.any(h <= 0):
        raise ValueError("Cell widths must be finite and positive.")

    n = sigma.size

    if n == 1:
        return csr_matrix((1, 1), dtype=float)

    # --------------------------------------------------
    # 1. Calculate conductance at each cell face
    # --------------------------------------------------

    resistance_left = h[:-1] / (2.0 * sigma[:-1])
    resistance_right = h[1:] / (2.0 * sigma[1:])

    face_conductance = 1.0 / (
        resistance_left + resistance_right
    )

    # --------------------------------------------------
    # 2. Assemble finite-volume conductivity matrix
    # --------------------------------------------------

    main = np.zeros(n, dtype=float)

    upper = -face_conductance / h[:-1]
    lower = -face_conductance / h[1:]

    main[:-1] += face_conductance / h[:-1]
    main[1:] += face_conductance / h[1:]

    K = diags(
        [lower, main, upper],
        offsets=[-1, 0, 1],
        shape=(n, n),
        format="csr"
    )

    return K

def solve_extracellular_potential(Ki, Ke, Vm, cell_widths):
    """Solve the extracellular potential with a volume-weighted gauge.

    For nonuniform control volumes the left null vector of the conservative
    finite-volume operator is the vector of cell widths. Therefore the gauge
    constraint is sum(h[i] * phi_e[i]) = 0, not an unweighted mean.
    """
    Vm = np.asarray(Vm, dtype=float)
    h = np.asarray(cell_widths, dtype=float)
    if Vm.ndim != 1 or h.shape != Vm.shape:
        raise ValueError("Vm and cell_widths must be 1D arrays of equal length.")
    if Ki.shape != (Vm.size, Vm.size) or Ke.shape != (Vm.size, Vm.size):
        raise ValueError("Ki and Ke must be square matrices matching Vm.")
    if np.any(h <= 0) or not np.all(np.isfinite(h)):
        raise ValueError("cell_widths must be finite and positive.")

    A = (Ki + Ke).tocsr()
    b = -(Ki @ Vm)
    ones = csr_matrix(np.ones((Vm.size, 1)))
    volume_row = csr_matrix(h.reshape(1, -1))
    A_aug = bmat([[A, ones], [volume_row, None]], format="csr")
    b_aug = np.concatenate((np.asarray(b).ravel(), [0.0]))
    solution = spsolve(A_aug, b_aug)
    phi_e = np.asarray(solution[:Vm.size], dtype=float)
    if not np.all(np.isfinite(phi_e)):
        raise FloatingPointError("Extracellular potential solve returned non-finite values.")
    return phi_e


def calculate_dVm(Ki, Vm, phi_e, beta, Cm, I_ion, I_stim):
    """Calculate membrane-voltage derivatives using the existing convention.

    ``beta`` and ``Cm`` may be scalars or cell-wise arrays. The current terms
    deliberately retain the convention in Bidomain_functions_1D.py:
        dVm/dt = -1e-3 * Ki @ phi_i / (beta * Cm) - I_ion + I_stim
    where inward stimulus current is positive.
    """
    Vm = np.asarray(Vm, dtype=float)
    phi_e = np.asarray(phi_e, dtype=float)
    beta = np.asarray(beta, dtype=float)
    Cm = np.asarray(Cm, dtype=float)
    I_ion = np.asarray(I_ion, dtype=float)
    I_stim = np.asarray(I_stim, dtype=float)
    if not (Vm.shape == phi_e.shape == I_ion.shape == I_stim.shape):
        raise ValueError("Vm, phi_e, I_ion and I_stim must have matching shapes.")
    if np.any(beta <= 0) or np.any(Cm <= 0):
        raise ValueError("beta and Cm must be positive.")
    phi_i = Vm + phi_e
    return -1e-3 * (Ki @ phi_i) / (beta * Cm) - I_ion + I_stim


def make_combined_grid(n_purkinje, n_ventricle, cell_length_p, cell_length_v,
                       purkinje_first=True):
    """Return cell-type labels, widths, centre coordinates and region indices."""
    #if n_purkinje < 1 or n_ventricle < 1:
        #raise ValueError("Both regions must contain at least one cell.")
    if cell_length_p <= 0 or cell_length_v <= 0:
        raise ValueError("Both cell lengths must be positive.")

    if purkinje_first:
        cell_types = np.array(["purkinje"] * n_purkinje + ["ventricle"] * n_ventricle)
        widths = np.concatenate((np.full(n_purkinje, cell_length_p),
                                  np.full(n_ventricle, cell_length_v)))
    else:
        cell_types = np.array(["ventricle"] * n_ventricle + ["purkinje"] * n_purkinje)
        widths = np.concatenate((np.full(n_ventricle, cell_length_v),
                                  np.full(n_purkinje, cell_length_p)))

    edges = np.concatenate(([0.0], np.cumsum(widths)))
    centres = 0.5 * (edges[:-1] + edges[1:])
    p_indices = np.flatnonzero(cell_types == "purkinje")
    v_indices = np.flatnonzero(cell_types == "ventricle")
    return cell_types, widths, centres, p_indices, v_indices


def _region_profile(cell_types, value_p, value_v):
    """Expand scalar Purkinje and ventricular values to the combined grid."""
    return np.where(cell_types == "purkinje", float(value_p), float(value_v))


def purkinje_ventricle_bidomain_1D(
    total_time,
    purkinje_states,
    ventricle_states,
    dt,
    cell_length_p,
    cell_length_v,
    sigma_i_p,
    sigma_e_p,
    sigma_i_v,
    sigma_e_v,
    beta_p,
    beta_v,
    Cm_p,
    Cm_v,
    purkinje_first=True,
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
    """Simulate one continuous 1D Purkinje--ventricular bidomain strand.

    Parameters
    ----------
    purkinje_states : ndarray, shape (Np, 46)
        Initial Purkinje states in ``purk.STATE_NAMES`` order.
    ventricle_states : ndarray, shape (Nv, 93)
        Initial ventricular states in ``vent.STATE_NAMES`` order.
    cell_length_p, cell_length_v : float
        Purkinje and ventricular control-volume widths, respectively, in m.
    sigma_i_p, sigma_e_p, sigma_i_v, sigma_e_v : float
        Region-specific intracellular and extracellular conductivities, S/m.
    beta_p, beta_v : float
        Region-specific membrane surface-to-volume ratios.
    Cm_p, Cm_v : float
        Region-specific specific membrane capacitances, in the units expected
        by the existing bidomain voltage equation.
    purkinje_first : bool
        If True, arrange Purkinje cells before ventricular cells along x.
    stimulus_amp : float
        Positive inward stimulus current in the sign convention of the
        bidomain voltage equation. Applied to the first ``stimulus_cells``
        spatial cells (whichever tissue occupies that end of the strand).
    current_scale_p, current_scale_v : float
        Optional multipliers on each model's reported ionic current. Leave at
        1 initially; only change after independently establishing a justified
        unit conversion between the two cell models.

    Returns
    -------
    By default: ``times, voltage_history``.
    With ``return_diagnostics=True`` additionally returns Purkinje state
    history, ventricular state history and a diagnostics dictionary.

    Notes
    -----
    This is an explicit-Euler coupled solver, matching the stepping approach
    in the supplied tissue functions. It is a numerical implementation, not
    evidence that the two source models' ionic-current units are calibrated
    consistently. Validate each region alone and then the interface before
    interpreting propagation quantitatively.
    """
    p_states = np.asarray(purkinje_states, dtype=float).copy()
    v_states = np.asarray(ventricle_states, dtype=float).copy()
    n_p = p_states.shape[0] if p_states.ndim == 2 else 0
    n_v = v_states.shape[0] if v_states.ndim == 2 else 0

    #if p_states.shape != (n_p, len(purk.STATE_NAMES)) or n_p < 1:
        #raise ValueError(f"purkinje_states must have shape (Np, {len(purk.STATE_NAMES)}), Np >= 1.")
    #if v_states.shape != (n_v, len(vent.STATE_NAMES)) or n_v < 1:
        #raise ValueError(f"ventricle_states must have shape (Nv, {len(vent.STATE_NAMES)}), Nv >= 1.")
    if total_time <= 0 or dt <= 0:
        raise ValueError("total_time and dt must be positive.")
    n_steps_float = total_time / dt
    n_steps = int(round(n_steps_float))
    if not np.isclose(n_steps_float, n_steps):
        raise ValueError("total_time must be an integer multiple of dt.")
    if stimulus_period <= 0 or stimulus_duration <= 0:
        raise ValueError("stimulus_period and stimulus_duration must be positive.")
    if not 1 <= stimulus_cells <= n_p + n_v:
        raise ValueError("stimulus_cells must be between 1 and the total cell count.")
    if current_scale_p <= 0 or current_scale_v <= 0:
        raise ValueError("Current scale factors must be positive.")

    if purkinje_geometry_length_cm is None:
        # 1 m = 100 cm. This links single-cell geometry to the spatial width.
        purkinje_geometry_length_cm = cell_length_p * 100.0
    if ventricle_geometry_length_um is None:
        # 1 m = 1e6 micrometres. T-WORLD's cellLength parameter is in micrometres.
        ventricle_geometry_length_um = cell_length_v * 1e6

    cell_types, widths, x, p_idx, v_idx = make_combined_grid(
        n_p, n_v, cell_length_p, cell_length_v, purkinje_first
    )
    n_total = n_p + n_v

    sigma_i = _region_profile(cell_types, sigma_i_p, sigma_i_v)
    sigma_e = _region_profile(cell_types, sigma_e_p, sigma_e_v)
    beta = _region_profile(cell_types, beta_p, beta_v)
    Cm = _region_profile(cell_types, Cm_p, Cm_v)
    Ki = variable_conductivity_matrix(sigma_i, widths)
    Ke = variable_conductivity_matrix(sigma_e, widths)

    # The T-WORLD cell geometry is part of its ionic-state equations, so keep
    # its cellLength consistent with the ventricular spatial control volume.
    v_parameters = {} if ventricle_parameters is None else dict(ventricle_parameters)
    v_parameters.setdefault("cellLength", float(ventricle_geometry_length_um))
    v_parameters.setdefault("cellRadius", float(ventricle_geometry_radius_um))

    p_v_idx = purk.STATE_NAMES.index("v")
    v_v_idx = vent.STATE_NAMES.index("v")
    Vm = np.empty(n_total, dtype=float)
    Vm[p_idx] = p_states[:, p_v_idx]
    Vm[v_idx] = v_states[:, v_v_idx]

    times = np.arange(n_steps + 1, dtype=float) * dt
    voltage_history = np.empty((n_steps + 1, n_total), dtype=float)
    voltage_history[0] = Vm

    if return_diagnostics:
        p_history = np.empty((n_steps + 1, n_p, p_states.shape[1]), dtype=float)
        v_history = np.empty((n_steps + 1, n_v, v_states.shape[1]), dtype=float)
        p_history[0] = p_states
        v_history[0] = v_states
        ionic_history = np.empty((n_steps, n_total), dtype=float)
        stimulus_history = np.zeros((n_steps, n_total), dtype=float)
        phi_e_history = np.empty((n_steps, n_total), dtype=float)
        dVm_history = np.empty((n_steps, n_total), dtype=float)

    for step, t in enumerate(times[:-1]):
        if print_progress and (step == 0 or step % max(1, int(round(10.0 / dt))) == 0):
            print(f"Time: {t:.3f} ms")

        d_p = np.zeros_like(p_states)
        d_v = np.zeros_like(v_states)
        I_ion = np.zeros(n_total, dtype=float)

        # Evaluate each Purkinje cell. The model returns (dstate, I_ion, I_Na, I_Ca).
        for j in range(n_p):
            d_p[j], i_ion_p, _, _ = purk.Trovato_Purkinje_Model(
                t, p_states[j], Cm_p,
                amp=0.0,
                duration=purkinje_duration,
                L=purkinje_geometry_length_cm,
                radius=purkinje_radius_cm,
            )
            I_ion[p_idx[j]] = current_scale_p * i_ion_p

        # Evaluate each ventricular cell. evaluate() returns (derivatives, I_tot).
        for j in range(n_v):
            d_v[j], i_tot_v = vent.evaluate(t, v_states[j], v_parameters)
            I_ion[v_idx[j]] = current_scale_v * i_tot_v

        # Inward stimulus is positive in calculate_dVm's sign convention.
        I_stim = np.zeros(n_total, dtype=float)
        if t >= stimulus_start:
            phase = (t - stimulus_start) % stimulus_period
            if phase < stimulus_duration:
                I_stim[:stimulus_cells] = stimulus_amp
                
        phi_e = solve_extracellular_potential(Ki, Ke, Vm, widths)
        dVm = calculate_dVm(Ki, Vm, phi_e, beta, Cm, I_ion, I_stim)
        Vm_new = Vm + dt * dVm

        # Explicit-Euler update of all non-voltage state variables. Voltage is
        # overwritten with the common bidomain solution for each cell type.


        p_new = p_states + dt * d_p
        v_new = v_states + dt * d_v
        p_new[:, p_v_idx] = Vm_new[p_idx]
        v_new[:, v_v_idx] = Vm_new[v_idx]

        if not (np.all(np.isfinite(Vm_new)) and np.all(np.isfinite(p_new)) and np.all(np.isfinite(v_new))):
            raise FloatingPointError(
                f"Non-finite state encountered at t={t:.6g} ms. "
                "Try a smaller dt and inspect the single-cell model states/currents."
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
        "cell_types": cell_types,
        "cell_widths_m": widths,
        "x_centres_m": x,
        "purkinje_indices": p_idx,
        "ventricle_indices": v_idx,
        "I_ion": ionic_history,
        "I_stim": stimulus_history,
        "phi_e": phi_e_history,
        "dVm_dt": dVm_history,
        "sigma_i_profile": sigma_i,
        "sigma_e_profile": sigma_e,
        "beta_profile": beta,
        "Cm_profile": Cm,
        "ventricle_parameters_used": v_parameters,
        "purkinje_geometry_length_cm": purkinje_geometry_length_cm,
        "ventricle_geometry_length_um": ventricle_geometry_length_um,
    }
    return times, voltage_history, p_history, v_history, diagnostics
