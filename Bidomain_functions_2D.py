
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, bmat
from scipy.sparse.linalg import spsolve, splu

def cell_locations(no_cells_width, no_cells_length,
                   cell_length, cell_width):
    """
    Define the centre coordinates of each cell in a 2D rectangular grid.

    The x-direction represents tissue length.
    The y-direction represents tissue width.

    Returns
    -------
    positions : numpy.ndarray
        Shape (Ny*Nx, 2), containing [x, y] coordinates
        for each cell.

    Cell ordering:
        First index: y position (row)
        Second index: x position (column)
    """

    if no_cells_width <= 0 or no_cells_length <= 0:
        raise ValueError("Number of cells must be positive.")

    if cell_length <= 0 or cell_width <= 0:
        raise ValueError("Cell dimensions must be positive.")

    positions_x = (
        np.arange(no_cells_length) + 0.5
    ) * cell_length

    positions_y = (
        np.arange(no_cells_width) + 0.5
    ) * cell_width

    X, Y = np.meshgrid(
        positions_x,
        positions_y,
        indexing="xy"
    )

    positions = np.column_stack((
        X.ravel(),
        Y.ravel()
    ))

    return positions


def variable_conductivity_matrix_2D(
    cell_types,
    cell_widths_x,
    cell_widths_y,
    conductivities
):
    """
    Construct a conservative 2D anisotropic conductivity matrix
    using a cell-centred finite-volume method.

    Assumes fibres are aligned with the x-direction.

    Parameters
    ----------
    cell_types : ndarray, shape (Ny, Nx)
        Cell type at each grid location.

    cell_widths_x : ndarray, shape (Nx,)
        Cell dimensions in the x-direction (m).

    cell_widths_y : ndarray, shape (Ny,)
        Cell dimensions in the y-direction (m).

    conductivities : dict
        Conductivities for each cell type:
        {
            "Purkinje": (sigma_L, sigma_T),
            "Ventricle": (sigma_L, sigma_T)
        }

        Units: S/m.

    Returns
    -------
    K : scipy.sparse.csr_matrix
        Positive conductivity operator of shape (Ny*Nx, Ny*Nx).
    """

    cell_types = np.asarray(cell_types)
    hx = np.asarray(cell_widths_x, dtype=float)
    hy = np.asarray(cell_widths_y, dtype=float)

    if cell_types.ndim != 2:
        raise ValueError("cell_types must be a 2D array.")

    ny, nx = cell_types.shape

    if hx.shape != (nx,) or hy.shape != (ny,):
        raise ValueError("Cell width arrays do not match grid dimensions.")

    if (np.any(~np.isfinite(hx)) or np.any(hx <= 0)
            or np.any(~np.isfinite(hy)) or np.any(hy <= 0)):
        raise ValueError("Cell dimensions must be finite and positive.")

    # Assign conductivity values to each cell
    sigma_L = np.zeros((ny, nx))
    sigma_T = np.zeros((ny, nx))

    for cell_type in np.unique(cell_types):

        if cell_type not in conductivities:
            raise ValueError(f"No conductivity specified for {cell_type}.")

        sigma_l, sigma_t = conductivities[cell_type]

        if (not np.isfinite(sigma_l) or sigma_l <= 0
                or not np.isfinite(sigma_t) or sigma_t <= 0):
            raise ValueError("Conductivities must be finite and positive.")

        mask = cell_types == cell_type

        sigma_L[mask] = sigma_l
        sigma_T[mask] = sigma_t

    # Cell areas
    areas = np.outer(hy, hx)

    # Flattening convention: index = row * Nx + column
    def index(i, j):
        return i * nx + j

    rows = []
    cols = []
    values = []

    def add_face(p, q, conductance):

        area_p = areas.flat[p]
        area_q = areas.flat[q]

        rows.extend([p, p, q, q])
        cols.extend([p, q, q, p])

        values.extend([
            conductance / area_p,
            -conductance / area_p,
            conductance / area_q,
            -conductance / area_q
        ])

    # X-direction: longitudinal conductivity
    for i in range(ny):
        for j in range(nx - 1):

            p = index(i, j)
            q = index(i, j + 1)

            resistance_p = hx[j] / (2 * sigma_L[i, j])
            resistance_q = hx[j + 1] / (2 * sigma_L[i, j + 1])

            conductance = hy[i] / (resistance_p + resistance_q)

            add_face(p, q, conductance)

    # Y-direction: transverse conductivity
    for i in range(ny - 1):
        for j in range(nx):

            p = index(i, j)
            q = index(i + 1, j)

            resistance_p = hy[i] / (2 * sigma_T[i, j])
            resistance_q = hy[i + 1] / (2 * sigma_T[i + 1, j])

            conductance = hx[j] / (resistance_p + resistance_q)

            add_face(p, q, conductance)

    # Assemble sparse matrix
    n = nx * ny

    K = coo_matrix(
        (values, (rows, cols)),
        shape=(n, n)
    ).tocsr()

    return K


def cell_areas_2D(cell_widths_x, cell_widths_y):
    """
    Return flattened cell areas in the same row-major order as the grid.

    The left null vector of the cell-centred finite-volume conductivity
    operator is the vector of cell areas. These areas therefore provide
    the correct weighting for the extracellular-potential gauge constraint.
    """
    hx = np.asarray(cell_widths_x, dtype=float)
    hy = np.asarray(cell_widths_y, dtype=float)

    if hx.ndim != 1 or hy.ndim != 1:
        raise ValueError("Cell-width arrays must be one-dimensional.")
    if hx.size == 0 or hy.size == 0:
        raise ValueError("At least one cell is required in each direction.")
    if (np.any(~np.isfinite(hx)) or np.any(hx <= 0)
            or np.any(~np.isfinite(hy)) or np.any(hy <= 0)):
        raise ValueError("Cell widths must be finite and positive.")

    return np.outer(hy, hx).ravel()

def prepare_extracellular_solver_2D(
    Ki, Ke, cell_widths_x, cell_widths_y
):
    """
    Construct and factorise the extracellular potential
    matrix once for reuse throughout the simulation.
    """

    areas = cell_areas_2D(
        cell_widths_x, cell_widths_y
    )

    n = areas.size

    A = (Ki + Ke).tocsc()

    ones = csr_matrix(np.ones((n, 1)))

    area_row = csr_matrix(
        areas.reshape(1, -1)
    )

    A_aug = bmat(
        [[A, ones],
         [area_row, None]],
        format="csc"
    )

    solver = splu(A_aug)

    return solver

def solve_extracellular_potential_2D_fast(
    solver, Ki, Vm
):

    Vm = np.asarray(Vm, dtype=float).ravel()

    b = -(Ki @ Vm)

    b_aug = np.concatenate((b, [0.0]))

    solution = solver.solve(b_aug)

    return solution[:-1]

def solve_extracellular_potential_2D(
    Ki, Ke, Vm, cell_widths_x, cell_widths_y
):
    """
    Solve for extracellular potential in a 2D bidomain model.

    The extracellular potential is defined up to an arbitrary constant.
    A cell-area-weighted zero-mean gauge is imposed, analogous to the
    volume-weighted gauge used in the 1D implementation.

    Parameters
    ----------
    Ki, Ke : scipy sparse matrices, shape (N, N)
        Intracellular and extracellular conductivity operators.
    Vm : ndarray, shape (N,) or (Ny, Nx)
        Scalar transmembrane potential at each cell (V).
    cell_widths_x : ndarray, shape (Nx,)
        Cell widths in the x-direction (m).
    cell_widths_y : ndarray, shape (Ny,)
        Cell widths in the y-direction (m).

    Returns
    -------
    phi_e : ndarray, shape (N,)
        Extracellular potential at each cell (V), flattened row-major.
    """
    Vm = np.asarray(Vm, dtype=float).ravel()
    areas = cell_areas_2D(cell_widths_x, cell_widths_y)
    n = Vm.size

    if areas.size != n:
        raise ValueError("Cell areas and Vm do not contain the same number of cells.")
    if Ki.shape != (n, n) or Ke.shape != (n, n):
        raise ValueError("Ki and Ke must be square matrices matching Vm.")
    if not np.all(np.isfinite(Vm)):
        raise ValueError("Vm must contain only finite values.")

    A = (Ki + Ke).tocsr()
    b = np.asarray(-(Ki @ Vm)).ravel()

    # Enforce sum(area_i * phi_e_i) = 0 while resolving the constant nullspace.
    ones = csr_matrix(np.ones((n, 1), dtype=float))
    area_row = csr_matrix(areas.reshape(1, -1))
    A_aug = bmat([[A, ones], [area_row, None]], format="csr")
    b_aug = np.concatenate((b, [0.0]))

    solution = spsolve(A_aug, b_aug)
    phi_e = np.asarray(solution[:n], dtype=float)

    if not np.all(np.isfinite(phi_e)):
        raise FloatingPointError(
            "Extracellular potential solve returned non-finite values."
        )

    return phi_e

def calculate_dVm(Ki, Vm, phi_e, beta, Cm, I_ion, I_stim):
    """
    Calculate transmembrane-voltage derivatives using the same convention
    as Bidomain_functions_1D.py and coupling_1D.py.

    The convention is:
        dVm/dt = -1e-3 * Ki @ (Vm + phi_e) / (beta * Cm)
                 - I_ion + I_stim

    Positive I_stim is inward/depolarising, matching the 1D coupling code.
    Ionic currents and stimulus currents remain scalar values per cell.

    Parameters
    ----------
    Ki : scipy.sparse matrix, shape (N, N)
        Intracellular conductivity operator.
    Vm, phi_e : array_like, shape (N,)
        Transmembrane and extracellular potentials.
    beta, Cm : scalar or array_like, shape (N,)
        Cell-wise membrane parameters.
    I_ion, I_stim : scalar or array_like, shape (N,)
        Scalar ionic and stimulus current values at each cell.

    Returns
    -------
    dVm_dt : ndarray, shape (N,)
        Transmembrane-voltage derivative, using the same units/convention
        as the existing 1D implementation.
    """
    Vm = np.asarray(Vm, dtype=float).ravel()
    phi_e = np.asarray(phi_e, dtype=float).ravel()
    n = Vm.size

    if phi_e.size != n or Ki.shape != (n, n):
        raise ValueError("Potential and conductivity dimensions do not match.")

    def cell_profile(value, name):
        arr = np.asarray(value, dtype=float)
        try:
            result = np.broadcast_to(arr, (n,))
        except ValueError as exc:
            raise ValueError(
                f"{name} must be a scalar or contain one value per cell."
            ) from exc
        #if not np.all(np.isfinite(result)):
        #   raise ValueError(f"{name} must contain only finite values.")
        return result

    beta = cell_profile(beta, "beta")
    Cm = cell_profile(Cm, "Cm")
    I_ion = cell_profile(I_ion, "I_ion")
    I_stim = cell_profile(I_stim, "I_stim")

    if np.any(beta <= 0) or np.any(Cm <= 0):
        raise ValueError("beta and Cm must be positive.")

    phi_i = Vm + phi_e

    return (
        -1e-3 * (Ki @ phi_i) / (beta * Cm)
        - I_ion
        + I_stim
    )

