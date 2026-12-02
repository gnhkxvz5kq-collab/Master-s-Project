import numpy as np
from scipy.sparse import diags, coo_matrix, bmat, csr_matrix
from scipy.sparse.linalg import spsolve

'''
For now assume that it is a rectangular grid - define the number of cells wide and the number of cells long
Also want to create this to also work within the coupled system 
- this will affect how we define the conductivity matrix and set up for that solution
'''
def cell_locations(no_cells_width, no_cells_length, cell_length, cell_width):
    '''
    Define the x direction as the length and the y direction as the width
    Each cell will have a set of coordinates to locate its centre:
    - first index is the x coordinate, length
    - second index is the y coordinate, width
    
    Assume rectangular shape geometry for now
    '''
    length = no_cells_length * cell_length
    width = no_cells_width * cell_width 
    total_cells = length * width 

    positions_x = (np.arange(no_cells_length + 0.5)) * cell_length
    positions_y = (np.arange(no_cells_width + 0.5)) * cell_width 

    final_positions = []

    for x_position in positions_x:
        for y_position in positions_y:
            final_positions.append([x_position, y_position])

    if total_cells != len(final_positions):
        raise ValueError(
            f"total number of cells is "
            f"{total_cells}"
            "but got a final array for positions with shape "
            f"{final_positions.shape}"
                         )
    return np.asarray(final_positions)


import numpy as np
from scipy.sparse import coo_matrix


def variable_conductivity_matrix_2D(
    cell_types,
    cell_widths_x,
    cell_widths_y,
    conductivities
):
    """
    Build a conservative cell-centred 2D anisotropic
    conductivity operator using a finite-volume method.

    Assumes longitudinal fibres are aligned with the x-axis
    and transverse fibres with the y-axis.

    Parameters
    ----------
    cell_types : array_like, shape (Ny, Nx)
        Cell type at each grid location.

    cell_widths_x : array_like, shape (Nx,)
        Width of each control volume in the x-direction (m).

    cell_widths_y : array_like, shape (Ny,)
        Width of each control volume in the y-direction (m).

    conductivities : dict
        Conductivity values for each cell type.

        Format:
        {
            "Purkinje": (sigma_L, sigma_T),
            "Ventricle": (sigma_L, sigma_T)
        }

        Conductivities are in S/m.

    Returns
    -------
    K : scipy.sparse.csr_matrix
        Positive, conservative conductivity operator
        of shape (Ny*Nx, Ny*Nx).
    """

    cell_types = np.asarray(cell_types)
    hx = np.asarray(cell_widths_x, dtype=float)
    hy = np.asarray(cell_widths_y, dtype=float)

    # --------------------------------------------------
    # 1. Validate input dimensions
    # --------------------------------------------------

    if cell_types.ndim != 2:
        raise ValueError("cell_types must be a 2D array.")

    ny, nx = cell_types.shape

    if hx.ndim != 1 or hx.size != nx:
        raise ValueError(
            "cell_widths_x must have length Nx."
        )

    if hy.ndim != 1 or hy.size != ny:
        raise ValueError(
            "cell_widths_y must have length Ny."
        )

    if (
        np.any(~np.isfinite(hx)) or np.any(hx <= 0)
        or np.any(~np.isfinite(hy)) or np.any(hy <= 0)
    ):
        raise ValueError(
            "Cell widths must be finite and positive."
        )

    # --------------------------------------------------
    # 2. Assign longitudinal and transverse conductivities
    #    to each cell according to its cell type
    # --------------------------------------------------

    sigma_L = np.zeros((ny, nx), dtype=float)
    sigma_T = np.zeros((ny, nx), dtype=float)

    for cell_type in np.unique(cell_types):

        if cell_type not in conductivities:
            raise ValueError(
                f"No conductivity specified for {cell_type}."
            )

        sigma_l, sigma_t = conductivities[cell_type]

        if (
            not np.isfinite(sigma_l) or sigma_l <= 0
            or not np.isfinite(sigma_t) or sigma_t <= 0
        ):
            raise ValueError(
                f"Conductivities for {cell_type} "
                "must be finite and positive."
            )

        mask = cell_types == cell_type

        sigma_L[mask] = sigma_l
        sigma_T[mask] = sigma_t

    # --------------------------------------------------
    # 3. Calculate cell areas and flatten indices
    # --------------------------------------------------

    areas = np.outer(hy, hx)

    def index(i, j):
        return i * nx + j

    # Lists for sparse matrix assembly
    rows = []
    cols = []
    values = []

    def add_face(p, q, conductance):
        """
        Add the contribution from a shared cell face.

        Each row is divided by its own cell area.
        """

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

    # --------------------------------------------------
    # 4. Calculate conductances across vertical faces
    #    (longitudinal conductivity)
    # --------------------------------------------------

    for i in range(ny):

        for j in range(nx - 1):

            p = index(i, j)
            q = index(i, j + 1)

            resistance_left = (
                hx[j] / (2.0 * sigma_L[i, j])
            )

            resistance_right = (
                hx[j + 1] / (2.0 * sigma_L[i, j + 1])
            )

            face_conductance = hy[i] / (
                resistance_left + resistance_right
            )

            add_face(p, q, face_conductance)

    # --------------------------------------------------
    # 5. Calculate conductances across horizontal faces
    #    (transverse conductivity)
    # --------------------------------------------------

    for i in range(ny - 1):

        for j in range(nx):

            p = index(i, j)
            q = index(i + 1, j)

            resistance_bottom = (
                hy[i] / (2.0 * sigma_T[i, j])
            )

            resistance_top = (
                hy[i + 1] / (2.0 * sigma_T[i + 1, j])
            )

            face_conductance = hx[j] / (
                resistance_bottom + resistance_top
            )

            add_face(p, q, face_conductance)

    # --------------------------------------------------
    # 6. Assemble sparse conductivity matrix
    # --------------------------------------------------

    n = nx * ny

    K = coo_matrix(
        (values, (rows, cols)),
        shape=(n, n),
        dtype=float
    ).tocsr()

    return K

def solve_extracellular_potential_2D(Ki, Ke, Vm, cell_widths, cell_lengths):
    '''
    Solve for the extracellular potential in 2D using the bidomain equations.
    Parameters:
    -----------
    Ki: scipy.sparse.csr_matrix, intracellular conductivity matrix
    Ke: scipy.sparse.csr_matrix, extracellular conductivity matrix
    Vm: numpy.ndarray, transmembrane potential (V)
    cell_widths: array_like, widths of cells (m)
    cell_lengths: array_like, lengths of cells (m)

    Returns:
    --------
    phi_e: numpy.ndarray, extracellular potential (V)
    '''
    
    # Construct the system matrix and right-hand side
    A = Ki + Ke
    b = -(Ki @ Vm)

    # Solve the linear system for phi_e
    phi_e = spsolve(A, b)

    return phi_e

def calculate_dVm(Ki, Vm, phi_e, beta, Cm, I_ion, I_stim):
    """
    Calculate the rate of change of the transmembrane potential (dVm/dt)
    using the bidomain equations in 2D.

    Parameters:
    -----------
    Ki: scipy.sparse.csr_matrix, intracellular conductivity matrix
    Vm: numpy.ndarray, transmembrane potential (V)
    phi_e: numpy.ndarray, extracellular potential (V)
    beta: float, surface-to-volume ratio (1/m)
    Cm: float, membrane capacitance (F/m^2)
    I_ion: numpy.ndarray, ionic current density (A/m^2), vector quantity
    I_stim: numpy.ndarray, stimulus current density (A/m^2), vector quantity

    Returns:
    --------
    dVm_dt: numpy.ndarray, rate of change of transmembrane potential (V/s)
    """
    
    # Calculate the total current density
    I_total = I_ion + I_stim

    # Calculate the rate of change of Vm
    dVm_dt = (1 / Cm) * (-beta * I_total - Ki @ phi_e)

    return dVm_dt
