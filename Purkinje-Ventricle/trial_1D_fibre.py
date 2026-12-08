import numpy as np
import matplotlib.pyplot as plt
import sys 
from pathlib import Path 
sys.path.append(str(Path(__file__).resolve().parent.parent))
from Trovato import Purkinje_functions_tissues as purk
from TWorld import Ventricle_func_tissues as vent

from coupling_1D import (
    purkinje_ventricle_bidomain_1D
)

import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))

from Trovato import Purkinje_functions_tissues as purk
from TWorld import Ventricle_func_tissues as vent

from coupling_1D import (
    purkinje_ventricle_bidomain_1D
)


def run_plot_1D(
        total_time,
        dt,
        N_p,
        N_v,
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
        stimulus_amp=40.0,
        stimulus_duration=2.2,
        stimulus_period=600,
        stimulus_cells=6,
        return_diagnostics=False
        ):

    # --------------------------------------------------
    # 1. Initialise the two tissue types
    # --------------------------------------------------

    purkinje_states = np.tile(
        purk.initial_state(),
        (N_p, 1)
    )

    ventricle_states = np.tile(
        vent.initial_state(),
        (N_v, 1)
    )

    N_total = N_p + N_v

    # --------------------------------------------------
    # 2. Run the coupled bidomain model
    # --------------------------------------------------

    times, voltage_history = purkinje_ventricle_bidomain_1D(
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

            purkinje_first=purkinje_first,
            stimulus_amp=stimulus_amp,
            stimulus_duration=stimulus_duration,
            stimulus_period=stimulus_period,
            stimulus_cells=stimulus_cells,
            return_diagnostics=return_diagnostics,
    )[:2]

    # --------------------------------------------------
    # 3. Construct the combined spatial coordinate array
    # --------------------------------------------------

    if purkinje_first:

        # Purkinje cells followed by ventricular cells
        cell_widths = np.concatenate((
            np.full(N_p, cell_length_p),
            np.full(N_v, cell_length_v)
        ))

        p_indices = np.arange(N_p)
        v_indices = np.arange(N_p, N_total)

    else:

        # Ventricular cells followed by Purkinje cells
        cell_widths = np.concatenate((
            np.full(N_v, cell_length_v),
            np.full(N_p, cell_length_p)
        ))

        v_indices = np.arange(N_v)
        p_indices = np.arange(N_v, N_total)

    # Calculate cell-centre positions from the cell widths
    cell_edges = np.concatenate((
        [0.0],
        np.cumsum(cell_widths)
    ))

    positions = 0.5 * (
        cell_edges[:-1] + cell_edges[1:]
    )

    positions_mm = positions * 1e3

    # --------------------------------------------------
    # 4. Plot voltage traces at selected cells
    # --------------------------------------------------
    #select all cells for now
    selected_cells = np.arange(0,len(positions_mm), 10)

    plt.figure(figsize=(10, 6))

    for i in selected_cells:

        if i in p_indices:
            cell_type = "Purkinje"
        else:
            cell_type = "Ventricle"

        plt.plot(
            times,
            voltage_history[:, i],
            label=f"{cell_type} cell {i}"
        )

    plt.xlabel("Time (ms)")
    plt.ylabel("Membrane potential (mV)")
    plt.title("Coupled Purkinje–ventricular fibre: voltage traces")
    plt.tight_layout()
    plt.show()

    # --------------------------------------------------
    # 5. Plot space-time voltage propagation
    # --------------------------------------------------

    plt.figure(figsize=(10, 6))

    plt.pcolormesh(
        positions_mm,
        times,
        voltage_history,
        shading="auto"
    )

    # Mark the interface between the two tissue types
    if purkinje_first:
        interface_position = N_p * cell_length_p * 1e3
    else:
        interface_position = N_v * cell_length_v * 1e3

    plt.axvline(
        interface_position,
        color="white",
        linestyle="--",
        linewidth=1.5,
        label="Purkinje–ventricular interface"
    )

    plt.colorbar(label="Membrane potential (mV)")
    plt.xlabel("Position along fibre (mm)")
    plt.ylabel("Time (ms)")
    plt.title("Action potential propagation through coupled tissue")
    plt.tight_layout()
    plt.show()

    # --------------------------------------------------
    # 6. Calculate activation times
    # --------------------------------------------------

    activation_times = np.full(N_total, np.nan)

    threshold = -30.0

    for i in range(N_total):

        V = voltage_history[:, i]

        crossings = np.where(
            (V[:-1] < threshold) &
            (V[1:] >= threshold)
        )[0]

        if len(crossings) > 0:

            # Use the first upward threshold crossing
            j = crossings[0]

            # Linear interpolation between time points
            t1 = times[j]
            t2 = times[j + 1]

            V1 = V[j]
            V2 = V[j + 1]

            activation_times[i] = (
                t1
                + (threshold - V1)
                * (t2 - t1)
                / (V2 - V1)
            )

    activated = np.isfinite(activation_times)

    # --------------------------------------------------
    # 7. Plot activation time against position
    # --------------------------------------------------

    plt.figure(figsize=(9, 5))

    plt.scatter(
        positions_mm[activated],
        activation_times[activated]
    )

    plt.axvline(
        interface_position,
        color="grey",
        linestyle="--",
        label="Tissue interface"
    )

    plt.xlabel("Position along fibre (mm)")
    plt.ylabel("Activation time (ms)")
    plt.title(
        f"Activation times (threshold = {threshold} mV)"
    )

    plt.legend()
    plt.grid()
    plt.tight_layout()
    plt.show()

    # --------------------------------------------------
    # 8. Identify stimulated cells
    # --------------------------------------------------

    # The coupled model applies the stimulus to the first
    # stimulus_cells cells in the combined fibre.
    stimulated_indices = np.arange(stimulus_cells)

    # --------------------------------------------------
    # 9. Function to estimate conduction velocity
    # --------------------------------------------------

    def estimate_velocity(region_indices, region_name):

        # Select activated cells belonging to this tissue
        fit_mask = np.zeros(N_total, dtype=bool)

        fit_mask[region_indices] = True

        # Exclude stimulated cells from the fit
        fit_mask[stimulated_indices] = False

        # Only include cells that have activated
        fit_mask &= activated

        if np.sum(fit_mask) < 2:

            print(
                f"Insufficient activated {region_name} cells "
                f"to estimate conduction velocity."
            )

            return None

        x_fit = positions_mm[fit_mask]
        t_fit = activation_times[fit_mask]

        # Sort positions before plotting the fitted line
        sort_indices = np.argsort(x_fit)

        x_fit = x_fit[sort_indices]
        t_fit = t_fit[sort_indices]

        slope, intercept = np.polyfit(
            x_fit,
            t_fit,
            1
        )

        if slope <= 0:

            print(
                f"{region_name}: activation-time fit "
                f"has a non-positive slope."
            )

            return None

        # Since 1 mm/ms = 1 m/s
        conduction_velocity = 1.0 / slope

        print(
            f"{region_name} conduction velocity: "
            f"{conduction_velocity:.3f} m/s"
        )

        # Plot the fitted activation times
        plt.figure(figsize=(9, 5))

        plt.scatter(
            x_fit,
            t_fit,
            label="Measured activation times"
        )

        plt.plot(
            x_fit,
            slope * x_fit + intercept,
            label="Linear fit"
        )

        plt.xlabel("Position along fibre (mm)")
        plt.ylabel("Activation time (ms)")
        plt.title(
            f"{region_name} conduction velocity"
        )

        plt.legend()
        plt.grid()
        plt.tight_layout()
        plt.show()

        return conduction_velocity

    # --------------------------------------------------
    # 10. Estimate velocities separately in each tissue
    # --------------------------------------------------

    cv_p = estimate_velocity(
        p_indices,
        "Purkinje"
    )

    cv_v = estimate_velocity(
        v_indices,
        "Ventricular"
    )

    return times, voltage_history

times, voltage_history = run_plot_1D(
    total_time = 10, 
    dt = 0.0005, 
    N_p = 40,
    N_v = 0,
    cell_length_p = 0.0000164  ,
    cell_length_v = 0.00002,
    sigma_i_p = 6 * 0.2 ,
    sigma_e_p= 6 * 0.6 , 
    sigma_i_v = 0.2, 
    sigma_e_v = 0.6, 
    beta_p= 115500, 
    beta_v = 215122, 
    Cm_p = 0.01, 
    Cm_v = 0.02, 
)