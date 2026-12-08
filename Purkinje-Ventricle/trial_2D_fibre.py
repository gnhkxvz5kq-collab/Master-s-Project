'''
This script will be used to run the 2D fibre model using the bidomain equatioms
Will initialise the state variables for the Pukinje and Ventricles 

Output:
------
Plots: 3 plots of APs, Ionic currents and heatmaps at specified time intervals
Conduction velocity: conduction velocity for both cell types in transverse and longitudinal directions

'''
import coupling_2D_fn as coupling

# Purkinje conductivities
sigma_i_p_L = 6 * 0.2
sigma_i_p_T = sigma_i_p_L / 10

sigma_e_p_L =  0.6 
sigma_e_p_T = sigma_e_p_L / 2.5

# Ventricular conductivities
sigma_i_v_L = 6 * 0.2
sigma_i_v_T = sigma_i_v_L / 10

sigma_e_v_L = 0.6 
sigma_e_v_T = sigma_e_v_L / 2.5

# Pass to the 2D coupling function
sigma_i = [
    [sigma_i_p_L, sigma_i_p_T],
    [sigma_i_v_L, sigma_i_v_T]
]

sigma_e = [
    [sigma_e_p_L, sigma_e_p_T],
    [sigma_e_v_L, sigma_e_v_T]
]
times, voltage_history,diagnostics = coupling.run_and_plot_2D(
    total_time = 100, 
    dt = 0.0005, 
    no_cells_width = [6,6],
    no_cells_length = [30,30],
    cell_length= [0.000164, 0.00002],
    cell_width = [0.0000174 * 2, 0.000002],#0.000174 is the radius of the Purkinje cell 
    sigma_i = sigma_i,
    sigma_e = sigma_e,
    beta = [115500, 215122],
    Cm = [0.01, 0.02],
    stimulus_amp = 45.0,
    stimulus_duration = 2.2,
    stimulus_period = 600,
    stimulus_locations = [[2, 1], [2,2],[2,3],[2,4],[2,0],[1,0],[1,1],[1,2],[1,3],[1,4],[0,0],[0,1],[0,2],[0,3],[0,4]],
    return_diagnostics = True,
)
'''
no_cells_length is actually the x coordinate length 
no_cells_width is the y coordinate length 

stimulus location is done by column, row -> travelling along the row is longitudinal and travelling along the column is transverse


x direction is the longitudinal direction for faster conduction velocity
y direction is the transverse direction for slower conduction velocity
'''
import matplotlib.pyplot as plt

for row in range(5):
    plt.plot(times, voltage_history[:, row, 0], label=f"Cell {row}")

plt.xlabel("Time (ms)")
plt.ylabel("Membrane potential (mV)")
plt.legend()
plt.show()