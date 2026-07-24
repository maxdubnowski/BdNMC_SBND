import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import LogNorm
from scipy.interpolate import griddata

eps_values =[]
dmV_values = []
dmX_values =[]
alpha_D = []
numEvts =[]
y_values = []

# Reading data from the file
with open('/nfs/disk1/users/mdubnowski/SBND_BdNMC/BdNMC_Mphys/Events/Exclusion14/summary.dat', 'r') as file: 
    lines = file.readlines()
    j=0
    for i in range(len(lines)):
        if 'Total' in lines[i]:
            # Split the line by whitespace to extract the values
            values = lines[i].split()
            
            # Ensure that there are enough columns
            if len(values) >= 9:
                if float(values[4]) != 1e-06: 
                    if float(values[2]) >= 9e-03:
                        eps_values.append(float(values[4]))  # 1st column
                        dmV_values.append(float(values[1]))  # 3rd column
                        dmX_values.append(float(values[2]))
                        alpha_D.append(float(values[5]))
                        numEvts.append(float(values[3]))
                        y_values.append(float(values[4])* float(values[4]) * float(values[5]) * (float(values[2]) / float(values[1]))**4 )
                        #y_values.append(eps_values[j] )#  * eps_values[j] * alpha_D[j]* (dmX_values[j] / dmV_values[j])**4) 
                        #print(eps_values[j], eps_values[j]**2, y_values[j] , dmV_values[j], dmX_values[j], alpha_D[j], numEvts[j] )
                        j+=1




z_values = numEvts
x_values = dmX_values

for j in range(len(x_values)):
    print(x_values[j], y_values[j], z_values[j])




##############################    
# up to here looks promising!
##############################






# Convert lists to numpy arrays
x_values = np.array(x_values)
y_values = np.array(y_values)
z_values = np.array(z_values)


# Mask extremely small z values
z_values = np.ma.masked_less(z_values, 1e-18)
if np.all(z_values.mask):
    raise ValueError("All z-values are masked. Adjust your threshold.")

# Create regular grid for interpolation
x_lin = np.linspace(np.min(x_values), np.max(x_values), 200)
y_lin = np.linspace(np.min(y_values), np.max(y_values), 200)
x_grid, y_grid = np.meshgrid(x_lin, y_lin)

# Interpolate z values on the grid
z_grid = griddata((x_values, y_values), z_values, (x_grid, y_grid), method='linear')

# Check if interpolation returned NaNs only
if np.all(np.isnan(z_grid)):
    raise ValueError("Interpolation failed; all z values are NaN.")

# Mask out invalid or zero/negative values (for LogNorm)
z_grid = np.ma.masked_where((z_grid <= 0) | np.isnan(z_grid), z_grid)

# Get valid vmin/vmax for LogNorm scaling
valid_z = z_grid.compressed()
vmin = np.min(valid_z) if valid_z.size > 0 else 1e-18
vmax = np.max(valid_z) if valid_z.size > 0 else 1e18

# Plot contour
plt.figure(figsize=(8, 6))
contour = plt.contourf(x_grid, y_grid, z_grid, 30, cmap=cm.viridis, norm=LogNorm(vmin=vmin, vmax=vmax))

# Optional contour lines
plt.contour(x_grid, y_grid, z_grid, levels=[1, 10, 1000], colors=['blue', 'red', 'purple'], linewidths=2)

# x_flat = x_grid.flatten()
# y_flat = y_grid.flatten()
# z_flat = z_grid.flatten()

# tolerance = 7e-12

# # Loop through and print only the values where y ≈ 1e-12
# for x, y, z in zip(x_flat, y_flat, z_flat):
#     if abs(y - 1e-12) < tolerance:
#         print(f"x = {x}, y = {y}, z = {z}")

#for x, y, z in zip(x_flat, y_flat, z_flat):
 #   print(x, y, z)


# Color bar
plt.colorbar(contour, label='Signal Events')

# Labels and scaling
plt.title('Contour of Signal Events in Y vs mX')
plt.xlabel('Dark Matter Mass X [GeV]')
plt.ylabel('Y = ε² α_D (mX/mV)^4')
plt.xscale('log')
plt.yscale('log')

# Save or show
plt.tight_layout()
plt.savefig("contour_plot.png")
plt.show()









# # Mask the values of z that are very small (below threshold)
# z_values_masked = np.ma.masked_where(z_values < 1e-18, z_values)

# # Check if there are any valid values left after masking
# if np.all(z_values_masked.mask):  # If all values are masked
#     raise ValueError("No valid data points left after masking. Check your z_values thresholds.")

# # Create a grid for x and y values (for contour plotting)
# x_grid, y_grid = np.meshgrid(np.linspace(min(x_values), max(x_values), 100),
#                              np.linspace(min(y_values), max(y_values), 100))

# # Interpolate z values on the grid (using linear interpolation)
# z_grid = griddata((x_values, y_values), z_values_masked, (x_grid, y_grid), method='linear')

# # Check if the interpolation has returned any valid data
# if np.all(np.isnan(z_grid)):
#     raise ValueError("Interpolated grid contains only NaN values. Check your input data or interpolation method.")

# # Mask out invalid or zero values in the z_grid
# z_grid = np.ma.masked_less_equal(z_grid, 0)

# # Check if z_grid is empty or has only invalid values
# if np.all(z_grid.mask):
#     raise ValueError("All values in z_grid are masked. The data may not be suitable for contour plotting.")

# # Determine the valid vmin and vmax for the LogNorm scaling
# valid_z = z_grid[np.isfinite(z_grid)]
# if valid_z.size > 0:  # Ensure there are valid data points
#     vmin = np.min(valid_z)
#     vmax = np.max(valid_z)
# else:
#     vmin, vmax = 1e-18, 1e18  # Default min and max if no valid data

# # Step 6: Plot the contour with LogNorm scaling
# contour = plt.contourf(x_grid, y_grid, z_grid, 20, cmap=cm.viridis, norm=LogNorm(vmin=vmin, vmax=vmax))

# # Add contour line for "10 events"
# plt.contour(x_grid, y_grid, z_grid, levels=[10], colors='red', linewidths=2)
# plt.contour(x_grid, y_grid, z_grid, levels=[1000], colors='purple', linewidths=2)
# plt.contour(x_grid, y_grid, z_grid, levels=[1], colors='blue', linewidths=2)
# # Add color bar
# plt.colorbar(contour, label='Number of signal events')

# # Title and labels
# plt.title('Contour of signal events in Y-mX')
# plt.xlabel('Dark Matter X Mass [GeV]')
# plt.ylabel('Y = epsilon^2 alpha_D (mX/mV)^4')

# # Set log scale for axes
# plt.yscale('log')
# plt.xscale('log')

# # Save the plot as a PNG file
# plt.savefig('Contourhistogram.png')

