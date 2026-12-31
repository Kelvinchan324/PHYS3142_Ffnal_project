# Title: 3 Body Problem initial conditions for Figure 8 orbit (PHYS3142 final project Q2b)
# Description: This code calculates the initial conditions for a stable figure 8 orbit of the 3 body problem using RK45 method.
# This code is failed because the range and step size of the search is too small and the initial guess is not close enough to the stable figure 8 orbit.
# Author:  Kelvin Chan (ckchancd) SID: 20588400

import numpy as np
from scipy.integrate import solve_ivp

# Search parameters_____________________________________________________________________________________
# Search range for initial positions and velocities
x_range = np.linspace(-1.1, 1.1, 100)
v_range = np.linspace(-1.1, 1.1, 100)
#rtol and atol are the relative and absolute tolerances of the solver.
rtol_value = 1e-6
atol_value = 1e-8
#______________________________________________________________________________________________________
# Give initial guess for the positions of the suns
x1,y1,y3 = -1,0,2
x2 = x1
y2 = -y1
x3 = 2*x1
# Give initial guess for the velocities of the suns
vx1,vy1 = 2,-1
vx2,vy2 = -vx1,vy1
vx3,vy3 = 0,0

# Function defining the equations of motion for the three suns
def figure_eight(t, y):
    # Constants
    G = 1.0  # Gravitational constant
    m = 1.0  # Mass of the suns


    # Positions and velocities of the suns
    x1, y1, x2, y2, x3, y3, vx1, vy1, vx2, vy2, vx3, vy3 = y
 
    # # Stable Configuration 3 (Suns are moving in a shaple of number 8)
    # x1 = -0.540508541325324
    # y1 = 0.345263314425768
    # x2 = -0.540508541325324
    # y2 = -0.345263314425768
    # x3 = 1.081017082650648
    # y3 = 0.0
    # vx1 = 1.097122382351121
    # vy1 = -0.233604763600612
    # vx2 = -1.097122382351121
    # vy2 = -0.233604763600612
    # vx3 = 0.0
    # vy3 = 0.467209527201224
    

    # Calculate the distances between the suns
    r12 = np.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)
    r13 = np.sqrt((x3 - x1) ** 2 + (y3 - y1) ** 2)
    r23 = np.sqrt((x3 - x2) ** 2 + (y3 - y2) ** 2)

    # Calculate the accelerations
    ax1 = G * m * (x2 - x1) / r12 ** 3 + G * m * (x3 - x1) / r13 ** 3
    ay1 = G * m * (y2 - y1) / r12 ** 3 + G * m * (y3 - y1) / r13 ** 3

    ax2 = G * m * (x1 - x2) / r12 ** 3 + G * m * (x3 - x2) / r23 ** 3
    ay2 = G * m * (y1 - y2) / r12 ** 3 + G * m * (y3 - y2) / r23 ** 3

    ax3 = G * m * (x1 - x3) / r13 ** 3 + G * m * (x2 - x3) / r23 ** 3
    ay3 = G * m * (y1 - y3) / r13 ** 3 + G * m * (y2 - y3) / r23 ** 3

    # Return the derivatives of the positions and velocities
    return [vx1, vy1, vx2, vy2, vx3, vy3, ax1, ay1, ax2, ay2, ax3, ay3]

# Function to find the stable figure 8 orbit
def find_figure_eight():
    # Define the number of steps for integration
    num_steps = 100

    # Iterate over the search range
    for x1 in x_range:
        print("x1 = ", x1)
        for v1 in v_range:
            print("x1 = ", x1, "v1 = ", v1)
            for v2 in v_range:
                # Set initial positions and velocities
                y0 = [x1, y1, x2, y2, x3, y3, v1, vy1, v2, vy2, vx3, vy3]

                # Solve the initial value problem
                # Arguments: function, time span, initial conditions, method, tolerances
                sol = solve_ivp(figure_eight, (0, 10), y0, method='RK45', rtol= rtol_value, atol= atol_value,t_eval= np.linspace(0, 10, num_steps))
                # Add message to print the status of the solver
                print(sol.message)
                

                # Check if the orbit is stable
                if np.max(np.abs(sol.y)) < 10.0:
                    return sol.y
    # Return None if no stable orbit is found
    print("No stable orbit found.")
    return None

# Find the stable figure 8 orbit
result = find_figure_eight()

# Print the positions and velocities of the suns
if result is not None:
    print("x1, y1, x2, y2, x3, y3, vx1, vy1, vx2, vy2, vx3, vy3")
    print(result)
else:
    print("Stable figure 8 orbit not found.")