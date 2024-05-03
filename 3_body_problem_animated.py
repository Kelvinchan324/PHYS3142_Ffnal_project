# This code aims to solve the three-body problem using the fourth-order Runge-Kutta method.

import numpy as np
import matplotlib.pyplot as plt
import math

# Define the constants
G = 6.67430e-11  # m^3 kg^(-1) s^(-2)
M_sun = 1.989e30  # kg

R = 1*10^13  # distane of suns (m)
v_R = math.sqrt(5/4*(G*M_sun/R)) # velocity of suns (m/s)

# First orbits initial conditions--------------------------------#
# Define the initial conditions
# x positions of the Suns
x1 = R # x position of the first Sun (m)
x2 = -R # x position of the second Sun (m)
x3 = 0.0 # x position of the third Sun (m)
# y positions of the Suns
y1 = y2 = y3 = 0.0 # y positions of the Suns (m)

# y velocities of the Suns
v_x1 = v_x2 = v_x3 = 0.0 # x velocities of the Suns (m/s)
# y velocities of the Suns
v_y1 = v_R # x velocity of the first Sun (m/s)
v_y2 = -v_R # x velocity of the second Sun (m/s)
v_y3 = 0.0 # x velocity of the third Sun (m/s)

# Second orbits initial conditions--------------------------------#
# Third orbits initial conditions--------------------------------#
# Fourth orbits initial conditions--------------------------------#

# Time parameters
t_start = 0.0
t_end = 100.0
delta_t = 0.01
num_steps = int((t_end - t_start) / delta_t)

# Arrays to store results for the first solution
t_values = np.zeros(num_steps)
x1_values = np.zeros(num_steps)
x2_values = np.zeros(num_steps)
x3_values = np.zeros(num_steps)
y1_values = np.zeros(num_steps)
y2_values = np.zeros(num_steps)
y3_values = np.zeros(num_steps)

# Solving the three-body problem using the fourth-order Runge-Kutta method
def runge_kutta_4(x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3):
    # Find the distances between the Suns
    r12 = np.sqrt((x1 - x2)**2 + (y1 - y2)**2)
    r13 = np.sqrt((x1 - x3)**2 + (y1 - y3)**2)
    r23 = np.sqrt((x2 - x3)**2 + (y2 - y3)**2)
    
    # Find the forces between the Suns
    F12_x = G * M_sun * (x2 - x1) / r12**3
    F12_y = G * M_sun * (y2 - y1) / r12**3
    F13_x = G * M_sun * (x3 - x1) / r13**3
    F13_y = G * M_sun * (y3 - y1) / r13**3
    F23_x = G * M_sun * (x3 - x2) / r23**3
    F23_y = G * M_sun * (y3 - y2) / r23**3
    
    # Update positions
    x1_new = x1 + delta_t * v_x1
    x2_new = x2 + delta_t * v_x2
    x3_new = x3 + delta_t * v_x3
    y1_new = y1 + delta_t * v_y1
    y2_new = y2 + delta_t * v_y2
    y3_new = y3 + delta_t * v_y3

    # Update velocities
    v_x1_new = v_x1 + (delta_t / M_sun) * (F12_x + F13_x)
    v_x2_new = v_x2 + (delta_t / M_sun) * (-F12_x + F23_x)
    v_x3_new = v_x3 + (delta_t / M_sun) * (-F13_x - F23_x)
    v_y1_new = v_y1 + (delta_t / M_sun) * (F12_y + F13_y)
    v_y2_new = v_y2 + (delta_t / M_sun) * (-F12_y + F23_y)
    v_y3_new = v_y3 + (delta_t / M_sun) * (-F13_y - F23_y)

    return x1_new, x2_new, x3_new, y1_new, y2_new, y3_new, v_x1_new, v_x2_new, v_x3_new, v_y1_new, v_y2_new, v_y3_new

# Perform numerical integration using Runge-Kutta method for the first solution
for i in range(num_steps):
    t = t_start + i * delta_t
    t_values[i] = t
    x1_values[i] = x1
    x2_values[i] = x2
    x3_values[i] = x3
    y1_values[i] = y1
    y2_values[i] = y2
    y3_values[i] = y3
    
    # # Apply Runge-Kutta method for the first solution
    # x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3 = runge_kutta_4(x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3)
    
    # Apply Runge-Kutta method for the first solution
    k1 = runge_kutta_4(x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3)
    k2 = runge_kutta_4(x1 + 0.5 * delta_t * k1[0], x2 + 0.5 * delta_t * k1[1], x3 + 0.5 * delta_t * k1[2], y1 + 0.5 * delta_t * k1[3], y2 + 0.5 * delta_t * k1[4], y3 + 0.5 * delta_t * k1[5], v_x1 + 0.5 * delta_t * k1[6], v_x2 + 0.5 * delta_t * k1[7], v_x3 + 0.5 * delta_t * k1[8], v_y1 + 0.5 * delta_t * k1[9], v_y2 + 0.5 * delta_t * k1[10], v_y3 + 0.5 * delta_t * k1[11])
    k3 = runge_kutta_4(x1 + 0.5 * delta_t * k2[0], x2 + 0.5 * delta_t * k2[1], x3 + 0.5 * delta_t * k2[2], y1 + 0.5 * delta_t * k2[3], y2 + 0.5 * delta_t * k2[4], y3 + 0.5 * delta_t * k2[5], v_x1 + 0.5 * delta_t * k2[6], v_x2 + 0.5 * delta_t * k2[7], v_x3 + 0.5 * delta_t * k2[8], v_y1 + 0.5 * delta_t * k2[9], v_y2 + 0.5 * delta_t * k2[10], v_y3 + 0.5 * delta_t * k2[11])
    k4 = runge_kutta_4(x1 + delta_t * k3[0], x2 + delta_t * k3[1], x3 + delta_t * k3[2], y1 + delta_t * k3[3], y2 + delta_t * k3[4], y3 + delta_t * k3[5], v_x1 + delta_t * k3[6], v_x2 + delta_t * k3[7], v_x3 + delta_t * k3[8], v_y1 + delta_t * k3[9], v_y2 + delta_t * k3[10], v_y3 + delta_t * k3[11])
    
    x1 += (delta_t / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
    x2 += (delta_t / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    x3 += (delta_t / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
    y1 += (delta_t / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
    y2 += (delta_t / 6.0) * (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4])
    y3 += (delta_t / 6.0) * (k1[5] + 2 * k2[5] + 2 * k3[5] + k4[5])
    v_x1 += (delta_t / 6.0) * (k1[6] + 2 * k2[6] + 2 * k3[6] + k4[6])
    v_x2 += (delta_t / 6.0) * (k1[7] + 2 * k2[7] + 2 * k3[7] + k4[7])
    v_x3 += (delta_t / 6.0) * (k1[8] + 2 * k2[8] + 2 * k3[8] + k4[8])
    v_y1 += (delta_t / 6.0) * (k1[9] + 2 * k2[9] + 2 * k3[9] + k4[9])
    v_y2 += (delta_t / 6.0) * (k1[10] + 2 * k2[10] + 2 * k3[10] + k4[10])
    v_y3 += (delta_t / 6.0) * (k1[11] + 2 * k2[11] + 2 * k3[11] + k4[11])
    
    
# Plot the orbits of the Suns
plt.figure(figsize=(8, 8))
plt.plot(x1_values, y1_values, label='Sun 1')
plt.plot(x2_values, y2_values, label='Sun 2')
plt.plot(x3_values, y3_values, label='Sun 3')

plt.title('Orbits of three Suns')
plt.xlabel('x (m)')
plt.ylabel('y (m)')

plt.legend()
plt.show()
