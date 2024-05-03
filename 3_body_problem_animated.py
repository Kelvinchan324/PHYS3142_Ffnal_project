import numpy as np
import matplotlib.pyplot as plt

# Constants
G = 1.0  # Gravitational constant
M_sun = 1.0  # Mass of each Sun

# Initial conditions for the first solution
x1 = -1.0
x2 = 1.0
x3 = 0.0
y1 = y2 = y3 = 0.0
v1 = 0.5  # Initial speed for Suns 1 and 2
v2 = 0.3  # Initial speed for Suns 1 and 2
v_x1 = v_x2 = v1
v_y1 = v_y2 = v2
v_x3 = -2.0 * v1 / M_sun
v_y3 = -2.0 * v2 / M_sun

# Initial conditions for the second solution
x1_2 = -0.5
x2_2 = 0.5
x3_2 = 0.0
y1_2 = y2_2 = y3_2 = 0.0
v_x1_2 = v_x2_2 = v1
v_y1_2 = v_y2_2 = v2
v_x3_2 = -2.0 * v1 / M_sun
v_y3_2 = -2.0 * v2 / M_sun

# Initial conditions for the third solution
# Define the variables and assign the values
x1_3 = -0.5
x2_3 = 0.5
x3_3 = 0.0
y1_3 = y2_3 = y3_3 = 0.0
v_x1_3 = v_x2_3 = v1
v_y1_3 = v_y2_3 = v2
v_x3_3 = -4.0 * v1 / M_sun
v_y3_3 = -4.0 * v2 / M_sun

# Initial conditions for the fourth solution
# Define the variables and assign the values
x1_4 = -0.5
x2_4 = 0.5
x3_4 = 0.0
y1_4 = y2_4 = y3_4 = 1.0
v_x1_4 = v_x2_4 = v1
v_y1_4 = v_y2_4 = v2
v_x3_4 = -3.0 * v1 / M_sun
v_y3_4 = -3.0 * v2 / M_sun

# Time parameters
t_start = 0.0
t_end = 10.0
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

# Arrays to store results for the second solution
t_values_2 = np.zeros(num_steps)
x1_values_2 = np.zeros(num_steps)
x2_values_2 = np.zeros(num_steps)
x3_values_2 = np.zeros(num_steps)
y1_values_2 = np.zeros(num_steps)
y2_values_2 = np.zeros(num_steps)
y3_values_2 = np.zeros(num_steps)

# Arrays to store results for the third solutions
# Define the arrays for the third solutions
t_values_3 = np.zeros(num_steps)
x1_values_3 = np.zeros(num_steps)
x2_values_3 = np.zeros(num_steps)
x3_values_3 = np.zeros(num_steps)
y1_values_3 = np.zeros(num_steps)
y2_values_3 = np.zeros(num_steps)
y3_values_3 = np.zeros(num_steps)

# Arrays to store results for the fourth solutions
# Define the arrays for the fourth solutions
t_values_4 = np.zeros(num_steps)
x1_values_4 = np.zeros(num_steps)
x2_values_4 = np.zeros(num_steps)
x3_values_4 = np.zeros(num_steps)
y1_values_4 = np.zeros(num_steps)
y2_values_4 = np.zeros(num_steps)
y3_values_4 = np.zeros(num_steps)

# Fourth-order Runge-Kutta method
def runge_kutta_4(x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3):
    r12 = np.sqrt((x1 - x2)**2 + (y1 - y2)**2)
    r13 = np.sqrt((x1 - x3)**2 + (y1 - y3)**2)
    r23 = np.sqrt((x2 - x3)**2 + (y2 - y3)**2)
    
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
    
    # Apply Runge-Kutta method for the first solution
    x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3 = runge_kutta_4(x1, x2, x3, y1, y2, y3, v_x1, v_x2, v_x3, v_y1, v_y2, v_y3)

# Perform numerical integration using Runge-Kutta method for the second solution
for i in range(num_steps):
    t = t_start + i * delta_t
    t_values_2[i] = t
    x1_values_2[i] = x1_2
    x2_values_2[i] = x2_2
    x3_values_2[i] = x3_2
    y1_values_2[i] = y1_2
    y2_values_2[i] = y2_2
    y3_values_2[i] = y3_2
    
    # Apply Runge-Kutta method for the second solution
    x1_2, x2_2, x3_2, y1_2, y2_2, y3_2, v_x1_2, v_x2_2, v_x3_2, v_y1_2, v_y2_2, v_y3_2 = runge_kutta_4(x1_2, x2_2, x3_2, y1_2, y2_2, y3_2, v_x1_2, v_x2_2, v_x3_2, v_y1_2, v_y2_2, v_y3_2)
    
for i in range(num_steps):
    t = t_start + i * delta_t
    t_values_3[i] = t
    x1_values_3[i] = x1_3
    x2_values_3[i] = x2_3
    x3_values_3[i] = x3_3
    y1_values_3[i] = y1_3
    y2_values_3[i] = y2_3
    y3_values_3[i] = y3_3
    
    # Apply Runge-Kutta method for the second solution
    x1_3, x2_3, x3_3, y1_3, y2_3, y3_3, v_x1_3, v_x2_3, v_x3_3, v_y1_3, v_y2_3, v_y3_3 = runge_kutta_4(x1_3, x2_3, x3_3, y1_3, y2_3, y3_3, v_x1_3, v_x2_3, v_x3_3, v_y1_3, v_y2_3, v_y3_3)

for i in range(num_steps):
    t = t_start + i * delta_t
    t_values_4[i] = t
    x1_values_4[i] = x1_4
    x2_values_4[i] = x2_4
    x3_values_4[i] = x3_4
    y1_values_4[i] = y1_4
    y2_values_4[i] = y2_4
    y3_values_4[i] = y3_4
    
    # Apply Runge-Kutta method for the second solution
    x1_4, x2_4, x3_4, y1_4, y2_4, y3_4, v_x1_4, v_x2_4, v_x3_4, v_y1_4, v_y2_4, v_y3_4 = runge_kutta_4(x1_4, x2_4, x3_4, y1_4, y2_4, y3_4, v_x1_4, v_x2_4, v_x3_4, v_y1_4, v_y2_4, v_y3_4)

# Perform numerical integration using Runge-Kutta method for the third and fourth solutions
# Add similar loops for the third and fourth solutions, following the same pattern as above

# Plotting the orbits of all four solutions
# plt.plot(x1_values, y1_values, label='Sun 1 (Sol 1)')
# plt.plot(x2_values, y2_values, label='Sun 2 (Sol 1)')
# plt.plot(x3_values, y3_values, label='Sun 3 (Sol 1)')


# plt.plot(x1_values_2, y1_values_2, label='Sun 1 (Sol 2)')
# plt.plot(x2_values_2, y2_values_2, label='Sun 2 (Sol 2)')
# plt.plot(x3_values_2, y3_values_2, label='Sun 3 (Sol 2)')

# Add additional plots for the third and fourth solutions
# plt.plot(x1_values_3, y1_values_2, label='Sun 1 (Sol 3)')
# plt.plot(x2_values_2, y2_values_2, label='Sun 2 (Sol 3)')
# plt.plot(x3_values_2, y3_values_2, label='Sun 3 (Sol 3)')

plt.plot(x1_values_2, y1_values_2, label='Sun 1 (Sol 4)')
plt.plot(x2_values_2, y2_values_2, label='Sun 2 (Sol 4)')
plt.plot(x3_values_2, y3_values_2, label='Sun 3 (Sol 4)')

plt.xlabel('x')
plt.ylabel('y')
plt.title('Orbit of Three-Body System (Multiple Solutions)')
plt.legend()
plt.grid(True)
plt.show()