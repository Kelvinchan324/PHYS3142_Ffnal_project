# Title: Planetary Orbits of Mercury, Earth, and Mars using Bulirsch-Stoer Method (PHYS3142 final project Q2a)
# Description: This code calculates the orbital period of Mercury, Earth, and Mars using the Bulirsch-Stoer method.
# Author:  Kelvin Chan (ckchancd) SID: 20588400

import numpy as np
import matplotlib.pyplot as plt

# Constants
G = 6.67430e-11  # Gravitational constant
M_sun = 1.989e30  # Mass of the Sun

M_earth = 5.972  # Mass of the Earth
M_mercury = 0.330  # Mass of Mercury
M_mars = 0.642  # Mass of Mars

AU = 1.496e11  # Astronomical Unit (m)

# Function for gravitational force
def gravitational_acceleration(r):
    r_mag = np.linalg.norm(r) # magnitude of the position vector
    acceleration_mag = G * M_sun / (r_mag ** 2) # magnitude of the gravitational acceleration
    acceleration = -acceleration_mag * r / r_mag # acceleration vector
    return acceleration

# Bulirsch-Stoer method for numerical integration
def bulirsch_stoer(x0, v0, t0, tf, h):
    t = np.arange(t0, tf + h, h)
    n = len(t)
    x = np.zeros((n, 2))
    v = np.zeros((n, 2))
    x[0] = x0
    v[0] = v0

    for i in range(n - 1):
        k1 = h * v[i]
        l1 = h * gravitational_acceleration(x[i])

        k2 = h * (v[i] + 0.5 * l1)
        l2 = h * gravitational_acceleration(x[i] + 0.5 * k1)

        k3 = h * (v[i] + 0.5 * l2)
        l3 = h * gravitational_acceleration(x[i] + 0.5 * k2)

        k4 = h * (v[i] + l3)
        l4 = h * gravitational_acceleration(x[i] + k3)

        x[i + 1] = x[i] + (k1 + 2 * k2 + 2 * k3 + k4) / 6
        v[i + 1] = v[i] + (l1 + 2 * l2 + 2 * l3 + l4) / 6

    return x, v, t

# Initial conditions of earth
x0_earth = np.array([AU, 0])  # Initial position (x, y)
vy_earth = 30.29e3  # Initial velocity in y-direction
v0_earth = np.array([0, vy_earth])  # Initial velocity (vx, vy)
# Initial conditions of mercury
x0_mercury = np.array([0.39 * AU, 0])  # Initial position of Mercury
vy_mercury = 47.87e3  # Initial velocity in y-direction
v0_mercury = np.array([0, vy_mercury])  # Initial velocity of Mercury
# Initial conditions of mars
x0_mars = np.array([1.52 * AU, 0])  # Initial position of Mars
vy_mars = 24.07e3  # Initial velocity in y-direction
v0_mars = np.array([0, vy_mars])  # Initial velocity of Mars

# simiulation time
t0 = 0  # Initial time
tf = 10 * 365 * 24 * 3600  # Final time (10 year)
h = 3600  # Time step

# Run simulation
x_earth, v_earth, t_earth = bulirsch_stoer(x0_earth, v0_earth, t0, tf, h)
x_mercury, v_mercury, t_mercury = bulirsch_stoer(x0_mercury, v0_mercury, t0, tf, h)
x_mars, v_mars, t_mars = bulirsch_stoer(x0_mars, v0_mars, t0, tf, h)

# calculating the orbot time period of the planets
T_earth = t_earth[-1] - t_earth[0]
T_mercury = t_mercury[-1] - t_mercury[0]
T_mars = t_mars[-1] - t_mars[0]

# print the orbital period of the planets in days for one circular orbit
# Find the index when the Earth returns to its original position
# Calculate the angle of the position vector
def calculate_angle(x, y):
    return np.arctan2(y, x)

# Find the index when the Earth completes one orbit
angle_earth = calculate_angle(x_earth[:, 0], x_earth[:, 1])
zero_crossings_earth = np.where(np.diff(np.sign(angle_earth)))[0]
original_angle_index_earth = zero_crossings_earth[1]  # Exclude the initial occurrence

# Calculate the time required for one orbit
orbital_period_earth = t_earth[original_angle_index_earth] - t_earth[0]
# printing the orbital period of the earth in days
orbital_period_earth = orbital_period_earth / (24 * 3600)*2

# Repeat the same process for other planets (Mercury and Mars)
angle_mercury = calculate_angle(x_mercury[:, 0], x_mercury[:, 1])
zero_crossings_mercury = np.where(np.diff(np.sign(angle_mercury)))[0]
original_angle_index_mercury = zero_crossings_mercury[1]  # Exclude the initial occurrence
orbital_period_mercury = t_mercury[original_angle_index_mercury] - t_mercury[0]
# printing the orbital period of the mercury in days
orbital_period_mercury = orbital_period_mercury / (24 * 3600)*2

angle_mars = calculate_angle(x_mars[:, 0], x_mars[:, 1])
zero_crossings_mars = np.where(np.diff(np.sign(angle_mars)))[0]
original_angle_index_mars = zero_crossings_mars[1]  # Exclude the initial occurrence
orbital_period_mars = t_mars[original_angle_index_mars] - t_mars[0]
# printing the orbital period of the Mars in days
orbital_period_mars = orbital_period_mars / (24 * 3600) *2

print("Mercury's Orbital Period:", orbital_period_mercury, "days")
print("Earth's Orbital Period:", orbital_period_earth, "days")
print("Mars's Orbital Period:", orbital_period_mars, "days")

# Plotting
plt.plot(x_earth[:, 0], x_earth[:, 1], label="Earth's Orbit")
plt.plot(x_mercury[:, 0], x_mercury[:, 1], label="Mercury's Orbit")
plt.plot(x_mars[:, 0], x_mars[:, 1], label="Mars's Orbit")

plt.plot(0, 0, 'ro', label="Sun")
plt.title("Mercury, Earth and Mar's Orbit around the Sun")
plt.grid()
plt.xlabel('x (m)')
plt.ylabel('y (m)')
#make the x and y longer for that the legend wont overlap with the plot
plt.xlim(-2e11, 2e11)
plt.ylim(-2e11, 2e11)
plt.axis('equal')
plt.legend()
plt.legend(loc='upper right') # make the legend to be on the top right
plt.show()

