# Title: 3 Body Problem Simulation and Animation with Euler and Runge-Kutta Methods (PHYS3142 final project Q2b)
# Description: This code simulates the 3 body problem and animates the orbits of the suns using Euler's and Runge-Kutta methods.
# Author:  Kelvin Chan (ckchancd) SID: 20588400

import numpy as np
import math
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# Define the constants used in the 3 body problem
G = 6.67430e-11  # m^3 kg^(-1) s^(-2)
M_sun = 1.989e30  # kg
R = 1e13  # distance of suns (m)
dt = 1e7  # time step (s)
# Define a class for the Suns in the 3 body problem, we can just use the sun to create objects laater on
class Sun:
    def __init__(self, x, y, radius, color, mass, vx=0, vy=0, index = 0):
        self.index = index
        self.x = x # x position of the Sun (m)
        self.y = y  # y position of the Sun (m)
        self.radius = radius # radius of the Sun (m)
        self.color = color # color of the Sun in the plot
        self.mass = mass # mass of the Sun (kg)
        self.vx = vx # x velocity of the Sun (m/s)
        self.vy = vy # y velocity of the Sun (m/s)
        
        # Separate orbits for Euler and Runge-Kutta methods
        self.orbit_euler = [(x, y)]   # Array to store the positions of the Sun for Euler's method
        self.orbit_rk = [(x, y)]  # Array to store the positions of the Sun for Runge-Kutta method

#_________________- Configure the initial positions and velocities of the suns -_______________________
# Create instances of Sun with initial coordinates and velocities
#       Sun( x, y, radius, color, mass, vx, vy,sun_id)
#  Create a switch to choose the configuration of the suns
def case_1():
    # Stable Configuration 1 (One Sun is stationary and the other two are moving in a circular orbit)
    v_1 = math.sqrt(5/4*(G*M_sun/R))  # velocity of suns (m/s)
    sun_1 = Sun( R, 0, 6.96e8, 'red', M_sun , 0, v_1,1)
    sun_2 = Sun(-R, 0, 6.96e8, 'green', M_sun, 0, -v_1,2)
    sun_3 = Sun( 0, 0, 6.96e8, 'blue', M_sun, 0, 0,3)
    suns = [sun_1, sun_2, sun_3]
    return suns

def case_2():
    # Stable Configuration 2 (All Suns are moving in a circular orbit)
    v_2 = math.sqrt(G*M_sun/(2*R*np.cos(np.pi/6)))  # velocity of suns (m/s)
    sun_1 = Sun(-R * np.sin(np.pi / 3), R * np.cos(np.pi / 3), 6.96e8, 'red', M_sun, -v_2 * np.sin(np.pi / 6), -v_2 * np.cos(np.pi / 6),1)
    sun_2 = Sun(R * np.sin(np.pi / 3), R * np.cos(np.pi / 3), 6.96e8, 'green',M_sun, -v_2 * np.cos(np.pi / 3), v_2 * np.sin(np.pi / 3),2)
    sun_3 = Sun(0, -R, 6.96e8, 'blue',M_sun, v_2 ,0,3)
    suns = [sun_1, sun_2, sun_3]
    return suns

def case_3():
    # Stable Configuration 3 (Suns are moving in a shaple of number 8)
    v_3 = math.sqrt((G*M_sun/R)) # velocity of suns (m/s)
    sun_1 = Sun(-0.540508541325324*R, 0.345263314425768*R, 6.96e8, 'red', M_sun , 1.097122382351121*v_3, -0.233604763600612*v_3,1)
    sun_2 = Sun(-0.540508541325324*R, -0.345263314425768*R, 6.96e8, 'green', M_sun, -1.097122382351121*v_3, -0.233604763600612*v_3,2)
    sun_3 = Sun( 1.081017082650648*R, 0, 6.96e8, 'blue', M_sun, 0, 0.467209527201224*v_3,3)
    suns = [sun_1, sun_2, sun_3]
    #Reference: https://link.springer.com/article/10.1134/S1560354721030023
    return suns

def case_4():
    # Stable Configuration 4 (Broucke A2)
    v_4 = math.sqrt((G*M_sun/R)) # velocity of suns (m/s)
    sun_1 = Sun(0.336130095*R, 0, 6.96e8, 'red', M_sun , 0, 1.532431537 * v_4,1)
    sun_2 = Sun(0.769989380*R, 0, 6.96e8, 'green', M_sun, 0, -0.6287350978 * v_4,2)
    sun_3 = Sun(-1.1061194753*R , 0, 6.96e8, 'blue', M_sun, 0, -0.9036964391 * v_4,3)
    suns = [sun_1, sun_2, sun_3]
    # Reference: https://observablehq.com/@rreusser/periodic-planar-three-body-orbits
    return suns

def case_5():
    # Stable Configuration 5 (Broucke A12)
    v_5 = math.sqrt((G*M_sun/R)) # velocity of suns (m/s)
    sun_1 = Sun(-0.337076702*R, 0, 6.96e8, 'red', M_sun , 0, 0.9174260238 * v_5,1)
    sun_2 = Sun(2.1164029743*R, 0, 6.96e8, 'green', M_sun, 0, -0.0922665014 * v_5,2)
    sun_3 = Sun(-1.7793262723*R , 0, 6.96e8, 'blue', M_sun, 0, -0.8251595224 * v_5,3)
    suns = [sun_1, sun_2, sun_3]
    # Reference: https://observablehq.com/@rreusser/periodic-planar-three-body-orbits
    return suns

def case_6():
    # Stable Configuration 6 (Broucke A15)
    v_6 = math.sqrt((G*M_sun/R)) # velocity of suns (m/s)
    sun_1 = Sun(-1.1889693067*R, 0, 6.96e8, 'red', M_sun , 0 * v_6, 0.8042120498 * v_6,1)
    sun_2 = Sun( 3.8201881837*R, 0, 6.96e8, 'green', M_sun, 0 * v_6, 0.0212794833 * v_6,2)
    sun_3 = Sun(-2.631218877*R, 0, 6.96e8, 'blue', M_sun, 0 * v_6, -0.8254915331 * v_6,3)
    suns = [sun_1, sun_2, sun_3]
    # Reference: https://observablehq.com/@rreusser/periodic-planar-three-body-orbits
    return suns
#______________________________________________________________________________________________________
# Choose the configuration of the suns by uncommenting the desired configuration
switch = {
    1: case_1,
    2: case_2,
    3: case_3,
    4: case_4,
    5: case_5,
    6: case_6
}

# User input to choose the configuration of the suns
user_input = int (input ("Enter the case configuration of the suns: "))
selected_case = switch.get(user_input, lambda: "Invalid case configuration")
suns = selected_case()
# User input to choose the method of the simulation (0 for Euler's method, 1 for Runge-Kutta method)
user_input = int (input ("Enter the method of the simulation (0 for Euler's method, 1 for Runge-Kutta method): "))
method = 'euler' if user_input == 0 else 'runge_kutta'

# Define a function to update the position of the sun according to its velocity
def update_position(sun, dt):
    sun.x += sun.vx * dt
    sun.y += sun.vy * dt

# Define a function to update the velocity of the sun according to the force acting on it
def update_velocity(sun, force, dt):
    ax = force[0] / sun.mass
    ay = force[1] / sun.mass
    sun.vx += ax * dt
    sun.vy += ay * dt

# Define a function to calculate the gravitational force between two suns using Newton's law of gravitation
def gravitational_force(sun1, sun2):
    dx = sun2.x - sun1.x
    dy = sun2.y - sun1.y
    distance_squared = dx**2 + dy**2
    distance = math.sqrt(distance_squared)
    force_magnitude = G * sun1.mass * sun2.mass / distance_squared
    force_x = force_magnitude * dx / distance
    force_y = force_magnitude * dy / distance
    print(force_x, force_y, distance_squared, force_magnitude, sun1.color, sun2.color)
    return (force_x, force_y)

# Define a function to update the position of the sun using Euler's method
def euler_step(sun, dt, suns):
    for sun in suns:
        net_force = [0, 0]
        for other_sun in suns:
            if sun != other_sun:
                force = gravitational_force(sun, other_sun)
                net_force[0] += force[0]
                net_force[1] += force[1]


        update_velocity(sun, net_force, dt)
    for sun in suns:
        update_position(sun, dt)
        sun.orbit_euler.append((sun.x, sun.y))
    
# Define a function to update the position of the sun using the Runge-Kutta method
def runge_kutta_step(sun, dt, suns):
    # Backup the original velocities and positions
    vx_backup, vy_backup = sun.vx, sun.vy
    x_backup, y_backup = sun.x, sun.y

    # Calculate forces at the initial position
    initial_force = calculate_total_force(sun, suns)
    update_rate = dt/300
    # Update velocity using Runge-Kutta method
    k1x, k1y = initial_force[0] / sun.mass, initial_force[1] / sun.mass
    sun.vx = vx_backup + k1x * update_rate
    sun.vy = vy_backup + k1y * update_rate
    sun.x = x_backup + sun.vx * update_rate
    sun.y = y_backup + sun.vy * update_rate
 
    # Calculate forces at the updated position
    second = calculate_total_force(sun, suns)
    k2x, k2y = second[0] / sun.mass, second[1] / sun.mass
    sun.vx = vx_backup + k2x * update_rate
    sun.vy = vy_backup + k2y * update_rate
    sun.x = x_backup + sun.vx * update_rate
    sun.y = y_backup + sun.vy * update_rate
    
    third = calculate_total_force(sun, suns)
    k3x, k3y = third[0] / sun.mass, third[1] / sun.mass
    sun.vx = vx_backup + k3x * update_rate
    sun.vy = vy_backup + k3y * update_rate
    sun.x = x_backup + sun.vx * update_rate
    sun.y = y_backup + sun.vy * update_rate

    last = calculate_total_force(sun, suns)
    k4x, k4y = last[0] / sun.mass, last[1] / sun.mass

    sun.vx = vx_backup + (k1x + 2 * k2x + 2 * k3x + k4x) * dt / 6
    sun.vy = vy_backup + (k1y + 2 * k2y + 2 * k3y + k4y) * dt / 6

    # Update position
    update_position(sun, dt)

    # Append the updated position to the orbit
    sun.orbit_rk.append((sun.x, sun.y))

# Define a function to calculate the total force acting on a sun from all other suns
def calculate_total_force(sun, suns):
    total_force = [0, 0]
    # Calculate the total force acting on the sun
    for other_sun in suns:
        if sun != other_sun:
            force_component = gravitational_force(sun, other_sun)
            total_force[0] += force_component[0]
            total_force[1] += force_component[1]
    return total_force

# Define a function to simulate the movement of the suns
def simulate(suns, dt, method):
        # Update the position of the suns according to the method chosen by the user
        if method == 'euler':
            for sun in suns:
                euler_step(sun, dt, suns)
        elif method == 'runge_kutta':
            for sun in suns:
                runge_kutta_step(sun, dt, suns)

def animate(frame, suns, ax, method):
    simulate(suns, dt, method)
    ax.clear()
    
    # Add Cartesian axis lines
    ax.axhline(0, color='black', linewidth=0.5)
    ax.axvline(0, color='black', linewidth=0.5)
    
    for sun in suns:
        orbit = sun.orbit_euler if method == 'euler' else sun.orbit_rk
        ax.scatter(sun.x, sun.y, color=sun.color, s=100, label=f'Sun {sun.index} ')
        updated_points = list(zip(*orbit))
        ax.plot(updated_points[0], updated_points[1], color=sun.color, linewidth=2)

    # Set legend outside the animation function
    ax.legend()

# Configure the animation
# plot the animation according to the method chosen by the user (if 0 then Euler's method, if 1 then Runge-Kutta method)
if method == 'euler':
    fig, ax = plt.subplots()
    ani_euler = FuncAnimation(fig, animate, frames=range(4800), fargs=(suns, ax, 'euler'), interval=50)
    ax.set_title("Euler's Method")
    
elif method == 'runge_kutta':
    fig, ax = plt.subplots()
    ani_rk = FuncAnimation(fig, animate, frames=range(100), fargs=(suns, ax, 'runge_kutta'), interval=100)
    ax.set_title("Runge-Kutta Method")
else:
    raise ValueError("Invalid method selected")

# Save the animation as a GIF
# Duration = frames (1/fps) = 2400/20 = 120 seconds

# Names of each orbit: 
# Case1_Euler_Euler.gif,
# Case2_Circular_Euler.gif,
# Case3_Figure8_Euler.gif,
# Case4_Broucke_A2_Euler.gif,
# Case5_Broucke_A12_Euler.gif,
# Case6_Broucke_A15_Euler.gif,

# ani_euler.save('Case6_Broucke_A15_Euler.gif', writer='Pillow', fps=20, dpi=200)

# Show the animation
plt.show()

