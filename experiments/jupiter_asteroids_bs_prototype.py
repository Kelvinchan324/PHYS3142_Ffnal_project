

# This code is used to simulate the Jupiter Lagrange points that asteroids can occupy. 
# In the system of Sun-Jupiter system, there are 5 equilibrium positions
# for asteroids to stay. They are Lagrange points, named as 𝐿_1, 𝐿_2, 𝐿_3, 𝐿_4, 𝐿_5,
# among which only 𝐿_4, 𝐿_5 are stable. Therefore, these positions are surrounded by
# many asteroids, further divided into Trojan camp and Greek camp. 
# There are also asteroids in Hildas group moving between 𝐿_3, 𝐿_4, 𝐿_5.

# The code treats Sun and Jupiter as two suns with mass of the Jupiter 𝑀௃ = 1.898 × 10^27kg. 
# We ignore the gravity between the asteroids. The groups of asteriods are distinguished by different colors.
# Trojans are in green, Greeks are in blue, and Hildas are in red. Each group has 50 asteroids.

# Hint 1: Put the asteroids on 𝐿_4 or 𝐿_5 with random small shifts.
# Hint 2: The groups can be distinguished by the positions and speeds of asteroids relative to Sun and Jupiter.

# First, we simulate the orbits of Sun and Jupiter using the Bulirsch-Stoer method.


import math
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import scipy.integrate

# Define the constants used in the 3 body problem
G = 1  # m^3 kg^(-1) s^(-2)
M_sun = 1.989e30  # kg
R = 1e13  # distance of suns (m)
v_R = math.sqrt(5/4*(G*M_sun/R))  # velocity of suns (m/s)
dt = 100


# Define a class for the Suns in the 3 body problem, we can just use the sun to create objects laater on
class Sun:
    def __init__(self, x, y, radius, color, mass, vx=0, vy=0):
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
    
# Define a function to update the position of the sun using the Bulirsch-Stoer method
def bulirsch_stoer_step(sun, dt, suns):
    # Backup the original velocities and positions
    vx_backup, vy_backup = sun.vx, sun.vy
    x_backup, y_backup = sun.x, sun.y

    # Calculate forces at the initial position
    initial_force = calculate_total_force(sun, suns)

    # Use the Bulirsch-Stoer method to solve the ODEs
    result = scipy.integrate(initial_force, [x_backup, y_backup], [vx_backup, vy_backup], dt)

    # Update the position and velocity of the sun
    sun.x, sun.y = result.x
    sun.vx, sun.vy = result.v

    # Append the updated position to the orbit
    sun.orbit_rk.append((sun.x, sun.y))

# Define a function to calculate the total force acting on a sun from all other suns
def calculate_total_force(sun, suns):
    total_force = [0, 0]
    for other_sun in suns:
        if sun != other_sun:
            force_component = gravitational_force(sun, other_sun)
            total_force[0] += force_component[0]
            total_force[1] += force_component[1]
    return total_force


def simulate(suns, dt, method):
    if method == 'euler':
        for sun in suns:
            euler_step(sun, dt, suns)
    elif method == 'bulirsch_stoer':
        for sun in suns:
            bulirsch_stoer_step(sun, dt, suns)

        

def animate(frame, suns, ax, method):
    
    simulate(suns, dt, method)
    ax.clear()
    
    # Add Cartesian axis lines
    ax.axhline(0, color='black', linewidth=0.5)
    ax.axvline(0, color='black', linewidth=0.5)
    
    for sun in suns:
        orbit = sun.orbit_euler if method == 'euler' else sun.orbit_rk
        ax.scatter(sun.x, sun.y, color=sun.color, s=100, label=f'{sun.color} Sun')
        updated_points = list(zip(*orbit))
        ax.plot(updated_points[0], updated_points[1], color=sun.color, linewidth=2)

    # Set legend outside the animation function
    ax.legend()

# Create instances of Sun with initial coordinates and velocities
#       Sun( x, y, radius, color, mass, vx, vy)
sun_1 = Sun( R, 0, 6.96e8, 'red', M_sun , 0, v_R)
sun_2 = Sun(-R, 0, 6.96e8, 'green', M_sun, 0, -v_R)
sun_3 = Sun( 0, 0, 6.96e8, 'blue', M_sun, 0, 0)
suns = [sun_1, sun_2, sun_3]

fig, ax = plt.subplots()
ani_rk = FuncAnimation(fig, animate, frames=range(100), fargs=(suns, ax, 'bulirsch_stoer'), interval=100)
ax.set_title("Bulirsch-Stoer Method")

plt.show()