import math
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# Define the constants used in the 3 body problem
G = 1  # m^3 kg^(-1) s^(-2)
M_sun = 1.989e30  # kg
R = 1e13  # distance of suns (m)
v_R = math.sqrt(5/4*(G*M_sun/R))  # velocity of suns (m/s)
dt = 100   


#Define a class for the Suns in the 3 body problem, we can just use the sun to create objects laater on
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
    
# Define a function to update the position of the sun using the Runge-Kutta method
def runge_kutta_step(sun, dt, suns):
    # Backup the original velocities and positions
    vx_backup, vy_backup = sun.vx, sun.vy
    x_backup, y_backup = sun.x, sun.y

    # Calculate forces at the initial position
    initial_force = calculate_total_force(sun, suns)


    update_rate = dt/1000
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
ani_rk = FuncAnimation(fig, animate, frames=range(100), fargs=(suns, ax, 'runge_kutta'), interval=100)
ax.set_title("Runge-Kutta Method")

plt.show()


# # Configure the animation for Euler's method
# fig, ax = plt.subplots()
# ani_euler = FuncAnimation(fig, animate, frames=range(100), fargs=(suns, ax, 'euler'), interval=50)
# ax.set_title("Euler's Method")

# plt.show()

# # Create a single figure with two subplots
# fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5))

# # Animation function for Euler's method
# def animate_euler(frame, suns, ax):
#     simulate(suns, dt, 'euler')
#     ax.clear()
#     ax.axhline(0, color='black', linewidth=0.5)
#     ax.axvline(0, color='black', linewidth=0.5)
    
#     for sun in suns:
#         orbit = sun.orbit_euler
#         ax.scatter(sun.x, sun.y, color=sun.color, s=100, label=f'{sun.color} Sun')
#         updated_points = list(zip(*orbit))
#         ax.plot(updated_points[0], updated_points[1], color=sun.color, linewidth=2)
    
#     ax.legend()

# # Animation function for Runge-Kutta method
# def animate_rk(frame, suns, ax):
#     simulate(suns, dt, 'runge_kutta')
#     ax.clear()
#     ax.axhline(0, color='black', linewidth=0.5)
#     ax.axvline(0, color='black', linewidth=0.5)
    
#     for sun in suns:
#         orbit = sun.orbit_rk
#         ax.scatter(sun.x, sun.y, color=sun.color, s=100, label=f'{sun.color} Sun')
#         updated_points = list(zip(*orbit))
#         ax.plot(updated_points[0], updated_points[1], color=sun.color, linewidth=2)
    
#     ax.legend()

# # Create the animations for Euler's method and Runge-Kutta method
# ani_euler = FuncAnimation(fig, animate_euler, frames=range(100), fargs=(suns, ax1), interval=50)
# ani_rk = FuncAnimation(fig, animate_rk, frames=range(100), fargs=(suns, ax2), interval=100)

# # Set titles for the subplots
# ax1.set_title("Euler's Method")
# ax2.set_title("Runge-Kutta Method")

# # Adjust the layout
# plt.tight_layout()

# # Show the plot
# plt.show()