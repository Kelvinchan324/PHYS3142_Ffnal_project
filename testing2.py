# Title: Jupiter Asteroids camps (PHYS3142 final project Q2c) 
# Description: This code simulates the motion of Jupiter and its asteroids in the solar system using Verlet integration.
# Author:  Kelvin Chan (ckchancd) SID: 20588400

import numpy as np
from numpy.random import rand
import matplotlib.pyplot as plt
from matplotlib import animation

#Define constants
AU = 1.496e11 # astronomical unit
G = 6.67e-11 # gravitational constant
M_sun = 1.989e30 # mass of the Sun

# Define Jupiter's properties
M_jupiter = 1.898e27 # mass of Jupiter
distance_Jupiter = 5.203 # distance of Jupiter from the Sun in AU
velocity_Jupiter = 13.07e3 # velocity of Jupiter

# Define Venus's properties
M_venus = 4.867e24 # mass of Venus
distance_venus = 0.72 # distance of Venus from the Sun in AU
velocity_venus = 35.02e3 # velocity of Venus

# Define Earth's properties
RE = 1.496e11 # distance of Earth from the Sun in meters
ME = 5.972e24 # mass of Earth
velocity_earth = -29.78e3 # velocity of Earth

# Define Mars's properties
M_mars = 6.39e23 # mass of Mars
distance_mars = 1.52 # distance of Mars from the Sun in AU
velocity_mars = -24.077e3 # velocity of Mars

# Define Saturn's properties
M_saturn = 5.683e26 # mass of Saturn
distance_saturn = 9.58 # distance of Saturn from the Sun in AU
velocity_saturn = 9.69e3 # velocity of Saturn

# Define Uranus's properties
M_uranus = 8.681e25 # mass of Uranus
distance_uranus = 19.22 # distance of Uranus from the Sun in AU
velocity_uranus = 6.81e3 # velocity of Uranus


# Define the properties of the planets
mass_of_planets = np.array([M_sun, M_venus,ME, M_mars, M_saturn, M_uranus, M_jupiter])*G # mass of the planets
distance_of_planets = np.array([0, distance_venus, 1,distance_mars, distance_saturn, distance_uranus, distance_Jupiter])*AU # distance of the planets from the Sun in meters
velocity_of_planets = np.array([0,velocity_venus, velocity_earth, velocity_mars, velocity_saturn, velocity_uranus, velocity_Jupiter]) # velocity of the planets

theta = rand(len(mass_of_planets))*np.pi*2 # random initial angle for the planets
theta[-1] = 0   # Initial angle of Jupiter is set to 0

def cos_theta(theta): return np.cos(theta)
def sin_theta(theta): return np.sin(theta)

# Define the initial positions and velocities of the planets
Cartesian_position = distance_of_planets*np.array([cos_theta(theta), sin_theta(theta)]) #xyz Cartesian coordinates
Cartesian_velocity = velocity_of_planets*np.array([-sin_theta(theta), cos_theta(theta)]) #uvw Cartesian velocities

# Set the number of asteroids and their properties
number_of_asteroids = 300 # number of asteroids
rand_scaling_factor = 0.05

# # Create random positions for the asteroids in the L4 and L5 points of Jupiter
# Cartesian_position [0][-1] is the x position of Jupiter

# # Create random positions for the asteroids in the L4 points of Jupiter (Trojans)
x_trojans = Cartesian_position[0][-1]/2*(1+(np.random.rand(100)-0.5)*rand_scaling_factor) # asteroid x position
y_trojans = Cartesian_position[0][-1]/2*np.sqrt(3)*(1+(np.random.rand(100)-0.5)*rand_scaling_factor) 
# Create random positions for the asteroids in the L5 points of Jupiter by flipping the sign of the y position (Greeks)
x_greeks = Cartesian_position[0][-1]/2*(1+(np.random.rand(100)-0.5)*rand_scaling_factor) # asteroid x position
y_greeks = -Cartesian_position[0][-1]/2*np.sqrt(3)*(1+(np.random.rand(100)-0.5)*rand_scaling_factor)
# Create random positions for the asteroids in the L3 point of Jupiter (Hildas)
x_hildas = -Cartesian_position[0][-1]*(1+(np.random.rand(100)-0.5)*rand_scaling_factor) # asteroid x position
y_hildas = np.zeros (100) # asteroid y position

# Combine the list of asteroids in all the camps into one list
x_ast = np.append(x_trojans, x_greeks)
y_ast = np.append(y_trojans, y_greeks)
x_ast = np.append(x_ast, x_hildas)
y_ast = np.append(y_ast, y_hildas)

# Asteroid initial conditions
m_ast = rand(number_of_asteroids)*1e20 # asteroid mass
r_ast = np.sqrt(x_ast**2+y_ast**2) # asteroid distance from Jupiter
v_ast = np.sqrt(G*3.32e5*ME/r_ast)  # asteroid velocity sqrt(GM/R)
theta = rand(number_of_asteroids)*np.pi*2 # random initial angle for the asteroids
phi = (rand(number_of_asteroids)-0.5)*0.3     # random small inclination shift

def cos_theta(): return x_ast/r_ast
def sin_theta(): return y_ast/r_ast
def cos_phi(phi): return np.cos(phi)
def sin_phi(phi): return np.sin(phi)

asteroid_pos = np.array([x_ast, y_ast]) # Cartesian coordinates of the asteroids
asteroid_velocity = v_ast*np.array([-sin_theta()*cos_phi(phi), cos_theta()*cos_phi(phi)]) # Cartesian velocities of the asteroids

N = 20000 # number of time steps
dt = 3600*24*3 # Overall run time 
ts =  np.arange(0,N*dt,dt)
planet_pos_array,asteroid_pos_array = [],[] # Arrays to store the positions of the planets and the asteroids

# Calculate the positions of the planets and the asteroids using Verlet integration
for _ in ts:
    xyz_ij = (Cartesian_position.reshape(2,1,len(mass_of_planets))-Cartesian_position.reshape(2,len(mass_of_planets),1)) # 
    r_ij = np.sqrt(np.sum(xyz_ij**2,0))
    xyza_ij = (Cartesian_position.reshape(2,1,len(mass_of_planets))-asteroid_pos.reshape(2,number_of_asteroids,1))
    ra_ij = np.sqrt(np.sum(xyza_ij**2,0))   
    for j in range(len(mass_of_planets)):
        for i in range(len(mass_of_planets)):
            if i!=j :
                Cartesian_velocity[:,i] += mass_of_planets[j]*xyz_ij[:,i,j]*dt/r_ij[i,j]**3
        for i in range(number_of_asteroids):
            asteroid_velocity[:,i] += mass_of_planets[j]*xyza_ij[:,i,j]*dt/ra_ij[i,j]**3    
    Cartesian_position += Cartesian_velocity*dt
    asteroid_pos += asteroid_velocity*dt
    planet_pos_array.append(Cartesian_position.tolist())
    asteroid_pos_array.append(asteroid_pos.tolist())
planets = np.array(planet_pos_array).transpose(2,1,0)
asteroids = np.array(asteroid_pos_array).transpose(2,1,0)

# Plotting parameters
fig = plt.figure(figsize=(10,10))
ax = fig.add_subplot()
ax.grid()
ax.set_xlim([-20*RE,20*RE])
ax.set_ylim([-20*RE,20*RE])
ax.set_aspect('equal', 'box') # Making same legth for x and y axis

# Plot markings

traces = [ax.plot([],[],'-', lw=0.5)[0] for _ in range(len(mass_of_planets))]
planet = [ax.plot([],[],marker='o')[0] for _ in range(len(mass_of_planets))]
trojans_plots = [ax.plot([],[],marker='.',lw=0.2, color='green')[0] for _ in range(100)]  # Assuming 100 Trojans
greeks_plots = [ax.plot([],[],marker='.',lw=0.2, color='blue')[0] for _ in range(100)]  # Assuming 100 Greeks
hildas_plots = [ax.plot([],[],marker='.',lw=0.2, color='red')[0] for _ in range(100)]  # Assuming 100 Hildas


# Animation step 
def animate(n):
    for i in range(len(mass_of_planets)):
        xyz = planets[i]
        traces[i].set_data(xyz[0,:n],xyz[1,:n])  
        planet[i].set_data(xyz[0,n],xyz[1,n])  
        
    for i in range(100):  # Assuming 100 Trojans
        trojans_plots[i].set_data(asteroids[i,0,n], asteroids[i,1,n])
    for i in range(100):  # Assuming 100 Greeks
        greeks_plots[i].set_data(asteroids[i+100,0,n], asteroids[i+100,1,n])
    for i in range(100):  # Assuming 100 Greeks
        hildas_plots[i].set_data(asteroids[i+200,0,n], asteroids[i+200,1,n])
        
    return  traces + planet + trojans_plots + greeks_plots + hildas_plots  
ani = animation.FuncAnimation(fig, animate, range(1,N,800), interval=100, blit=True)
plt.show()

# Save the animation
name = "whole solar system.gif"
ani.save(name)
