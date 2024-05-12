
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

# For multiple planets (we use the Earth as a reference)
RE = 1.496e11 # distance of Earth from the Sun in meters
ME = 5.972e24 # mass of Earth

# Define the properties of the planets in arrays
# Array format: [Sun, Mercury, Venus, Earth, Mars, Jupiter]
mass_of_planets = np.array([3.32e5, 0.055, 0.815, 1, 0.107, 317.8])*ME*G # mass of the planets
distance_of_planets = np.array([0, 0.387, 0.723, 1, 1.524, 5.203])*RE # distance of the planets from the Sun in meters
velocity_of_planets = np.array([0, 47.89, 35.03, 29.79, 24.13, 13.06])*1e3 # velocity of the planets

theta = rand(len(mass_of_planets))*np.pi*2 # random initial angle for the planets
theta[-1] = 0   # Initial angle of Jupiter is set to 0

def cos_theta(theta): return np.cos(theta)
def sin_theta(theta): return np.sin(theta)

# Define the initial positions and velocities of the planets
Cartesian_position = distance_of_planets*np.array([cos_theta(theta), sin_theta(theta), 0*distance_of_planets]) #xyz Cartesian coordinates
Cartesian_velocity = velocity_of_planets*np.array([-sin_theta(theta), cos_theta(theta), 0*velocity_of_planets]) #uvw Cartesian velocities

# Set the number of asteroids and their properties
number_of_asteroids = 100 # number of asteroids
x_ast = Cartesian_position[0][-1]/2*(1+(np.random.rand(100)-0.5)*0.1)
y_ast = Cartesian_position[0][-1]/2*np.sqrt(3)*(1+(np.random.rand(100)-0.5)*0.1)
y_flag = np.random.rand(100)>0.5 # How random is the asteroid's position
y_ast = y_ast*(2*y_flag-1) 

# Asteriod initial conditions
m_ast = rand(number_of_asteroids)*1e20 # asteroid mass
r_ast = np.sqrt(x_ast**2+y_ast**2) # asteroid distance from Jupiter
v_ast = np.sqrt(G*3.32e5*ME/r_ast)  # asteroid velocity sqrt(GM/R)
theta = rand(number_of_asteroids)*np.pi*2 # random initial angle for the asteroids
phi = (rand(number_of_asteroids)-0.5)*0.3     # random small inclination shift

def cos_theta(): return x_ast/r_ast
def sin_theta(): return y_ast/r_ast
def cos_phi(phi): return np.cos(phi)
def sin_phi(phi): return np.sin(phi)

asteriod_pos = np.array([x_ast, y_ast, sin_phi(phi)]) # Cartesian coordinates of the asteroids
asteriod_velocity = v_ast*np.array([-sin_theta()*cos_phi(phi), cos_theta()*cos_phi(phi), sin_phi(phi)]) # Cartesian velocities of the asteroids

N = 10000 # number of time steps
dt = 3600*50 # Overall run time (50 hours)
ts =  np.arange(0,N*dt,dt)
planet_pos_array,asteriod_pos_array = [],[] # Arrays to store the positions of the planets and the asteroids

# Calculate the positions of the planets and the asteroids using Verlet integration
for _ in ts:
    xyz_ij = (Cartesian_position.reshape(3,1,len(mass_of_planets))-Cartesian_position.reshape(3,len(mass_of_planets),1)) # 
    r_ij = np.sqrt(np.sum(xyz_ij**2,0))
    xyza_ij = (Cartesian_position.reshape(3,1,len(mass_of_planets))-asteriod_pos.reshape(3,number_of_asteroids,1))
    ra_ij = np.sqrt(np.sum(xyza_ij**2,0))   
    for j in range(len(mass_of_planets)):
        for i in range(len(mass_of_planets)):
            if i!=j :
                Cartesian_velocity[:,i] += mass_of_planets[j]*xyz_ij[:,i,j]*dt/r_ij[i,j]**3
        for i in range(number_of_asteroids):
            asteriod_velocity[:,i] += mass_of_planets[j]*xyza_ij[:,i,j]*dt/ra_ij[i,j]**3    
    Cartesian_position += Cartesian_velocity*dt
    asteriod_pos += asteriod_velocity*dt
    planet_pos_array.append(Cartesian_position.tolist())
    asteriod_pos_array.append(asteriod_pos.tolist())
xyzs = np.array(planet_pos_array).transpose(2,1,0)
xyzas = np.array(asteriod_pos_array).transpose(2,1,0)

# Plot the planets and the asteroids (parameters)
name = "jupiter_asteriods.gif"
fig = plt.figure(figsize=(10,10))
ax = fig.add_subplot(projection='3d')
ax.grid()
ax.set_xlim3d([-5.5*RE,5.5*RE])
ax.set_ylim3d([-5.5*RE,5.5*RE])
ax.set_zlim3d([-5.5*RE,5.5*RE])
traces = [ax.plot([],[],[],'-', lw=0.5)[0] for _ in range(len(mass_of_planets))]
pts = [ax.plot([],[],[],marker='o')[0] for _ in range(len(mass_of_planets))]
pt_asts = [ax.plot([],[],[],marker='.',lw=0.2)[0] for _ in range(number_of_asteroids)]

# Animation step 
def animate(n):
    for i in range(len(mass_of_planets)):
        xyz = xyzs[i]
        traces[i].set_data(xyz[0,:n],xyz[1,:n])
        traces[i].set_3d_properties(xyz[2,:n])
        pts[i].set_data(xyz[0,n],xyz[1,n])
        pts[i].set_3d_properties(xyz[2,n])
        
    for i in range(number_of_asteroids):
        pt_asts[i].set_data(xyzas[i,0,n],xyzas[i,1,n])
        pt_asts[i].set_3d_properties(xyzas[i,2,n])
    return traces+pts+pt_asts
ani = animation.FuncAnimation(fig, animate, range(1,N,100), interval=10, blit=True)
plt.show()
ani.save(name)
