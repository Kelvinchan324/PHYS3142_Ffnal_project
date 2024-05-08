# import numpy as np
# import matplotlib.pyplot as plt

# # Constants
# G = 6.67430e-11  # Gravitational constant
# M_sun = 1.989e30  # Mass of the Sun
# M_jupiter = 1.898e27  # Mass of Jupiter

# # Initial conditions
# r_sun = np.array([0.0, 0.0])
# r_jupiter = np.array([5.2 * 1.496e11, 0])  # Distance of Jupiter from the Sun: 5.2 AU
# r_asteroids = np.random.uniform(low=4.5 * 1.496e11, high=5.5 * 1.496e11, size=(50, 2))

# v_sun = np.array([0.0, 0.0])
# v_jupiter = np.array([0, (2 * np.pi * r_jupiter[0]) / (11.86 * 365.25 * 24 * 60 * 60)])  # Jupiter's orbital velocity
# v_asteroids = np.zeros((50, 2))

# # Function to calculate gravitational force
# def gravitational_force(r1, r2, m1, m2):
#     r = r2 - r1
#     r_norm = np.linalg.norm(r)
#     return (G * m1 * m2 / r_norm**3) * r

# # Time parameters
# t_start = 0
# t_end = 20 * 365.25 * 24 * 60 * 60  # 20 years
# dt = 3600  # 1 hour
# num_steps = int((t_end - t_start) / dt)
# time = np.linspace(t_start, t_end, num_steps)

# # Perform the simulation
# positions_sun = np.zeros((num_steps, 2))
# positions_jupiter = np.zeros((num_steps, 2))
# positions_asteroids = np.zeros((num_steps, 50, 2))

# for i, t in enumerate(time):
#     positions_sun[i] = r_sun
#     positions_jupiter[i] = r_jupiter
#     positions_asteroids[i] = r_asteroids

#     # Calculate gravitational forces
#     force_sun = gravitational_force(r_sun, r_jupiter, M_sun, M_jupiter)
#     force_jupiter = -force_sun
#     force_asteroids = np.zeros_like(r_asteroids)

#     for j, r_ast in enumerate(r_asteroids):
#         force_asteroids[j] = gravitational_force(r_ast, r_sun, M_sun, 1)
#         force_asteroids[j] += gravitational_force(r_ast, r_jupiter, M_jupiter, 1)

#     # Update velocities and positions
#     v_sun += force_sun / M_sun * dt
#     v_jupiter += force_jupiter / M_jupiter * dt
#     v_asteroids += force_asteroids * dt

#     r_sun += v_sun * dt
#     r_jupiter += v_jupiter * dt
#     r_asteroids += v_asteroids * dt

# # Plotting
# plt.figure(figsize=(10, 10))
# plt.plot(positions_sun[:, 0], positions_sun[:, 1], 'o', label='Sun')
# plt.plot(positions_jupiter[:, 0], positions_jupiter[:, 1], 'o', label='Jupiter')
# plt.plot(positions_asteroids[:, :, 0], positions_asteroids[:, :, 1], 'o', markersize=1, label='Asteroids')
# plt.xlabel('X position')
# plt.ylabel('Y position')
# plt.title('Jupiter Lagrange Point Asteroids')
# plt.legend()
# plt.grid(True)
# plt.axis('equal')
# plt.show()

import numpy as np
from numpy.random import rand
import matplotlib.pyplot as plt
from matplotlib import animation

# Define constants
au = 1.496e11  # Astronomical unit
G = 6.67e-11  # Gravitational constant

M_sun = 1.989e30  # Mass of the Sun


au,G,RE,ME = 1.48e11,6.67e-11,1.48e11,5.965e24 
m = np.array([3.32e5,0.055,0.815,1,0.107,317.8])*ME*G
r = np.array([0,0.387,0.723,1,1.524,5.203])*RE
v = np.array([0,47.89,35.03,29.79,24.13,13.06])*1000
theta = rand(len(m))*np.pi*2
theta[-1] = 0   # initial position of Jupiter is on x-axis (theta=0)
cTheta,sTheta = np.cos(theta), np.sin(theta)
xyz = r*np.array([cTheta, sTheta, 0*r])     # posistion array
uvw = v*np.array([-sTheta, cTheta, 0*v])    # velocity array
N_ast = 100 # number of asteroids

# Generate random asteroid positions
x_ast = xyz[0][-1]/2*(1+(np.random.rand(100)-0.5)*0.1) # x position of asteroids
y_ast = xyz[0][-1]/2*np.sqrt(3)*(1+(np.random.rand(100)-0.5)*0.1) # y position of asteroids
y_flag = np.random.rand(100)>0.5 
y_ast = y_ast*(2*y_flag-1)
m_ast = rand(N_ast)*1e20
r_ast = np.sqrt(x_ast**2+y_ast**2)
v_ast = np.sqrt(G*3.32e5*ME/r_ast)  # velocity of asteroids (sqrt(G*M/r)
theta = rand(N_ast)*np.pi*2
phi = (rand(N_ast)-0.5)*0.3     # random small shifts for asteroids

cTheta,sTheta = x_ast/r_ast, y_ast/r_ast # 
cPhi,sPhi = np.cos(phi),np.sin(phi) # 
xyza = np.array([x_ast, y_ast, sPhi])
uvwa = v_ast*np.array([-sTheta*cPhi, cTheta*cPhi, sPhi])
name = "solar1.gif"
fig = plt.figure(figsize=(10,10))
ax = fig.add_subplot(projection='3d') #
ax.grid()
ax.set_xlim3d([-5.5*RE,5.5*RE]) # set x limits of the graph
ax.set_ylim3d([-5.5*RE,5.5*RE]) # set y limits of the graph
ax.set_zlim3d([-5.5*RE,5.5*RE]) # set z limits of the graph
traces = [ax.plot([],[],[],'-', lw=0.5)[0] for _ in range(len(m))] # plotting orbits
pts = [ax.plot([],[],[],marker='o')[0] for _ in range(len(m))] # plotting planets
pt_asts = [ax.plot([],[],[],marker='.',lw=0.2)[0] for _ in range(N_ast)] # plotting asteroids

N = 10000 # number of time steps
dt = 3600*50 # time step
ts =  np.arange(0,N*dt,dt)
xyzs,xyzas = [],[]
for _ in ts:
    xyz_ij = (xyz.reshape(3,1,len(m))-xyz.reshape(3,len(m),1))
    r_ij = np.sqrt(np.sum(xyz_ij**2,0))
    xyza_ij = (xyz.reshape(3,1,len(m))-xyza.reshape(3,N_ast,1))
    ra_ij = np.sqrt(np.sum(xyza_ij**2,0))   
    for j in range(len(m)):
        for i in range(len(m)):
            if i!=j :
                uvw[:,i] += m[j]*xyz_ij[:,i,j]*dt/r_ij[i,j]**3
        for i in range(N_ast):
            uvwa[:,i] += m[j]*xyza_ij[:,i,j]*dt/ra_ij[i,j]**3   
    xyz += uvw*dt
    xyza += uvwa*dt
    xyzs.append(xyz.tolist())
    xyzas.append(xyza.tolist())
xyzs = np.array(xyzs).transpose(2,1,0)
xyzas = np.array(xyzas).transpose(2,1,0)
def animate(n):
    for i in range(len(m)):
        xyz = xyzs[i]
        traces[i].set_data(xyz[0,:n],xyz[1,:n])
        traces[i].set_3d_properties(xyz[2,:n])
        pts[i].set_data(xyz[0,n],xyz[1,n])
        pts[i].set_3d_properties(xyz[2,n])
    for i in range(N_ast):
        pt_asts[i].set_data(xyzas[i,0,n],xyzas[i,1,n])
        pt_asts[i].set_3d_properties(xyzas[i,2,n])
    return traces+pts+pt_asts

# Plotting the animation 
ani = animation.FuncAnimation(fig, animate, range(1,N,100), interval=10, blit=True)
plt.show()

# ani.save(name)