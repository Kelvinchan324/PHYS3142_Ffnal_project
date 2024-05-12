import numpy as np
from numpy.random import rand
import matplotlib.pyplot as plt
from matplotlib import animation

# Define constants
au = 1.496e11  # Astronomical unit
G = 6.67e-11  # Gravitational constant

#Define the o=parameters of Jupiter
R_jupiter_sun = 5.2  # Jupiter's distance from the Sun (AU)
M_jupiter = 1.898e27  # Mass of Jupiter
v_jupiter = 13.06e3  # Velocity of Jupiter (m/s)

M_sun = 1.989e30  # Mass of the Sun

distance = 1.496e11  # Earth's distance from the Sun
M_earth = 5.965e24  # Mass of the Earth
# Arrays storing the masses, distances, and velocities of the planets
# m = np.array([3.32e5,0.055,0.815,1,0.107,317.8])*M_earth*G
# r = np.array([0,0.387,0.723,1,1.524,5.203])*distance
# v = np.array([0,47.89,35.03,29.79,24.13,13.06])*1000
# theta = rand(len(m))*np.pi*2 # random angles for the planets
# cTheta,sTheta = np.cos(theta), np.sin(theta)

# random angle for Jupiter
theta_jupiter = np.pi*2*np.random.rand(1)
theta_jupiter[-1] = 0   # initial position of Jupiter is on x-axis (theta=0)
cos_theta = np.cos(theta_jupiter)
sin_theta = np.sin(theta_jupiter)

xyz = R_jupiter_sun*np.array([cos_theta, sin_theta, 0*R_jupiter_sun])     # posistion array
uvw = v_jupiter*np.array([-sin_theta, cos_theta, 0*v_jupiter])    # velocity array
number_of_asteriods = 100 # number of asteroids

# Generate random asteroid positions
x_ast = xyz[0][-1]/2*(1+(np.random.rand(100)-0.5)*0.1) # x position of asteroids
y_ast = xyz[0][-1]/2*np.sqrt(3)*(1+(np.random.rand(100)-0.5)*0.1) # y position of asteroids
y_flag = np.random.rand(100)>0.5 # random flag for y position
y_ast = y_ast*(2*y_flag-1) # random y position of asteroids

# Generate random asteroid mass & velocities
m_ast = rand(number_of_asteriods)*1e20 # random mass of asteroids
r_ast = np.sqrt(x_ast**2+y_ast**2) # distance of asteroids from the Sun
v_ast = np.sqrt(G*3.32e5*M_earth/r_ast)  # velocity of asteroids (sqrt(G*M/r)
theta = rand(number_of_asteriods)*np.pi*2 # random angles for the asteroids
phi = (rand(number_of_asteriods)-0.5)*0.3     # random small shifts for asteroids

cos_theta =x_ast/r_ast
sin_theta = y_ast/r_ast 
cos_phi = np.cos(phi)
sin_phi = np.sin(phi)

#Define the position and velocity array for the asteroids
pos_array = np.array([x_ast, y_ast, sin_phi]) # position array of asteroids
veolcity_array = v_ast*np.array([-sin_theta*cos_phi, cos_theta*cos_phi, sin_phi]) # velocity array of asteroids

# cTheta,sTheta = x_ast/r_ast, y_ast/r_ast # 
# # cPhi,sPhi = np.cos(phi),np.sin(phi) # 
# xyza = np.array([x_ast, y_ast, sPhi]) # position array of asteroids
# uvwa = v_ast*np.array([-sTheta*cPhi, cTheta*cPhi, sPhi]) # velocity array of asteroids

# Plotting figure parameters
fig = plt.figure(figsize=(10,10))
ax = fig.add_subplot() #
ax.grid() # add grid
ax.set_xlim([-5.5*distance,5.5*distance]) # set x limits of the graph
ax.set_ylim([-5.5*distance,5.5*distance]) # set y limits of the graph
traces = [ax.plot([],[],'-', lw=0.5)[0] for _ in range(1)] # plotting orbits
pts = [ax.plot([],[],marker='o')[0] for _ in range(1)] # plotting planets
pt_asts = [ax.plot([],[],marker='.',lw=0.2)[0] for _ in range(number_of_asteriods)] # plotting asteroids

name = "solar1.gif"
# fig = plt.figure(figsize=(10,10))
# # ax = fig.add_subplot() #
# ax = fig.add_subplot(projection='3d') #
# ax.grid() # add grid
# ax.set_xlim3d([-5.5*distance,5.5*distance]) # set x limits of the graph
# ax.set_ylim3d([-5.5*distance,5.5*distance]) # set y limits of the graph
# ax.set_zlim3d([-5.5*distance,5.5*distance]) # set z limits of the graph

# # ax.set_xlim([-5.5*distance,5.5*distance]) # set x limits of the graph
# # ax.set_ylim([-5.5*distance,5.5*distance]) # set y limits of the graph
# # # ax.set_zlim([-5.5*distance,5.5*distance]) # set z limits of the graph
# traces = [ax.plot([],[],[],'-', lw=0.5)[0] for _ in range(len(m))] # plotting orbits
# pts = [ax.plot([],[],[],marker='o')[0] for _ in range(len(m))] # plotting planets
# pt_asts = [ax.plot([],[],[],marker='.',lw=0.2)[0] for _ in range(number_of_asteriods)] # plotting asteroids

N = 10000 # number of time steps
dt = 3600*50 # time step
ts =  np.arange(0,N*dt,dt)
xyzs,xyzas = [],[]

# Calculate the gravitational forces between planets and asteroids using Verlet integration
for _ in ts:
    # Calculate the distance between jupiter and sun
    xyz_jupiter_sun = (xyz.reshape(3,1,1)-xyz.reshape(3,1,1)) # distance between jupiter and sun in Cartesian coordinates
    r_ij = np.sqrt(np.sum(xyz_jupiter_sun**2,0))
    
    # Calculate the distance between jupiter and asteroids
    xyza_jupiter = (xyz.reshape(3,1,1)-pos_array.reshape(3,1,number_of_asteriods)) # distance between jupiter and asteroids in Cartesian coordinates
    ra_ij = np.sqrt(np.sum(xyza_jupiter**2,0))
    
    # Update the velocities of jupiter due to gravitational forces
    uvw += M_sun*xyz_jupiter_sun*dt/r_ij**3
    # Update the velocities of the asteroids due to gravitational forces
    for i in range(number_of_asteriods):
        veolcity_array[:,i] += M_sun*xyza_jupiter[:,i]*dt/ra_ij[i]**3
        
    # Update the positions of jupiter and asteroids
    xyz += uvw*dt
    pos_array += veolcity_array*dt
    
    #Store the positions of jupiter and asteroids at each time step
    xyzs.append(xyz.tolist())
    xyzas.append(pos_array.tolist())
    
    # # Calculate the distance between each pair of planets
    # xyz_ij = (xyz.reshape(3,1,len(m))-xyz.reshape(3,len(m),1))
    # r_ij = np.sqrt(np.sum(xyz_ij**2,0))
    
    # # Calculate the distance between each planet and asteroid
    # xyza_ij = (xyz.reshape(3,1,len(m))-xyza.reshape(3,number_of_asteriods,1))
    # ra_ij = np.sqrt(np.sum(xyza_ij**2,0))   
    
    # # Update the velocities of the planets due to gravitational forces
    # for j in range(len(m)):
    #     for i in range(len(m)):
    #         if i!=j :
    #             uvw[:,i] += m[j]*xyz_ij[:,i,j]*dt/r_ij[i,j]**3
                
    # # Update the velocities of the asteroids due to gravitational forces
    # for j in range(len(m)):
    #     for i in range(number_of_asteriods):
    #         uvwa[:,i] += m[j]*xyza_ij[:,i,j]*dt/ra_ij[i,j]**3   
    
    # # Update the positions of the planets and asteroids
    # xyz += uvw*dt
    # xyza += uvwa*dt
    
    # # Store the positions of the planets and asteroids at each time step
    # xyzs.append(xyz.tolist())
    # xyzas.append(xyza.tolist())

# Convert the position lists to numpy arrays
xyzs = np.array(xyzs).transpose(2,1,0)
xyzas = np.array(xyzas).transpose(2,1,0)

# Define the animation function
def animate(n):
    # Update the positions and traces of the planets
    for i in range(1):
        xyz = xyzs[i]
        traces[i].set_data(xyz[0,:n],xyz[1,:n])
        traces[i].set_3d_properties(xyz[2,:n])
        pts[i].set_data(xyz[0,n],xyz[1,n])
        pts[i].set_3d_properties(xyz[2,n])
    
    # Update the positions of the asteroids
    for i in range(number_of_asteriods):
        pt_asts[i].set_data(xyzas[i,0,n],xyzas[i,1,n])
        pt_asts[i].set_3d_properties(xyzas[i,2,n])
    
    # Return the updated traces, points, and asteroid markers
    return traces+pts+pt_asts

# Plotting the animation 
ani = animation.FuncAnimation(fig, animate, range(1,N,100), interval=10, blit=True)
plt.show()

# ani.save(name)