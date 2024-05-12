import numpy as np
from numpy.random import rand
import matplotlib.pyplot as plt
from matplotlib import animation

# Define constants
au = 1.496e11  # Astronomical unit
G = 6.67e-11  # Gravitational constant
R_jupiter_sun = 5.2  # Jupiter's distance from the Sun (AU)
M_jupiter = 1.898e27  # Mass of Jupiter
M_sun = 1.989e30  # Mass of the Sun

distance = 1.496e11  # Earth's distance from the Sun
M_earth = 5.965e24  # Mass of the Earth
# Define angles


m = np.array([3.32e5,0.055,0.815,1,0.107,317.8])*M_earth*G
r = np.array([0,0.387,0.723,1,1.524,5.203])*distance
v = np.array([0,47.89,35.03,29.79,24.13,13.06])*1000
theta = rand(len(m))*np.pi*2
theta[-1] = 0   # initial position of Jupiter is on x-axis (theta=0)
cTheta,sTheta = np.cos(theta), np.sin(theta)
xyz = r*np.array([cTheta, sTheta, 0*r])     # posistion array
uvw = v*np.array([-sTheta, cTheta, 0*v])    # velocity array
number_of_asteriods = 100 # number of asteroids

# Generate random asteroid positions
x_ast = xyz[0][-1]/2*(1+(np.random.rand(100)-0.5)*0.1) # x position of asteroids
y_ast = xyz[0][-1]/2*np.sqrt(3)*(1+(np.random.rand(100)-0.5)*0.1) # y position of asteroids
y_flag = np.random.rand(100)>0.5 
y_ast = y_ast*(2*y_flag-1)
m_ast = rand(number_of_asteriods)*1e20
r_ast = np.sqrt(x_ast**2+y_ast**2)
v_ast = np.sqrt(G*3.32e5*M_earth/r_ast)  # velocity of asteroids (sqrt(G*M/r)
theta = rand(number_of_asteriods)*np.pi*2
phi = (rand(number_of_asteriods)-0.5)*0.3     # random small shifts for asteroids

cTheta,sTheta = x_ast/r_ast, y_ast/r_ast # 
cPhi,sPhi = np.cos(phi),np.sin(phi) # 
xyza = np.array([x_ast, y_ast, sPhi])
uvwa = v_ast*np.array([-sTheta*cPhi, cTheta*cPhi, sPhi])


name = "solar1.gif"
fig = plt.figure(figsize=(10,10))
# ax = fig.add_subplot() #
ax = fig.add_subplot(projection='3d') #
ax.grid() # add grid
ax.set_xlim3d([-5.5*distance,5.5*distance]) # set x limits of the graph
ax.set_ylim3d([-5.5*distance,5.5*distance]) # set y limits of the graph
ax.set_zlim3d([-5.5*distance,5.5*distance]) # set z limits of the graph

# ax.set_xlim([-5.5*distance,5.5*distance]) # set x limits of the graph
# ax.set_ylim([-5.5*distance,5.5*distance]) # set y limits of the graph
# # ax.set_zlim([-5.5*distance,5.5*distance]) # set z limits of the graph
traces = [ax.plot([],[],[],'-', lw=0.5)[0] for _ in range(len(m))] # plotting orbits
pts = [ax.plot([],[],[],marker='o')[0] for _ in range(len(m))] # plotting planets
pt_asts = [ax.plot([],[],[],marker='.',lw=0.2)[0] for _ in range(number_of_asteriods)] # plotting asteroids

N = 10000 # number of time steps
dt = 3600*50 # time step
ts =  np.arange(0,N*dt,dt)
xyzs,xyzas = [],[]


for _ in ts:
    xyz_ij = (xyz.reshape(3,1,len(m))-xyz.reshape(3,len(m),1))
    r_ij = np.sqrt(np.sum(xyz_ij**2,0))
    xyza_ij = (xyz.reshape(3,1,len(m))-xyza.reshape(3,number_of_asteriods,1))
    ra_ij = np.sqrt(np.sum(xyza_ij**2,0))   
    for j in range(len(m)):
        for i in range(len(m)):
            if i!=j :
                uvw[:,i] += m[j]*xyz_ij[:,i,j]*dt/r_ij[i,j]**3
        for i in range(number_of_asteriods):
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
    for i in range(number_of_asteriods):
        pt_asts[i].set_data(xyzas[i,0,n],xyzas[i,1,n])
        pt_asts[i].set_3d_properties(xyzas[i,2,n])
    return traces+pts+pt_asts

# Plotting the animation 
ani = animation.FuncAnimation(fig, animate, range(1,N,100), interval=10, blit=True)
plt.show()

# ani.save(name)