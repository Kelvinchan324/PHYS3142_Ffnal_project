import numpy as np
import matplotlib.pyplot as plt

# Define constants
G = 6.67408e-11  # Gravitational constant
M_sun = 1.989e30  # Mass of the Sun
M_jupiter = 5.97237e24  # Mass of Jupiter
M_asteroid = 1e10  # Mass of the asteroid
R_jupiter = 7.1492e10  # Radius of Jupiter
R_asteroid = 1e5  # Radius of the asteroid
L4 = 1.5e11  # Distance from Jupiter to the L4 stable point
dt = 0.01  # Time step
tmax = 1000  # Maximum time

# Define initial conditions
x0 = R_jupiter + L4  # Initial position of the asteroid
y0 = 0  # Initial position of the asteroid
vx0 = 0  # Initial velocity of the asteroid
vy0 = 0  # Initial velocity of the asteroid

# Define functions for calculating the acceleration and energy
def acceleration(x, y):
    r = np.sqrt(x**2 + y**2)
    ax = -G*M_sun*(x - M_jupiter)/r**3
    ay = -G*M_sun*(y - M_jupiter)/r**3
    return ax, ay

def energy(x, y, vx, vy):
    r = np.sqrt(x**2 + y**2)
    E = 0.5*vx**2 + 0.5*vy**2 - G*M_sun/r
    return E

# Define function for performing the Bulirsch-Stoer extrapolation
def bulirsch_stoer(x, y, vx, vy, h):
    r = np.array([x, y])
    v = np.array([vx, vy])
    a = np.array(acceleration(x, y))
    k1 = h * v
    l1 = h * a
    k2 = h * (v + 0.5*l1)
    l2 = h * np.array(acceleration(x + 0.5*k1[0], y + 0.5*k1[1]))
    k3 = h * (v + 0.5*l2)
    l3 = h * np.array(acceleration(x + 0.5*k2[0], y + 0.5*k2[1]))
    k4 = h * (v + l3)
    l4 = h * np.array(acceleration(x + k3[0], y + k3[1]))
    k5 = h * (v + 0.5*(l1 + l4))
    l5 = h * np.array(acceleration(x + 0.5*(k1[0] + k4[0]), y + 0.5*(k1[1] + k4[1])))
    k6 = h * (v + (l1 - 2*l2 + 2*l3 - l4) / 5)
    l6 = h * np.array(acceleration(x + (k1[0] - 2*k2[0] + 2*k3[0] - k4[0]) / 5, y + (k1[1] - 2*k2[1] + 2*k3[1] - k4[1]) / 5))
    xnew = x + (k1[0] + 4*k5[0] + k6[0]) / 6
    ynew = y + (k1[1] + 4*k5[1] + k6[1]) / 6
    vnew = v + (l1 + 4*l5 + l6) / 6
    return xnew, ynew, vnew[0], vnew[1]

# Initialize arrays to store the trajectory
t = np.arange(0, tmax, dt)
x = np.zeros_like(t)
y = np.zeros_like(t)
vx = np.zeros_like(t)
vy = np.zeros_like(t)
E = np.zeros_like(t)

# Set initial conditions
x[0] = x0
y[0] = y0
vx[0] = vx0
vy[0] = vy0
E[0] = energy(x[0], y[0], vx[0], vy[0])

# Perform the numerical integration using the Bulirsch-Stoer method
for i in range(len(t)-1):
    h = dt
    xprev = x[i]
    yprev = y[i]
    vxprev = vx[i]
    vyprev = vy[i]
    xnew, ynew, vxnew, vynew = bulirsch_stoer(xprev, yprev, vxprev, vyprev, h)
    while True:
        h /= 2
        xprev = xnew
        yprev = ynew
        vxprev = vxnew
        vyprev = vynew
        xnew, ynew, vxnew, vynew = bulirsch_stoer(xprev, yprev, vxprev, vyprev, h)
        xextrapol = 2*xnew - xprev
        yextrapol = 2*ynew - yprev
        vxextrapol = 2*vxnew - vxprev
        vyextrapol = 2*vynew - vyprev
        xerr = (xextrapol - xnew) / 30
        yerr = (yextrapol - ynew) / 30
        vxerr = (vxextrapol - vxnew) / 30
        vyerr = (vyextrapol - vynew) / 30
        error = np.sqrt(xerr**2 + yerr**2 + vxerr**2 + vyerr**2)
        if error < 1e-10:
            break
    x[i+1] = xnew
    y[i+1] = ynew
    vx[i+1] = vxnew
    vy[i+1] = vynew
    E[i+1] = energy(x[i+1], y[i+1], vx[i+1], vy[i+1])

# Plot the results
plt.figure()
plt.plot(x, y, label='Asteroid')
plt.plot(R_jupiter, 0, 'o', label='Jupiter')
plt.legend()
plt.show()

plt.figure()
plt.plot(t, E, label='Energy')
plt.legend()
plt.show()