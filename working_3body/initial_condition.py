import numpy as np

# This code is used to generate the initial conditions for the figure-8 orbit of the 3-body problem
# The initial conditions are then used to run the simulation in the 3_body_problem_animated.py file

# Define the function to calculate the derivatives of the positions and velocities
def f(t, y):
    # Unpack the positions and velocities
    x1, y1, x2, y2, x3, y3, vx1, vy1, vx2, vy2, vx3, vy3 = y
    
    # Calculate the distances between the bodies
    r12 = np.sqrt((x2 - x1)**2 + (y2 - y1)**2)
    r13 = np.sqrt((x3 - x1)**2 + (y3 - y1)**2)
    r23 = np.sqrt((x3 - x2)**2 + (y3 - y2)**2)
    
    # Calculate the derivatives of positions and velocities
    dx1dt = vx1
    dy1dt = vy1
    dx2dt = vx2
    dy2dt = vy2
    dx3dt = vx3
    dy3dt = vy3
    
    dvx1dt = (x2 - x1) / r12**3 + (x3 - x1) / r13**3
    dvy1dt = (y2 - y1) / r12**3 + (y3 - y1) / r13**3
    dvx2dt = (x1 - x2) / r12**3 + (x3 - x2) / r23**3
    dvy2dt = (y1 - y2) / r12**3 + (y3 - y2) / r23**3
    dvx3dt = (x1 - x3) / r13**3 + (x2 - x3) / r23**3
    dvy3dt = (y1 - y3) / r13**3 + (y2 - y3) / r23**3
    
    return np.array([dx1dt, dy1dt, dx2dt, dy2dt, dx3dt, dy3dt,dvx1dt, dvy1dt, dvx2dt, dvy2dt, dvx3dt, dvy3dt])


# Function to perform one step of the Runge-Kutta method
def rk4_step(t, y, dt):
    k1 = dt * f(t, y)
    k2 = dt * f(t + dt/2, y + k1/2)
    k3 = dt * f(t + dt/2, y + k2/2)
    k4 = dt * f(t + dt, y + k3)
    
    return y + (k1 + 2*k2 + 2*k3 + k4) / 3

# Set the initial guess conditions for the figure-8 orbit
# The initial conditions are based on the figure-8 orbit solution of the 3-body problem
x1_0 = 1.027
y1_0 = 0
x2_0 = -0.5135
y2_0 = 0.889
x3_0 = -0.5135
y3_0 = -0.889
vx_0 = 0
vy_0 = 0.001


# Combine the initial conditions into a single array
y0 = np.array([x1_0, y1_0, x2_0, y2_0, x3_0, y3_0,vx_0, vy_0, vx_0, vy_0, vx_0, vy_0])

# Set the time step and number of steps
dt = 1e100
num_steps = 10000

# Perform the integration using the Runge-Kutta method
t_values = np.linspace(0, dt*num_steps, num_steps+1)
y_values = np.zeros((num_steps+1, len(y0)))
y_values[0] = y0

for i in range(num_steps):
    t = t_values[i]
    y = y_values[i]
    y_values[i+1] = rk4_step(t, y, dt)

# Access the positions and velocities at each time step
x1_values = y_values[:, 0]
y1_values = y_values[:, 1]
x2_values = y_values[:, 2]
y2_values = y_values[:, 3]
x3_values = y_values[:, 4]
y3_values = y_values[:, 5]
vx1_values = y_values[:, 6]
vy1_values = y_values[:, 7]
vx2_values = y_values[:, 8]
vy2_values = y_values[:, 9]
vx3_values = y_values[:, 10]
vy3_values = y_values[:, 11]
