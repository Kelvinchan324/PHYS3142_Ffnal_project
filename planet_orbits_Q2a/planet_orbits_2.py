# Title: Planetary Orbits of Mercury, Earth, and Mars using equations of motion (PHYS3142 final project Q2b)
# Description: This code calculates the orbital period of Mercury, Earth, and Mars using Equations of Motion and also the data from NASA.
# This code will give more accurate results than the previous code as it uses the exact equations of motion.
# Author:  Kelvin Chan (ckchancd) SID: 20588400

import numpy as np
import matplotlib.pyplot as plt

# Constants 
G = 6.6738e-11  # m^3 kg^(-1) s^(-2)
M_solar = 1.9891e30  # kg

# Planet data from https://nssdc.gsfc.nasa.gov/planetary/factsheet/
planet_data = {
    'Mercury': {
        'mass': 3.3e23,     # kg
        'Perihelion': 46.0e9, # m
        'Aphelion' : 69.8e9, # m
        'eccentricity': 0.206,
    },
    'Earth': {
        'mass': 5.97e24,    # kg
        'Perihelion': 147.1e9, # m
        'Aphelion' : 152.1e9, # m
        'eccentricity': 0.0167,
    },
    'Mars': {
        'mass': 6.42e23,    # kg
        'Perihelion': 206.7e9, # m
        'Aphelion' : 249.3e9, # m
        'eccentricity': 0.0934,
        
    }
}

# Simulation parameters
num_steps = 10000
dt = 10000  # seconds

def orbital_period(semi_major_axis, mass1, mass2):
    T_squared = (4 * np.pi**2 * semi_major_axis**3) / (G * (mass1 + mass2))
    T = np.sqrt(T_squared)
    return T

# Arrays for storing positions
positions = {planet: np.zeros((num_steps, 2)) for planet in planet_data}
 
# Simulation loop
for planet, data in planet_data.items():
    mass = data['mass']
    per = data['Perihelion'] 
    aph = data['Aphelion']
    semi_major_axis = (per + aph)/2 # semi major axis is (Perihelion + Aphelion)/2
    ecc = data['eccentricity']
   
    
    # Initial conditions
    theta = np.linspace(0, 2*np.pi, num_steps)
    distance_to_sun = semi_major_axis * (1 - ecc**2) / (1 + ecc * np.cos(theta))
    
    positions[planet][:, 0] = distance_to_sun * np.cos(theta)
    positions[planet][:, 1] = distance_to_sun * np.sin(theta)
    
    period = orbital_period(semi_major_axis, M_solar, mass)
    data['orbital_period'] = period


for planet, data in planet_data.items():
    print(f"{planet}'s orbital period: {data['orbital_period'] / (60 * 60 * 24)} days")

# Plotting the orbits
plt.figure(figsize=(8, 8))
for planet, pos in positions.items():
    plt.plot(pos[:, 0], pos[:, 1], label=planet)

plt.plot(0, 0, 'o', color='yellow', label='Sun')
plt.title('Orbits of Mercury, Earth, and Mars around the Sun')
plt.xlabel('x (x^11 m)')
plt.ylabel('y (y^11 m)')
plt.legend()
plt.axis('equal')
plt.grid(True)
plt.show()


#  RESULTS:
# Mercury's orbital period: 87.93647101844257 days
# Earth's orbital period: 365.21445801379605 days
# Mars's orbital period: 687.1529634495406 days
