<div align="center">

# PHYS 3142 — Computational Methods in Physics

*Gravitational N-body orbital mechanics in Python: RK4 planetary orbits, 6 periodic planar three-body choreographies, and 3D Jupiter Lagrange-point asteroid camps.*

[![COURSE](https://img.shields.io/badge/HKUST-PHYS%203142%20FINAL%20PROJECT-0EA5E9?style=for-the-badge)](#project-overview)
[![INTEGRATORS](https://img.shields.io/badge/NUMERICS-RK4%20%C2%B7%20VERLET%20%C2%B7%20KEPLER-7C3AED?style=for-the-badge&logo=python&logoColor=white)](#project-overview)
[![HIGHLIGHTS](https://img.shields.io/badge/ANIMATIONS-9%20ORBIT%20GIFS-10B981?style=for-the-badge)](#highlights)
[![LICENSE](https://img.shields.io/badge/LICENSE-MIT-3B82F6?style=for-the-badge)](LICENSE)

</div>

---

**Author:** Kelvin Chan Chi Kit ([Website](https://kelvinchanchikit.com/) · [GitHub](https://github.com/Kelvinchan324))  
**Course:** PHYS 3142 — Computational Methods in Physics, Department of Physics, HKUST

Numerical modeling, ODE integration, and animated visualization of **gravitational N-body orbital mechanics** in Python. This project explores three progressively richer celestial mechanics problems — from Keplerian two-body planetary motion, to chaotic and periodic three-body choreographies, to 2D and 3D simulations of Jupiter's Lagrange-point asteroid camps.

---

## Highlights

| Periodic 3-Body: Figure-8 | Periodic 3-Body: Broucke A2 | 3D Jupiter Asteroid Camps (L4 / L5) |
| :---: | :---: | :---: |
| ![Figure-8 3-Body Orbit](assets/previews/case3_figure8.gif) | ![Broucke A2 3-Body Orbit](assets/previews/case4_broucke_a2.gif) | ![3D Jupiter Trojans and Greeks](assets/previews/jupiter_asteroids_3d.gif) |

---

## Project Overview

| Section | Physics Problem | Numerical / Analytical Methods | Main Scripts |
| :--- | :--- | :--- | :--- |
| **Q2a** | Inner Solar System planetary orbits (Mercury, Earth, Mars) | 4th-order Runge-Kutta (RK4) integration & analytical Keplerian equations with NASA factsheet parameters | [`planetary_orbits_rk4.py`](q2a_planetary_orbits/planetary_orbits_rk4.py), [`planetary_orbits_kepler.py`](q2a_planetary_orbits/planetary_orbits_kepler.py) |
| **Q2b** | Planar three-body problem (6 classical periodic orbits) | Explicit Euler vs. RK4 interactive animator + `scipy.integrate.solve_ivp` (`RK45`) initial-condition search | [`three_body_animated.py`](q2b_three_body/three_body_animated.py), [`figure8_ic_search.py`](q2b_three_body/figure8_ic_search.py) |
| **Q2c** | Jupiter Lagrange points ($L_3, L_4, L_5$) & asteroid camps | Symplectic Verlet (kick-drift) N-body integration in 2D, 3D inclined space, and full Solar System | [`jupiter_asteroids_2d.py`](q2c_jupiter_asteroids/jupiter_asteroids_2d.py), [`jupiter_asteroids_3d.py`](q2c_jupiter_asteroids/jupiter_asteroids_3d.py), [`solar_system_asteroids_2d.py`](q2c_jupiter_asteroids/solar_system_asteroids_2d.py) |

---

## Part 1 (Q2a) — Planetary Orbits: Mercury, Earth & Mars

### What I Did
1. **Numerical Integration (`planetary_orbits_rk4.py`):** Integrated Newton's law of universal gravitation for Mercury, Earth, and Mars around the Sun over a 10-year window ($h = 3600\text{ s}$) using a 4th-order Runge-Kutta integrator, then measured each planet's orbital period from zero-crossings of its polar angle $\theta = \operatorname{atan2}(y, x)$.
2. **Exact Keplerian Model (`planetary_orbits_kepler.py`):** Used perihelion, aphelion, eccentricity, and mass data from the [NASA Planetary Fact Sheet](https://nssdc.gsfc.nasa.gov/planetary/factsheet/) to evaluate the exact elliptical orbit equation

$$r(\theta) = \frac{a(1 - e^2)}{1 + e\cos\theta}, \qquad T = 2\pi\sqrt{\frac{a^3}{G(M_\odot + m)}}$$

### Orbit Plots & Computed Periods

| Numerical RK4 Integration | Analytical Keplerian Orbits (NASA Data) |
| :---: | :---: |
| ![Numerical RK4 Planetary Orbits](q2a_planetary_orbits/figures/planetary_orbits_rk4.png) | ![Analytical Keplerian Planetary Orbits](q2a_planetary_orbits/figures/planetary_orbits_kepler.png) |

| Planet | Semi-Major Axis $a$ | Eccentricity $e$ | Computed Period (`planetary_orbits_kepler.py`) | NASA Reference | Relative Error |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Mercury** | $5.79 \times 10^{10}\text{ m}$ | 0.2060 | **87.94 days** | 87.97 days | 0.03% |
| **Earth** | $1.496 \times 10^{11}\text{ m}$ | 0.0167 | **365.21 days** | 365.25 days | 0.01% |
| **Mars** | $2.280 \times 10^{11}\text{ m}$ | 0.0934 | **687.15 days** | 686.98 days | 0.02% |

---

## Part 2 (Q2b) — The Planar Three-Body Problem

### What I Did
Built an interactive simulator and GIF animator ([`three_body_animated.py`](q2b_three_body/three_body_animated.py)) for three equal-mass solar bodies ($M = M_\odot = 1.989 \times 10^{30}\text{ kg}$, scale radius $R = 10^{13}\text{ m}$) supporting both **Euler's method** and **4th-order Runge-Kutta (RK4)**. The solver implements **6 classical periodic planar three-body solutions**, ranging from analytic collinear/Lagrange configurations to delicate numerical choreographies and Broucke resonance families.

I also built [`figure8_ic_search.py`](q2b_three_body/figure8_ic_search.py) using `scipy.integrate.solve_ivp` (`RK45`) to experiment with automated initial-condition searches for closed periodic orbits.

### Animated Periodic Three-Body Solutions

| Case 1: Euler Central-Stationary | Case 2: Circular Lagrange | Case 3: Figure-8 Choreography |
| :---: | :---: | :---: |
| ![Case 1 Euler Orbit](assets/previews/case1_euler.gif) | ![Case 2 Circular Lagrange](assets/previews/case2_circular.gif) | ![Case 3 Figure-8 Orbit](assets/previews/case3_figure8.gif) |
| Two stars orbit a stationary central star ($v_1 = \sqrt{\frac{5}{4}\frac{GM}{R}}$). [Full GIF](q2b_three_body/animations/Case1_Euler_Euler.gif) | Three stars at equilateral vertices rotating along a shared circle. [Full GIF](q2b_three_body/animations/Case2_Circular_Euler.gif) | All three stars chase one another along a single figure-8 curve. [Full GIF](q2b_three_body/animations/Case3_Figure8_Euler.gif) |

| Case 4: Broucke A2 | Case 5: Broucke A12 | Case 6: Broucke A15 |
| :---: | :---: | :---: |
| ![Case 4 Broucke A2](assets/previews/case4_broucke_a2.gif) | ![Case 5 Broucke A12](assets/previews/case5_broucke_a12.gif) | ![Case 6 Broucke A15](assets/previews/case6_broucke_a15.gif) |
| Symmetric outer ring enveloping an inner two-body rosette braid. [Full GIF](q2b_three_body/animations/Case4_Broucke_A2_Euler.gif) | Interlocking three-lobed periodic resonance. [Full GIF](q2b_three_body/animations/Case5_Broucke_A12_Euler.gif) | Wide asymmetric looping Broucke resonance. [Full GIF](q2b_three_body/animations/Case6_Broucke_A15_Euler.gif) |

> **Numerical Observation:** Because explicit Euler is non-symplectic and first-order, long integrations accumulate subtle secular energy drift (visible as slight widening of closed traces over multiple orbits in the Euler GIFs), motivating higher-order RK4 and symplectic Verlet integration in Part 3.

---

## Part 3 (Q2c) — Jupiter Lagrange Points & Asteroid Camps

### What I Did
Simulated the gravitational interaction of the Sun, Jupiter (and inner/outer planets), and **300 test asteroids** (neglecting mutual asteroid gravity) using a **Verlet / symplectic kick-drift integrator** (`dt = 3 days` over `20,000` steps $\approx 164$ years in 2D; `dt = 50 hours` over `10,000` steps in 3D).

Asteroids are initialized with small random perturbations around three co-orbital Lagrange regions relative to Jupiter:
- **Trojan Camp (Green · $L_4$):** Leading Jupiter by $+60^\circ$ — dynamically **stable** triangular equilibrium; asteroids stay bound and librate around $L_4$.
- **Greek Camp (Blue · $L_5$):** Trailing Jupiter by $-60^\circ$ — dynamically **stable** triangular equilibrium; asteroids stay clustered around $L_5$.
- **Hilda Group (Red · $L_3$):** Opposite Jupiter at $180^\circ$ — **unstable** collinear saddle point; asteroids drift and spread along the orbital ring rather than remaining tightly localized.

### Animated Asteroid Camp Simulations

| 2D Sun–Jupiter Asteroid Camps ($L_3, L_4, L_5$) | 3D Inclined Solar System + Trojans & Greeks | Multi-Planet Solar System (Venus → Uranus) |
| :---: | :---: | :---: |
| ![2D Jupiter Asteroid Camps](assets/previews/jupiter_asteroids_2d.gif) | ![3D Jupiter Asteroid Camps](assets/previews/jupiter_asteroids_3d.gif) | ![Whole Solar System with Asteroid Camps](assets/previews/whole_solar_system.gif) |
| 300 asteroids split across **Trojans** (green), **Greeks** (blue), and **Hildas** (red) over ~164 years. [Full GIF](q2c_jupiter_asteroids/animations/jupiter_asteroids_2d.gif) | 3D extension with Mercury, Venus, Earth, Mars, Jupiter, and 100 inclined $L_4$/$L_5$ asteroids. [Full GIF](q2c_jupiter_asteroids/animations/jupiter_asteroids_3d.gif) | Extended 2D N-body view including Venus, Earth, Mars, Jupiter + 300 asteroids, Saturn, and Uranus. [Full GIF](q2c_jupiter_asteroids/animations/whole_solar_system.gif) |

---

## Repository Structure

```text
PHYS3142_Ffnal_project/
├── README.md
├── requirements.txt
├── assets/
│   └── previews/                         # Web-optimized GIF previews rendered in this README
│       ├── case1_euler.gif
│       ├── case2_circular.gif
│       ├── case3_figure8.gif
│       ├── case4_broucke_a2.gif
│       ├── case5_broucke_a12.gif
│       ├── case6_broucke_a15.gif
│       ├── jupiter_asteroids_2d.gif
│       ├── jupiter_asteroids_3d.gif
│       └── whole_solar_system.gif
├── q2a_planetary_orbits/                 # Part 1: Inner Solar System orbits
│   ├── planetary_orbits_rk4.py           # Numerical RK4 orbit solver & period finder
│   ├── planetary_orbits_kepler.py        # Analytical Keplerian orbits (NASA factsheet data)
│   └── figures/
│       ├── planetary_orbits_rk4.png
│       └── planetary_orbits_kepler.png
├── q2b_three_body/                       # Part 2: Periodic planar 3-body simulations
│   ├── three_body_animated.py            # Interactive 6-case Euler / RK4 animator
│   ├── figure8_ic_search.py              # SciPy RK45 periodic initial-condition explorer
│   └── animations/                       # Full-resolution original GIFs (Cases 1–6)
├── q2c_jupiter_asteroids/                # Part 3: Jupiter Lagrange-point asteroid camps
│   ├── jupiter_asteroids_2d.py           # 2D Sun–Jupiter + 300 Trojans/Greeks/Hildas
│   ├── jupiter_asteroids_3d.py           # 3D inner planets + Jupiter + 100 inclined asteroids
│   ├── solar_system_asteroids_2d.py      # Multi-planet Solar System (Venus to Uranus) + asteroids
│   └── animations/                       # Full-resolution original GIFs
└── experiments/                          # Earlier development drafts & method prototypes
    ├── three_body_initial_draft.py
    ├── bulirsch_stoer_jupiter_draft.py
    ├── jupiter_asteroids_bs_prototype.py
    ├── jupiter_asteroids_2d_short.py
    └── jupiter_asteroids_2d_short.gif
```

---

## How to Run

### 1. Install Dependencies
```bash
pip install -r requirements.txt
```

### 2. Run the Simulations
```bash
# Q2a — Planetary orbits (Mercury, Earth, Mars)
python q2a_planetary_orbits/planetary_orbits_rk4.py
python q2a_planetary_orbits/planetary_orbits_kepler.py

# Q2b — Interactive 3-Body Problem (prompts for Case 1–6 and 0=Euler / 1=RK4)
python q2b_three_body/three_body_animated.py

# Q2c — Jupiter Lagrange-point asteroid camps
python q2c_jupiter_asteroids/jupiter_asteroids_2d.py
python q2c_jupiter_asteroids/jupiter_asteroids_3d.py
python q2c_jupiter_asteroids/solar_system_asteroids_2d.py
```

---

## References
- NASA Goddard Space Flight Center, [*Planetary Fact Sheet*](https://nssdc.gsfc.nasa.gov/planetary/factsheet/)
- M. Šuvakov & V. Dmitrašinović, *Three Classes of Newtonian Three-Body Planar Periodic Orbits* (Figure-8 initial conditions)
- R. Reusser, [*Periodic Planar Three-Body Orbits*](https://observablehq.com/@rreusser/periodic-planar-three-body-orbits) (Broucke A2, A12, A15 initial conditions)
