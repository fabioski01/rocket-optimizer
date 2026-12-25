# Rocket optimizer

[![MATLAB](https://github.com/fabioski01/rocket-optimizer/actions/workflows/matlab.yml/badge.svg)](https://github.com/fabioski01/rocket-optimizer/actions/workflows/matlab.yml)

Finds the lightest three-stage rocket that can bring a 7 t payload to a 300 km orbit. It optimizes the size of the stages and the ascent trajectory together, in MATLAB or Octave.

Started as the final project of the TU Delft course ME46060, Engineering Optimization: Concepts and Applications, by Jan Canet and Fabio Meloni (2024). Completed in December 2026.

![Ascent of the optimized rocket](figures/trajectory.png)

## Results

The optimized rocket with four first-stage engines:

| | 1st stage | 2nd stage | 3rd stage |
|---|---|---|---|
| Diameter | 5.00 m | 5.00 m | 2.46 m |
| Length | 7.76 m | 10.90 m | 7.00 m |
| Wall thickness | 2.16 mm | 1.25 mm | 1.00 mm |
| Propellant | 93.3 t | 96.2 t | 4.7 t |

It has a structural mass of 6.3 t and a lift-off mass of 207.5 t. It arrives at 300 km in horizontal flight at 8.17 km/s, above the required 7.73 km/s.

Every extra engine adds about 0.8 t, because engines are heavy and the walls have to carry more thrust and air pressure:

| First-stage engines | Structural mass | Lift-off thrust-to-weight | Peak dynamic pressure |
|---|---|---|---|
| 4 | 6.34 t | 1.77 | 49 kPa |
| 5 | 7.12 t | 2.26 | 74 kPa |
| 6 | 7.93 t | 2.74 | 99 kPa |
| 7 | 8.74 t | 3.22 | 125 kPa |
| 8 | 9.55 t | 3.68 | 149 kPa |
| 9 | 10.36 t | 4.13 | 174 kPa |

Three engines give an even lighter rocket (5.69 t), but its thrust-to-weight ratio of 1.18 leaves little margin at lift-off.

## Method

**Design variables:** diameter, wall thickness and length of each stage, plus the time and angle of the kick that starts the gravity turn. That makes 11 in total.

**Objective:** lowest structural mass, engines and fairing included.

**Constraints**
- Yield, shear and buckling stress in every stage, with a safety factor of 2
- Thin walls, slender stages, and no stage wider than the one below it
- Engines that fit inside their stage
- Final altitude of 300 km, in horizontal flight, at 7.73 km/s or more

**Breaking the loop between rocket and trajectory.** The constraints need the trajectory, and the best trajectory depends on the rocket. Optimizing the trajectory again inside every constraint evaluation is slow, gives noisy gradients, and can settle on a flight that returns to the ground. Here the kick is a design variable like the others, and the final altitude and flight angle are equality constraints. A single SQP optimizer then solves everything at once.

**Models**
- Point-mass ascent over a spherical Earth, with thrust along the velocity
- Layered atmosphere and drag that depends on the Mach number
- Ideal nozzle performance
- Axial force, shear and bending along the rocket, at lift-off mass and peak dynamic pressure

![Loads along the rocket](figures/loads.png)

## Run it

Run `main.m`. In MATLAB it needs the Optimization Toolbox. There it takes a few seconds. It also runs in GNU Octave without extra packages, in about 6 minutes, and all results here were made with Octave 8.4.

GitHub runs `main.m` in MATLAB after every push and checks the result. MATLAB (`fmincon`) and Octave (`sqp`) find the same 6344 kg rocket. Their kick times and angles differ slightly, because several combinations lead to the same mass.

| File | Content |
|---|---|
| `main.m` | Optimizes the rocket and plots it |
| `optimizeRocket.m` | Optimization problem and solver |
| `constraints.m` | Loads, stresses and all constraints |
| `structural_mass.m` | Objective function |
| `flightModel.m`, `Fsyst.m` | Ascent trajectory and equations of motion |
| `engine.m` | Nozzle performance |
| `parameters.m` | Payload, orbit, engines and material |
| `check_result.m` | Checks the result of `main.m`, used by the automatic MATLAB test |
| `analysis.m` | Studies of the structural mass and its sensitivities |
| `multistage_theory.m` | Separate first estimate with ideal staging theory |

## Limitations

This is a conceptual study, and the rocket is lighter than a real one would be:
- Only the shell, engines and fairing are weighed. Tank ends, pressurization, plumbing and avionics are left out.
- The third-stage wall reaches the lower limit of 1 mm.
- Nozzles are ideal, so their specific impulse is optimistic (377 s in vacuum).
- The fairing stays on, stages burn all their propellant, and there is no coasting phase or limit on acceleration, which peaks at about 9 g.
- The optimizer finds a local optimum. For 7, 8 and 9 engines, two different starting designs gave the same mass to within 3 kg.
