# Rocket optimizer

[![MATLAB](https://github.com/fabioski01/rocket-optimizer/actions/workflows/matlab.yml/badge.svg)](https://github.com/fabioski01/rocket-optimizer/actions/workflows/matlab.yml)

Finds the lightest rocket that can bring a 7 t payload to a 300 km orbit. It optimizes the size of the stages and the ascent trajectory together, in MATLAB or Octave, and its models are compared with real rockets.

Started as the final project of the TU Delft course ME46060, Engineering Optimization: Concepts and Applications, by Jan Canet and Fabio Meloni (2024). Improved in 2026.

![Ascent of the optimized rocket](figures/trajectory.png)

## Results

The lightest rocket has two stages and five first-stage engines:

| | 1st stage | 2nd stage |
|---|---|---|
| Diameter | 5.00 m | 4.44 m |
| Length | 9.8 m | 12.4 m |
| Wall thickness | 3 mm | 3 mm |
| Propellant | 132.9 t | 99.5 t |
| Empty mass | 6.7 t | 4.3 t |

Its structural mass is 13.1 t, fairing included, and its lift-off mass is 252.5 t. It reaches 300 km in horizontal flight at 7.73 km/s after 458 s.

| Stages | First-stage engines | Structural mass | Lift-off mass | Lift-off thrust-to-weight | Peak dynamic pressure |
|---|---|---|---|---|---|
| 2 | 4 | 13.34 t | 278.2 t | 1.32 | 31 kPa |
| **2** | **5** | **13.14 t** | **252.5 t** | **1.82** | **56 kPa** |
| 2 | 6 | 13.49 t | 244.9 t | 2.25 | 80 kPa |
| 2 | 7 | 14.06 t | 242.0 t | 2.65 | 104 kPa |
| 2 | 8 | 14.67 t | 240.9 t | 3.05 | 128 kPa |
| 3 | 5 | 14.34 t | 245.3 t | 1.87 | 58 kPa |
| 3 | 6 | 14.71 t | 238.7 t | 2.31 | 82 kPa |

- With few engines, the rocket climbs slowly and needs more propellant to fight gravity. With many, the engines themselves are heavy and the walls must carry more load. Five is the best balance.
- A third stage lowers the lift-off mass slightly, but adds 1.2 t of structure.

## Comparison with real rockets

`validation.m` gives real rockets to the same models.

**Gemini IV (1965).** Masses, thrusts and burn times are the ones NASA measured in flight. Only the kick angle is adjusted, so that the flight ends horizontally.

| | Flight | Model | Difference |
|---|---|---|---|
| 1st stage cutoff: altitude | 65.4 km | 58.3 km | −11% |
| 1st stage cutoff: velocity | 3001 m/s | 3171 m/s | +6% |
| Orbit insertion: altitude | 161.9 km | 119.7 km | −26% |
| Orbit insertion: velocity | 7821 m/s | 8227 m/s | +5% |
| Peak dynamic pressure | 34.8 kPa | 38.4 kPa | +11% |

![Model against Gemini IV](figures/validation.png)

The model flies lower because it can only follow a gravity turn, while the real rocket steered itself to its target orbit.

**Falcon 9, expendable.** The model carries 22.8 t to a 279 km orbit, the same as the published payload to low Earth orbit. Such a close match is partly luck: the published orbit is not specified, and 8% less first-stage thrust already changes the result by more than 1 t.

**Empty mass of the stages.** The mass that the shell and engines don't explain is set to 500 kg plus 2% of the propellant. This rule was chosen to fit these four stages, so it is a calibration and not an independent test:

| | Real | Model | Difference |
|---|---|---|---|
| Falcon 9 v1.1, 1st stage | 23.1 t | 19.2 t | −17% |
| Falcon 9 v1.2, 2nd stage | 3.9 t | 4.7 t | +22% |
| Gemini-Titan, 1st stage | 5.3 t | 6.0 t | +15% |
| Gemini-Titan, 2nd stage | 2.5 t | 2.0 t | −17% |

## Method

**Design variables:** diameter, wall thickness and length of each stage, plus the time and angle of the kick that starts the gravity turn.

**Objective:** lowest structural mass, engines and fairing included.

**Constraints**
- Yield, shear and buckling stress in every stage, with a safety factor of 2
- Walls of at least 3 mm, slender stages, and no stage wider than the one below it
- Engines that fit inside their stage
- Final altitude of 300 km, in horizontal flight, at 7.73 km/s or more

**Breaking the loop between rocket and trajectory.** The constraints need the trajectory, and the best trajectory depends on the rocket. The kick is therefore a design variable like the others, and the final altitude and flight angle are equality constraints. A single SQP optimizer solves everything at once, without optimizing the trajectory again for every rocket it tries.

**Models**
- Point-mass ascent over a spherical Earth, with thrust along the velocity
- Rotation of the Earth, for an eastward launch from 28.5° latitude
- Layered atmosphere and drag that depends on the Mach number
- Ideal nozzles with an efficiency of 92%, which gives specific impulses of 318 s and 347 s in vacuum
- Axial force, shear and bending along the rocket, at lift-off mass and peak dynamic pressure

![Loads along the rocket](figures/loads.png)

## Run it

Run `main.m` to optimize the rocket, or `validation.m` for the comparison with real rockets. In MATLAB the optimization needs the Optimization Toolbox. Both also run in GNU Octave without extra packages, and all results here were made with Octave 8.4.

GitHub runs both scripts in MATLAB after every push and checks the optimized mass.

| File | Content |
|---|---|
| `main.m` | Optimizes the rocket and plots it |
| `validation.m`, `levelKick.m` | Comparison with real rockets |
| `optimizeRocket.m` | Optimization problem and solver |
| `constraints.m` | Loads, stresses and all constraints |
| `structural_mass.m` | Objective function |
| `flightModel.m`, `ascent.m`, `Fsyst.m` | Ascent trajectory and equations of motion |
| `engine.m` | Engine performance |
| `parameters.m` | Payload, orbit, engines, material and mass rule |
| `check_result.m` | Checks the result of `main.m`, used by the automatic MATLAB test |
| `analysis.m` | Studies of the structural mass and its sensitivities |
| `multistage_theory.m` | Separate first estimate with ideal staging theory |

## Limitations

This is a conceptual study:
- Differences with real flights are about 5 to 25%, and with real stage masses about 20%.
- Both stages end up at the 3 mm wall limit, so their mass depends on that choice.
- The rocket is wider and shorter than real ones, because the model doesn't include the practical limits on diameter, such as road transport.
- The fairing stays on, stages burn all their propellant, and there is no steering, coasting phase or throttling. Acceleration peaks at about 7 g.
- The optimizer finds a local optimum. For two stages with 5 to 8 engines and three stages with 5 or 6, two different starting designs agreed to within 6 kg. With 4 engines only one of them led to a rocket that reaches orbit.

## Sources

- NASA, *Gemini Program Mission Report, Gemini IV*, [MSC-G-R-65-3](https://ntrs.nasa.gov/api/citations/19670095754/downloads/19670095754.pdf), 1965
- SpaceX, [Falcon 9](https://www.spacex.com/vehicles/falcon-9)
- Wevolver, [Falcon 9 v1.2](https://www.wevolver.com/specs/falcon-9-v12-or-full-thrust-block-5), and Spaceflight101, [Falcon 9 v1.1](https://spaceflight101.com/spacerockets/?p=56), for stage masses and dimensions
