# Black Hole Quasinormal Modes and Gravitational Ringdown

## Overview

This project investigates black hole quasinormal modes (QNMs) and gravitational ringdown using numerical methods in Schwarzschild spacetime.

The framework implements two complementary computational approaches:

1. Leaver's continued-fraction method for calculating complex quasinormal frequencies.
2. Time-domain numerical evolution of the Regge–Wheeler wave equation to simulate black hole perturbations and gravitational ringdown.

The resulting time-domain waveform is fitted using an exponentially damped sinusoidal model, and its frequency and damping rate are compared with the frequency-domain calculations and reference values.

## Objectives

- Calculate Schwarzschild black hole quasinormal frequencies.
- Implement Leaver's continued-fraction method.
- Numerically evolve the Regge–Wheeler wave equation.
- Investigate gravitational perturbations and ringdown.
- Extract oscillation frequencies and damping rates.
- Compare frequency-domain and time-domain results.

## Physical Framework

**1. Regge–Wheeler equation**

The project models gravitational perturbations through the Regge–Wheeler effective potential.

**2. Leaver's continued-fraction method**

A continued-fraction residual is constructed and numerically solved to determine complex QNM frequencies.

**3. Time-domain evolution**

The wave equation is evolved using a finite-difference method with an initial Gaussian perturbation.

The tortoise coordinate is used to transform the radial coordinate and describe wave propagation around the Schwarzschild black hole.

**4. Ringdown analysis**

The late-time waveform is fitted using:

\[
\Psi(t)=A e^{-\omega_I(t-t_0)}
\cos[\omega_R(t-t_0)+\phi]
\]

The fitted parameters provide estimates of the oscillation frequency and damping rate.

## Technologies Used

- Python
- NumPy
- SciPy
- Matplotlib
- Lambert W function
- Leaver continued-fraction method
- Finite-difference numerical integration
- Nonlinear curve fitting
- Computational general relativity

## Simulation Configuration

| Parameter | Configuration |
|---|---|
| Spacetime | Schwarzschild |
| Perturbation spin | s = 2 |
| Angular modes | l = 2, 3 |
| Overtones | n = 0, 1 |
| Continued-fraction depth | 500 |
| Numerical method | Finite differences |
| Spatial step | 0.1 |
| Time step | 0.05 |
| Observation coordinate | x = 40 |
| Ringdown fitting interval | t/M = 90–130 |

## Results

The frequency-domain calculation investigates the following modes:

| Mode | Reference frequency × M |
|---|---|
| l = 2, n = 0 | 0.37367 − 0.08896i |
| l = 2, n = 1 | 0.34671 − 0.27391i |
| l = 3, n = 0 | 0.59944 − 0.09270i |

The time-domain ringdown fit produces:

| Measurement | Result |
|---|---:|
| Fitted damping rate | 0.0904 |
| Reference damping rate | 0.08896 |

The results demonstrate the relationship between black hole perturbation evolution and the complex frequencies characterizing its quasinormal ringing.

## Visualizations

The project generates:

```text
quasinormal_modes.png
```

The visualization contains:

- Time-domain ringdown waveform.
- Exponential damping envelope.
- Complex Schwarzschild QNM frequencies.
- Comparison between fitted and frequency-domain results.

## How to Run

Install dependencies:

```bash
pip install numpy scipy matplotlib
```

Run:

```bash
python black_hole_qnm.py
```

The program calculates the selected QNM frequencies, evolves the Regge–Wheeler equation, fits the ringdown signal, and generates the visualization.

## Scientific Significance

Black hole quasinormal modes characterize the oscillatory response of perturbed black holes and are fundamental to understanding gravitational-wave ringdown.

This project demonstrates numerical techniques for studying black hole stability, gravitational perturbations, and the connection between theoretical general relativity and gravitational-wave observations.

## Limitations

- Uses Schwarzschild rather than rotating Kerr spacetime.
- Models linear gravitational perturbations.
- Uses a finite spatial and temporal computational grid.
- Fits a single damped sinusoid over a selected time interval.
- Does not include nonlinear merger dynamics or a full numerical-relativity simulation.
- Requires convergence studies and independent frequency validation for stronger numerical verification.

## Author

Srikanth Shanmugam

**Research Areas:** General Relativity | Gravitational Physics | Computational Astrophysics
