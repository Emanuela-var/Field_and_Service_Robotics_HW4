# Field and Service Robotics - Homework 4

**University of Naples Federico II**  
Master's Degree in Automation and Robotics Engineering

**Student:** Emanuela Varone  
**ID:** P38000284

---

## Overview

This repository contains the solutions for Homework 4 of the Field and Service Robotics course. The homework covers underwater robotics dynamics, quadruped locomotion control using Model Predictive Control (MPC), and passive dynamic walking analysis with the rimless wheel model.

📁 **Full files available on [Google Drive](link-to-google-drive)** (due to large video files)

## Repository Structure

```
Field_and_Service_Robotics_HW4/
├── README.md
├── Report_HW4_FSR.pdf
├── quadruped_simulation/
│   ├── main_simulation.m
│   ├── VIDEO/
│   │   ├── NOMINAL/
│   │   │   ├── Robot_animation_Nominal_G_0.mp4
│   │   │   ├── Robot_animation_Nominal_G_1.mp4
│   │   │   ├── Robot_animation_Nominal_G_2.mp4
│   │   │   ├── Robot_animation_Nominal_G_3.mp4
│   │   │   ├── Robot_animation_Nominal_G_4.mp4
│   │   │   └── Robot_animation_Nominal_G_5.mp4
│   │   ├── VELOCITY_VARIATION/
│   │   ├── FRICTION_VARIATION/
│   │   └── MASS_VARIATION/
└── POINT_4/
    └── 4_a/
        └── rimless_wheel_plots/
```

## Topics Covered

### 1. Buoyancy Effect
Analysis of hydrostatic effects on submerged rigid bodies:
- **Gravity force**: Acts at center of mass
- **Buoyancy force**: Acts at center of buoyancy, counteracts gravity
- Key insight: ρ_water ≈ 1000 kg/m³ vs ρ_air ≈ 1.2 kg/m³

### 2. Underwater Robotics Effects

| Statement | Answer | Explanation |
|-----------|--------|-------------|
| Added mass is structural load | **FALSE** | It's a hydrodynamic reaction from fluid acceleration |
| Added mass significant in water | **TRUE** | Robot density ≈ water density |
| Damping improves stability | **TRUE** | Positive definite damping matrix ensures Lyapunov stability |
| Ocean currents are constant | **FALSE** | Only simplified as constant in world frame for modeling |

### 3. Quadruped Simulation with MPC

Implementation of Model Predictive Control using **qpSWIFT** solver for a dynamic quadruped robot.

#### QP Formulation
```
min  ½xᵀHx + gᵀx
s.t. Aeq·x = beq     (Newton-Euler dynamics)
     Aineq·x ≤ bineq  (friction cones, unilateral forces)
```

#### Gait Analysis (Nominal Parameters: m=5.5kg, μ=1, v_d=0.5m/s)

| Gait | Type | Avg Speed | GRF Peaks | Characteristics |
|------|------|-----------|-----------|-----------------|
| **Gait 0** | Trot | 0.46 m/s | ~30N | Diagonal synchrony, stable |
| **Gait 1** | Bound | 0.58 m/s | 70-80N | Flight phases, dynamic |
| **Gait 2** | Pacing | 0.46 m/s | ~40N | Lateral alternation |
| **Gait 3** | Gallop | 0.49 m/s | ~100N | Asymmetric, complex |
| **Gait 4** | Trot Run | 0.47 m/s | ~80N | Optimized trot |
| **Gait 5** | Crawl | 0.47 m/s | ~35N | Static, most stable |

#### Parameter Variation Studies

**Velocity Variation (0.5 → 2 m/s):**
- Increased GRF peaks across all gaits
- Larger angular velocity oscillations
- All gaits maintain stability at higher speeds

**Friction Variation (μ: 1 → 0.3):**
- Trot: Good resilience, slight performance reduction
- Bound/Pacing/Gallop: Severe degradation, slippage
- Crawl: Robust at low speeds

**Mass Variation (5.5 → 4 kg):**
- Reduced GRF peaks (20-30% reduction)
- Improved tracking and stability
- Lower energy consumption

### 4. Rimless Wheel Analysis

Passive dynamic walking model exploring limit cycles and fixed points.

#### Initial Angular Velocity Study (θ̇₀ ∈ [-2.5, 2.5] rad/s)

**Basin of Attraction Results:**
- **Stop (65.5%)**: Convergence to stable equilibrium
- **Limit Cycle (34.5%)**: Sustained periodic motion

**Limit Cycle Characteristics:**
- Period: ~1.0345 s
- Amplitude: 0.192-0.203 rad

#### Parameter Variation Effects

| Parameter | Range | Limit Cycles | Key Finding |
|-----------|-------|--------------|-------------|
| **Leg Length (l)** | 0.5-2.0 m | 62.5% (l≥1.1m) | Critical bifurcation at l=1.1m |
| **Inter-leg Angle (α)** | π/16 - π/4 rad | 28.6% (α<22.5°) | Energy conservation factor: cos²(α) |
| **Slope (γ)** | -0.2 - 0.3 rad | 0% | All simulations stopped |

**Key Insights:**
- **Leg length**: Angular acceleration ∝ 1/l; longer legs = longer periods
- **Inter-leg angle**: Determines kinetic energy conservation at impact
- **Slope**: Equilibrium at θ_eq ≈ γ (leg perpendicular to surface)

## Requirements

- MATLAB R2020a or later
- qpSWIFT solver
- Optimization Toolbox

## Usage

### Quadruped Simulation
```matlab
% Set parameters
gait = 0;           % 0-5 for different gaits
p.mass = 5.5;       % Robot mass [kg]
p.mu = 1;           % Friction coefficient
p.vel_d = [0.5; 0]; % Desired velocity [m/s]

% Run simulation
run('main_simulation.m')
```

### Rimless Wheel
```matlab
% Set parameters
theta_dot_0 = 0.95;  % Initial angular velocity [rad/s]
l = 1.0;             % Leg length [m]
alpha = pi/8;        % Inter-leg angle [rad]
gamma = 0.08;        % Slope inclination [rad]

% Run analysis
run('rimless_wheel_analysis.m')
```

## Videos

The repository includes demonstration videos organized by analysis type:

**Quadruped Simulation:**
- `VIDEO/NOMINAL/` - All 6 gaits with nominal parameters
- `VIDEO/VELOCITY_VARIATION/` - Gaits at 2 m/s
- `VIDEO/FRICTION_VARIATION/` - Gaits with μ=0.3
- `VIDEO/MASS_VARIATION/` - Gaits with m=4kg

**Rimless Wheel:**
- `rimless_wheel_plots/animation_case_*.mp4` - Various initial conditions

## Key Findings Summary

| Topic | Main Result |
|-------|-------------|
| Underwater Dynamics | Damping provides natural stability advantage |
| Quadruped MPC | Trot most robust; Crawl best for low friction |
| Mass Reduction | 27% reduction improves all performance metrics |
| Rimless Wheel | Bifurcation at l=1.1m separates stop/limit cycle regimes |

## References

- Ollero, A., & Siciliano, B. - *Aerial Robotic Manipulation*
- qpSWIFT Documentation

## License

This project is for educational purposes as part of the Field and Service Robotics course at University of Naples Federico II.
