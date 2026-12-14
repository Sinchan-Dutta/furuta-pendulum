# Furuta Pendulum: Nonlinear MPC and State Estimation

Two simulation implementations of rotary inverted pendulum swing-up and upright stabilization. The Python implementation uses constrained nonlinear model predictive control (NMPC) with either full-state feedback or an extended Kalman filter (EKF). The MATLAB implementations use energy-based swing-up on a five-state model with motor current, followed by either LQR with full-state feedback or an H2 output-feedback controller (LQR gain plus a Kalman filter that measures angles and current only).

## Results at a glance

| Simulation | What to look for | Output |
| --- | --- | --- |
| Python NMPC, full-state feedback | Swing-up from hanging and upright balancing under a ±4 V limit (upright in about 1 s; voltage saturates at ±4 V during swing-up) | [State and voltage traces](python/results/nmpc_results_without_noise.png) · [Animation](python/results/nmpc_closed_loop.mp4) |
| Python NMPC with EKF | Recovery from a +0.3 rad perturbation at 2.5 s with noisy measurements and one-sample actuator latency (recovers in about 0.7 s) | [Closed-loop traces](python/results/nmpc_results_ekf.png) · [EKF traces](python/results/nmpc_results_with_noise.png) · [Animation](python/results/nmpc_closed_loop_ekf.mp4) |
| MATLAB swing-up and LQR | Swing-up, transition to LQR near upright, and motor-current response | [State and voltage traces](Matlab/results/state_variation_with_time.png) · [Animation](Matlab/results/furuta_motor.mp4) |
| MATLAB H2 (Kalman filter + LQR) | Balancing from angle and current measurements with noise, estimate vs true state, and comparison with full-state feedback | [State tracking](Matlab/results/h2_state_tracking.png) · [Covariance](Matlab/results/h2_P33.png) · [Output vs full-state feedback](Matlab/results/h2_output_vs_full_state.png) · [Swing-up](Matlab/results/h2_swingup.png) · [Animation](Matlab/results/furuta_h2_balancing.mp4) |

![Furuta pendulum state and voltage traces for the NMPC and EKF simulation](python/results/nmpc_results_ekf.png)

The Python and MATLAB runs use different plant parameters and actuator models. The [setup table](#simulation-setups) shows how to interpret the results.

## Quick start

From the repository root, install the [Python dependencies](requirements.txt) and run either simulation:

```sh
python -m pip install -r requirements.txt
cd python/src
python unified_nmpc_without_noise.py
python unified_nmpc_with_noise.py
```

The scripts write PNG plots and MP4 animations to the working directory, and call `plt.show()`, so close each plot window for the script to continue. For MATLAB, open and run [swingup_lqr_controller.m](Matlab/src/swingup_lqr_controller.m). The script plots state trajectories and writes the animation to the working directory. It uses `yline` (R2018b or later) and `wrapToPi` from Mapping Toolbox.

The H2 script, [swingup_h2_controller.m](Matlab/src/swingup_h2_controller.m), needs only base MATLAB (R2018b or later); the Control System Toolbox is used for one optional check (`dare`). The `opts` struct at the top of the file controls the outputs: with `record_video = true` (the default) the animation is written to `furuta_h2_balancing.mp4` next to the script, and `save_figures = true` (the default is `false`) writes the four result PNGs to `Matlab/results`.

## Implementation

- [Dynamics derivation and actuator models](docs/pendulum_dynamics.pdf)
- [Symbolic nonlinear dynamics and RK4 integrator](python/src/dynamics.py)
- [DC-motor voltage-to-torque model](python/src/motor_model.py)
- [Full-state NMPC](python/src/unified_nmpc_without_noise.py) and [NMPC with EKF](python/src/unified_nmpc_with_noise.py)
- [Sensor noise model](python/src/noise_models.py) and [EKF implementation](python/src/ekf.py)
- [MATLAB swing-up and LQR](Matlab/src/swingup_lqr_controller.m)
- [MATLAB swing-up and H2 (Kalman filter + LQR)](Matlab/src/swingup_h2_controller.m)

## Physical model

The arm angle is denoted θ and the pendulum angle φ, with φ = 0 the hanging-down position and φ = π the upright (inverted) equilibrium. `docs/pendulum_dynamics.pdf` contains the derivation: the Euler–Lagrange method applied to the kinetic and potential energy of the centre rod, arm and pendulum, the resulting coupled nonlinear ODEs, their linearization about the equilibria (hanging and inverted), and the corresponding transfer functions. It also derives the actuator model in both forms used in this repository: the full electrical model with armature inductance (used in MATLAB), and the quasi-static simplification obtained by assuming the electrical time constant is much faster than the control sample time, i.e. `Lm/Rm << sample time` (used in Python). The equations of motion are:

```
Den      = α·β + β²·sin²(φ) − (γ·cos(φ))²
U        = −β·sin(2φ)·θ̇·φ̇ + γ·sin(φ)·φ̇² − c·θ̇ + τ
V        = 0.5·β·sin(2φ)·θ̇² − δ·sin(φ) − b·φ̇
θ̈        = (β·U − γ·cos(φ)·V) / Den
φ̈        = (−γ·cos(φ)·U + (α + β·sin²(φ))·V) / Den
```

where c and b are the arm and pendulum viscous damping coefficients, τ is the torque applied at the arm shaft, and

```
α = Jr + mp·la²      β = Jp      γ = ½·mp·la·lp      δ = ½·mp·g·lp
```

with `Jr` the arm (base) inertia and `Jp` the pendulum inertia about its pivot. The two tracks use the same equations with different numerical parameters:

- **Python** takes the arm and pendulum dimensions, masses, inertias and damping from published Quanser QUBE-Servo 2 specifications (`la = 0.085 m`, `lp = 0.129 m`, `mp = 0.024 kg`, measured `Jr = 2.306e-4`, `Jp = 1.3313e-4 kg·m²`).
- **MATLAB** uses illustrative values that are not tied to a specific platform (`la = 0.25 m`, `ma = 0.3 kg`, `lp = 0.15 m`, `mp = 0.05 kg`, base inertia `J = 1e-3 kg·m²`), with `α = J + ma·la²/3 + mp·la²` and `β = mp·lp²/3`, i.e. the arm and pendulum modeled as uniform thin rods.

## Actuator model

Torque is not a free input. The arm is driven by a DC gearmotor with full electrical dynamics:

```
Lm·(di/dt) = Vin − Rm·i − Kb·N·θ̇
τ          = N·Kt·i
```

where `Kt` and `Kb` are the torque and back-EMF constants, `Rm` and `Lm` the armature resistance and inductance, and `N` the gear ratio. Assuming `Lm·di/dt ≈ 0`, this reduces to the quasi-static relationship

```
τ = N·Kt·(Vin − Kb·N·θ̇) / Rm
```

Either way, the achievable torque depends on the arm's speed (back-EMF reduces available torque as speed increases), and the quantity that is actually bounded is voltage, not torque. `python/src/motor_model.py` implements the quasi-static form; the MATLAB model carries the current as a fifth state.

## MATLAB: swing-up + LQR

`Matlab/src/swingup_lqr_controller.m` simulates the full nonlinear plant with the electrical dynamics, with the state `[θ, θ̇, φ, φ̇, i]`, using `ode45` (`RelTol = 1e-6`, `AbsTol = 1e-7`) over 6 s from a pendulum slightly displaced from hanging (`φ = 0.1 rad`, zero current). The controller switches between two modes depending on the pendulum angle error `φ_err = wrap(φ − π)`:

- **Energy-based swing-up** (`|φ_err| ≥ 40°`): the pendulum energy `E = ½·β·φ̇² + δ·(1 − cos φ)` is driven towards the upright energy `E_d = 2δ` with `τ_swing = kE·(E_d − E)·tanh(φ̇·cos φ / ε)` (`kE = 30`, `ε = 0.1`), plus a centering term `−1.5·θ − 0.05·θ̇` that keeps the arm near the middle of its range. The desired torque is converted to a feed-forward voltage through the quasi-static motor equations, `V = Rm·τ/(N·Kt) + Ke·N·θ̇`.
- **LQR stabilization** (`|φ_err| < 40°`): a state-feedback law `V = −K·[θ, θ̇, φ_err, φ̇, i]ᵀ` designed on the linearization about the upright equilibrium, including the motor current as a fifth state. The Riccati solution is computed with the Hamiltonian eigenvector method rather than a black-box call, to keep it explicit. The weights are `Q = diag(1, 1, 10, 1, 0.01)` and `R = 0.5`, and a controllability check (rank of the controllability matrix) is run before the design.

Voltage is saturated at ±24 V in both modes.

## MATLAB: H2 output feedback (Kalman filter + LQR)

`Matlab/src/swingup_h2_controller.m` keeps the plant and energy-based swing-up of the LQR script and replaces full-state feedback with output feedback. The only sensors are the arm encoder, the pendulum encoder and a current sensor (`θ`, `φ − π`, `i`); velocities are never measured. The control loop runs at `Ts = 5 ms` with the voltage held between samples, and the nonlinear plant is integrated over each sample with `ode45`.

**Model.** The linearization about upright, with state `x = [θ, θ̇, φ − π, φ̇, i]`, is

```
ẋ = A·x + B2·u + B1·w          y = C·x + v
```

where `u` is the voltage, `w = [arm torque, pendulum torque, voltage]` are process disturbances entering through `B1`, and `v` is sensor noise. The model is discretized exactly for a held input, `Ad = e^{A·Ts}` and `Bd = ∫ e^{Aτ}dτ·B2`, with one `expm` of the augmented matrix `[A B2; 0 0]·Ts`.

**Noise.** The simulated disturbances are held over each sample with standard deviations `[0.01, 0.005] N·m` (arm and pendulum torque) and `0.1 V`. The filter uses `Qd = Ts·B1·W·B1ᵀ` with `W = σ²·Ts`, which matches the injected noise to first order, and `Rd = diag(σ_θ², σ_φ², σ_i²)` with `σ_θ = σ_φ = 0.1°` and `σ_i = 10 mA`. These values are chosen, not identified from hardware.

**Kalman filter** (written out, no toolbox call). Each sample:

```
x̂⁻ = Ad·x̂ + Bd·u_prev                 P⁻ = Ad·P·Adᵀ + Qd                  (predict)
S  = C·P⁻·Cᵀ + Rd                      L  = P⁻·Cᵀ·S⁻¹
x̂  = x̂⁻ + L·(y − C·x̂⁻)               P  = (I − L·C)·P⁻·(I − L·C)ᵀ + L·Rd·Lᵀ   (correct)
```

The update uses the Joseph form to keep `P` symmetric and positive semidefinite. The estimate starts deliberately wrong with a large `P`. After the handoff from swing-up, it is initialized from the measurements with zero velocities.

**Control gain.** `K` solves the continuous Riccati equation `AᵀP + PA − P·B2·R⁻¹·B2ᵀ·P + Q = 0` by the Hamiltonian eigenvector method, with `Q = diag(1, 1, 15, 1.5, 0.01)` and `R = 0.5`, and the law is `u = −K·x̂`. The gain does not depend on the noise model, so the H2 optimality is of the combined design: the optimal state-feedback gain and the minimum-variance estimator (the LQG structure). The controller is applied to the plant with a held voltage, so the continuous-time gain is an approximation at `Ts = 5 ms`.

**Swing-up.** The same energy-based law as in the LQR script runs until `|φ − π| < 30°` of the measured angle, then the filter and the H2 law take over.

**Checks the script prints** (seed 101, start 0.1 rad from upright):

| Check | Result |
| --- | --- |
| Innovation mean and lag-1 autocorrelation (θ channel) | ~1e-4 and 0.015: zero-mean, white |
| Steady-state prior covariance against the discrete Riccati solution (`dare`) | difference ~1e-17 |
| Steady-state predictor gain against `dare` | difference ~3e-14 |
| Quadratic cost, same noise realisation | 2.30 with output feedback, 1.90 with full-state feedback |

The covariance of the pendulum angle error settles in about 0.05 s, and the estimation error stays mostly inside the ±3σ bounds. Figures: [state tracking and error bounds](Matlab/results/h2_state_tracking.png), [pendulum-angle variance](Matlab/results/h2_P33.png), [output vs full-state feedback](Matlab/results/h2_output_vs_full_state.png), [swing-up and handoff](Matlab/results/h2_swingup.png), and the [animation](Matlab/results/furuta_h2_balancing.mp4).

## Python: unified Nonlinear MPC

`python/src/` contains a from-scratch CasADi/IPOPT implementation that replaces the switched architecture with a single nonlinear optimal control problem, solved at every control step over a finite receding horizon.

- **`dynamics.py`** builds the equations of motion as a CasADi symbolic function, and a fourth-order Runge–Kutta integrator on top of it. Working symbolically allows the same model to be reused, unmodified, inside the NMPC's prediction, as the simulated plant, and (through automatic differentiation) as the source of the EKF's Jacobian.
- **`motor_model.py`** converts the NMPC's voltage decision variable into the torque the dynamics model expects, so the optimizer solves for a realistic, voltage-bounded input.
- **`unified_nmpc_without_noise.py`** is the NMPC with perfect state feedback.
- **`unified_nmpc_with_noise.py`** is the same controller in a closed loop with noisy sensors and an EKF.

### NMPC formulation

At every step the controller solves, over a horizon of N = 20 steps at dt = 0.025 s (0.5 s lookahead), for the state trajectory `X` and the voltage sequence `U`.

**Cost**, summed over the horizon:

```
Σ_k  Qθ·θ_k² + Qθ̇·θ̇_k² + Qφ·(1 + cos φ_k) + (k/N)²·Qφ̇·φ̇_k²   +   Σ_k R_u·u_k²   +   Q_T·(1 + cos φ_N)
```

- The upright cost `1 + cos φ` is zero at φ = π and handles angle wraparound correctly.
- The pendulum-velocity penalty is ramped by `(k/N)²`, so fast motion is cheap early in the horizon (needed to swing up) and expensive near its end.
- A heavy terminal cost `Q_T = 1e5` on `1 + cos φ_N` pushes the optimizer to finish the horizon upright.
- Weights: Qθ = 40, Qθ̇ = 20, Qφ = 1, Qφ̇ = 5, R_u = 0.1 (without noise); Qθ = 50, Qθ̇ = 15, Qφ = 1, Qφ̇ = 5, R_u = 0.5 (with noise).

**Constraints:**

- The true nonlinear dynamics (RK4, with the motor model in the loop) as an equality constraint at every step, and the initial state equal to the current state (or estimate).
- Arm angle |θ| ≤ π, pendulum angle |φ| ≤ 2π, and actuator voltage |V| ≤ 4 V. These bound the *predicted* trajectory only. In the noisy run the true arm angle peaks at about 3.2 rad, slightly beyond π, because the plant sees estimation error and a one-step delay that the prediction does not.

**Solver:** IPOPT through CasADi, built once and reused, with the initial state as a parameter. Warm starting is enabled, with at most 50 iterations and a tolerance of 1e-4 for speed. Only the first voltage of each solution is applied (receding horizon). The solver is warm-started from the previous solution; the noiseless run uses a swing-up trajectory as the first guess, the noisy run starts from zeros.

In Python, one receding-horizon optimization handles both swing-up and upright stabilization.

## Sensor noise model

`python/src/noise_models.py` provides `SensorModel`, which turns the true state `[θ, θ̇, φ, φ̇]` into a measurement by adding zero-mean Gaussian noise to all four states and then wrapping the two angles to [−π, π], as an encoder would report them.

| State | Noise standard deviation |
| ----- | ------------------------ |
| θ (arm angle)         | 0.002 rad   |
| φ (pendulum angle)    | 0.003 rad   |
| θ̇ (arm velocity)      | 0.05 rad/s  |
| φ̇ (pendulum velocity) | 0.08 rad/s  |

## Extended Kalman Filter

`python/src/ekf.py` implements an EKF over the four states `[θ, θ̇, φ, φ̇]`.

- **Predict:** the estimate is propagated with the same nonlinear RK4 model, using the previously applied torque. The covariance is propagated as `P ← F·P·Fᵀ + Q`, where `F ≈ I + A·dt` is a first-order discretization of the Jacobian `A = ∂f/∂x`, obtained symbolically with CasADi and evaluated at the already-propagated estimate.
- **Update:** all four states are measured (`H = I`). The innovation is computed with the angular error wrapped to the shortest path in [−π, π], followed by the standard Kalman gain update.
- **Continuous state:** the estimated state itself is not wrapped, so the NMPC always sees a continuous angle.
- **Tuning:** `R` equals the sensor variances; `Q = diag(1e-6, 1e-4, 1e-6, 1e-4)` (larger on the velocities, which are harder to predict); `P0 = 1e-4·I`.

## Closed loop with noise and estimation

`unified_nmpc_with_noise.py` runs the full loop. At every step:

1. The sensor model produces a noisy measurement of the true plant state.
2. The EKF predicts with the previous torque and fuses the measurement.
3. The NMPC solves using the **EKF estimate**, never the true state.
4. The first voltage is applied to the true plant with **one step of actuator latency** (the previous command is the one that acts).

The 5 s simulation starts with the pendulum hanging at rest and the EKF initialized at the simulated state. A +0.3 rad perturbation is added to the pendulum angle at step 100.

## Observed performance (Python NMPC)

Read off the plots in `python/results/`, so values are approximate. Solve time per step is not measured.

| | Full-state feedback | NMPC + EKF |
| --- | --- | --- |
| Pendulum first upright | ~1 s | ~1.3 s (overshoots to ~3.55 rad, settles by ~2 s) |
| Peak \|voltage\| | 4 V (saturated) | 4 V (saturated, several times) |
| Perturbation recovery (+0.3 rad at 2.5 s) | n/a | ~0.7 s |
| Arm angle at 5 s | ~0.3 rad from center | ~-0.2 rad from center |

The arm is not fully recentered within the 5 s run in either case. Because φ is unwrapped, the upright equilibrium appears as φ ≈ −π in the plots.

## Simulation setups

|                         | MATLAB (`Matlab/src/swingup_lqr_controller.m`)                                                                                    | Python (`python/src/`)                                                                                                                                  |
| ----------------------- | --------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Control architecture    | Switched: energy-based swing-up, then LQR once the pendulum is within 40° of upright                                              | Unified: a single NMPC solves swing-up and stabilization together, no switching                                                                         |
| Mechanical parameters   | Illustrative values (`la = 0.25 m`, `lp = 0.15 m`, `mp = 0.05 kg`), rods modeled as uniform, not tied to a platform                | Arm/pendulum dimensions and measured inertias taken from published Quanser QUBE-Servo 2 specifications                                                  |
| Actuator model          | Full electrical model: armature resistance *and* inductance, with motor current as an explicit fifth state                         | Quasi-static voltage-to-torque relationship (instantaneous current, no inductance)                                                                      |
| Motor constants         | `Rm = 2.0 Ω`, `Lm = 5 mH`, `Kt = Ke = 0.05 N·m/A`, `N = 20`                                                                       | `R = 8.4 Ω`, `Kt = Kb = 0.042 N·m/A`, `N = 8`                                                                                                           |
| Voltage limit           | ±24 V (saturation)                                                                                                                | ±4 V (hard constraint inside the optimization)                                                                                                          |
| State constraints       | None (no workspace bound on arm or pendulum angle)                                                                                | Arm angle \|θ\| ≤ π and pendulum angle \|φ\| ≤ 2π, as hard constraints                                                                                   |
| Sensing                 | Full state, including motor current, assumed known                                                                                | Perfect state feedback, or noisy measurements with EKF state estimation                                                                                 |
| Simulation              | Continuous-time (`ode45`), 6 s, controller evaluated inside the ODE                                                               | Discrete-time (RK4, dt = 0.025 s), 5 s, one control update per step                                                                                     |

## Scope of validation

The results are from simulation. The MATLAB H2 controller is designed on the linearization at upright and its filter noise levels are assumed, and its results come from one random seed. Its swing-up phase is the energy-based law, not an H2 design. The Python EKF receives noisy measurements of angles and angular velocities, so the experiment leaves angle-only estimation open. The NMPC solve time per step has not been measured, so real-time feasibility is untested. The disturbance run uses a matched prediction model (the controller's model equals the simulated plant), a fixed one-sample delay and one injected angle perturbation. The MATLAB controller assumes full-state feedback and switches modes inside the ODE function.
