# MSS General Library

The MSS general library contains reusable MATLAB and GNU Octave functions for marine-craft modeling, kinematics, environmental loads, maneuvering tests, numerical integration, signal processing, and motion-sickness analysis.

## Catalogue

| Directory | Contents |
| --- | --- |
| [`modeling`](modeling/) | Rigid-body and hydrodynamic matrices, restoring forces, lift and drag, thruster configurations, propeller data, modal analysis, and vessel periods. |
| [`kinematics`](kinematics/) | Euler-angle and quaternion transformations, rotation matrices, skew-symmetric matrices, geodetic transformations, and attitude determination. |
| [`environment`](environment/) | Ocean-current kinematics, wind loads, encounter frequency, wave spectra, directional spreading, wave initialization, force and motion RAOs, and regular-wave response. |
| [`maneuvering`](maneuvering/) | Turning-circle, zigzag, pullout, and ship-animation utilities. |
| [`numericalMethods`](numericalMethods/) | Euler and Runge–Kutta integration, matrix-exponential approximations, and QR-based matrix inversion. |
| [`signalFilters`](signalFilters/) | Low-pass, high-pass, notch, wave-frequency, integration, and waveform utilities. |
| [`motionSickness`](motionSickness/) | ISO and O’Hanlon–McCauley motion-sickness-incidence calculations. |

## Selected Entry Points

- `mssConstants.m`: common seawater density, air density, and standard gravity values used throughout MSS.
- `rbody.m`, `m2c.m`, `Dmtrx.m`, and `Gmtrx.m`: standard 6-DOF system matrices.
- `crossFlowDrag.m`, `forceLiftDrag.m`, and `XuuITTC.m`: nonlinear hydrodynamic loads.
- `eulerang.m`, `Rzyx.m`, `Rquat.m`, and `Tquat.m`: attitude kinematics.
- `oceanCurrents.m`: BODY-frame current velocity and derivative from NED speed, azimuth, and elevation, with constant and bounded stochastic models following Section 10.3 of Fossen (2027).
- `waveSpectrum.m`, `waveDirectionalSpectrum.m`, `waveInitialization.m`, `waveForceRAO.m`, `waveDriftRAO.m`, and `waveMotionRAO.m`: irregular-wave modeling and response.
- `waveEncounterPhase.m`: signed encounter-phase accumulation shared by the force- and motion-RAO functions.
- `turncircle.m`, `zigzag.m`, and `zigzag6dof.m`: standard maneuvering trials.
- `rk4.m`: fourth-order Runge–Kutta integration.
- `lowPassFilter.m`, `highPassFilter.m`, and `waveFreqObserver.m`: signal filtering and wave-frequency estimation.

For stochastic currents, pass the simulation time `t(i)` to `oceanCurrents`.
The function retains each realization internally, reuses samples across
integration stages, and restarts automatically when time moves backwards.
Use `parameters.id` to distinguish independent current realizations.

## Wave Simulation

`waveInitialization` automatically selects a frequency band targeting the central
99% of the requested spectrum's energy, bounded by the selected RAO dataset.
Keep `environment.numFreqIntervals = 100` (or another user-selected count) to
control the number of components; initialization does not increase it. No
`environment.maxFreq` input is needed or used. The selected band and retained
energy fraction are returned as `environment.frequencyBand` and
`environment.retainedEnergyFraction`.

A peak outside the RAO range is rejected. Warnings report energy retention below
95% and frequency intervals containing over 10% of the retained energy. Missing
energy is not restored by rescaling the spectrum. The band selection respects
both ends of the RAO range, so wave loads use interpolation without frequency
extrapolation. The ShipX/VERES 10 rad/s infinity marker is excluded for datasets
identified by `vessel.roll.veres`; valid higher frequencies from other solvers
remain available.

Initialize the spectrum and RAO tables once, then retain the updated
`waveModel` at each simulation update:

```matlab
[environment, waveModel] = waveInitialization(vessel, environment);
for t = 0:0.1:100
    [tau_wave1, waveElevation, waveModel] = waveForceRAO( ...
        t, waveModel, U, psi, beta_wave);
    [tau_wave2, waveModel] = waveDriftRAO( ...
        waveModel, psi, beta_wave);
end
```

`waveDriftRAO` implements the Wiley mean-drift convention
`H_wave2(omega,beta_rel) * A^2`. It interpolates the real, signed
`vessel.drift.coeff{1:3}` tables for surge, sway, and yaw and sums the
squared-amplitude contributions. The base result is
`[X Y 0 0 0 N]'` at the hydrodynamic dataset's reference origin. No load
application point is inferred. When a simulation origin differs, transform
the generalized load explicitly with the same convention used for other
hydrodynamic loads, for example `tau_CO = Hmtrx(r_CO_to_data)' * tau_data`.
That explicit translation may create roll and pitch moments from the
horizontal forces.

The drift tables and first-order RAOs currently use speed index 1. Forward
speed changes the first-order encounter phase but does not alter the stored
zero-speed mean-drift coefficients. `waveDriftRAO` includes equal-frequency
mean drift only; it does not synthesize fluctuating difference-frequency or
sum-frequency QTF loads. Its returned `waveModel` is unchanged.

For a submerged body, an optional positive-down depth applies
`exp[-2(omega^2/g) Delta_d]` below `waveModel.raoReferenceDepth`. This is the
square of the first-order incident-wave amplitude attenuation because the
mean-drift contribution scales with wave amplitude squared. Omitting depth
preserves the surface-vessel behavior; shallower depths do not amplify loads.

For motion RAOs, select the motion model and retain the fifth output:

```matlab
[environment, waveModel] = waveInitialization(vessel, environment, 'motion');
for t = 0:0.1:100
    [eta_WF, nu_WF, nudot_WF, waveElevation, waveModel] = waveMotionRAO( ...
        t, waveModel, U, psi, beta_wave);
end
```

The signed encounter rate is integrated with the trapezoidal rule instead
of multiplying its instantaneous value by elapsed time. This preserves phase
continuity during changes in speed and heading, including negative encounter
rates when overtaking wave components in following seas. The nonnegative
encounter-frequency magnitude remains the absolute value of this rate, as
described in Chapter 10 of Fossen (2027). Motion velocities and accelerations
use the quasi-steady RAO derivatives at the current operating point.

`beta_wave` is the propagation direction in NED; the relative direction is
`beta_wave - psi`. This heading convention is shared by the first-order and
mean-drift interpolations. Pass the speed used in the book's forward-speed
encounter relation. Calls must be in nondecreasing time order. Each realization
retains its own phase history in `waveModel`; reinitialize it to restart. No
persistent wave state or `clear` statement is required.

**Updating existing simulation loops:** the input arguments are unchanged.
Retain the third output of `waveForceRAO` or the fifth output of
`waveMotionRAO` to accumulate phase when operating conditions change. Calls
that omit this output and use a fresh initialized model remain suitable for
direct evaluation at constant speed and heading. `SIMotter`, `SIMlauvMarie`,
`SIMblueROV2`, `SIMhydroVessel`, and the RAO examples retain the updated
model explicitly.

`waveForceRAO.m` also accepts an optional positive-down vehicle depth. For a
submerged vessel, `waveInitialization.m` reads the RAO reference depth from
`vessel.main.submergenceDepth`, and each force component is attenuated below
that reference by `exp[-(omega^2/g) Delta_d]`. Omitting the depth preserves
the original surface-vessel behavior, and shallower depths do not amplify the
loads.

## Getting Started

In MATLAB, add MSS and its subfolders to the path by running the following command from the MSS root directory:

```matlab
mssPath
```

For GNU Octave, follow the [GNU Octave installation guide](../How%20to%20install%20MSS%20for%20GNU%20Octave.md).

See the [MSS Quick Reference](../MSS%20Quick%20Reference.md) for a function-by-function catalogue and the individual function headers for syntax, assumptions, and references.
