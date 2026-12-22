# CRAFT Library

CRAFT contains ready-to-run mathematical models and editable time-domain simulation scripts for ships, autonomous underwater vehicles (AUVs), remotely operated vehicles (ROVs), articulated underwater robots, uncrewed surface vehicles (USVs), floating structures, and uncrewed aerial vehicles (UAVs). It also provides a unified workflow for simulating user-defined 6-DOF marine craft from WAMIT or Capytaine seakeeping data. The files are compatible with MATLAB and GNU Octave.

## Modeling Workflows

### Established craft models

Each established model is paired with an editable `SIM*.m` script that demonstrates guidance, control, maneuvering, or dynamic positioning.

| Type | Model | Simulation |
| --- | --- | --- |
| AUV | [`DSRV.m`](AUV/models/DSRV.m) | [`SIMdsrv.m`](AUV/SIMdsrv.m) |
| AUV | [`lauvMarie.m`](AUV/models/lauvMarie.m) | [`SIMlauvMarie.m`](AUV/SIMlauvMarie.m) |
| AUV | [`npsauv.m`](AUV/models/npsauv.m) | [`SIMnpsauv.m`](AUV/SIMnpsauv.m) |
| AUV | [`remus100.m`](AUV/models/remus100.m) | [`SIMremus100.m`](AUV/SIMremus100.m) |
| ROV | [`blueROV2.m`](ROV/models/blueROV2.m) | [`SIMblueROV2.m`](ROV/SIMblueROV2.m) |
| ROV | [`blueROV2Heavy.m`](ROV/models/blueROV2Heavy.m) | [`SIMblueROV2Heavy.m`](ROV/SIMblueROV2Heavy.m) |
| Snake robot | [`eelume.m`](SNAKE/models/eelume.m) | [`SIMeelume.m`](SNAKE/SIMeelume.m) |
| UAV | [`skywalkerX8.m`](UAV/models/skywalkerX8.m) | [`SIMskywalkerX8.m`](UAV/SIMskywalkerX8.m) |
| USV | [`otter.m`](USV/models/otter.m) | [`SIMotter.m`](USV/SIMotter.m) |
| USV | [`otter_legacy.m`](USV/models/otter_legacy.m) | [`SIMotter.m`](USV/SIMotter.m), with the legacy-model checkbox selected |
| Ship | [`clarke83.m`](SHIP/models/clarke83.m) | [`SIMclarke83.m`](SHIP/SIMclarke83.m) |
| Ship | [`container.m`](SHIP/models/container.m) and [`Lcontainer.m`](SHIP/models/Lcontainer.m) | [`SIMcontainer.m`](SHIP/SIMcontainer.m) |
| Ship | [`frigate.m`](SHIP/models/frigate.m) | [`SIMfrigate.m`](SHIP/SIMfrigate.m) |
| Ship | [`mariner.m`](SHIP/models/mariner.m) | [`SIMmariner.m`](SHIP/SIMmariner.m) |
| Ship | [`navalvessel.m`](SHIP/models/navalvessel.m) | [`SIMnavalvessel.m`](SHIP/SIMnavalvessel.m) |
| Ship | [`northernClipper.m`](SHIP/models/northernClipper.m) | [`SIMnorthernClipper.m`](SHIP/SIMnorthernClipper.m) |
| Ship | [`osv.m`](SHIP/models/osv.m) | [`SIMosv.m`](SHIP/SIMosv.m) |
| Floating structure | [`rig.m`](SHIP/models/semisubModels/rig.m) | [`SIMsemisub.m`](SHIP/SIMsemisub.m) |
| Ship | [`tanker.m`](SHIP/models/tanker.m) | [`SIMtanker.m`](SHIP/SIMtanker.m) |
| Craft | [`zeefakkel.m`](SHIP/models/zeefakkel.m) | [`SIMzeefakkel.m`](SHIP/SIMzeefakkel.m) |

The 76.2 m low-speed model called `supply.m` in the published WOPC paper is
now `northernClipper.m`. Run [`exWOPC`](../mssExamples/exWOPC.m) for the WOPC
case study. Run `checkHydroVessel('supply.mat')` to inspect the Capytaine
[82.8 m hydrodynamic dataset](../HYDRO/vessels_capytaine/supply/Supply.md).

The AUV models `remus100`, `npsauv`, and `lauvMarie` specify ocean currents
using horizontal speed `Vc`, NED azimuth `betaVc`, and positive-down NED
velocity `vD_c`. They use `oceanCurrents` to obtain the BODY current
components `u_c`, `v_c`, and `w_c` and their derivatives. The argument
order is unchanged.

### Eelume articulated underwater robot

Run `SIMeelume` after adding MSS and its subfolders to the path. The default
500 s example animates the robot and plots base motion and joint tracking.
The nine-link model has eight revolute joints and twelve thrusters. The
controller uses PID feedback for base pose and joint angles, with quaternion
hysteresis for attitude. A weighted pseudoinverse allocates joint torques
and thrust. The default current flows at 0.3 m/s toward a NED
azimuth of 170°. Edit the `USER INPUTS` section to change the current,
controller gains, or setpoint sequence. [SIMeelume.m](SNAKE/SIMeelume.m)

For a 10 s run, disable both animation and plotting:

```matlab
data = SIMeelume(10, false, false);
```

The returned structure includes time, state and reference histories,
controller integral errors and hysteresis mode, and the applied joint
torques and thrust after saturation. Samples occupy rows.

For a custom simulation, build the model and evaluate the state derivative
at the identity attitude with zero initial velocity and actuator commands:

```matlab
kc = eelume();
x = zeros(13 + 2*kc.n_joints,1);
x(kc.index.quaternion) = [1; 0; 0; 0];
u = zeros(kc.n_joints + kc.n_thrusters,1);
[xdot, uApplied] = eelume(x, u, kc, 0.3, deg2rad(170), 0);
```

The 29-state vector contains the six BODY velocities of the base, eight
joint rates, NED base position, scalar-first base quaternion, and eight
joint angles. The input vector contains eight joint torques in N m followed
by twelve thrust forces in N. The optional current arguments are horizontal
speed `Vc` in m/s, NED azimuth `betaVc` in radians, and positive-down speed
`vD_c` in m/s. They default to zero when omitted. [eelume.m](SNAKE/models/eelume.m)

The implementation uses MSS kinematics (`Hmtrx`, `Smtrx`, `Rzyx`, and
`Rquat`), Coriolis modeling (`m2c`), current kinematics (`oceanCurrents`),
and saturation (`sat`). The cylindrical-link mass and drag models and the
articulated-body dynamics are based on Henrik M. Schmidt-Didlaukies's Eelume
simulation.

### Skywalker X8 fixed-wing UAV

Run `SIMskywalkerX8` after adding MSS and its subfolders to the path. The
90 s example trims the aircraft at 18 m/s, then uses `LOSchi` to follow
four waypoints with two turns while holding airspeed and an altitude of
100 m. `LOSobserver` smooths the command at each waypoint transition.
The default wind `v_w_n = [-2; 4; 0]` m/s gives a 2 m/s headwind and a
4 m/s crosswind on the northbound legs. The course plot shows the LOS
command `chi_ref`, filtered course reference `chi_d`, ground course `chi`,
and heading `psi`. Edit `V_a_d`, `z_d`, `v_w_n`, and the waypoints under
`USER INPUTS`. The observer gain `K_f_chi` and the autopilot gains and limits
are under `CONTROL SYSTEM CONFIGURATION`.
[SIMskywalkerX8.m](UAV/SIMskywalkerX8.m)

```matlab
data = SIMskywalkerX8(90, false);  % Run without graphics
P = skywalkerX8();                % Get the X8 parameters
x = data.trim.state;
ui = data.trim.input;
[xdot, air] = skywalkerX8(x, ui, [], P);  % Evaluate the still-air trim
```

The main loop stores one row per sample in `simdata`, with
`nTimeSteps = length(t)`. The function returns the logged quantities in
`data` with sample times in `data.time`.

| `simdata` columns | Returned fields | Quantities |
| --- | --- | --- |
| 1–14 | `data.state` | State vector `x` |
| 15–17 | `data.input` | Control input `ui` |
| 18–20 | `data.euler` | Roll `phi`, pitch `theta`, heading `psi` (rad) |
| 21–23 | `data.course`, `data.courseReference`, `data.crossTrackError` | Ground course `chi` (rad), filtered course reference `chi_d` (rad), cross-track error `y_e` (m) |
| 24–26 | `data.airspeed`, `data.alpha`, `data.beta` | Airspeed `V_a` (m/s), angle of attack `alpha` (rad), sideslip `beta` (rad) |
| 27 | `data.courseCommand` | LOS course command `chi_ref` (rad) |

The plant uses the 3.364 kg flight-test configuration with a 2.10 m
wingspan. Its state and control vectors are

```matlab
x  = [u v w p q r xn yn zn eta eps1 eps2 eps3 Omega_p]';
ui = [delta_e delta_a delta_t]';
```

`nu1 = [u v w]'` and `nu2 = [p q r]'` are the BODY linear and angular
velocities. `[xn yn zn]'` is position in NED, `[eta eps1 eps2 eps3]'` is the
scalar-first BODY-to-NED quaternion, and `Omega_p` is propeller speed in
rad/s. The effective elevator and aileron angles `delta_e` and `delta_a`
are in radians, and `delta_t` is the applied throttle fraction from 0 to 1.
The model accepts those surface angles and throttle directly. Servo dynamics
and command delays can be applied upstream. Use `[]` for `v_w_n` in still
air. The model uses constant air density and battery voltage by default and
caps the propeller advance ratio near zero thrust.
[skywalkerX8.m](UAV/models/skywalkerX8.m)

The flight-test configuration, stability-axis aerodynamics, and electric
propulsion coefficients are from Løw-Hansen et al. (2025), Tables 1 and 6–8.
The article is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The original wind-tunnel and numerical aerodynamic study is Gryte et al.
(2018). [2025 flight-test model](https://doi.org/10.1007/s13272-025-00816-3) ·
[2018 aerodynamic study](https://doi.org/10.1109/ICUAS.2018.8453370)

### Otter maneuvering and seakeeping model

[`otter.m`](USV/models/otter.m) combines power-based added mass and radiation
damping and Capytaine hydrostatic restoring with rigid-body and payload
dynamics, nonlinear Coriolis/centripetal terms, damping, twin-pontoon
cross-flow drag, propeller thrust, and ocean currents. The hydrodynamic
matrices use the nominal 80 kg dataset, with a 55 kg hull and 25 kg payload,
and are transformed from the dataset CG to the fixed CO at midships on
the centerline. Both dynamics models use that CO.
Their fixed reference spectrum is independent of the wave settings selected
for an individual simulation.

[`SIMotter.m`](USV/SIMotter.m) provides a single setup GUI for PID heading
control, ALOS/ILOS waypoint guidance, ALOS guidance using Hermite splines,
current speed and direction, waves, duration, and time step. The default
model is `otter`; the legacy-model checkbox selects the first-principles
[`otter_legacy.m`](USV/models/otter_legacy.m) developed in 2019-2026.
The model calling interface and argument order are retained. The
first-principles formulation remains available through the legacy model.
The EKF/course-control example `exOtterEKF` uses the default `otter` model
with a thrust schedule illustrating transit and low-speed behavior.

First-order force-RAO wave excitation is available with either model. The
loads are transformed from the nominal dataset CG to CO and applied through
the selected model's mass matrix. Waves are initially disabled; the sea-state
inputs default to Hs = 0.20 m and a peak frequency of 3.0 rad/s. The simulation
plots vessel motion, heading tracking, wave forces, the spectrum, and wave
elevation. These additions provide a unified simulation model; calibration
against measured vessel motion remains necessary for quantitative prediction.

### Craft images

Craft photographs and simulation illustrations are stored alongside the models:

- [AUV images](AUV/models/figs/), including `remus100.jpg` and `SIMremus100.jpg`.
- [ROV images](ROV/models/figs/), with separate photographs of BlueROV2 and BlueROV2 Heavy. The Heavy photograph is reproduced from Fig. 2 of Skaldebø et al. (2023), courtesy of Blue Robotics. [Paper](https://doi.org/10.1109/ICMA57826.2023.10215600) · [Blue Robotics media kit](https://bluerobotics.com/press/)
- [Snake-robot image](SNAKE/models/figs/), showing the Eelume 2020 vehicle. The photograph is reproduced unchanged from Fig. 7 of Borlaug, Pettersen and Gravdahl (2022) under the article's CC BY-NC-ND license. [Paper](https://doi.org/10.1002/rnc.6212) · [Image notice](SNAKE/models/figs/README.md)
- [USV images](USV/models/figs/), including `otter.jpg`.
- [Ship and floating-structure images](SHIP/models/figs/).

`displayVehicleData` searches these folders first when a simulator supplies
an image name. It also accepts explicit image paths and supports lookups on
the MATLAB or GNU Octave search path.

### LAUV Marie standalone wave model

[`lauvMarie.m`](AUV/models/lauvMarie.m) is a dedicated 6-DOF model of the 2.15 m
LAUV Marie at NTNU. It combines hydrodynamic coefficients generated by
MSS-Capytaine with a power-based constant seakeeping/maneuvering model,
calibratable viscous and friction terms, and additional nonlinear damping,
cross-flow, lift, drag, and Coriolis terms. The idealized bare-hull data are
not a validated digital twin; the calibration parameters can be adjusted when
experimental data are available.

[`SIMlauvMarie.m`](AUV/SIMlauvMarie.m) is the corresponding standalone
simulation. It includes ocean currents, directional JONSWAP waves,
first-order wave loads from force RAOs with frequency-dependent depth
attenuation, MIMO depth/heading control, and ALOS guidance for 3-D path
following. It also provides LAUV-specific input and result windows, including
wave-spectrum and wave-force plots.
The selected wave peak is also the PM weighting parameter. The controller
and all RK4 stages use the same equivalent matrices, cached by `lauvMarie`
until the frequency changes.

Run `checkHydroVessel('LAUV_marie.mat')` to inspect the saved hydrodynamic
data and damping inputs. The dedicated LAUV model supplies its own damping
calibration.

### BlueROV2

Run `SIMblueROV2` to follow horizontal waypoints with ALOS heading guidance
and track depth with gradient-based heave control. The depth setpoint uses
eased transitions and supplies its rate directly to the heave controller.

The third output of `blueROV2` is the constant `6 × 6` input matrix `B` for
the six fixed thrusters. The geometry uses lever arms and horizontal
thruster angles estimated from the source CAD. The simulator uses a right
inverse of the surge, sway, heave, roll, and yaw rows to minimize the sum of
squared thruster forces. The command is `[X_d 0 Z_d 0 0 N_d]'` in
`[X Y Z K M N]` order. The sway-force and roll-moment targets are zero.
Roll responds passively to disturbances and to any residual moment after
thruster saturation. The geometry couples the pitch moment to surge and
heave through their offsets from the CG.

Each force command is converted to signed RPM using separate forward and
reverse quadratic thrust coefficients fitted to the T200 bollard-pull
data at 16 V. The simulator clips each RPM command to the corresponding
limit and computes the applied wrench from the clipped speeds.
[Blue Robotics T200 performance data](https://cad.bluerobotics.com/T200-Public-Performance-Data-10-20V-September-2019.xlsx)

In the default run, the vehicle descends from 1.4 m to 6 m, holds depth,
then ascends to 2.3 m. The environment combines a three-component current
and directional JONSWAP waves with `Hs = 0.20` m and `w0 = 3` rad/s. The
simulation attenuates first-order wave loads and mean drift below the 1 m
RAO reference depth. In the default Octave run, RMS heave wave force drops
from 2.73 N at 1.4 m (2–13 s) to 0.059 N near 6 m (130–144 s).

The figures show the six total wave loads, six body velocities, Euler
angles, depth and heading against their setpoints, the North-East path,
commanded and applied RPM for each thruster, and a Blue Robotics photograph
with vehicle particulars.

Edit the `USER INPUTS` section to change the waypoints, depth commands, or
environment. [Simulation source](ROV/SIMblueROV2.m)

The simulator passes its wave peak frequency `environment.w0` as the PM
weighting parameter for the equivalent matrices. The model caches those
matrices and recomputes them when the frequency changes. It uses the mass and
displaced volume in the MSS-Capytaine export to compute weight and buoyancy.
The export gives 2.14 N of positive buoyancy for the modeled loading.
[Model source](ROV/models/blueROV2.m) · [Hydrodynamic dataset](../HYDRO/vessels_capytaine/Capytaine-Vessels.md#bluerov2) · [MSS-Capytaine case](https://github.com/cybergalactic/MSS-Capytaine/tree/main/vessels_capytaine/blueROV2_stl)

### BlueROV2 Heavy

Run `SIMblueROV2Heavy` for the eight-thruster Heavy Configuration. It follows
the same waypoints and eased depth schedule as `SIMblueROV2`, with the same
gradient-based depth controller, ALOS heading guidance, current, and waves.
It uses its own MSS-Capytaine mesh and hydrodynamic dataset, with nominal
mass 11.5 kg, rigid-body moments of inertia 0.16 kg m² on all three axes,
and approximately 3.6 N of positive buoyancy.

The third output of `blueROV2Heavy` is the constant `6 × 8` matrix `B` from
Skaldebø et al. (2023), Eq. (24), referenced to CG. Columns 1–4 represent
the horizontal thrusters and columns 5–8 the vertical thrusters. The
published signs, rounding, and numbering are retained. The simulator uses
the equal-weight right inverse `B' * invQR(B * B')` for all six axes.
The wrench command is `[X_d 0 Z_d K_d M_d N_d]'`, with zero sway force.
PD roll and pitch feedback keeps the Heavy vehicle near level during the
dive and ascent; the standard example leaves these angles passive.
The eight thrusters can realize this full wrench before saturation, while
the standard six-thruster model cannot prescribe pitch independently.

Signed T200 RPM conversion and individual speed limits follow the standard
BlueROV2 example. The thruster figure has eight panels, and the particulars
window displays the Heavy photograph with the image fitted below the text.

Reference: M. Skaldebø, H. B. Amundsen, B. Su, and E. Kelasidi (2023).
“Modeling of Remotely Operated Vehicle (ROV) Operations for Aquaculture.”
*IEEE International Conference on Mechatronics and Automation*, pp. 705–712.
[DOI](https://doi.org/10.1109/ICMA57826.2023.10215600)

[Simulation source](ROV/SIMblueROV2Heavy.m) · [Model source](ROV/models/blueROV2Heavy.m) · [Hydrodynamic dataset](../HYDRO/vessels_capytaine/Capytaine-Vessels.md#bluerov2-heavy) · [MSS-Capytaine case](https://github.com/cybergalactic/MSS-Capytaine/tree/main/vessels_capytaine/blueROV2Heavy_stl)

### User-defined hydrodynamic craft

[`hydroVessel.m`](hydroVessel.m) implements a 12-state, nonlinear 6-DOF model using the common MSS `vessel` structure.

For preliminary testing, run [`SIMhydroVessel`](SIMhydroVessel.m) and choose **Open vessel**.
Open an MSS-Capytaine case JSON for geometry and hydrodynamic plots, or
open a standalone MAT-file for hydrodynamic plots. **Check MAT-file**
reports force RAO coverage, saved damping inputs, and maneuvering matrices.
For a time-domain test, review the waves, current, initial conditions,
damping, and controller, then select **Run simulation**.

`SIMhydroVessel` runs at `vessel.hydrodynamic_reference`. The model matrices
and wave loads use CG for MSS-Capytaine and the waterline for WAMIT.

[`SIMosv`](SHIP/SIMosv.m), [`SIMsurveyUSV`](USV/SIMsurveyUSV.m), and
[`SIMsemisub`](SHIP/SIMsemisub.m) default to midships on the design
waterline. Set `craft_CO_shift_m` to the vector from CG to the desired
origin for control and logging in forward-starboard-down metres. Use
`craft_CO_description` to name that point.

After the preliminary tests, use the checked data to build a craft-specific
model and simulation script. Extend the baseline dynamics with the craft's
actuators and propulsion, and add its guidance, navigation, and control.
See the [guide to building a simulator](../DOCS/BUILD-YOUR-OWN-SIMULATOR.md).

Hydrodynamic vessel data and processing instructions are organized by source:

- [WAMIT vessel data](../HYDRO/vessels_wamit/WAMIT-Vessels.md)
- [Capytaine vessel data](../HYDRO/vessels_capytaine/Capytaine-Vessels.md)

WAMIT is a commercial program. The open-source [MSS-Capytaine](https://github.com/cybergalactic/MSS-Capytaine) add-on uses Capytaine to generate compatible vessel structures without commercial seakeeping software.

## Getting Started

From the MSS root directory, update the MATLAB path and run a simulation:

```matlab
mssPath
SIMremus100
```

To run the standalone LAUV Marie model with currents and waves, use:

```matlab
SIMlauvMarie
```

For the Otter setup GUI, including the legacy-model and wave selections, use:

```matlab
SIMotter
```

MATLAB users can also display the concise command-window catalogue:

```matlab
help CRAFT
```

To use the hydrodynamic workflow, run:

```matlab
SIMhydroVessel
```

Run `mssCraft` to list all CRAFT dynamics models with their companion simulation scripts, as well as the hydrodynamic MAT-file catalogue. The ShipX importer and general catalogue have been removed; the speed-dependent S175 file used by `exManeuveringModel` is retained separately in [`mssExamples/data`](../mssExamples/data/README.md).
