# HYDRO Library

HYDRO imports, processes, inspects, and converts seakeeping data for use in MSS. The common `vessel` structure stores rigid-body properties, frequency-dependent added mass and potential damping, hydrostatic restoring matrices, response amplitude operators (RAOs), and, when computed, signed mean-drift coefficients under `vessel.drift.w` and `vessel.drift.coeff{1:3}` (surge, sway, yaw). The functions and included data are compatible with MATLAB and GNU Octave. Drift coefficients are loads per squared incident-wave amplitude; retain each dataset's documented moment reference when applying them.

## Hydrodynamic Data Sources

| Source | License | Included cases and instructions |
| --- | --- | --- |
| WAMIT | Commercial | [Configuration and import](vessels_wamit/WAMIT-Configuration.md) · [Bundled vessels](vessels_wamit/WAMIT-Vessels.md) |
| Capytaine through MSS-Capytaine | Open source | [Capytaine vessel documentation](vessels_capytaine/Capytaine-Vessels.md) |

[MSS-Capytaine](https://github.com/cybergalactic/MSS-Capytaine) computes 6-DOF linear potential-flow hydrodynamics with the open-source Capytaine solver and exports the results in the MSS `vessel` format. Pre-generated Capytaine examples are included and do not require Python unless they are regenerated.

The ShipX importer and catalogue have been removed. The 82.8 m supply vessel and S175 now use Capytaine data. The legacy speed-dependent S175 file is retained only for [`exManeuveringModel`](../mssExamples/exManeuveringModel.m); see [`mssExamples/data`](../mssExamples/data/README.md).

## Typical Workflow

1. Import WAMIT data with `wamit2vessel` or generate a vessel MAT-file with MSS-Capytaine.
2. Run [`SIMhydroVessel`](../CRAFT/SIMhydroVessel.m) and open the MSS-Capytaine case JSON or a standalone MAT-file. Use **Plot hydrodynamics** or **Check MAT-file** to inspect the exported data.
3. Use `computeManeuveringModel` to form the equivalent matrices at your simulation's PM frequency parameter. Inspect the results with the plotting and modal-analysis functions.
4. Use [`hydroVessel`](../CRAFT/hydroVessel.m) in your own simulation and add vessel-specific propulsion and control.

Example:

```matlab
checkHydroVessel('testShip.mat')
load testShip.mat vessel
vessel = computeManeuveringModel(vessel);
plotABC(vessel,'A');
plotABC(vessel,'B');
plotBv(vessel);
```

## Principal Functions

| Function | Purpose |
| --- | --- |
| [`vessels_wamit/wamit2vessel.m`](vessels_wamit/wamit2vessel.m) | Import WAMIT output into an MSS vessel structure. |
| [`checkHydroVessel.m`](checkHydroVessel.m) | Inspect a vessel MAT-file and report its maneuvering matrices. |
| `computeManeuveringModel.m` | Compute power-based constant hydrodynamic and viscous-damping matrices. |
| [`utils/vessel2ss.m`](utils/vessel2ss.m) | Identify state-space radiation-force models from frequency-dependent vessel data using the FDI toolbox. |
| `plotABC.m` | Plot added mass, potential damping, or restoring matrices. |
| `plotAB_eq.m` | Compare frequency-dependent matrices with their power-based equivalents. |
| `plotBv.m` | Compare potential, equivalent, viscous, and total damping. |
| [`plotRAO.m`](plotRAO.m) | Plot motion and force RAO amplitudes and phases for selected headings, using colored or black-and-white lines. |
| [`utils/plotTF.m`](utils/plotTF.m) | Plot motion or force RAOs. |
| [`utils/plotWD.m`](utils/plotWD.m) | Plot second-order mean wave-drift loads. |
| [`vesselPeriods.m`](../LIBRARY/modeling/vesselPeriods.m) | Compute coupled or decoupled heave/roll/pitch periods, damped and undamped natural frequencies, and damping ratios. |
| `Hoerner.m` and `cylinderDrag.m` | Hydrodynamic drag-coefficient utilities. |

Supporting numerical functions are located in [`utils`](utils/), plotting helpers in [`utils/plotting`](utils/plotting/), and WAMIT geometry tools in [`utils/gdf`](utils/gdf/). Radiation-model identification is documented in the [FDI Toolbox documentation](../FDI_TOOLBOX/FDI-Toolbox.md).

`computeManeuveringModel(vessel)` uses the normalized Pierson–Moskowitz (PM) spectrum from Fossen (2025), Eq. (7). An omitted or empty frequency parameter uses `omega_p = 1.0` rad/s. The PM spectrum peaks at `(4*0.74/5)^(1/4) * omega_p`, about `0.877 * omega_p`. Pass a different parameter as the second argument to change the weighting. Set the excitation spectrum in the simulation configuration. See [Fossen (2025)](../DOCS/REFERENCES.md).

The function recomputes `A_eq`, `B_eq`, and `Bv` in memory using the frequency-dependent data and damping inputs from `vessel.powerBased` or supplied explicitly. Total linear damping is `D = B_eq + Bv`. Catalogue files store damping inputs, and `wamit2vessel` offers editable defaults during import. Rerun `computeManeuveringModel` after changing the frequency parameter or damping inputs. Save the returned structure to retain the calculated matrices on disk.

Run [`exLoadCondition`](../mssExamples/exLoadCondition.m) to plot heave, roll, and pitch periods versus draft and metacentric height for the bundled supply vessel. Use `exLoadCondition(vessel)` to examine another MSS vessel structure.

Run [`exRegularWaveEstimation`](../mssExamples/exRegularWaveEstimation.m) to compare manual regular-wave heave, roll and pitch excitation estimates with MSS-Capytaine force RAOs for the supply vessel and the 80 kg Otter USV. Both methods use the center of flotation as the load reference, with head seas for heave and pitch and beam seas for roll. The example prints the wave conditions and comparison tables; `results = exRegularWaveEstimation;` also returns the amplitudes in N and Nm.

The supply-vessel case uses wave amplitude `A = 1 m` and period `T = 20 s`, representing long-period swell. The deep-water relation `lambda = g*T^2/(2*pi)` gives a wavelength of approximately 625 m, about 7.5 times the vessel length of 82.8 m. The wave height is `2*A = 2 m`. This long-wave case is chosen to illustrate the hydrostatic estimates. The Otter case uses `A = 0.1 m` and `T = 3 s`, giving a wavelength of approximately 14.05 m. Both cases assume zero forward speed and deep water.

## Motion and Force RAO Plots

Run `mssCraft` to list the included vessel-structure MAT-files and all CRAFT dynamics models. For example:

```matlab
load(resolveHydroVesselFile('supply.mat'), 'vessel');
plotRAO(vessel)                     % Default: [0 30 60 90] degrees, colored lines
plotRAO(vessel,[0 30 60 90],false)   % Explicit headings and color setting
plotRAO(vessel,0:30:180,true)        % Seven headings, black-and-white lines
plotRAO(vessel,[],true)             % Default headings, black-and-white lines
```

Figures 1 and 2 show motion RAOs; figures 3 and 4 show force RAOs. Each figure has three rows for three DOFs, with amplitude on the left and phase on the right. The first speed case is used. Headings are specified in degrees and must be present in `vessel.headings`; no interpolation is performed.
