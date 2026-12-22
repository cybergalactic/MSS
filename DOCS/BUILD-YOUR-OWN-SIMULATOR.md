# How to Build Your Own Marine Craft Simulator

The default MSS workflow uses the open-source Capytaine solver.
[MSS-Capytaine](https://github.com/cybergalactic/MSS-Capytaine) computes
hydrodynamic data from your hull geometry and exports a vessel MAT-file.
Use that file for a preliminary test in MATLAB or GNU Octave, then build
your craft-specific model and simulator.

![CSV hull sections and Capytaine panel meshes for the surface Test ship and submerged LAUV Marie, with each center of gravity marked in red](images/vessel-geometry.png)

*Test ship and LAUV Marie hull sections and meshes from [MSS-Capytaine](https://github.com/cybergalactic/MSS-Capytaine).*

## 1. Check a bundled vessel

After [installing MSS](GETTING-STARTED.md#1-install-mss), run:

```matlab
SIMhydroVessel
```

Choose **Open vessel** and open
`HYDRO/vessels_capytaine/testShip/testShip.mat`. The bundled dataset lets
you try **Plot hydrodynamics**, **Check MAT-file**, or **Run simulation**
before installing Python or generating a mesh.

## 2. Prepare your hull and vessel properties

Install [MSS-Capytaine](https://github.com/cybergalactic/MSS-Capytaine#requirements)
separately. Start with its [vessel configuration guide](https://github.com/cybergalactic/MSS-Capytaine/blob/main/How%20to%20configure%20the%20vessel%20JSON%20file.md)
and copy a case that matches your craft. Use the `testShip_csv` case for a
surface monohull or `LAUV_marie_csv` for a submerged vehicle.

Put your geometry and `config.json` together in a case folder such as
`vessels_capytaine/myVessel_csv/`. Use **CSV hull offsets** if you have
hull sections and need MSS-Capytaine to generate the panels. Existing
STL or GDF meshes and MGF hull sections are also supported.

![Five rows from the Test ship offsets CSV mapped to a hull section, with the section's station marked on the waterline plan](images/offset-points-csv.png)

*How the Test ship CSV defines one hull section.*

Set `geometry_file`, `body_name`, and `output_filename` to match your
case. Enter the mass, center of gravity (CG), and inertia properties for
the same loading condition as the hull geometry. Check the waterline for a
surface craft or the submergence depth for an underwater vehicle. Use metres
and MSS forward–starboard–down axes for CSV coordinates, STL vertices, and
reference points in the JSON. Set the frequency grid, mesh resolution, and
viscous damping inputs for your vessel.

## 3. Generate and check the vessel MAT-file

From the MSS-Capytaine repository root, run:

```sh
python main.py myVessel_csv
```

With `output_filename` set to `myVessel.mat`, the exporter writes
`vessels_capytaine/myVessel_csv/myVessel.mat` beside `config.json`.
The file contains the MSS `vessel` structure with rigid-body properties,
added mass, radiation damping, hydrostatic restoring, and wave-response data.
The hydrodynamic coefficients are computed at zero forward speed and
exported about the CG.

If you edit only the saved damping inputs, use
`python main.py myVessel_csv --update-damping` to refresh the MAT-file.

## 4. Test the export with SIMhydroVessel

Run `SIMhydroVessel`, choose **Open vessel**, and open your case's
`config.json` inside the MSS-Capytaine installation. MSS finds the
geometry viewer and the MAT-file named by `output_filename`.

- **View geometry** shows the source offsets or panels and the saved solver
  mesh when available. Check the hull shape, waterline or submergence, and CG.
- **Plot hydrodynamics** shows the force RAOs, added mass, radiation
  damping, and available damping and mean wave-drift data from the export.
  Check convergence over the frequency range of interest.

You can also open a standalone MAT-file for hydrodynamic plots and
simulation. Select **Check MAT-file** to review the force RAO frequency
and heading coverage.
The Command Window shows the vessel particulars, the saved damping inputs,
and the maneuvering matrices. To use the same check without a picker, pass
the full path to `checkHydroVessel`.

The check is read-only. It displays saved maneuvering matrices when present.
For a new export it computes them in memory using the saved damping inputs
and reports the Pierson–Moskowitz frequency parameter used for the weighting.

For a preliminary run, set the waves, current, initial conditions, damping,
and controller in the same window. Select **Run simulation** to plot the
motion and wave loads from the generic equations in
[`hydroVessel.m`](../CRAFT/hydroVessel.m). The setup window stays open so you
can adjust the settings and run again. Select **Close** in the **Vessel data**
panel when finished.

## 5. Build and validate your craft-specific simulator

After the preliminary tests, use the checked MAT-file in your own model and
simulation:

- **`myVessel.m`** implements the craft dynamics. Use `hydroVessel.m` as a
  starting point for the 6-DOF equations and add propulsion, actuator
  dynamics and limits, and any craft-specific forces such as control-surface
  loads or nonlinear drag. Keep the hull data and applied loads at the same
  reference point.
- **`SIMmyVessel.m`** loads the MAT-file, computes the equivalent matrices
  for the chosen PM frequency parameter, and sets the initial state, waves,
  and current. Add the guidance, navigation, and control for the intended
  application, then run the model and plot the results.

The [Otter USV](../CRAFT/USV/models/otter.m) and
[LAUV Marie](../CRAFT/AUV/models/lauvMarie.m) models show how to extend the
baseline for different craft.

Calibrate the added terms using available free-decay tests, maneuvering
trials, or other measurements, and assess the model against separate data
over the intended operating range.

For existing WAMIT solver results, see the
[WAMIT configuration and import guide](../HYDRO/vessels_wamit/WAMIT-Configuration.md).
