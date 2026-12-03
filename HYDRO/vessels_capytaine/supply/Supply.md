# Supply vessel (82.8 m)

`supply.mat` contains the zero-speed hydrodynamics for the 82.8 m supply
vessel. The [MSS-Capytaine `supply_mgf` case](https://github.com/cybergalactic/MSS-Capytaine/tree/main/vessels_capytaine/supply_mgf)
uses the hull geometry from the former ShipX supply dataset. The 76.2 m WOPC
model is documented in
[`northernClipper.m`](../../../CRAFT/SHIP/models/northernClipper.m).

The file includes rigid-body properties, frequency-dependent added mass and
radiation damping, hydrostatic restoring, force and motion RAOs, and mean
wave-drift loads. Data use forward-starboard-down axes at the center of gravity.
Stored damping inputs are `T_126 = [6.4 2.4 3.3]` s and
`delta_zeta_345 = [0 0.1 0]`. MSS computes the power-based model using the
Pierson–Moskowitz spectrum in Fossen (2025), Eq. (7), with `omega_p = 1.0`
rad/s by default.

Run `checkHydroVessel('supply.mat')` to inspect the vessel file. To plot the
additional viscous damping, run:

```matlab
load(resolveHydroVesselFile('supply.mat'), 'vessel');
vessel = computeManeuveringModel(vessel);
plotBv(vessel);
```

To regenerate in MSS-Capytaine 1.2, run `python main.py supply_mgf`.
Copy `vessels_capytaine/supply_mgf/supply.mat` into this directory.
Changing only JSON damping inputs requires `python main.py supply_mgf --update-damping`
and copying the updated MAT-file; no hydrodynamic solve is required.

These are zero-speed hydrodynamics. Forward-speed wave encounter calculations
do not supply speed-dependent added-mass or radiation-damping matrices.
