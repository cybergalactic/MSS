# Wigley benchmark hull

`wigley.mat` is copied from `MSS-Capytaine/vessels/wigley/wigley.mat`.
It contains zero-speed Capytaine hydrodynamics, first-order RAOs, signed mean
drift and JSON-selected damping inputs under `vessel.powerBased`.
The saved inputs are `T_126 = [80 8 12]` s,
`delta_zeta_345 = [0 0.1 0]` and `nonlinear_456 = [0 0 0]`.

Run `checkHydroVessel('wigley.mat')` to inspect the vessel file.
Regenerate with `python main.py wigley` in MSS-Capytaine, or refresh only
damping inputs with `python main.py wigley --update-damping`, then copy
the resulting MAT-file here.

The source geometry is credited to the OpenFOAM Foundation, via Ddcampayo's
[Wikimedia Commons upload](https://commons.wikimedia.org/wiki/File:Wigley_hull.stl).
The adapted mesh is distributed in MSS-Capytaine under CC BY-SA 4.0; see its
[source and licence notice](https://github.com/cybergalactic/MSS-Capytaine/blob/main/vessels/wigley/README.md#source-and-licence).
Geometry files are not included in this MSS directory.
