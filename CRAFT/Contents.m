% CRAFT - Marine craft and UAV models and time-domain simulation scripts
%
% CRAFT provides established craft models and a unified workflow for
% user-defined 6-DOF vessels generated from WAMIT or Capytaine
% seakeeping data. Full documentation is available in CRAFT/CRAFT-Library.md.
%
% Hydrodynamic vessel workflow:
%   SIMhydroVessel  - Vessel MAT-file check and configurable 6-DOF simulation.
%   hydroVessel     - Nonlinear 12-state, 6-DOF equations of motion using
%                     the common MSS vessel structure.
%
% AUV simulation scripts and models:
%   SIMdsrv         - DSRV depth-control simulation.
%   SIMlauvMarie    - LAUV Marie simulation with currents, directional waves,
%                     depth/heading control, and 3-D ALOS path following.
%   SIMnpsauv       - NPS AUV depth, heading, and 3-D path-following simulation.
%   SIMremus100     - REMUS 100 depth, heading, and 3-D path-following simulation.
%   DSRV            - Deep Submergence Rescue Vehicle model.
%   lauvMarie       - Unified LAUV Marie seakeeping/maneuvering model using
%                     MSS-Capytaine data and nonlinear hydrodynamic terms.
%   npsauv          - Naval Postgraduate School AUV model.
%   remus100        - REMUS 100 AUV model.
%
% ROV simulations and models:
%   SIMblueROV2      - BlueROV2 depth control and ALOS waypoint following
%                      with six-thruster allocation, currents, and wave loads.
%   blueROV2         - Unified 6-DOF BlueROV2 model using MSS-Capytaine data.
%   SIMblueROV2Heavy - BlueROV2 Heavy depth control and ALOS waypoint following
%                      with eight-thruster allocation in all six axes.
%   blueROV2Heavy    - Unified 6-DOF Heavy model with a 6-by-8 input matrix.
%
% Articulated underwater robot:
%   SIMeelume        - Eelume pose and joint control in an ocean current.
%   eelume           - Nine-link Eelume articulated-body dynamics.
%
% Fixed-wing UAV:
%   SIMskywalkerX8   - Skywalker X8 trim, LOS waypoint following with filtered
%                      course commands, and altitude and airspeed control.
%   skywalkerX8      - Nonlinear 6-DOF flying-wing model with electric propulsion.
%
% USV simulation scripts and models:
%   SIMotter        - Otter heading/path-following simulation with currents,
%                     waves, an integrated GUI, and a legacy-model option.
%   otter           - Unified Otter maneuvering/seakeeping model using
%                     MSS-Capytaine data and nonlinear hydrodynamic terms.
%   otter_legacy    - First-principles Otter model developed in 2019-2026.
%
% Ship and floating-structure simulation scripts:
%   SIMclarke83     - Generic ship maneuvering and heading-control simulation.
%   SIMcontainer    - Container and linear-container ship simulation.
%   SIMfrigate      - Frigate heading-autopilot simulation.
%   SIMmariner      - Mariner heading and path-following simulation.
%   SIMnavalvessel  - Multipurpose naval-vessel simulation.
%   SIMnorthernClipper - Northern Clipper low-speed DP simulation.
%   SIMosv          - Offshore supply vessel DP and control-allocation simulation.
%   SIMsemisub      - Semisubmersible 6-DOF control simulation.
%   SIMtanker       - Course-unstable tanker heading-control simulation.
%   SIMzeefakkel    - Zeefakkel heading-autopilot simulation.
%
% Ship and floating-structure models:
%   clarke83        - Linear ship maneuvering model parameterized by L, B, and T.
%   container       - Nonlinear container-ship model with roll dynamics.
%   Lcontainer      - Linearized container-ship model with roll dynamics.
%   frigate         - Nonlinear frigate heading model.
%   mariner         - Nonlinear Mariner-class ship model.
%   navalvessel     - Nonlinear multipurpose naval-vessel model.
%   northernClipper - Linear 76.2 m Northern Clipper low-speed DP model.
%   osv             - Nonlinear offshore supply vessel model.
%   rig             - Linear semisubmersible mass-spring-damper model.
%   tanker          - Nonlinear course-unstable tanker model.
%   zeefakkel       - Nonlinear Zeefakkel recreational-craft model.
%
% See also MSSHELP.
