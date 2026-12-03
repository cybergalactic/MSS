% The m-files of the MSS (Marine Systems Simulator) toolbox are fully
% compatible with MATLAB (https://www.mathworks.com) and the free software
% GNU Octave (https://www.octave.org), facilitating broad accessibility and
% application in marine systems simulation. It includes models for ships,
% underwater vehicles, uncrewed surface vehicles, and floating structures,
% as well as the Skywalker X8 fixed-wing UAV.
% The library also contains guidance, navigation, and control (GNC) functions
% for time-domain simulation.
%
% To begin using the MSS toolbox, ensure it is installed and properly set
% up in your MATLAB/Octave environment. Copy the directory MSS/... to your
% computer and "add the path with subfolders" to MATLAB/Octave.
%
%   >> mssHelp  - Online Quick Reference Guide
%   >> mssCraft - List hydrodynamic MAT-files and all CRAFT models
%   >> SIMhydroVessel - Check and simulate an exported vessel MAT-file
%
% Useful demonstrations and examples:
%
%   Book examples       /MSS/mssExamples/
%   GNC m-file demos    /MSS/mssDemos/
%   Craft simulations   /MSS/CRAFT/
%   Hydrodynamic data   /MSS/HYDRO/
%
% The algorithms are described in the lecture notes available at
% https://wiley.fossen.biz, and in the book by T. I. Fossen (2027),
% Handbook of Marine Craft Hydrodynamics and Motion Control, 3rd edition,
% published by John Wiley & Sons Ltd.
%
% CRAFT includes established, ready-to-run marine craft models and the
% hydroVessel equations for user-defined 6-DOF models. Hydrodynamic data can
% be generated using the commercial WAMIT program or the free,
% open-source Capytaine solver. Import tools, example data, and processing
% instructions are located under /MSS/HYDRO/. The license-free workflow and
% vessel-data exporter are provided by MSS-Capytaine:
%
%   https://github.com/cybergalactic/MSS-Capytaine
%
% Dedicated unified maneuvering/seakeeping simulations include SIMotter,
% SIMlauvMarie, SIMblueROV2, and SIMblueROV2Heavy, with nonlinear dynamics,
% currents, and wave RAOs.
% SIMotter also offers the first-principles otter_legacy model for comparison.
