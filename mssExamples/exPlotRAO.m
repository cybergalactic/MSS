function exPlotRAO()
% Example plotting the Otter USV motion and force RAOs.
% Run exPlotRAO to plot the bundled 80 kg Otter dataset.
%
% Author:    Thor I. Fossen
% Date:      2026-10-26
% Revisions: 

load(resolveHydroVesselFile('otter_80kg.mat'), 'vessel');
plotRAO(vessel,0:30:180);

end

