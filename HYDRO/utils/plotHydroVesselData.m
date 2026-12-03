function figures = plotHydroVesselData(vessel, hasForceRAO, figures)
% Plot the available hydrodynamic data in figures owned by the setup window.

hasDamping = isfield(vessel, 'powerBased') && isstruct(vessel.powerBased) && ...
    isscalar(vessel.powerBased) && all(isfield(vessel.powerBased, {'B_eq', 'Bv'})) && ...
    ~isempty(vessel.powerBased.B_eq) && ~isempty(vessel.powerBased.Bv);
headings = rad2deg(vessel.headings(:));
hasDrift = isfield(vessel, 'drift') && isstruct(vessel.drift) && ...
    isscalar(vessel.drift) && all(isfield(vessel.drift, {'w', 'coeff'})) && ...
    numel(headings) == 36 && all(abs(headings - (0:10:350)') < 1e-6);

names = {'Force RAOs: surge, sway, heave', 'Force RAOs: roll, pitch, yaw', ...
    'Added mass', 'Radiation damping', 'Longitudinal damping', ...
    'Lateral damping', 'Mean wave drift'};
available = [hasForceRAO, hasForceRAO, true, true, hasDamping, hasDamping, hasDrift];
for i = 1:numel(names)
    hasFigure = ~isempty(figures{i}) && isgraphics(figures{i}, 'figure');
    if available(i) && ~hasFigure
        figures{i} = figure('Name', names{i}, 'NumberTitle', 'off');
    elseif ~available(i) && hasFigure
        delete(figures{i});
        figures{i} = [];
    end
end

if hasForceRAO
    % Use headings from this dataset, even if its grid differs from the default.
    [~, nearest] = min(abs(mod(headings - [0 30 60 90] + 180, 360) - 180), [], 1);
    selectedHeadings = headings(unique(nearest, 'stable'));
    plotRAO(vessel, selectedHeadings, false, {[], [], figures{1}, figures{2}});
end
plotABC(vessel, 'A', 1, figures(3));
plotABC(vessel, 'B', 1, figures(4));
if hasDamping
    plotBv(vessel, figures(5:6));
end
if hasDrift
    plotWD(vessel, 'rads', 1, figures{7});
end
end
