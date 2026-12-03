function [summary, model, hasForceRAO] = checkHydroVessel(matFile)
% checkHydroVessel opens a file picker for an MSS vessel MAT-file.
% checkHydroVessel(matFile) checks a specified file from the command line.
%
% The report summarizes the force RAO grids and saved damping inputs. It
% displays saved M, D and G or computes them in memory from the hydrodynamic
% data and saved damping inputs. The calculation uses the saved PM frequency
% parameter when present, or the MSS reference of 1.0 rad/s. The MAT-file is
% read-only. A vessel-specific simulation can use its own damping settings.
%
% Author: Thor I. Fossen
% Date:   2026-12-03

useFilePicker = nargin == 0;
summary = {};
model = [];
hasForceRAO = false;
if useFilePicker
    [fileName, folder] = uigetfile({'*.mat', 'Vessel MAT-files (*.mat)'}, ...
        'Select a vessel MAT-file');
    if isequal(fileName, 0)
        return;
    end
    matFile = fullfile(folder, fileName);
end

try
    matPath = resolveHydroVesselFile(matFile);
    if ~any(strcmp(who('-file', matPath), 'vessel'))
        error('MSS:InvalidVesselFile', 'The MAT-file must contain a scalar vessel structure.');
    end
    data = load(matPath, 'vessel');
    if ~isstruct(data.vessel) || ~isscalar(data.vessel)
        error('MSS:InvalidVesselFile', ...
            'The MAT-file must contain a scalar vessel structure.');
    end
catch problem
    if useFilePicker
        errordlg(problem.message, 'Unable to open vessel MAT-file');
        return;
    end
    rethrow(problem);
end

vessel = data.vessel;
[raoSummary, hasForceRAO] = inspectForceRAOs(vessel);
[model, modelSummary] = inspectManeuveringModel(vessel);

fprintf('\nVessel MAT-file %s\n%s\n%s\n\n', ...
    matPath, raoSummary, modelSummary);
displayDampingInputs(vessel);
displayHydroData(model);

[~, name, extension] = fileparts(matPath);
summary = {[name extension]; ''; raoSummary; modelSummary; ''; ...
    'See the Command Window for details.'};
if useFilePicker
    msgbox(summary, 'Vessel MAT-file check');
end

end

function [summary, valid] = inspectForceRAOs(vessel)
valid = false;
if ~isfield(vessel, 'forceRAO') || isempty(vessel.forceRAO)
    summary = 'Force RAOs are missing.';
    return;
end

rao = vessel.forceRAO;
if ~isstruct(rao) || ~isscalar(rao) || ...
        ~all(isfield(rao, {'w', 'amp', 'phase'})) || ...
        ~isfield(vessel, 'headings') || ...
        ~isIncreasingGrid(rao.w, 2) || ...
        ~isIncreasingGrid(vessel.headings, 1) || vessel.headings(end) >= 2*pi
    summary = 'Force RAO frequency or heading data are incomplete or invalid.';
    return;
end

if ~iscell(rao.amp) || ~iscell(rao.phase) || ...
        numel(rao.amp) ~= 6 || numel(rao.phase) ~= 6
    summary = 'Force RAOs require amplitude and phase for all six DOFs.';
    return;
end

nFreqs = numel(rao.w);
nHeadings = numel(vessel.headings);
for dof = 1:6
    amp = rao.amp{dof};
    phase = rao.phase{dof};
    if isempty(amp) || isempty(phase) || ...
            size(amp, 1) ~= nFreqs || size(amp, 2) ~= nHeadings || ...
            size(phase, 1) ~= nFreqs || size(phase, 2) ~= nHeadings || ...
            ~isFiniteRealNumeric(amp(:, :, 1)) || ...
            ~isFiniteRealNumeric(phase(:, :, 1))
        summary = sprintf('Force RAO amplitude or phase data are invalid for DOF %d.', dof);
        return;
    end
end

summary = sprintf('Force RAOs: %.4g to %.4g rad/s, %.4g to %.4g deg (%d headings).', ...
    rao.w(1), rao.w(end), rad2deg(vessel.headings(1)), ...
    rad2deg(vessel.headings(end)), nHeadings);
valid = true;
end

function [model, summary] = inspectManeuveringModel(vessel)
matrixNames = {'M', 'D', 'G'};
model = vessel;
for i = 1:numel(matrixNames)
    name = matrixNames{i};
    if isfield(model, name) && ~isMatrix6(model.(name))
        model = rmfield(model, name);
    end
end
if all(isfield(model, matrixNames))
    summary = 'Showing M, D and G as saved in the MAT-file.';
    return;
end

required = {'MRB', 'A', 'B', 'C', 'freqs'};
missing = required(~isfield(vessel, required));
if ~isempty(missing)
    summary = ['Cannot compute M, D and G. Missing ' strjoin(missing, ', ') '.'];
    return;
end
if ~isIncreasingGrid(vessel.freqs, 2) || nnz(vessel.freqs < 10) < 2 || ...
        ~isMatrix6(vessel.MRB) || ...
        ~isCoefficientTable(vessel.A) || size(vessel.A, 3) ~= numel(vessel.freqs) || ...
        ~isCoefficientTable(vessel.B) || size(vessel.B, 3) ~= numel(vessel.freqs) || ...
        ~isCoefficientTable(vessel.C)
    summary = 'Cannot compute M, D and G. Invalid frequency grid or coefficient matrices.';
    return;
end

% Match computeManeuveringModel's heave classification and verify that it
% can use stored inputs without requesting damping values interactively.
G345 = vessel.C(3:5, 3:5, 1);
if abs(G345(1, 1)) > 1e-10 * max(1, norm(G345, 'fro'))
    dampingFields = {'T_126', 'delta_zeta_345'};
else
    dampingFields = {'T_1236', 'delta_zeta_45'};
end
powerBased = struct();
if isfield(vessel, 'powerBased') && isstruct(vessel.powerBased) && ...
        isscalar(vessel.powerBased)
    powerBased = vessel.powerBased;
end
if strcmp(dampingFields{1}, 'T_126') && ...
        isfield(powerBased, 'kappa_126') && ~isempty(powerBased.kappa_126)
    dampingFields{1} = 'kappa_126';
end
missing = dampingFields(~isfield(powerBased, dampingFields));
for i = 1:numel(dampingFields)
    name = dampingFields{i};
    if isfield(powerBased, name) && isempty(powerBased.(name))
        missing{end+1} = name;
    end
end
if ~isempty(missing)
    summary = ['Cannot compute M, D and G. Missing damping inputs: ' ...
        strjoin(missing, ', ') '.'];
    return;
end

omega_p = 1.0;
if isfield(powerBased, 'omega_p') && ~isempty(powerBased.omega_p)
    omega_p = powerBased.omega_p;
end
if ~isFiniteRealNumeric(omega_p) || ~isscalar(omega_p) || omega_p <= 0
    summary = 'Cannot compute M, D and G. The saved PM frequency parameter is invalid.';
    return;
end
try
    equivalent = computeManeuveringModel(vessel, omega_p);
    if ~isMatrix6(equivalent.M) || ~isMatrix6(equivalent.D) || ...
            ~isMatrix6(equivalent.G) || ~isMatrix6(equivalent.Minv)
        error('The computed maneuvering matrices are nonfinite or complex.');
    end
    model = equivalent;
    summary = sprintf('Computed M, D and G in memory using PM omega_p = %.4g rad/s.', omega_p);
catch problem
    summary = sprintf('Cannot compute M, D and G at PM omega_p = %.4g rad/s. %s', ...
        omega_p, problem.message);
end
end

function displayDampingInputs(vessel)
fprintf('Damping inputs from the MAT-file\n');
if ~isfield(vessel, 'powerBased') || ~isstruct(vessel.powerBased) || ...
        ~isscalar(vessel.powerBased)
    fprintf('  No saved power-based damping inputs.\n\n');
    return;
end

powerBased = vessel.powerBased;
fields = {'T_126', 'T_1236', 'kappa_126', ...
    'delta_zeta_345', 'delta_zeta_45', 'nonlinear_456'};
for i = 1:numel(fields)
    name = fields{i};
    if isfield(powerBased, name) && isnumeric(powerBased.(name))
        values = powerBased.(name);
        fprintf('  %s = %s\n', name, mat2str(values(:).', 6));
    end
end
if ~isfield(powerBased, 'nonlinear_456') || isempty(powerBased.nonlinear_456)
    fprintf('  No saved nonlinear_456 multipliers.\n');
elseif ~isFiniteRealNumeric(powerBased.nonlinear_456) || ...
        ~isvector(powerBased.nonlinear_456) || numel(powerBased.nonlinear_456) ~= 3 || ...
        any(powerBased.nonlinear_456 < 0)
    fprintf('  nonlinear_456 requires three finite nonnegative multipliers.\n');
end
fprintf('\n');
end

function valid = isIncreasingGrid(values, minCount)
valid = isFiniteRealNumeric(values) && isvector(values) && ...
    numel(values) >= minCount && values(1) >= 0 && all(diff(values) > 0);
end

function valid = isMatrix6(values)
valid = isFiniteRealNumeric(values) && isequal(size(values), [6 6]);
end

function valid = isCoefficientTable(values)
valid = isFiniteRealNumeric(values) && size(values, 1) == 6 && ...
    size(values, 2) == 6 && ~isempty(values);
end

function valid = isFiniteRealNumeric(values)
valid = isnumeric(values) && isreal(values) && all(isfinite(values(:)));
end
