function guiSIMhydroVessel(runSimulation)
% guiSIMhydroVessel(runSimulation) opens the hydrodynamic vessel setup.
% Run simulation passes the vessel and the edited settings to the callback.
% The setup stays open so another run can use the same or revised settings.
%
% Author:    Thor I. Fossen
% Date:      2026-10-04
% Revisions:
%   2026-10-04 Added user-facing controller names while preserving the
%              internal DPsystem and headingAutopilot mode flags.
%   2026-10-07 Added loading of custom MSS-compatible vessel MAT-files.
%   2026-10-24 Emphasize custom model testing; keep demonstration/imported
%              cases and use SIMlauvMarie for the dedicated LAUV model.
%   2026-12-03 Open an MSS-Capytaine case or a standalone MAT-file.

selectedMatFile = '';
selectedConfigFile = '';
hydroFigures = cell(1, 7);
hydroPath = fileparts(fileparts(mfilename('fullpath')));
customStartFile = [hydroPath filesep];

f = figure('Position', [120, 60, 1084, 532], ...
    'Name', 'Hydrodynamic vessel simulation', ...
    'MenuBar', 'none', ...
    'NumberTitle', 'off', ...
    'Resize', 'off', ...
    'WindowStyle', 'normal', ...
    'CloseRequestFcn', @onClose);

% Vessel file selection and inspection.
pVessel = uipanel('Parent', f, ...
    'Units', 'pixels', ...
    'Position', [12 330 342 190], ...
    'Title', 'Vessel data', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');

buttonLoad = uicontrol('Parent', pVessel, ...
    'Style', 'pushbutton', ...
    'String', 'Open vessel...', ...
    'Position', [14 136 312 30], ...
    'FontSize', 10, ...
    'FontWeight', 'bold', ...
    'Callback', @onBrowseVessel);
textStatus = addText(pVessel, ...
    {'Open an MSS-Capytaine config.json'; 'or a standalone vessel MAT-file.'}, ...
    [14 86 312 45], 'normal');
buttonGeometry = uicontrol('Parent', pVessel, ...
    'Style', 'pushbutton', ...
    'String', 'View geometry', ...
    'Position', [14 51 151 28], ...
    'FontSize', 10, ...
    'Enable', 'off', ...
    'Callback', @onViewGeometry);
buttonHydrodynamics = uicontrol('Parent', pVessel, ...
    'Style', 'pushbutton', ...
    'String', 'Plot hydrodynamics', ...
    'Position', [175 51 151 28], ...
    'FontSize', 10, ...
    'Enable', 'off', ...
    'Interruptible', 'off', ...
    'BusyAction', 'cancel', ...
    'Callback', @onPlotHydrodynamics);
buttonCheck = uicontrol('Parent', pVessel, ...
    'Style', 'pushbutton', ...
    'String', 'Check MAT-file', ...
    'Position', [14 8 101 28], ...
    'FontSize', 10, ...
    'Enable', 'off', ...
    'Callback', @onCheckFile);
buttonRun = uicontrol('Parent', pVessel, ...
    'Style', 'pushbutton', ...
    'String', 'Run simulation', ...
    'Position', [125 8 120 28], ...
    'FontSize', 10, ...
    'FontWeight', 'bold', ...
    'Enable', 'off', ...
    'Interruptible', 'off', ...
    'BusyAction', 'cancel', ...
    'Callback', @onRun);
uicontrol('Parent', pVessel, ...
    'Style', 'pushbutton', ...
    'String', 'Close', ...
    'Position', [255 8 71 28], ...
    'FontSize', 10, ...
    'Callback', @onClose);

% Environmental parameters
pEnvironment = uipanel('Parent', f, ...
    'Units', 'pixels', ...
    'Position', [12 12 342 306], ...
    'Title', 'Environment', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');

addText(pEnvironment, 'Wave spectrum', [15 251 173 22], 'normal');
popupSpectrum = uicontrol('Parent', pEnvironment, ...
    'Style', 'popupmenu', ...
    'String', {'Modified PM', 'JONSWAP', 'Torsethaugen'}, ...
    'Position', [205 251 120 25], ...
    'FontSize', 10);

checkboxSpreading = uicontrol('Parent', pEnvironment, ...
    'Style', 'checkbox', ...
    'String', 'Enable directional spreading', ...
    'Position', [15 219 240 25], ...
    'FontSize', 10);

editHs = addEdit(pEnvironment, 'Significant wave height Hs (m)', 189, 190, 120);
editW0 = addEdit(pEnvironment, 'Peak frequency w0 (rad/s)', 161, 190, 120);
editBetaWave = addEdit(pEnvironment, 'Wave direction (deg)', 133, 190, 120);
editVc = addEdit(pEnvironment, 'Current speed Vc (m/s)', 105, 190, 120);
editBetaVc = addEdit(pEnvironment, 'Current direction (deg)', 77, 190, 120);
editNumFreq = addEdit(pEnvironment, 'Frequency intervals (> 50)', 49, 190, 120);
editNumDirections = addEdit(pEnvironment, 'Wave directions (> 15)', 21, 190, 120);

% Simulation and initial state
pSimulation = uipanel('Parent', f, ...
    'Units', 'pixels', ...
    'Position', [366 274 360 246], ...
    'Title', 'Simulation and initial state', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');

editTFinal = addEdit(pSimulation, 'Simulation time (s)', 198, 171, 156);
editH = addEdit(pSimulation, 'Integration step h (s)', 166, 171, 156);
textRAOUpdate = addText(pSimulation, '', ...
    [15 138 327 22], 'normal');
editChangeTime = addEdit(pSimulation, 'Setpoint change time (s)', 110, 171, 156);
editEta0 = addEdit(pSimulation, ...
    'eta = [xn yn zn phi theta psi]', 78, 171, 156);
addText(pSimulation, 'Positions in m, angles in deg', ...
    [15 54 327 20], 'normal');
editNu0 = addEdit(pSimulation, ...
    'nu = [u v w p q r]', 27, 171, 156);
addText(pSimulation, 'Linear velocities in m/s, angular rates in rad/s', ...
    [15 5 327 20], 'normal');

% Controller parameters
pControl = uipanel('Parent', f, ...
    'Units', 'pixels', ...
    'Position', [366 12 706 250], ...
    'Title', 'Control system', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');

addText(pControl, 'Controller', [15 204 100 22], 'bold');
controlLabels = {'DP control system', 'Heading autopilot'};
controlModes = {'DPsystem', 'headingAutopilot'};
popupControl = uicontrol('Parent', pControl, ...
    'Style', 'popupmenu', ...
    'String', controlLabels, ...
    'Position', [120 204 180 25], ...
    'FontSize', 10);

pDP = uipanel('Parent', pControl, ...
    'Units', 'pixels', ...
    'Position', [12 10 334 184], ...
    'Title', 'Dynamic positioning', ...
    'FontSize', 11, ...
    'FontWeight', 'bold');

editEtaRef = addEdit(pDP, 'Initial eta_ref [x y psi]', 137, 160, 143);
editEtaRefAfter = addEdit(pDP, 'After change [x y psi]', 110, 160, 143);
addText(pDP, 'Positions in m, heading in deg', [15 86 303 20], 'normal');
editDPWn = addEdit(pDP, 'wn [x y psi] (rad/s)', 61, 160, 143);
editDPZeta = addEdit(pDP, 'zeta [x y psi]', 34, 160, 143);
editTf = addEdit(pDP, 'Setpoint filter T_f (s)', 7, 160, 143);

pHeading = uipanel('Parent', pControl, ...
    'Units', 'pixels', ...
    'Position', [358 10 334 184], ...
    'Title', 'Heading autopilot', ...
    'FontSize', 11, ...
    'FontWeight', 'bold');

editPsiRef = addEdit(pHeading, 'Initial heading (deg)', 137, 160, 143);
editPsiRefAfter = addEdit(pHeading, 'Heading after change (deg)', 111, 160, 143);
editRMax = addEdit(pHeading, 'Maximum yaw rate (deg/s)', 85, 160, 143);
editHeadingWn = addEdit(pHeading, 'Natural frequency (rad/s)', 59, 160, 143);
editHeadingZeta = addEdit(pHeading, 'Relative damping ratio', 33, 160, 143);
editTauX = addEdit(pHeading, 'Constant surge force (N)', 7, 160, 143);

% Damping parameters
pDamping = uipanel('Parent', f, ...
    'Units', 'pixels', ...
    'Position', [738 331 334 189], ...
    'Title', 'Viscous damping', ...
    'FontSize', 12, ...
    'FontWeight', 'bold');

editAperiodicDamping = addEdit(pDamping, 'Aperiodic damping', ...
    137, 160, 143);
textAperiodicDamping = addText(pDamping, 'T_126 [s]: [surge sway yaw]', ...
    [15 114 303 20], 'normal');
editDeltaZeta = addEdit(pDamping, 'Damping ratio increase', ...
    86, 160, 143);
textDeltaZeta = addText(pDamping, 'delta_zeta_345: [heave roll pitch]', ...
    [15 63 303 20], 'normal');
editNonlinear456 = addEdit(pDamping, 'Quadratic damping factors', ...
    35, 160, 143);
addText(pDamping, 'kappa_456: [roll pitch yaw]', ...
    [15 12 303 20], 'normal');

settings = findobj([pEnvironment pSimulation pControl pDamping], 'Type', 'uicontrol');
set(settings, 'Enable', 'off');
matControls = [buttonCheck; buttonHydrodynamics; buttonRun; settings(:)];

    function onBrowseVessel(~, ~)
        [fileName, pathName] = uigetfile( ...
            {'*.json;*.mat', 'Vessel data (*.json, *.mat)'; ...
             '*.json', 'MSS-Capytaine case (*.json)'; ...
             '*.mat', 'Vessel MAT-file (*.mat)'}, ...
            'Open vessel', ...
            customStartFile);
        if ~ishandle(f)
            return;
        end
        figure(f);
        if isequal(fileName, 0)
            return
        end

        try
            selection = fullfile(pathName, fileName);
            [~, ~, extension] = fileparts(selection);
            configPath = '';
            label = fileName;
            switch lower(extension)
                case '.json'
                    configPath = selection;
                    [matPath, label] = capytaineCaseExport(configPath);
                case '.mat'
                    matPath = selection;
                otherwise
                    error('Select an MSS-Capytaine JSON file or an MSS vessel MAT-file.');
            end
            if ~isempty(configPath) && ~isfile(matPath)
                status = {label; 'Export missing. Run MSS-Capytaine for this case.'};
                matPath = '';
            else
                loadHydroVesselFile(matPath);
                populateControls(hydroVesselConfig(matPath, true));
                [~, stem, extension] = fileparts(matPath);
                status = {label; ['MAT-file: ' stem extension]};
            end
            selectedConfigFile = configPath;
            selectedMatFile = matPath;
            customStartFile = selection;
            set(f, 'Name', ['Hydrodynamic vessel simulation - ', label]);
            set(textStatus, 'String', status);
            updateControls();
        catch exception
            errordlg(exception.message, 'Unable to load vessel', 'modal');
        end
    end

    function onViewGeometry(~, ~)
        try
            viewCapytaineGeometry(selectedConfigFile);
        catch exception
            errordlg(exception.message, 'Unable to view hull geometry', 'modal');
        end
    end

    function onPlotHydrodynamics(~, ~)
        try
            [~, vessel, hasForceRAO] = checkHydroVessel(selectedMatFile);
            hydroFigures = plotHydroVesselData(vessel, hasForceRAO, hydroFigures);
        catch exception
            errordlg(exception.message, 'Unable to plot hydrodynamics', 'modal');
        end
    end

    function onCheckFile(~, ~)
        try
            summary = checkHydroVessel(selectedMatFile);
            msgbox(summary, 'Vessel MAT-file check', 'none', 'modal');
        catch exception
            errordlg(exception.message, 'Unable to check vessel', 'modal');
        end
    end

    function populateControls(defaults)
        spectrumNames = get(popupSpectrum, 'String');
        spectrumIndex = find(strcmp(spectrumNames, ...
            defaults.environment.spectrumType), 1);
        if isempty(spectrumIndex)
            spectrumIndex = 1;
        end
        set(popupSpectrum, 'Value', spectrumIndex);
        set(checkboxSpreading, 'Value', defaults.environment.spreadingFlag);
        set(editHs, 'String', scalarText(defaults.environment.Hs));
        set(editW0, 'String', scalarText(defaults.environment.w0));
        set(editBetaWave, 'String', ...
            scalarText(rad2deg(defaults.environment.beta_wave)));
        set(editVc, 'String', scalarText(defaults.environment.Vc));
        set(editBetaVc, 'String', ...
            scalarText(rad2deg(defaults.environment.betaVc)));
        set(editNumFreq, 'String', ...
            scalarText(defaults.environment.numFreqIntervals));
        set(editNumDirections, 'String', ...
            scalarText(defaults.environment.numDirections));

        set(editTFinal, 'String', scalarText(defaults.simulation.T_final));
        set(editH, 'String', scalarText(defaults.simulation.h));
        set(textRAOUpdate, 'String', ...
            sprintf('RAO update period %g s', defaults.RAO_update_period));
        set(editChangeTime, 'String', ...
            scalarText(defaults.control.setpointChangeTime));

        eta0 = defaults.initial.eta(:)';
        eta0(4:6) = rad2deg(eta0(4:6));
        set(editEta0, 'String', vectorText(eta0));
        set(editNu0, 'String', vectorText(defaults.initial.nu));

        controlIndex = find(strcmp(controlModes, defaults.control.mode), 1);
        if isempty(controlIndex)
            controlIndex = 1;
        end
        set(popupControl, 'Value', controlIndex);

        etaRef = defaults.control.dp.eta_ref(:)';
        etaRef(3) = rad2deg(etaRef(3));
        etaRefAfter = defaults.control.dp.eta_ref_after(:)';
        etaRefAfter(3) = rad2deg(etaRefAfter(3));
        set(editEtaRef, 'String', vectorText(etaRef));
        set(editEtaRefAfter, 'String', vectorText(etaRefAfter));
        set(editDPWn, 'String', vectorText(defaults.control.dp.wn));
        set(editDPZeta, 'String', vectorText(defaults.control.dp.zeta));
        set(editTf, 'String', scalarText(defaults.control.dp.T_f));

        set(editPsiRef, 'String', ...
            scalarText(rad2deg(defaults.control.heading.psi_ref)));
        set(editPsiRefAfter, 'String', ...
            scalarText(rad2deg(defaults.control.heading.psi_ref_after)));
        set(editRMax, 'String', ...
            scalarText(rad2deg(defaults.control.heading.r_max)));
        set(editHeadingWn, 'String', ...
            scalarText(defaults.control.heading.wn));
        set(editHeadingZeta, 'String', ...
            scalarText(defaults.control.heading.zeta));
        set(editTauX, 'String', ...
            scalarText(defaults.control.heading.tauX));

        if isfield(defaults.damping, 'T_1236')
            set(editAperiodicDamping, 'String', ...
                vectorText(defaults.damping.T_1236));
            set(textAperiodicDamping, 'String', ...
                'T_1236 [s]: [surge sway heave yaw]');
            set(editDeltaZeta, 'String', ...
                vectorText(defaults.damping.delta_zeta_45));
            set(textDeltaZeta, 'String', ...
                'delta_zeta_45: [roll pitch]');
        else
            set(editAperiodicDamping, 'String', ...
                vectorText(defaults.damping.T_126));
            set(textAperiodicDamping, 'String', ...
                'T_126 [s]: [surge sway yaw]');
            set(editDeltaZeta, 'String', ...
                vectorText(defaults.damping.delta_zeta_345));
            set(textDeltaZeta, 'String', ...
                'delta_zeta_345: [heave roll pitch]');
        end
        set(editNonlinear456, 'String', ...
            vectorText(defaults.damping.nonlinear_456));
    end

    function onRun(~, ~)
        try
            matFile = selectedMatFile;
            newCfg = hydroVesselConfig(matFile, true);

            spectrumNames = get(popupSpectrum, 'String');
            newCfg.environment.spectrumType = ...
                spectrumNames{get(popupSpectrum, 'Value')};
            newCfg.environment.spreadingFlag = ...
                get(checkboxSpreading, 'Value');
            newCfg.environment.Hs = readScalar(editHs, 'Hs');
            newCfg.environment.w0 = readScalar(editW0, 'w0');
            newCfg.environment.beta_wave = deg2rad( ...
                readScalar(editBetaWave, 'wave direction'));
            newCfg.environment.Vc = readScalar(editVc, 'Vc');
            newCfg.environment.betaVc = deg2rad( ...
                readScalar(editBetaVc, 'current direction'));
            newCfg.environment.numFreqIntervals = ...
                readScalar(editNumFreq, 'frequency intervals');
            newCfg.environment.numDirections = ...
                readScalar(editNumDirections, 'wave directions');

            newCfg.simulation.T_final = ...
                readScalar(editTFinal, 'simulation time');
            newCfg.simulation.h = readScalar(editH, 'integration step');
            newCfg.control.setpointChangeTime = ...
                readScalar(editChangeTime, 'setpoint change time');

            eta0 = readVector(editEta0, 'initial eta', 6);
            eta0(4:6) = deg2rad(eta0(4:6));
            newCfg.initial.eta = eta0(:);
            newCfg.initial.nu = readVector(editNu0, 'initial nu', 6)';

            newCfg.control.mode = ...
                controlModes{get(popupControl, 'Value')};

            etaRef = readVector(editEtaRef, 'initial DP reference', 3);
            etaRef(3) = deg2rad(etaRef(3));
            newCfg.control.dp.eta_ref = etaRef(:);
            etaRefAfter = readVector(editEtaRefAfter, ...
                'DP reference after change', 3);
            etaRefAfter(3) = deg2rad(etaRefAfter(3));
            newCfg.control.dp.eta_ref_after = etaRefAfter(:);
            newCfg.control.dp.wn = readVector(editDPWn, 'DP wn', 3);
            newCfg.control.dp.zeta = ...
                readVector(editDPZeta, 'DP zeta', 3);
            newCfg.control.dp.T_f = readScalar(editTf, 'DP filter time');

            newCfg.control.heading.psi_ref = deg2rad( ...
                readScalar(editPsiRef, 'initial heading reference'));
            newCfg.control.heading.psi_ref_after = deg2rad( ...
                readScalar(editPsiRefAfter, 'heading reference after change'));
            newCfg.control.heading.r_max = deg2rad( ...
                readScalar(editRMax, 'maximum yaw rate'));
            newCfg.control.heading.wn = ...
                readScalar(editHeadingWn, 'heading natural frequency');
            newCfg.control.heading.zeta = ...
                readScalar(editHeadingZeta, 'heading damping ratio');
            newCfg.control.heading.tauX = ...
                readScalar(editTauX, 'constant surge force');

            if isfield(newCfg.damping, 'T_1236')
                newCfg.damping.T_1236 = ...
                    readVector(editAperiodicDamping, 'T_1236', 4);
                newCfg.damping.delta_zeta_45 = ...
                    readVector(editDeltaZeta, 'delta_zeta_45', 2);
            else
                newCfg.damping.T_126 = ...
                    readVector(editAperiodicDamping, 'T_126', 3);
                newCfg.damping.delta_zeta_345 = ...
                    readVector(editDeltaZeta, 'delta_zeta_345', 3);
            end
            newCfg.damping.nonlinear_456 = ...
                readVector(editNonlinear456, 'nonlinear kappa_456', 3);

            validateConfiguration(newCfg);

            matPath = resolveHydroVesselFile(matFile);
            data = loadHydroVesselFile(matPath);

            vessel = data.vessel;
            vessel.matFile = matFile;
            vessel.kappa_4 = newCfg.damping.nonlinear_456(1);
            vessel.kappa_5 = newCfg.damping.nonlinear_456(2);
            vessel.kappa_6 = newCfg.damping.nonlinear_456(3);
        catch exception
            errordlg(exception.message, 'Invalid configuration', 'modal');
            return;
        end

        set([buttonLoad; buttonGeometry; matControls], 'Enable', 'off');
        set(buttonRun, 'String', 'Running...');
        restoreControls = onCleanup(@restoreAfterRun); %#ok<NASGU>
        drawnow;
        try
            runSimulation(vessel, newCfg);
        catch exception
            errordlg(exception.message, 'Simulation failed', 'modal');
        end
    end

    function restoreAfterRun()
        if ishandle(f)
            set(buttonLoad, 'Enable', 'on');
            set(buttonRun, 'String', 'Run simulation');
            updateControls();
        end
    end

    function updateControls()
        set(buttonGeometry, 'Enable', onOff(~isempty(selectedConfigFile)));
        set(matControls, 'Enable', onOff(~isempty(selectedMatFile)));
    end

    function onClose(~, ~)
        delete(f);
    end

end

function [matPath, caseName] = capytaineCaseExport(configPath)
config = jsondecode(fileread(configPath));
caseDir = fileparts(configPath);
[~, caseName] = fileparts(caseDir);
if ~isstruct(config) || ~isscalar(config)
    error('The MSS-Capytaine configuration must be a JSON object.');
end
if isfield(config, 'output_filename')
    matName = config.output_filename;
elseif isfield(config, 'body_name') && ischar(config.body_name) && ...
        isrow(config.body_name) && ~isempty(strtrim(config.body_name))
    matName = [config.body_name '.mat'];
else
    error('The case JSON must specify output_filename or body_name.');
end
if ~ischar(matName) || ~isrow(matName) || numel(matName) < 5 || ...
        ~strcmpi(matName(end-3:end), '.mat') || any(matName == '/' | matName == '\')
    error('output_filename must be a MAT-file name in the case folder.');
end
matPath = fullfile(caseDir, matName);
end

function viewCapytaineGeometry(configPath)
catalogue = fileparts(fileparts(configPath));
[root, catalogueName] = fileparts(catalogue);
viewerDir = fullfile(root, 'matlab');
if strcmp(catalogueName, 'vessels_capytaine') && ...
        isfile(fullfile(viewerDir, 'plotVesselGeometry.m'))
    oldPath = path;
    restorePath = onCleanup(@() path(oldPath)); %#ok<NASGU>
    addpath(viewerDir, '-begin');
elseif exist('plotVesselGeometry', 'file') ~= 2
    error('Open the case JSON inside the MSS-Capytaine installation to find its geometry viewer.');
end
plotVesselGeometry(configPath);
end

function value = onOff(enabled)
value = 'off';
if enabled
    value = 'on';
end
end

function data = loadHydroVesselFile(matPath)
% Load and minimally validate a hydrodynamic vessel MAT-file.

data = load(matPath, 'vessel');
if ~isfield(data, 'vessel') || ~isstruct(data.vessel) || ...
        ~isscalar(data.vessel)
    error('%s does not contain a vessel structure.', matPath);
end

% powerBased is optional here: legacy ShipX and WAMIT files build it when
% computeManeuveringModel runs, while configurations that need stored damping
% inputs validate it in hydroVesselConfig.
requiredFields = {'main', 'MRB', 'A', 'B', 'C', 'forceRAO', ...
    'freqs', 'headings', 'velocities', 'hydrodynamic_reference'};
missingFields = requiredFields(~isfield(data.vessel, requiredFields));
if ~isempty(missingFields)
    error('%s is missing vessel field(s): %s.', matPath, ...
        strjoin(missingFields, ', '));
end

end

function handle = addEdit(parent, label, yPosition, labelWidth, editWidth)
addText(parent, label, [15 yPosition labelWidth 22], 'normal');
handle = uicontrol('Parent', parent, ...
    'Style', 'edit', ...
    'String', '', ...
    'HorizontalAlignment', 'left', ...
    'Position', [labelWidth + 15 yPosition editWidth 24], ...
    'FontSize', 10);
end

function handle = addText(parent, label, position, fontWeight)
handle = uicontrol('Parent', parent, ...
    'Style', 'text', ...
    'String', label, ...
    'HorizontalAlignment', 'left', ...
    'Position', position, ...
    'FontSize', 10, ...
    'FontWeight', fontWeight);
end

function value = readScalar(handle, label)
value = str2double(get(handle, 'String'));
if ~isscalar(value) || ~isfinite(value)
    error('%s must be a finite scalar.', label);
end
end

function value = readVector(handle, label, expectedLength)
inputText = get(handle, 'String');
inputText = regexprep(inputText, '[\[\],;]', ' ');
value = sscanf(inputText, '%f')';
if numel(value) ~= expectedLength || any(~isfinite(value))
    error('%s must contain %d finite values.', label, expectedLength);
end
end

function validateConfiguration(cfg)
if cfg.simulation.h <= 0 || cfg.simulation.h > 0.1
    error('The integration step h must be positive and no greater than 0.1 s.');
end
if cfg.simulation.T_final <= 0
    error('The simulation time must be positive.');
end
if cfg.control.setpointChangeTime < 0
    error('The setpoint change time cannot be negative.');
end
if cfg.environment.Hs <= 0 || cfg.environment.w0 <= 0
    error('Hs and w0 must be positive.');
end
if cfg.environment.Vc < 0
    error('The current speed cannot be negative.');
end
if cfg.environment.numFreqIntervals <= 50 || ...
        cfg.environment.numFreqIntervals ~= ...
        round(cfg.environment.numFreqIntervals)
    error('The number of frequency intervals must be an integer above 50.');
end
if cfg.environment.numDirections <= 15 || ...
        cfg.environment.numDirections ~= round(cfg.environment.numDirections)
    error('The number of wave directions must be an integer above 15.');
end
if any(cfg.control.dp.wn <= 0) || any(cfg.control.dp.zeta < 0) || ...
        cfg.control.dp.T_f <= 0
    error('The DP tuning parameters must be nonnegative, with wn and T_f positive.');
end
if cfg.control.heading.r_max <= 0 || cfg.control.heading.wn <= 0 || ...
        cfg.control.heading.zeta < 0
    error('The heading-controller parameters are invalid.');
end
if isfield(cfg.damping, 'T_1236')
    invalidLinearDamping = any(cfg.damping.T_1236 <= 0) || ...
        any(cfg.damping.delta_zeta_45 < 0);
else
    invalidLinearDamping = any(cfg.damping.T_126 <= 0) || ...
        any(cfg.damping.delta_zeta_345 < 0);
end
if invalidLinearDamping || any(cfg.damping.nonlinear_456 < 0)
    error(['Time constants must be positive; damping increments and ' ...
        'nonlinear damping factors must be nonnegative.']);
end
end

function textValue = scalarText(value)
textValue = sprintf('%.12g', value);
end

function textValue = vectorText(value)
textValue = mat2str(value(:)', 12);
end
