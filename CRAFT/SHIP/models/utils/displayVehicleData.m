function displayVehicleData(vehicleName, vehicleData, imageFile, figNo, largePhoto)
% displayVehicleData(vehicleName, vehicleData, imageFile, figNo) displays
% the vehicle main characteristics and an image of the vehicle.
%
% Inputs:
%   vehicleName - A string representing the name of the vehicle 
%   vehicleData - A cell array of key-value pairs representing the vehicle's 
%                 characteristics
%   imageFile   - Vehicle image name or explicit path. Names are resolved in
%                 CRAFT/<type>/models/figs/ before searching the MATLAB path.
%   figNo       - Figure number
%   largePhoto  - Optional flag to use a larger image and figure window
%
% Author:     Thor I. Fossen
% Date:       2024-06-07
% Revisions:
%   2026-10-26 Prefer craft image folders; retain path lookup for older callers.

% Heading and table text
Heading = sprintf('%s\n%s\n', 'MSS Toolbox', vehicleName);
numEntries = numel(vehicleData)/2;
formatSpec = repmat('%-25s : %s\n', 1, numEntries);
MSS_text = sprintf(formatSpec, vehicleData{:});

figureSize = [480 420];
imagePosition = [0.15 0.10 0.70 0.33];
if nargin >= 5 && largePhoto
    figureSize = [660 600];
    imagePosition = [0.08 0.06 0.84 0.49];
end

% Figure window
figure(figNo); clf;
set(gcf, 'Name', vehicleName, 'NumberTitle', 'off', 'Color', 'w');
set(gcf, 'Units', 'pixels');
set(gcf, 'Position', [100 100 figureSize]);
set(gcf, 'Resize', 'off');

% Heading (top) 
axes('Position', [0.06 0.84 0.88 0.12]);
text(0, 0.95, Heading, ...
    'FontSize', 13, 'FontWeight', 'bold', ...
    'FontName', 'Courier', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
axis off;

% Vehicle info text (middle)
axes('Position', [0.06 0.56 0.88 0.25]);
text(0, 1, MSS_text, ...
    'FontSize', 11, 'FontName', 'Courier', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'Interpreter', 'none');
axis off;

% Image: prefer craft assets independently of MATLAB path ordering.
craftRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
filePath = resolveVehicleImage(imageFile, craftRoot);
axes('Position', imagePosition);
if isempty(filePath)
    text(0, 0.5, sprintf('Image not found:\n%s', imageFile), ...
        'FontSize', 11, 'Color', 'r', 'FontName', 'Courier', ...
        'Interpreter', 'none');
    axis off;
else
    [img, ~, alpha] = imread(filePath);
    hImage = imshow(img, 'InitialMagnification', 'fit');
    if ~isempty(alpha)
        if isinteger(alpha)
            alpha = double(alpha) / double(intmax(class(alpha)));
        else
            alpha = double(alpha);
        end
        set(hImage, 'AlphaData', alpha);
        set(gca, 'Color', 'w');
    end
end

end

function filePath = resolveVehicleImage(imageFile, craftRoot)
filePath = '';
imageFolder = fileparts(imageFile);
if isempty(imageFolder)
    craftTypes = {'AUV', 'USV', 'SHIP', 'ROV'};
    for k = 1:numel(craftTypes)
        candidate = fullfile(craftRoot, craftTypes{k}, 'models', 'figs', imageFile);
        if exist(candidate, 'file') == 2
            filePath = candidate;
            return;
        end
    end
end

% Preserve explicit paths and legacy/custom images elsewhere on the path.
filePath = which(imageFile);
if isempty(filePath) && exist(imageFile, 'file') == 2
    filePath = imageFile;
end
end
