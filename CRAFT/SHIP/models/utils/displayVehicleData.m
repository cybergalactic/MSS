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
%   2026-12-03 Fit large photos below the text when the window is resized.

% Heading and table text
Heading = sprintf('%s\n%s', 'MSS Toolbox', vehicleName);
numEntries = numel(vehicleData)/2;
formatSpec = repmat('%-25s : %s\n', 1, numEntries);
MSS_text = strtrim(sprintf(formatSpec, vehicleData{:}));

figureSize = [480 420];
imagePosition = [0.15 0.10 0.70 0.33];
if nargin >= 5 && largePhoto
    figureSize = [660 600];
    imagePosition = [0.08 0.06 0.84 0.49];
end

% Figure window
figure(figNo);
set(gcf, 'ResizeFcn', []);
clf;
set(gcf, 'Name', vehicleName, 'NumberTitle', 'off', 'Color', 'w');
set(gcf, 'Units', 'pixels');
set(gcf, 'Position', [100 100 figureSize]);
set(gcf, 'Resize', 'off');

% Heading (top) 
headingAxes = axes('Position', [0.06 0.84 0.88 0.12]);
headingText = text(0, 0.95, Heading, ...
    'FontSize', 13, 'FontWeight', 'bold', ...
    'FontName', 'Courier', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
axis off;

% Vehicle info text (middle)
infoAxes = axes('Position', [0.06 0.56 0.88 0.25]);
infoText = text(0, 1, MSS_text, ...
    'FontSize', 11, 'FontName', 'Courier', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    'Interpreter', 'none');
axis off;

% Image: prefer craft assets independently of MATLAB path ordering.
craftRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
filePath = resolveVehicleImage(imageFile, craftRoot);
imageAxes = axes('Position', imagePosition);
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

% These axes display information rather than interactive plots.
if isprop(headingAxes, 'Toolbar')
    set([headingAxes infoAxes imageAxes], 'Toolbar', []);
end

if nargin >= 5 && largePhoto
    % Measure the text in pixels so tiling the figure cannot put the image
    % over the particulars. ResizeFcn also handles programmatic resizing.
    set(gcf, 'ResizeFcn', @(src, ~) layoutLargePhoto(src, ...
        headingAxes, headingText, infoAxes, infoText, imageAxes));
    layoutLargePhoto(gcf, headingAxes, headingText, infoAxes, infoText, imageAxes);
end

end

function layoutLargePhoto(fig, headingAxes, headingText, infoAxes, infoText, imageAxes)
figurePosition = getpixelposition(fig);
width = figurePosition(3);
height = figurePosition(4);
left = 0.06 * width;
textWidth = 0.88 * width;
headingTop = 0.96 * height;

set([headingAxes infoAxes imageAxes], 'Units', 'pixels');
set([headingText infoText], 'Units', 'pixels', 'Position', [0 1 0]);
set(headingAxes, 'Position', [left headingTop-1 textWidth 1]);
headingExtent = get(headingText, 'Extent');
infoTop = headingTop - headingExtent(4) - 10;
set(infoAxes, 'Position', [left infoTop-1 textWidth 1]);
infoExtent = get(infoText, 'Extent');

imageBottom = 0.04 * height;
imageTop = infoTop - infoExtent(4) - 12;
set(imageAxes, 'Position', ...
    [0.08*width imageBottom 0.84*width max(1, imageTop-imageBottom)]);
end

function filePath = resolveVehicleImage(imageFile, craftRoot)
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
