function gdf_new = gdf_waterline(filename,draft,plotFlag)
% GDF_WATERLINE Clip low-order WAMIT panels at a specified draft (m).
%   gdf_waterline uses the MSS tanker at 7 m draft and writes tankernew.gdf
%   in the current folder. An existing local tanker.gdf takes precedence.
%   panels = gdf_waterline('ship.gdf',5,false) writes shipnew.gdf without
%   plotting. Each output row contains four consecutive (x,y,z) vertices.
%   The baseline is the lowest vertex. Input panels must be convex and
%   ordered counterclockwise as viewed from the fluid.
%
% Author: Thor I. Fossen
% 2026-12-31: Read and clip panels without external geometry functions.

if nargin < 1
    filename = 'tanker';
end
if nargin < 2
    draft = 7;
end
if nargin < 3
    plotFlag = true;
    if exist('OCTAVE_VERSION','builtin')
        plotFlag = ~isempty(available_graphics_toolkits());
    end
end
validateattributes(draft,{'numeric'},{'real','scalar','finite','positive'})
[folder,name,ext] = fileparts(char(filename));
if isempty(ext)
    ext = '.gdf';
end
source = fullfile(folder,[name ext]);
if isempty(folder) && strcmp(name,'tanker') && ~isfile(source)
    hydro = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    source = fullfile(hydro,'vessels_wamit','tanker_wamitData','tanker.gdf');
end
target = fullfile(folder,[name 'new.gdf']);
[data,units,symmetry] = readPanels(source);

% Shift all four vertex elevations so the new waterline is z = 0.
z = data(:,3:3:12);
z = z - (min(z(:)) + draft);
shifted = data;
shifted(:,3:3:12) = z;
gdf_new = zeros(2*size(data,1),12);
count = 0;
for i = 1:size(data,1)
    if all(z(i,:) >= 0)
        continue
    elseif all(z(i,:) <= 0)
        count = count + 1;
        gdf_new(count,:) = shifted(i,:);
    else
        vertices = reshape(shifted(i,:),3,4).';
        panels = clipPanel(vertices);
        rows = size(panels,1);
        gdf_new(count+(1:rows),:) = panels;
        count = count + rows;
    end
end
gdf_new = gdf_new(1:count,:);

fid = fopen(target,'w');
if fid < 0
    error('Cannot write %s.',target)
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'Modified GDF file with draft: %g m\n%s\n%s\n%d\n', ...
    draft,units,symmetry,count);
fprintf(fid,[repmat(' %.17g',1,12) '\n'],gdf_new.');
clear cleanup
fprintf('Wrote %d panels to %s\n',count,target)

if plotFlag
    flags = sscanf(symmetry,'%d',2);
    plotPanels(data,flags,1,'b',[name ext])
    plotPanels(gdf_new,flags,2,'g',[name 'new.gdf'])
end
end

function [data,units,symmetry] = readPanels(source)
fid = fopen(source,'r');
if fid < 0
    error('Cannot open %s.',source)
end
cleanup = onCleanup(@() fclose(fid));
fgetl(fid);
units = fgetl(fid);
symmetry = fgetl(fid);
header = sscanf(fgetl(fid),'%f',2);
if isempty(header) || header(1) <= 0 || header(1) ~= fix(header(1)) || ...
        (numel(header) > 1 && header(2) ~= 0)
    error('Expected a low-order WAMIT panel file in %s.',source)
end
% Whitespace separates coordinates in both one- and four-vertex records.
values = fscanf(fid,'%f');
if numel(values) ~= 12*header(1) || any(~isfinite(values))
    error('Expected four vertices per panel in %s.',source)
end
data = reshape(values,12,[]).';
end

function panels = clipPanel(v)
% Walk the perimeter in its original order. Insert an intersection only
% for strict crossings so vertices on the waterline appear once.
v = unique(v,'rows','stable');
p = zeros(0,3);
a = v(end,:);
for j = 1:size(v,1)
    b = v(j,:);
    if a(3)*b(3) < 0
        xy = (a(3)*b(1:2) - b(3)*a(1:2)) / (a(3)-b(3));
        p(end+1,:) = [xy 0];
    end
    if b(3) <= 0
        p(end+1,:) = b;
    end
    a = b;
end

% WAMIT represents a triangle by repeating its last vertex. A quadrilateral
% with one dry corner gives a pentagon, split along an internal diagonal.
switch size(p,1)
    case 3
        panels = reshape(p([1 2 3 3],:).',1,12);
    case 4
        panels = reshape(p.',1,12);
    case 5
        panels = [reshape(p(1:4,:).',1,12); ...
                  reshape(p([1 4 5 5],:).',1,12)];
    otherwise
        error('Expected a convex triangular or quadrilateral panel.')
end
end

function plotPanels(data,flags,number,color,label)
figure(number)
clf
hold on
for sx = [1 -ones(1,flags(1))]
    for sy = [1 -ones(1,flags(2))]
        patch(sx*data(:,1:3:12).',sy*data(:,2:3:12).',data(:,3:3:12).',color)
    end
end
hold off
axis equal
grid on
xlabel('X-axis (m)')
ylabel('Y-axis (m)')
zlabel('Z-axis (m)')
title(label,'Interpreter','none')
view(45,16)
end
