function displayHydroData(vessel)
% Display the available vessel particulars and maneuvering matrices.

if isfield(vessel, 'main') && isstruct(vessel.main) && isscalar(vessel.main)
    fprintf('%s\n', 'VESSEL MAIN CHARACTERISTICS');
    particulars = {
        'Lpp', 'Length (L)', 'm'
        'B', 'Beam (B)', 'm'
        'T', 'Draft (T)', 'm'
        'submergenceDepth', 'Submergence depth', 'm'
        'm', 'Mass (m)', 'kg'
        'rho', 'Density of water (rho)', 'kg/m^3'
        'nabla', 'Volume displacement (nabla)', 'm^3'
        'CG', 'Center of gravity (r_bG)', 'm'
        'CB', 'Center of buoyancy (r_bB)', 'm'
        'CF', 'Center of flotation (r_bF)', 'm'
        'GM_T', 'Transverse metacentric height (GM_T)', 'm'
        'GM_L', 'Longitudinal metacentric height (GM_L)', 'm'
    };
    for k = 1:size(particulars, 1)
        field = particulars{k, 1};
        if isfield(vessel.main, field) && isnumeric(vessel.main.(field))
            value = vessel.main.(field);
            fprintf('%-43s %s %s\n', particulars{k, 2}, ...
                mat2str(value(:).', 5), particulars{k, 3});
        end
    end
end

matrices = {'M', 'System inertia matrix M = MRB + MA'; ...
    'D', 'Linear damping matrix D'; 'G', 'Restoring matrix G'};

for k = 1:size(matrices, 1)
    field = matrices{k, 1};
    if ~isfield(vessel, field)
        continue;
    end
    matrix = vessel.(field);
    fprintf('\n%s\n', matrices{k, 2});
    for i = 1:size(matrix, 1)
        for j = 1:size(matrix, 2)
            if matrix(i,j) == 0
                fprintf('         0 ');
            else
                fprintf('%10.2e ', matrix(i,j));
            end
        end
        fprintf('\n');
    end
end
