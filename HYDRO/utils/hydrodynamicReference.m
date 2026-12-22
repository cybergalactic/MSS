function [reference, r_refG] = hydrodynamicReference(vessel)
% Reference for the hydrodynamic matrices and RAOs, with the FSD lever arm
% from that reference to CG. WAMIT stores the waterline lever arm in r_bG.

reference = vessel.hydrodynamic_reference;
switch lower(reference)
    case 'cg'
        reference = 'CG';
        r_refG = zeros(3,1);
    case 'waterline'
        reference = 'Waterline';
        r_refG = vessel.r_bG(:);
    otherwise
        error('MSS:HydrodynamicReference', ...
            'Unsupported hydrodynamic reference "%s".', reference);
end
end
