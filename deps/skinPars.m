function p = skinPars()
% skinPars gives the default optical properties of skin
% Syntax:
%   p = skinPars()
% Outputs:
%   p - struct of the skin properties with fields:
%       .tHb     (double) uM, total hemoglobin of the dermis
%       .StO2    (double) -, tissue oxygen saturation of the dermis
%       .water   (double) -, water volume fraction of the dermis
%       .musp500 (double) 1/mm, reduced scattering at 500 nm
%       .fray    (double) -, Rayleigh fraction
%       .bScat   (double) -, Mie scattering power
%       .nDry    (double) -, dry-tissue refractive index
%       .Lepi    (double) mm, epidermis thickness
%       .Rspec   (double) -, specular reflectance factor
%       .M       (double) -, melanin volume fraction

    % Dermis
    b = dermisTissueProps(false);
    p.tHb     = b.tHb;
    p.StO2    = b.StO2;
    p.water   = b.water;
    p.musp500 = b.musp500;
    p.fray    = b.fray;
    p.bScat   = b.bScat;
    p.nDry    = b.nDry;

    % Epidermis
    p.Lepi  = 0.2;   % epidermis thickness (mm)
    p.Rspec = 0.03;  % specular reflectance factor (SCI)
    p.M     = 0;     % melanin default
end

% -------------------------------------------------------------------------
function p = dermisTissueProps(applyFit)
% dermisTissueProps gives the properties of the dermis
% Syntax:
%   p = dermisTissueProps(applyFit)
% Inputs:
%   applyFit (logical) replace the values below with the fitted ones
%            in dermisProps.mat, when that file is present
% Outputs:
%   p - struct of the dermis properties with fields:
%       .tHb     (double) uM, total hemoglobin
%       .StO2    (double) -, tissue oxygen saturation
%       .water   (double) -, water volume fraction
%       .musp500 (double) 1/mm, reduced scattering at 500 nm
%       .fray    (double) -, Rayleigh fraction
%       .bScat   (double) -, Mie scattering power
%       .nDry    (double) -, dry-tissue refractive index
% Reference: Blaney, Frias, Tavakoli, et al., "Dual-ratio approach to pulse
% oximetry and the effect of skin tone," Journal of Biomedical Optics
% 29(S3), S33311 (2024), doi:10.1117/1.JBO.29.S3.S33311.

    arguments
        applyFit (1,1) logical = true
    end

    p.tHb   = 4.7;     % uM   -- total hemoglobin
    p.StO2  = 0.39;    % -    -- tissue oxygen saturation
    p.water = 0.65;    % -    -- water volume fraction
    p.musp500 = 4.360;  % 1/mm -- reduced-scattering at 500 nm
    p.fray    = 0.410;  % -    -- Rayleigh fraction
    p.bScat   = 0.562;  % -    -- Mie scattering power
    p.nDry    = 1.514;  % -    -- dry-tissue index

    if applyFit
        f = fullfile(fileparts(mfilename("fullpath")), "..", "dermisProps.mat");
        if isfile(f)
            s = load(f);
            if isfield(s, "props")
                for nm = ["tHb","StO2","musp500","bScat","fray"]
                    if isfield(s.props, nm)
                        p.(nm) = double(s.props.(nm));
                    end
                end
            end
        end
    end
end
