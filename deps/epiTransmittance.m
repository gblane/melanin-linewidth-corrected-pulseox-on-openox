function [Te, Emel, effPath] = epiTransmittance(M, lam, opt)
% epiTransmittance gives the transmission through melanin
% Syntax:
%   [Te, Emel, effPath] = epiTransmittance(M, lam, opt)
% Inputs:
%   M   (double) -, melanin volume fraction
%   lam (double vector) nm, wavelength
%   opt (struct) geometry, with the fields used here:
%       .mode    (string) "fixedPath" or "mcPath", picks the path length
%       .epiPath (double) mm, epidermal path length, "fixedPath" only
%       .MC      (struct) Monte Carlo run, "mcPath" only, with fields:
%           .Mfracs (double vector) -, melanin fraction of each run
%           .lams   (double vector) nm, wavelengths of the run
%           .l      (double array) mm, partial path Length per run and
%                   wavelength
% Outputs:
%   Te      (double vector) -, transmission, one per wavelength
%   Emel    (double vector) 1/mm, melanin extinction per unit volume
%           fraction, one per wavelength
%   effPath (double vector) mm, effective epidermal pathlength
% Reference 1: Jacques, "Optical properties of biological tissues: a 
% review," Physics in Medicine and Biology 58(11), R37 (2013), 
% doi:10.1088/0031-9155/58/11/r37.
% Reference 2: Giles Blaney, Sergio Fantini "Broad-linewidth sources result 
% in a skin-tone bias in noninvasive optical measurement of oxygen 
% saturation," Journal of Biomedical Optics 31(7), 070501 (9 Jul 2026) 
% https://doi.org/10.1117/1.JBO.31.7.070501

    c0 = 51.9;
    pJac = 3.5;
    Emel = c0 * (lam/500).^-pJac;   % 1/mm per unit melanin fraction

    switch opt.mode
        case "mcPath"
            MC = opt.MC;
            [~,iM]  = min(abs(MC.Mfracs - M));
            effPath = interp1(movmean(MC.lams,10), ...
                movmean(MC.l(iM,:,1),10), lam, "linear","extrap");
            Te = exp(-(M*c0*(lam/500).^-pJac) .* effPath);
        case "fixedPath"
            effPath = opt.epiPath;
            Te = exp(-(M .* Emel) .* effPath);
        otherwise
            error("epiTransmittance:mode", ...
                "opt.mode must be ""mcPath"" or ""fixedPath"".");
    end
end
