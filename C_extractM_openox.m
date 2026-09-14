%% Giles Blaney, PhD, Spring 2026
clear; home;

% IMPORTANT: Replace with your path to the openox-repo
% (e.g., ~/physionet.org/files/openox-repo/1.1.1)
dataRoot = "";

depPath = genpath("deps");
addpath(depPath);

% ----------------------------- Parameters --------------------------------
% Optical-property parameters:
%   M       melanin volume fraction      [-]
%   tHb     total hemoglobin             [uM]
%   StO2    tissue oxygen saturation     [-]
%   musp500 reduced-scattering amplitude [1/mm]
%   fray    Rayleigh fraction            [-]
%   bScat   Mie scattering power         [-]
%   Rspec   specular reflectance factor  [-]
% water [-] and nDry [-] are always fixed
% fitFor(k):  true  = fit this parameter for the whole population
%             false = fixed at dermisTissueProps value
% sampDep(k): true  = fir this parameter per spectra
%             false = one value for all spectra in the population
% WARNING: sampDep true for tHb, StO2, musp500, fray, or bScat is very slow
paramNames = [  "M",  "tHb","StO2","musp500", "fray","bScat","Rspec"];
fitFor     = [ true,   true,  true,    false,   true,  false,   true];
sampDep    = [ true,  false, false,    false,  false,  false,  false];
% Bounds lower   upper
bnds = [   0.0,   0.5;  % M       melanin volume fraction [-]
           0.0, 100.0;  % tHb     [uM]
           0.0,   1.0;  % StO2    [-]
           0.5,  50.0;  % musp500 [1/mm]
           0.0,   1.0;  % fray    [-]  (Rayleigh fraction)
           0.0,   4.0;  % bScat   [-]  (Mie power)
           0.0,   0.1]; % Rspec   [-]

% ---- Spectrum quality thresholds ----------------------------------------
qcMaxRefl  = 0.9;   % max peak reflectance
qcMinPeak  = 0.01;  % min peak reflectance
qcRepMinN  = 3;     % min replicates
qcRepK     = 5;     % replicate outlier threshold
qcRepFloor = 0.25;  % min replicate outlier threshold in log10 scale
qcMinR2    = 0.50;  % min per-spectrum R^2
% Fit is iterated: each iteration excludes spectra with R^2 below qcMinR2
% until all spectra pass

% ---- Sites included in the fit ------------------------------------------
fitSites = [ ...
    "Dorsal (B)"
    "Palmar (C)"
    "Forehead (E)"
    "Inner Upper Arm (D)"
    ];
fingerSites = ["Dorsal (B)";"Palmar (C)"];

%% Load the reflectance spectra
lamKM = (400:10:700)'; % [nm] wavelengths for CM-700d
kmVars = "km" + string(lamKM'); % column names

spOpts = detectImportOptions(fullfile(dataRoot,"spectrophotometer.csv"), ...
    "VariableNamingRule","preserve");
spOpts.SelectedVariableNames = ...
    ["patient_id","encounter_id","group", kmVars];
sp = readtable(fullfile(dataRoot,"spectrophotometer.csv"), spOpts);

sp.patient_id   = string(sp.patient_id);
sp.encounter_id = string(sp.encounter_id);
sp.group        = string(sp.group); % i.e., site

R = sp{:, cellstr(kmVars)} / 100; % Convert percent to factor

%% Quality gating and replicate averaging
qc = struct( ...
    "maxRefl",qcMaxRefl, ...
    "minPeak",qcMinPeak, ...
    "repMinN",qcRepMinN, ...
    "repK",qcRepK, ...
    "repFloor",qcRepFloor);
[Rc, comboRow, combos] = poolSpectra( ...
    R, sp.patient_id, sp.group, fitSites, qc);

[~, ~, ~, ITAc] = spectrumToLab(Rc, lamKM);

%% Optical property fit
keepFit = true(size(Rc,1),1);
badR2 = true;
nFit = 0;
while any(badR2)
    nFit = nFit + 1;

    fitOut = fitOpticalProps( ...
        lamKM, Rc(keepFit,:), paramNames, fitFor, sampDep, bnds);

    badR2 = ~(perSpectrumR2(Rc(keepFit,:), fitOut.Rmod) >= qcMinR2);
    keepFit(keepFit) = ~badR2;

    fprintf("Fit %d: %d of %d spectra past R^2 threshold\n", ...
        nFit, nnz(keepFit), numel(keepFit));
end
fprintf("Fit done\n");

%% Parse recovered optical properties
nCombo = size(Rc,1);
Mcombo = nan(nCombo,1);
Mcombo(keepFit) = fitOut.M;
RmodCombo = nan(nCombo, numel(lamKM));
RmodCombo(keepFit,:) = fitOut.Rmod;

props = struct();
for nm = ["tHb","StO2","musp500","fray","bScat","Rspec"]
    q = find(paramNames == nm);
    if fitFor(q) && ~sampDep(q)
        props.(nm) = fitOut.(nm);
    end
end

info = struct( ...
    "paramNames",paramNames, ...
    "fitFor",fitFor, ...
    "sampDep",sampDep, ...
    "bnds",bnds, ...
    "qcMinR2",qcMinR2, ...
    "nCombo",nCombo, ...
    "nDropR2",nnz(~keepFit), ...
    "nFitR2",nFit, ...
    "fitDate",datetime("now"));

save("dermisProps.mat", "props", "info", "fitOut");
fprintf("Saved dermisProps.mat\n");

%% Aggregate finger-site combos per encounter
encOpts = detectImportOptions(fullfile(dataRoot,"encounter.csv"), ...
    "VariableNamingRule","preserve");
encOpts.SelectedVariableNames = ["encounter_id","patient_id"];
en = readtable(fullfile(dataRoot,"encounter.csv"), encOpts);
encOwner = containers.Map(string(en.encounter_id), string(en.patient_id));

isFinger = ismember(combos.group, fingerSites);
[encU,~,gi] = unique(sp.encounter_id);
nE = numel(encU);

Mfrac = nan(nE,1);
Mfrac_max = nan(nE,1);
ITA = nan(nE,1);
n_sites = zeros(nE,1);
for j = 1:nE
    inEnc = gi == j;
    if isKey(encOwner, encU(j))
        owned = inEnc & (sp.patient_id == encOwner(encU(j)));
        inEnc = owned;
    end

    if numel(unique(sp.patient_id(inEnc))) > 1
        continue;
    end

    ci = unique(comboRow(inEnc & comboRow > 0));
    ci = ci(isFinger(ci) & isfinite(Mcombo(ci)));
    n_sites(j) = numel(ci);

    if isempty(ci)
        continue;
    end

    Mfrac(j) = mean(Mcombo(ci));
    Mfrac_max(j) = max(Mcombo(ci));
    ITA(j) = mean(ITAc(ci));
end

%% Save Mfrac table
Mfrac = table(encU, Mfrac, Mfrac_max, ITA, n_sites, ...
    'VariableNames', ["encounter_id","Mfrac","Mfrac_max","ITA","n_sites"]);

save("Mfrac.mat", "Mfrac", "-v7.3");
fprintf("Saved Mfrac.mat\n");

%% Cleanup
rmpath(depPath);



%% Functions
% =========================================================================
function [Rc, comboRow, combos] = poolSpectra( ...
    R, patientId, group, fitSites, qc)
% poolSpectra averages replicate spectra per patient and site combo
% Syntax:
%   [Rc, comboRow, combos] = poolSpectra(R, patientId, group, ...
%       fitSites, qc)
% Inputs:
%   R         (double matrix) frac, reflectance spectra, row per reading
%   patientId (string vector) patient identifier, one per row of R
%   group     (string vector) measurement site label, one per row of R
%   fitSites  (string vector) site labels kept for the fit
%   qc        (struct) quality control, with the fields used here:
%       .maxRefl  (double) frac, max peak reflectance
%       .minPeak  (double) frac, min peak reflectance
%       .repMinN  (double) -, min replicates per combo
%       .repK     (double) SD, replicate outlier threshold
%       .repFloor (double) log10, min replicate outlier threshold
% Outputs:
%   Rc       (double matrix) frac, mean spectrum per combo, one row each
%   comboRow (double vector) -, combo index per row of R, 0 if dropped
%   combos   - table of the combos with one row each and variables:
%       patient_id (string) patient identifier
%       group      (string) measurement site label
%       nRep       (double) -, replicates pooled into the combo

    arguments
        R          double
        patientId  (:,1) string
        group      (:,1) string
        fitSites   (:,1) string
        qc         (1,1) struct
    end

    nRow = size(R,1);

    % Reflectance values gate
    rowMax = max(R, [], 2);
    rowMin = min(R, [], 2);
    gate = all(isfinite(R),2) & ...
        rowMin > 0 & ...
        rowMax >= qc.minPeak & ...
        rowMax < qc.maxRefl;

    % Fix site labels
    site = strip(group);
    site(strcmpi(site,"calf")) = "Calf";
    site(site == "Upper Inner Arm (D)") = "Inner Upper Arm (D)";

    % Site toggle
    gate = gate & ismember(site, fitSites);

    % Group patient and site
    idxPhys = find(gate);
    [~, ~, gi] = unique(patientId(idxPhys) + "||" + site(idxPhys));

    % Min replicates gate
    nRepAll = accumarray(gi, 1);
    idxPhys = idxPhys(nRepAll(gi) >= qc.repMinN);
    [uKey, ~, gi] = unique(patientId(idxPhys) + "||" + site(idxPhys));
    nCombo = numel(uKey);

    % Loop through combos and pool
    Rc = zeros(nCombo, size(R,2));
    comboRow = zeros(nRow, 1);
    pid = strings(nCombo, 1);
    grp = strings(nCombo, 1);
    nRep = zeros(nCombo, 1);
    for c = 1:nCombo
        mem = idxPhys(gi == c);
        lev = log10(median(R(mem,:), 2));

        ctr = median(lev);
        sRob = mad(lev,1)/norminv(0.75);
        keep = abs(lev - ctr) <= max(qc.repFloor, qc.repK*sRob);
        rows = mem(keep);

        if ~all(patientId(rows) == patientId(rows(1))) || ...
                ~all(site(rows) == site(rows(1)))
            error("poolSpectra:mixedCombo", ...
                "Combo %d pooled more than one patient or site.", c);
        end

        Rc(c,:) = mean(R(rows,:), 1);
        comboRow(rows) = c;
        pid(c) = patientId(rows(1));
        grp(c) = site(rows(1));
        nRep(c) = numel(rows);
    end

    combos = table(pid, grp, nRep, ...
        'VariableNames', ["patient_id","group","nRep"]);
end

% =========================================================================
function [Lstar, astar, bstar, ITA] = spectrumToLab(R, lam)
% spectrumToLab converts reflectance spectra to CIE L*a*b* and ITA
% Syntax:
%   [Lstar, astar, bstar, ITA] = spectrumToLab(R, lam)
% Inputs:
%   R   (double matrix) frac, reflectance spectra, row per spectrum
%   lam (double vector) nm, wavelength of each column of R
% Outputs:
%   Lstar (double vector) -, CIE L* lightness, one per spectrum
%   astar (double vector) -, CIE a* red-green, one per spectrum
%   bstar (double vector) -, CIE b* yellow-blue, one per spectrum
%   ITA   (double vector) deg, individual typology angle
% Uses the CIE 1931 2-deg color-matching functions under illuminant D65.
% CIE 15:2004 / Berns, Principles of Color Technology (2019).

    lamRef = (400:10:700).';
    xbar = [0.0143;0.0435;0.1344;0.2839;0.3483;0.3362;0.2908;0.1954; ...
            0.0956;0.0320;0.0049;0.0093;0.0633;0.1655;0.2904;0.4334; ...
            0.5945;0.7621;0.9163;1.0263;1.0622;1.0026;0.8544;0.6424; ...
            0.4479;0.2835;0.1649;0.0874;0.0468;0.0227;0.0114];
    ybar = [0.0004;0.0012;0.0040;0.0116;0.0230;0.0380;0.0600;0.0910; ...
            0.1390;0.2080;0.3230;0.5030;0.7100;0.8620;0.9540;0.9950; ...
            0.9950;0.9520;0.8700;0.7570;0.6310;0.5030;0.3810;0.2650; ...
            0.1750;0.1070;0.0610;0.0320;0.0170;0.0082;0.0041];
    zbar = [0.0679;0.2074;0.6456;1.3856;1.7471;1.7721;1.6692;1.2876; ...
            0.8130;0.4652;0.2720;0.1582;0.0782;0.0422;0.0203;0.0087; ...
            0.0039;0.0021;0.0017;0.0011;0.0008;0.0003;0.0002;0.0000; ...
            0.0000;0.0000;0.0000;0.0000;0.0000;0.0000;0.0000];
    D65  = [82.7549;91.4860;93.4318;86.6823;104.865;117.008;117.812; ...
            114.861;115.923;108.811;109.354;107.802;104.790;107.689; ...
            104.405;104.046;100.000;96.3342;95.7880;88.6856;90.0062; ...
            89.5991;87.6987;83.2886;83.6992;80.0268;80.2146;82.2778; ...
            78.2842;69.7213;71.6091];

    xb = interp1(lamRef, xbar, lam(:), "linear", 0);
    yb = interp1(lamRef, ybar, lam(:), "linear", 0);
    zb = interp1(lamRef, zbar, lam(:), "linear", 0);
    S = interp1(lamRef, D65,  lam(:), "linear", 0);

    kY = 100 / sum(S .* yb); % normalize so a perfect diffuser has Y=100

    Xn = kY*sum(S.*xb);
    Yn = 100;
    Zn = kY*sum(S.*zb);  % D65 white point

    X = kY*(R * (S.*xb));
    Y = kY*(R * (S.*yb));
    Z = kY*(R * (S.*zb));

    fx = labf(X/Xn);
    fy = labf(Y/Yn);
    fz = labf(Z/Zn);

    Lstar = 116*fy - 16;
    astar = 500*(fx - fy);
    bstar = 200*(fy - fz);

    ITA = atan2(Lstar - 50, bstar) * 180/pi;
end

% =========================================================================
function fit = fitOpticalProps(lam, Rok, paramNames, fitFor, sampDep, bnds)
% fitOpticalProps fits a skin reflectance model to measured spectra
% Syntax:
%   fit = fitOpticalProps(lam, Rok, paramNames, fitFor, sampDep, bnds)
% Inputs:
%   lam        (double vector) nm, wavelength of each column of Rok
%   Rok        (double matrix) frac, measured spectra, row per spectrum
%   paramNames (string vector) parameter names (e.g., M, tHb, StO2,
%                              musp500, fray, bScat, and Rspec)
%   fitFor     (logical vector) parameter is fit globally, one per name
%   sampDep    (logical vector) parameter is fit per spectrum, one per name
%   bnds       (double matrix) lower and upper bound, one set per name
% Outputs:
%   fit - struct of the fit result with fields:
%       .M             (double vector) -, melanin volume fraction
%       .tHb           (double) uM, total hemoglobin
%       .StO2          (double) -, tissue oxygen saturation
%       .musp500       (double) 1/mm, reduced scattering at 500 nm
%       .fray          (double) -, Rayleigh fraction
%       .bScat         (double) -, Mie scattering power
%       .Rspec         (double) -, specular reflectance factor
%       .nSpec         (double) -, spectra in the fit
%       .nPar          (double) -, number of free parameters
%       .resnorm       (double) -, sum of the squared residuals
%       .exitflag      (double) -, lsqnonlin exit flag
%       .dermisPerSpec (logical) a dermis parameter is fit per spectrum
%       .Rmod          (double matrix) frac, modeled spectra
%       .nObs          (double) -, residuals in the fit
%       .dof           (double) -, degrees of freedom
%       .R2            (double) -, coefficient of determination
%       .R2adj         (double) -, adjusted coefficient of determination
%       .rse           (double) frac, residual standard error
% Assumed parameters (rather then fit) take a value from skinPars.

    arguments
        lam        (:,1) double
        Rok        double
        paramNames (1,:) string
        fitFor     (1,:) logical
        sampDep    (1,:) logical
        bnds       (:,2) double
    end

    % CM-700d SAV geometry
    aIll = 3.0; % illumination port radius (mm)
    aCol = 1.5; % measurement (collection) area radius (mm)

    % Input parsing
    expected = ["M","tHb","StO2","musp500","fray","bScat","Rspec"];
    nP = numel(expected);
    [tf, loc] = ismember(expected, paramNames);
    if numel(paramNames) ~= nP || ...
        numel(unique(paramNames)) ~= nP || ~all(tf)

        error("fitOpticalProps:paramSet", ...
            "paramNames must be a permutation of [%s]", ...
            join(expected, ", "));
    end
    fitFor = fitFor(loc);
    sampDep = sampDep(loc);
    bnds = bnds(loc,:);

    nSpec = size(Rok,1);
    nLam = numel(lam);
    nRes = nSpec*nLam;

    % Load constants
    p = skinPars();
    Eod = makeE('ODW', lam);
    nIdx = p.nDry - (p.nDry - waterIndex(lam)) * p.water;
    geom = apertureGeom(aIll, aCol);
    [~, Emel, effPath] = epiTransmittance(1, lam, ...
        struct("mode","fixedPath", "epiPath",2*p.Lepi));
    k = Emel .* effPath;

    % Default values
    dflt = [p.M; p.tHb; p.StO2; p.musp500; p.fray; p.bScat; p.Rspec];

    % Dermis parameters [tHb StO2 musp500 fray bScat]
    dermisIx = [2 3 4 5 6];
    dermisPerSpec = any(fitFor(dermisIx) & sampDep(dermisIx));

    % Build x0, lb, and ub for fit
    lens = zeros(1,nP);
    lens(fitFor & ~sampDep) = 1;
    lens(fitFor &  sampDep) = nSpec;
    nPar  = sum(lens);
    colOf = zeros(1,nP);
    x0 = zeros(nPar,1);
    lb = zeros(nPar,1);
    ub = zeros(nPar,1);
    c = 0;
    for q = find(fitFor)
        idx = c + (1:lens(q));
        colOf(q) = c + 1;
        x0(idx) = seedFor(dflt(q), bnds(q,:));
        lb(idx) = bnds(q,1);
        ub(idx) = bnds(q,2);
        c = c + lens(q);
    end

    % Build Jacobian sparsity pattern
    specOfRow = repmat((1:nSpec).', nLam, 1);
    rowsAll = (1:nRes).';
    nActive = nnz(fitFor);
    Ir = zeros(nActive*nRes,1);
    Jc = Ir;
    w  = 0;
    for q = find(fitFor)
        if sampDep(q)
            cols = colOf(q) - 1 + specOfRow;
        else
            cols = colOf(q) * ones(nRes,1);
        end
        Ir(w+(1:nRes)) = rowsAll;
        Jc(w+(1:nRes)) = cols;
        w = w + nRes;
    end
    jacPat = sparse(Ir, Jc, 1, nRes, nPar);

    % Run fit
    opts = optimoptions("lsqnonlin", ...
        "Algorithm","trust-region-reflective", ...
        "SpecifyObjectiveGradient",false, ...
        "JacobPattern",jacPat, ...
        "FiniteDifferenceType","central", ...
        "Display","final", ...
        "MaxIterations",400, ...
        "FunctionTolerance",1e-12, ...
        "OptimalityTolerance",1e-10, ...
        "StepTolerance",1e-10);
    [x, resnorm, ~, exitflag] = lsqnonlin(@residual, x0, lb, ub, opts);

    % Unpack fit results
    [M, tHb, StO2, mus0, frac, bSc, Rsp] = unpack(x);
    fit = struct();
    fit.M = bcast(M);
    fit.tHb = tHb;
    fit.StO2 = StO2;
    fit.musp500 = mus0;
    fit.fray = frac;
    fit.bScat = bSc;
    fit.Rspec = Rsp;
    fit.nSpec = nSpec;
    fit.nPar = nPar;
    fit.resnorm = resnorm;
    fit.exitflag = exitflag;
    fit.dermisPerSpec = dermisPerSpec;
    fit.Rmod = modelSpectra(x);

    % Calculate fit quality
    yObs = Rok(:);
    ssRes = resnorm;
    ssTot = sum((yObs - mean(yObs)).^2);
    nObs = numel(yObs);
    fit.nObs = nObs;
    fit.dof = nObs - nPar;
    fit.R2 = 1 - ssRes/ssTot;
    fit.R2adj = 1 - (1 - fit.R2)*(nObs - 1)/(nObs - nPar - 1);
    fit.rse = sqrt(ssRes / max(fit.dof, 1));

    % ============================= Helpers ===============================
    function r = residual(xx)
    % residual measures the model minus the measurement
    % Syntax:
    %   r = residual(xx)
    % Inputs:
    %   xx (double vector) -, free parameters
    % Shared:
    %   Rok (double matrix) frac, measured spectra, row per spectrum
    % Outputs:
    %   r (double vector) frac, one residual per spectrum and wavelength
        r = reshape(modelSpectra(xx) - Rok, [], 1);
    end

    function Rmod = modelSpectra(xx)
    % modelSpectra builds the reflectance of the epidermis and dermis model
    % Syntax:
    %   Rmod = modelSpectra(xx)
    % Inputs:
    %   xx (double vector) -, free parameters
    % Shared:
    %   dermisPerSpec (logical) a dermis parameter is fit per spectrum
    %   nSpec         (double) -, spectra in the fit
    %   nLam          (double) -, wavelengths
    %   lam           (double vector) nm, wavelengths
    %   Eod           (double matrix) extinction coefficient matrix,
    %                                 HbO2 and Hb in 1/(mm*uM),
    %                                 water in 1/mm
    %   nIdx          (double vector) -, refractive index per wavelength
    %   geom          (struct) aperture geometry, from apertureGeom
    %   k             (double vector) -, epidermis specific attenuation
    %   p             (struct) skin defaults, with the field used here:
    %       .water (double) -, water volume fraction
    % Outputs:
    %   Rmod (double matrix) frac, modeled spectra, row per spectrum
        [Mv, THb, St, Mu, Fr, Bs, Rs] = unpack(xx);
        if dermisPerSpec
            THb = bcast(THb);
            St = bcast(St);
            Mu = bcast(Mu);
            Bs = bcast(Bs);
            Fr  = bcast(Fr);
            Rderm = zeros(nSpec, nLam);
            for i = 1:nSpec
                muaI = Eod * [THb(i)*St(i); THb(i)*(1-St(i)); p.water];
                Rderm(i,:) = dermisReflectance( ...
                    Mu(i), Bs(i), Fr(i), lam, geom, muaI, nIdx).';
            end
        else
            mua = Eod * [THb*St; THb*(1-St); p.water];
            Rderm = dermisReflectance(Mu, Bs, Fr, lam, geom, mua, nIdx).';
        end
        Tepi = exp(-bcast(Mv) .* k.');
        Rmod = bcast(Rs) + (1 - bcast(Rs)) .* (Tepi .* Rderm);
    end

    function [Mo, THb, St, Mu, Fr, Bs, Rs] = unpack(xx)
    % unpack spreads the vector used in the fit into the seven parameters
    % Syntax:
    %   [Mo, THb, St, Mu, Fr, Bs, Rs] = unpack(xx)
    % Inputs:
    %   xx (double vector) -, packed free parameters
    % Shared:
    %   nP      (double) -, parameters in the model
    %   fitFor  (logical vector) parameter is fit, one per parameter
    %   sampDep (logical vector) parameter is fit per spectrum
    %   dflt    (double vector) default of each parameter
    %   colOf   (double vector) -, first column of each parameter in xx
    %   nSpec   (double) -, spectra in the fit
    % Outputs:
    %   Mo  (double) -, melanin volume fraction
    %   THb (double) uM, total hemoglobin
    %   St  (double) -, tissue oxygen saturation
    %   Mu  (double) 1/mm, reduced scattering at 500 nm
    %   Fr  (double) -, Rayleigh fraction
    %   Bs  (double) -, Mie scattering power
    %   Rs  (double) -, specular reflectance factor
        v = cell(1,nP);
        for qq = 1:nP
            if ~fitFor(qq)
                v{qq} = dflt(qq);
            elseif ~sampDep(qq)
                v{qq} = xx(colOf(qq));
            else
                v{qq} = xx(colOf(qq) + (0:nSpec-1)).';
            end
        end
        [Mo, THb, St, Mu, Fr, Bs, Rs] = v{:};
    end

    function y = bcast(v)
    % bcast expands a value to one entry per spectrum
    % Syntax:
    %   y = bcast(v)
    % Inputs:
    %   v (double) -, one value, or one value per spectrum
    % Shared:
    %   nSpec (double) -, spectra in the fit
    % Outputs:
    %   y (double vector) -, one value per spectrum
        y = v(:) .* ones(nSpec,1);
    end
end

% =========================================================================
function r2 = perSpectrumR2(Rmeas, Rfit)
% perSpectrumR2 scores the fit of each spectrum individually
% Syntax:
%   r2 = perSpectrumR2(Rmeas, Rfit)
% Inputs:
%   Rmeas (double matrix) frac, measured spectra, row per spectrum
%   Rfit  (double matrix) frac, modeled spectra, sized as Rmeas
% Outputs:
%   r2 (double vector) -, coefficient of determination per spectrum

    arguments
        Rmeas double
        Rfit  double
    end

    ssRes = sum((Rfit - Rmeas).^2, 2);
    ssTot = sum((Rmeas - mean(Rmeas, 2)).^2, 2);
    r2    = 1 - ssRes ./ ssTot;
end

% -------------------------------------------------------------------------
function f = labf(t)
% labf applies the CIE L*a*b* nonlinearity with its linear toe
% Syntax:
%   f = labf(t)
% Inputs:
%   t (double vector) -, tristimulus value over the matching white point
% Outputs:
%   f (double vector) -, cube root of t, linear below a t of (6/29)^3
% CIE 15:2004.
    d = 6/29;
    f = t.^(1/3);
    m = t <= d^3;
    f(m) = t(m)/(3*d^2) + 4/29;
end

% -------------------------------------------------------------------------
function nw = waterIndex(lam)
% waterIndex gives the refractive index of water against wavelength
% Syntax:
%   nw = waterIndex(lam)
% Inputs:
%   lam (double vector) nm, wavelength
% Outputs:
%   nw (double vector) -, refractive index of water at 40 C
    ref = [226.50 1.39046; 361.05 1.34540; 404.41 1.34065; ...
           589.00 1.33095; 632.80 1.32972; 1013.98 1.32296];

    nw = interp1(ref(:,1), ref(:,2), lam, "linear", "extrap");
end

% -------------------------------------------------------------------------
function geom = apertureGeom(aIll, aCol)
% apertureGeom builds the grid for the CM-700d collection optics
% Syntax:
%   geom = apertureGeom(aIll, aCol)
% Inputs:
%   aIll (double) mm, illumination port radius
%   aCol (double) mm, measurement area radius
% Outputs:
%   geom - struct of the aperture with fields:
%       .rho (double vector) mm, source-detector separations
%       .w   (double vector) mm, weight of each separation

    dr = 0.01; %mm

    geom.rho = (0:dr:(aIll + aCol)).';
    C = diskOverlap(geom.rho, aIll, aCol); % C(0) = pi*min(aIll,aCol)^2
    geom.w = (C/(pi*min(aIll,aCol)^2)) .* (2*pi*geom.rho);
end

% -------------------------------------------------------------------------
function s = seedFor(d, bnd)
% seedFor picks the start value of one fit parameter
% Syntax:
%   s = seedFor(d, bnd)
% Inputs:
%   d   (double) default value of the parameter
%   bnd (double vector) lower and upper bound
% Outputs:
%   s (double) start value for the fit
    if d > bnd(1) && d < bnd(2)
        s = d;
    else
        s = mean(bnd);
    end
end

% -------------------------------------------------------------------------
function Rderm = dermisReflectance(musp500, bScat, fray, ...
    lam, geom, mua, nIdx)
% dermisReflectance models the reflectance of a semi-infinite dermis
% Syntax:
%   Rderm = dermisReflectance(musp500, bScat, fray, lam, geom, mua, ...
%       nIdx)
% Inputs:
%   musp500 (double) 1/mm, reduced scattering at 500 nm
%   bScat   (double) -, Mie scattering power
%   fray    (double) -, Rayleigh fraction
%   lam     (double vector) nm, wavelength
%   geom    (struct) aperture info, with the fields used here:
%       .rho (double vector) mm, source-detector separations
%       .w   (double vector) mm, weight of each separation
%   mua     (double vector) 1/mm, absorption of the dermis
%   nIdx    (double vector) -, refractive index of the dermis
% Outputs:
%   Rderm (double vector) frac, modeled reflectance factor

    % Rayleigh + Mie
    shape = fray*(lam/500).^-4 + (1-fray)*(lam/500).^-bScat;

    rho = geom.rho;
    dets = [rho, zeros(numel(rho),2)];

    nLam  = numel(lam);
    Rderm = zeros(nLam,1);
    for i = 1:nLam
        musp = musp500*shape(i);
        zs = 1/musp;
        op = struct("nin",nIdx(i), "nout",1, "musp",musp, "mua",mua(i));
        G = continuousReflectance([0 0 zs], dets, op);
        Rderm(i) = trapz(rho, G .* geom.w);
    end
end

% .........................................................................
function C = diskOverlap(rho, a1, a2)
% diskOverlap measures the overlap area of two coplanar disks
% Syntax:
%   C = diskOverlap(rho, a1, a2)
% Inputs:
%   rho (double vector) mm, distance between the disk centers
%   a1  (double) mm, radius of one disk
%   a2  (double) mm, radius of the other disk
% Outputs:
%   C (double vector) mm^2, overlap area at each distance

    rIn  = min(a1, a2);
    rOut = max(a1, a2);

    C = zeros(size(rho));
    C(rho <= rOut - rIn) = pi*rIn^2; % smaller disk wholly inside

    m = (rho > rOut - rIn) & (rho < rOut + rIn); % partial overlap
    d = rho(m);
    cosIn  = min(1, max(-1, (d.^2 + rIn^2 - rOut^2)./(2*d*rIn)));
    cosOut = min(1, max(-1, (d.^2 + rOut^2 - rIn^2)./(2*d*rOut)));
    C(m) = rIn^2*acos(cosIn) ...
        + rOut^2*acos(cosOut) ...
        - 0.5*sqrt(max(0, (rIn + rOut - d).*(d + rIn - rOut) ...
        .*(d - rIn + rOut).*(d + rIn + rOut)));
end

% .........................................................................
function [R] = continuousReflectance(rs, rd, optProp)
% continuousReflectance models the continuous-wave reflectance Green's
% function for a semi-infinite medium
% Syntax:
%   [R] = continuousReflectance(rs, rd, optProp)
% Inputs:
%   rs      (double matrix) mm, source coordinates, row per source
%   rd      (double matrix) mm, detector coordinates, row per detector
%   optProp (struct) optical properties, with the fields used here:
%       .nin  (double) -, refractive index inside the medium
%       .nout (double) -, refractive index outside the medium
%       .musp (double) 1/mm, reduced scattering coefficient
%       .mua  (double) 1/mm, absorption coefficient
% Outputs:
%   R (double vector) 1/mm^2, reflectance, one per source or detector
% Reference: Blaney, G., Sassaroli, A. & Fantini, S. Spatial sensitivity to
% absorption changes for various near-infrared spectroscopy methods: A 
% compendium review. J IOHS 17, 2430001 (2024).
% Vendored from https://github.com/gblane/dos-forward-models

    arguments
        rs (:,3) double;
        rd (:,3) double;

        optProp struct = [];
    end

    R=complexReflectance(rs, rd, 0, optProp);
end

% . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
function [R] = complexReflectance(rs, rd, omega, optProp)
% complexReflectance models the frequency-domain reflectance Green's
% function for a semi-infinite medium
% Syntax:
%   [R] = complexReflectance(rs, rd, omega, optProp)
% Inputs:
%   rs      (double matrix) mm, source coordinates, row per source
%   rd      (double matrix) mm, detector coordinates, row per detector
%   omega   (double) rad/s, angular modulation frequency
%   optProp (struct) optical properties, with the fields used here:
%       .nin  (double) -, refractive index inside the medium
%       .nout (double) -, refractive index outside the medium
%       .musp (double) 1/mm, reduced scattering coefficient
%       .mua  (double) 1/mm, absorption coefficient
% Outputs:
%   R (double vector) 1/mm^2, complex reflectance, one per source or
%     detector
% Reference: Blaney, G., Sassaroli, A. & Fantini, S. Spatial sensitivity to
% absorption changes for various near-infrared spectroscopy methods: A 
% compendium review. J IOHS 17, 2430001 (2024).
% Vendored from https://github.com/gblane/dos-forward-models

    arguments
        rs (:,3) double;
        rd (:,3) double;

        omega (1,1) double = [];
        optProp struct = [];
    end

    if isempty(omega)
        fmod=1.40625e8; %Hz
        omega=2*pi*fmod; %rad/sec
    end

    if isempty(optProp)
        clear optProp;

        optProp.nin=1.4;
        optProp.nout=1;
        optProp.musp=1.2; %1/mm
        optProp.mua=0.01; %1/mm

        warning(['Default optical properties used, this may be inconsistent'...
            ' with the musp used for source depth']);
    end

    if size(rs, 1)>1 && size(rd, 1)>1
        error('Can not use multiple sources and multiple detectors');
    end

    x0=rs(:, 1); %mm
    y0=rs(:, 2); %mm
    z0=rs(:, 3); %mm

    c=2.99792458e11; %mm/sec
    v=c/optProp.nin;

    A=n2A(optProp.nin, optProp.nout);
    D=1/(3*optProp.musp); %mm
    zb=-2*A*D; %mm

    mueff=sqrt(optProp.mua/D-1i*omega/(v*D)); %1/mm

    rsp=[x0, y0, -z0+2*zb]; %mm

    r1=vecnorm(rd-rs, 2, 2);
    r2=vecnorm(rd-rsp, 2, 2);

    R=(z0.*(1./r1+mueff).*exp(-mueff.*r1)./(r1.^2)+...
        (z0-2*zb).*(1./r2+mueff).*exp(-mueff.*r2)./(r2.^2))/...
        (4*pi);
end
