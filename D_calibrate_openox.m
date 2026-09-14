%% Giles Blaney, PhD, Spring 2026
clear; home;
rng(1337,"twister"); % make reproducible

% Case 1 -- Empirical linear: SaO2=a*RoR+b
% Case 2 -- Modified Beer-Lambert Law with nominal extinction
% Case 3 -- Modified Beer-Lambert Law with weighted extinction

% IMPORTANT: Replace with your path to the openox-repo
% (e.g., ~/physionet.org/files/openox-repo/1.1.1)
dataRoot = "";

depPath = genpath("deps");
addpath(depPath);

% -------------------- Wavelength assumptions -----------------------------
lamRED    = 660;          % nominal red wavelength (nm)
lamIR     = 910;          % nominal infrared wavelength (nm)
lam       = (550:1050).'; % all simulated wavelengths (nm)
fwhmIR    = 50;           % Case 3 IR-FWHM (nm)
fwhmRatio = 1/2;          % Case 3 Red/IR FWHM ratio

%% Training-set criteria
% FDA 2013 Premarket Notification:
% - >=10 healthy subjects that vary in age and sex
% - >=200 paired observations
% - at least 2 darkly pigmented subjects or 15% of your subject pool
% - accuracy specified over the SpO2 range of 70% to 100%
% - A_rms <= 3.0% for transmittance
fda.minSubjects = 10;
fda.minDraws    = 200;
fda.darkMin     = 2;
fda.darkFrac    = 0.15;
fda.saO2Range   = [70 100]; % Percent
fda.armsMax     = 3.0; % Percent
fda.triesPerK   = 20; % random redraws before growing subject count
fda.darkRace    = ["African American","Other/Multiethnic African American"];
nCV             = 200; % Cross-validation repeats

%% Load SaO2, RoR, Mfrac, and demographics
load("SaO2.mat"); % Loads table of SaO2 values (SaO2)
SaO2tmp = SaO2(:, ["encounter_id","patient_id","draw_sample","SaO2"]);

load("RoR.mat"); % Loads table of RoR points (Pts)

load("Mfrac.mat"); % Loads table of melanin fractions (Mfrac)

% Build calibration data table
tmp = innerjoin(Pts, SaO2tmp, "Keys", ["encounter_id","draw_sample"]);
tmp = innerjoin(tmp, Mfrac, "Keys", "encounter_id");
okCommon = isfinite(tmp.Mfrac) & isfinite(tmp.RoR_pp);
calData = tmp(okCommon, :);

Pid  = unique(calData.patient_id);
nPat = numel(Pid);

% Raw patient table
PatTab = readtable(fullfile(dataRoot,"patient.csv"), ...
    TextType="string", VariableNamingRule="preserve");

% Build race and sex lists
race = strings(nPat,1);
sex = strings(nPat,1);
[tf,loc] = ismember(Pid, PatTab.patient_id);
race(tf) = PatTab.race(loc(tf));
sex(tf) = PatTab.assigned_sex(loc(tf));
race(ismissing(race)) = "";
sex(ismissing(sex))   = "";

% Identify dark patients for FDA 2013 training criteria
isDark = ismember(race, fda.darkRace);

% Count SaO2 in range for FDA 2013 training criteria
inWin = ...
    (calData.SaO2 >= fda.saO2Range(1) & calData.SaO2 <= fda.saO2Range(2));
[g,gp] = findgroups(calData.patient_id);
cntIn = splitapply(@nnz, inWin, g);
nInRange = zeros(nPat,1);
[tf,loc] = ismember(Pid, gp);
nInRange(tf) = cntIn(loc(tf));

% Build patient table
patInfo = table(Pid, isDark, race, sex, nInRange,...
    VariableNames=["patient_id","isDark","race","sex","nInRange"]);

%% Diffuse slab forward model
bp = bulkTissueProps();
[muspTIS, muaTIS, nTIS] = tissueOptProps_func(lam, T=bp.tHb, S=bp.StO2, ...
    W=bp.water, L=bp.lipid, ap=bp.musp500*10, fray=bp.fray, bMie=bp.bScat);

extO = makeE('O',lam);
extD = makeE('D',lam);

[~,iRED] = min(abs(lam-lamRED));
[~,iIR] = min(abs(lam-lamIR));

s = 15; % slab thickness (mm)
rho = s;
m_max = 100;
dmuaNum = 1e-6; % 1/mm (for numerical derivative)
op.nout = 1;
Tgrn = nan(size(lam));
Lpath = nan(size(lam));
for i = 1:numel(lam)
    op.nin = nTIS(i);
    op.musp = muspTIS(i);
    op.mua = muaTIS(i);

    Tgrn(i) = Tslab(rho,s,op,m_max);

    op.mua = muaTIS(i)-dmuaNum/2;
    T0 = Tslab(rho,s,op,m_max);

    op.mua = muaTIS(i)+dmuaNum/2;
    T1 = Tslab(rho,s,op,m_max);

    Lpath(i) = -(log(T1)-log(T0))/dmuaNum; % mm
end
LratioModel = Lpath(iIR)/Lpath(iRED);

Enom = [extO(iRED) extD(iRED); extO(iIR) extD(iIR)];

%% Transparent slab forward model
Mgrid = (0:0.01:0.46).';
p = skinPars();
mcOpt = struct( ...
    "mode","fixedPath", ...
    "epiPath",2*p.Lepi);

Tepi = nan(numel(lam), numel(Mgrid));
for k = 1:numel(Mgrid)
    Tepi(:,k) = epiTransmittance(Mgrid(k), lam, mcOpt);
end
fm = struct( ...
    "lam",lam, ...
    "lamRED",lamRED, ...
    "lamIR",lamIR, ...
    "fwhmRatio",fwhmRatio, ...
    "Tgrn",Tgrn, ...
    "extO",extO, ...
    "extD",extD, ...
    "Lpath",Lpath);

%% Global fits
% Case 1 -- empirical linear
[gRes1, cf1] = linearCal(calData.RoR_pp, calData.SaO2);
gSlope1 = cf1.a;
gOffset1 = cf1.b;

% Case 2 -- modified Beer-Lambert + offset
[gRes2, gLratio2, gOffset2] = ...
    fitCal(@(L,o) recoverSaO2(calData.RoR_pp, Enom, L, o), calData.SaO2);

% Case 3 -- modified Beer-Lambert + offset, considering melanin
lutFix = struct( ...
    "Mgrid",Mgrid, ...
    "E",nan(numel(Mgrid),4), ...
    "rel",nan(numel(Mgrid),1));
for k = 1:numel(Mgrid)
    wc = weightedCoeffs(fwhmIR, Tepi(:,k), fm);
    lutFix.E(k,:) = [wc.eor, wc.eoi, wc.edr, wc.edi];
    lutFix.rel(k) = (wc.Li/wc.Lr)/LratioModel;
end
[gRes3, gLratio3, gOffset3] = ...
    fitCal(@(L,o) weightedSaO2(calData.RoR_pp, calData.Mfrac, lutFix, L, o), ...
    calData.SaO2);

%% Cross-validation fits  
caseName = ["Linear","mBLL","Weighted-mBLL"];
pigName = ["Mfrac","Mfrac-max","ITA"];
nCase = numel(caseName);
nPig = numel(pigName);

nNeedDark = max(fda.darkMin, ceil(fda.darkFrac*fda.minSubjects));
nNeedLight = fda.minSubjects - nNeedDark;

darkInds = find(patInfo.isDark);
lightInds = find(~patInfo.isDark);

cvTrArms = nan(nCV,nCase);
cvTeArms = nan(nCV,nCase);
cvPass = false(nCV,nCase);
cvSlope  = nan(nCV,nCase,nPig);
cvNtr = nan(nCV,1);
cvNte = nan(nCV,1);
cvSlope1 = nan(nCV,1);
cvOffset1 = nan(nCV,1);
cvLratio2 = nan(nCV,1);
cvOffset2 = nan(nCV,1);
cvLratio3 = nan(nCV,1);
cvOffset3 = nan(nCV,1);
for i = 1:nCV
    % Randomly draw the smallest training set based on the criteria
    while true
        sel = [darkInds(randperm(numel(darkInds), nNeedDark)); ...
           lightInds(randperm(numel(lightInds), nNeedLight))];

        if (sum(patInfo.nInRange(sel)) >= fda.minDraws) && ...
            any(patInfo.sex(sel)=="Female") && any(patInfo.sex(sel)=="Male")
            break;
        end
    end
    trPat = patInfo.patient_id(sel); % Training set patients
    
    isTr = ismember(calData.patient_id, trPat);
    trSet = isTr & inWin; % Training set
    teSet = ~isTr; % Testing set
    cvNtr(i) = nnz(trSet);
    cvNte(i) = nnz(teSet);
    
    resTr = nan(nnz(trSet), nCase);
    resTe = nan(nnz(teSet), nCase);

    % Case 1 -- empirical linear
    [resTr(:,1), c1] = ...
        linearCal(calData.RoR_pp(trSet),  calData.SaO2(trSet));
    resTe(:,1) = ...
        (c1.a*calData.RoR_pp(teSet)  + c1.b) - calData.SaO2(teSet);
    cvSlope1(i) = c1.a;
    cvOffset1(i) = c1.b;

    % Case 2 -- modified Beer-Lambert + offset
    [resTr(:,2), l2, o2] = fitCal(@(L,o) ...
        recoverSaO2(calData.RoR_pp(trSet), Enom, L, o), ...
        calData.SaO2(trSet));
    resTe(:,2) = recoverSaO2(calData.RoR_pp(teSet), Enom, l2, o2) - ...
        calData.SaO2(teSet);
    cvLratio2(i) = l2;
    cvOffset2(i) = o2;

    % Case 3 -- modified Beer-Lambert + offset, considering melanin
    [resTr(:,3), l3, o3] = fitCal(@(L,o) ...
        weightedSaO2(calData.RoR_pp(trSet), calData.Mfrac(trSet), ...
        lutFix, L, o), calData.SaO2(trSet));
    resTe(:,3) = weightedSaO2(calData.RoR_pp(teSet), calData.Mfrac(teSet), ...
        lutFix, l3, o3) - calData.SaO2(teSet);
    cvLratio3(i) = l3;
    cvOffset3(i) = o3;

    % RMS
    for j = 1:nCase
        cvTrArms(i,j) = rms(resTr(:,j));
        cvTeArms(i,j) = rms(resTe(:,j));
        cvPass(i,j) = cvTrArms(i,j) <= fda.armsMax;
    end
    
    % Test slope of residuals versus pigment metric for testing set
    pigTe = [calData.Mfrac(teSet), ...
        calData.Mfrac_max(teSet), calData.ITA(teSet)];
    tePat_g = findgroups(calData.patient_id(teSet));
    pigTePat = splitapply(@(x) mean(x,1), pigTe, tePat_g);
    teN = splitapply(@numel, resTe(:,1), tePat_g);
    for j = 1:nCase
        resTePat = splitapply(@mean, resTe(:,j), tePat_g);
        
        resTePat_sem = splitapply(@(x) std(x,0), ...
            resTe(:,j), tePat_g)./sqrt(teN);
        resTePat_sem(~isfinite(resTePat_sem) | resTePat_sem==0) = ...
            median(resTePat_sem(isfinite(resTePat_sem) & resTePat_sem>0), ...
            "omitnan");
        wTePat = 1./resTePat_sem.^2;
        
        for k = 1:nPig
            ok = isfinite(resTePat) & ...
                isfinite(pigTePat(:,k)) & isfinite(wTePat);

            mdl = fitlm(pigTePat(ok,k), resTePat(ok), Weights=wTePat(ok));
            cvSlope(i,j,k) = mdl.Coefficients.Estimate(2);
        end
    end
end

%% Package and save
calib = struct();
calib.nDraws = height(calData);
calib.nPatients = numel(unique(calData.patient_id));
calib.caseId = caseName;
calib.pigName = pigName;

calib.gSlope1  = gSlope1;
calib.gOffset1 = gOffset1;
calib.gLratio2 = gLratio2;
calib.gOffset2 = gOffset2;
calib.gLratio3 = gLratio3;
calib.gOffset3 = gOffset3;

calib.fwhmIR = fwhmIR;
calib.fwhmRatio = fwhmRatio;

calib.fda = fda;
calib.cv = struct( ...
    "nRepeats",nCV, ...
    "nTrainDraws",cvNtr, ...
    "nTestDraws",cvNte, ...
    "trainArms",cvTrArms, ...
    "testArms",cvTeArms, ...
    "fdaPass",cvPass, ...
    "testSlope",cvSlope, ...
    "Lratio",cvLratio2, ...
    "offset",cvOffset2, ...
    "Lratio3",cvLratio3, ...
    "offset3",cvOffset3);
calib.patInfo = patInfo;

save("calib.mat","calib","-v7.3");
fprintf("Saved calib.mat\n");

%% Cleanup
rmpath(depPath);



%% Functions
% =========================================================================
function p = bulkTissueProps(applyFit)
% bulkTissueProps gives the bulk properties of finger tissue
% Syntax:
%   p = bulkTissueProps(applyFit)
% Inputs:
%   applyFit (logical) replace the values below with the fitted ones
%            in bulkProps.mat, when that file is present
% Outputs:
%   p - struct of the tissue properties with fields:
%       .tHb     (double) uM, total hemoglobin
%       .StO2    (double) -, tissue oxygen saturation
%       .water   (double) -, water volume fraction
%       .lipid   (double) -, lipid volume fraction
%       .musp500 (double) 1/mm, reduced scattering at 500 nm
%       .fray    (double) -, Rayleigh fraction
%       .bScat   (double) -, Mie scattering power
%       .nDry    (double) -, dry-tissue refractive index
% Reference: Giles Blaney, Sergio Fantini "Broad-linewidth sources result 
% in a skin-tone bias in noninvasive optical measurement of oxygen 
% saturation," Journal of Biomedical Optics 31(7), 070501 (9 Jul 2026) 
% https://doi.org/10.1117/1.JBO.31.7.070501

    arguments
        applyFit (1,1) logical = true
    end

    p.tHb   = 66;      % uM
    p.StO2  = 0.65;    % -
    p.water = 0.55;    % -
    p.lipid = 0.16;    % -
    
    p.musp500 = 2.41;  % 1/mm
    p.fray    = 0.14;  % -
    p.bScat   = 0.7;   % -
    p.nDry    = 1.51;  % -

    if applyFit
        f = fullfile(fileparts(mfilename("fullpath")), "bulkProps.mat");
        if isfile(f)
            s = load(f);
            if isfield(s, "props")
                for nm = ["tHb","StO2","musp500","bScat"]
                    if isfield(s.props, nm)
                        p.(nm) = double(s.props.(nm));
                    end
                end
            end
        end
    end
end

% =========================================================================
function [muspTIS, muaTIS, nTIS] = tissueOptProps_func(lam, NVA)
% tissueOptProps_func gives the optical properties of soft tissue
% Syntax:
%   [muspTIS, muaTIS, nTIS] = tissueOptProps_func(lam, NVA)
% Inputs:
%   lam (double vector) nm, wavelength
%   NVA - name-value arguments, all optional, with names:
%       T    (double) uM, total hemoglobin
%       S    (double) -, hemoglobin oxygen saturation
%       W    (double) -, water volume fraction
%       L    (double) -, lipid volume fraction
%       ap   (double) 1/cm, reduced-scattering amplitude at 500 nm
%       fray (double) -, Rayleigh fraction
%       bMie (double) -, Mie scattering power
% Outputs:
%   muspTIS (double vector) 1/mm, reduced scattering per wavelength
%   muaTIS  (double vector) 1/mm, absorption per wavelength
%   nTIS    (double vector) -, refractive index per wavelength
% Reference 1: Jacques, "Optical properties of biological tissues: a 
% review," Physics in Medicine and Biology 58(11), R37 (2013), 
% doi:10.1088/0031-9155/58/11/r37.
% Reference 2: Blaney, Frias, Tavakoli, Sassaroli, and Fantini, "Dual-ratio
% approach to pulse oximetry and the effect of skin tone," Journal of 
% Biomedical Optics 29(S3), S33311 (2024), doi:10.1117/1.JBO.29.S3.S33311.
% Reference 3: Giles Blaney, Sergio Fantini "Broad-linewidth sources result 
% in a skin-tone bias in noninvasive optical measurement of oxygen 
% saturation," Journal of Biomedical Optics 31(7), 070501 (9 Jul 2026) 
% https://doi.org/10.1117/1.JBO.31.7.070501
% Vendored from https://github.com/gblane/dos-forward-models

    arguments
        lam (:,1) double; %nm

        NVA.T (1,1) double = ...
            69.8*0.119 + 117*0.457 + 12.5*0.228 + 4.70*0.196; %uM
        NVA.S (1,1) double = ...
            0.875*0.119 + 0.641*0.457 + 0.760*0.228 + 0.390*0.196;
        NVA.W (1,1) double = ...
            0.318*0.119 + 0.795*0.457 + 0.110*0.228 + 0.650*0.196;
        NVA.L (1,1) double = ...
            0.00*0.119 + 0.00*0.457 + 0.69*0.228 + 0.00*0.196;

        NVA.ap (1,1) double = ...
            15.3*0.119 + 13.0*0.457 + 34.2*0.228 + 43.6*0.196; %1/cm
        NVA.fray (1,1) double = ...
            0.022*0.119 + 0.000*0.457 + 0.260*0.228 + 0.410*0.196;
        NVA.bMie (1,1) double = ...
            0.326*0.119 + 0.926*0.457 + 0.567*0.228 + 0.562*0.196;
    end

    % Reduced scattering: combination of Rayleigh and Mie (Jacques 2013)
    ap = NVA.ap; % 1/cm
    fRay = NVA.fray;
    bMie = NVA.bMie;
    muspTIS = ap*0.1*(fRay*(lam/500).^-4 ...
        + (1-fRay)*(lam/500).^-bMie); %1/mm

    % Absorption: Beer's law over [HbO2; Hb; water; lipid]
    T = NVA.T; % uM
    S = NVA.S;
    W = NVA.W;
    L = NVA.L;
    E_ODWL = makeE('ODWL', lam);
    muaTIS = E_ODWL * [T*S; T*(1-S); W; L]; %1/mm

    % Refractive index: dry-tissue / water mixture (water n at 40 deg C)
    n_waterRef = [...
         226.50,  361.05,  404.41,  589.00,  632.80, 1013.98;
        1.39046, 1.34540, 1.34065, 1.33095, 1.32972, 1.32296].';
    n_water = interp1(n_waterRef(:, 1), n_waterRef(:, 2), lam, ...
        'linear', 'extrap');
    n_dry = 1.514;
    % Jacques (2013), Eq. 3
    nTIS = n_dry - (n_dry - n_water) * W;

end

% =========================================================================
function T = Tslab(rho, s, optProp, m_max)
% Tslab gives the transmittance Green's function of a slab
% Syntax:
%   T = Tslab(rho, s, optProp, m_max)
% Inputs:
%   rho     (double) mm, source-detector distance
%   s       (double) mm, slab thickness
%   optProp (struct) optical properties, with the fields used here:
%       .nin  (double) -, refractive index inside the slab
%       .nout (double) -, refractive index outside the slab
%       .musp (double) 1/mm, reduced scattering coefficient
%       .mua  (double) 1/mm, absorption coefficient
%   m_max   (double) -, image-source pairs each side
% Outputs:
%   T (double) 1/mm^2, transmittance Green's function
% Reference 1: Eq. 4.35 in Martelli, Del Bianco, Ismaelli, and Zaccanti,
% Light Propagation through Biological Tissue and Other Diffusive Media, 
% SPIE, 2010, doi:10.1117/3.824746.
% Reference 2: Giles Blaney, Sergio Fantini "Broad-linewidth sources result 
% in a skin-tone bias in noninvasive optical measurement of oxygen 
% saturation," Journal of Biomedical Optics 31(7), 070501 (9 Jul 2026) 
% https://doi.org/10.1117/1.JBO.31.7.070501
% Vendored from https://github.com/gblane/dos-forward-models

    arguments (Input)
        rho (1,1) double; %mm -- Source-detector distance
        s (1,1) double; %mm -- Slab thickness

        optProp struct = [];
        m_max (1,1) double = 100;
    end
    arguments (Output)
        T (1,1) double; %1/mm^2 -- Transmittance Green's function
    end

    % Set default optical properties if none given
    if isempty(optProp)
        clear optProp;

        optProp.nin = 1.4;
        optProp.nout = 1;
        optProp.musp = 1.1; %1/mm
        optProp.mua = 0.011; %1/mm

        warning('Tslab:defaultOptProp', 'Default optical properties used');
    end

    mua = optProp.mua; %1/mm
    D = 1/(3*optProp.musp); %mm

    zs = 1/optProp.musp; %mm
    A = n2A(optProp.nin, optProp.nout);
    ze = 2*A*D; %mm

    m = (-m_max:m_max).';
    z1m = (1-2*m)*s - 4*m*ze - zs; %mm
    z2m = (1-2*m)*s - (4*m-2)*ze + zs; %mm

    T = (1/(4*pi)) * sum( ...
        z1m.*(rho^2+z1m.^2).^(-3/2) .* ...
        (1+(mua*(rho^2+z1m.^2)/D).^(1/2)) .* ...
        exp(-(mua*(rho^2+z1m.^2)/D).^(1/2)) - ...
        z2m.*(rho^2+z2m.^2).^(-3/2) .* ...
        (1+(mua*(rho^2+z2m.^2)/D).^(1/2)) .* ...
        exp(-(mua*(rho^2+z2m.^2)/D).^(1/2)) ...
        ); %1/mm^2

end

% =========================================================================
function [res, fit] = linearCal(RoR, SaO2)
% linearCal fits the Case 1 empirical linear
% Syntax:
%   [res, fit] = linearCal(RoR, SaO2)
% Inputs:
%   RoR  (double vector) -, ratio-of-ratios, one per blood draw
%   SaO2 (double vector) percent, reference saturation, one per blood draw
% Outputs:
%   res (double vector) SaO2 percent, fitted minus reference saturation
%   fit - struct of the line with fields:
%       .a (double) SaO2 percent, slope on the ratio-of-ratios
%       .b (double) SaO2 percent, intercept

    p   = polyfit(RoR, SaO2, 1);
    fit = struct("a", p(1), "b", p(2));
    res = polyval(p, RoR) - SaO2;
end

% =========================================================================
function [res, Lratio, offset] = fitCal(recFn, SaO2)
% fitCal fits the pathlength ratio and offset of Case 2 or Case 3
% Syntax:
%   [res, Lratio, offset] = fitCal(recFn, SaO2)
% Inputs:
%   recFn (function handle) recovers the saturation of every draw
%   SaO2  (double vector) SaO2 percent, reference, one per draw
% Outputs:
%   res    (double vector) SaO2 percent, recovered minus reference
%   Lratio (double) -, infrared over red pathlength ratio
%   offset (double) SaO2 percent, added to the recovered saturation

    obj  = @(x) recFn(x(1), x(2)) - SaO2;
    opts = optimoptions("lsqnonlin", Display="off");
    [x, ~, res] = lsqnonlin(obj, [1; 0], [0.1; -100], [10; 100], opts);
    Lratio = x(1);
    offset = x(2);
end

% =========================================================================
function sat = recoverSaO2(RoR, E, Lratio, offset)
% recoverSaO2 recovers the Case 2 saturation
% Syntax:
%   sat = recoverSaO2(RoR, E, Lratio, offset)
% Inputs:
%   RoR    (double vector) -, ratio-of-ratios, one per blood draw
%   E      (double matrix) 1/(mm*uM), hemoglobin extinction matrix
%   Lratio (double) -, infrared over red path length ratio
%   offset (double) SaO2 percent, added to the recovered saturation
% Outputs:
%   sat (double vector) SaO2 percent, recovered, one per draw

    sat = 100*sao2eq(RoR, E(1,1), E(1,2), E(2,1), E(2,2), Lratio) + offset;
end

% =========================================================================
function c = weightedCoeffs(w, Te, fm)
% weightedCoeffs averages extinction and path length over the spectrum
% Syntax:
%   c = weightedCoeffs(w, Te, fm)
% Inputs:
%   w  (double) nm, infrared source full width at half maximum, where
%      zero or less is a laser-diode
%   Te (double vector) -, epidermal melanin transmission on fm.lam
%   fm (struct) forward model, with the fields used here:
%       .lam       (double vector) nm, wavelength
%       .lamRED    (double) nm, red peak wavelength
%       .lamIR     (double) nm, infrared peak wavelength
%       .fwhmRatio (double) -, red over infrared width ratio
%       .Tgrn      (double vector) 1/mm^2, bulk Green's function on lam
%       .extO      (double vector) 1/(mm*uM), oxy-hemoglobin extinction
%       .extD      (double vector) 1/(mm*uM), deoxy-hemoglobin
%                  extinction
%       .Lpath     (double vector) mm, bulk mean pathlength on lam
% Outputs:
%   c - struct of the weighted values with fields:
%       .eor (double) 1/(mm*uM), oxy-hemoglobin at red
%       .edr (double) 1/(mm*uM), deoxy-hemoglobin at red
%       .eoi (double) 1/(mm*uM), oxy-hemoglobin at infrared
%       .edi (double) 1/(mm*uM), deoxy-hemoglobin at infrared
%       .Lr  (double) mm, mean pathlength at red
%       .Li  (double) mm, mean pathlength at infrared

    arguments
        w  (1,1) double
        Te (:,1) double
        fm (1,1) struct
    end

    Pr = LEDspec_func(fm.lam, fm.lamRED, w*fm.fwhmRatio);
    Pi = LEDspec_func(fm.lam, fm.lamIR,  w);
    Wr = Pr.*Te.*fm.Tgrn;
    Wi = Pi.*Te.*fm.Tgrn;
    c.eor = sum(Wr.*fm.extO)/sum(Wr);
    c.edr = sum(Wr.*fm.extD)/sum(Wr);
    c.eoi = sum(Wi.*fm.extO)/sum(Wi);
    c.edi = sum(Wi.*fm.extD)/sum(Wi);
    c.Lr = sum(Wr.*fm.Lpath)/sum(Wr);
    c.Li = sum(Wi.*fm.Lpath)/sum(Wi);
end

% =========================================================================
function sat = weightedSaO2(RoR, pig, lut, Lratio, offset)
% weightedSaO2 recovers the Case 3 saturation, accounting for melanin
% Syntax:
%   sat = weightedSaO2(RoR, pig, lut, Lratio, offset)
% Inputs:
%   RoR    (double vector) -, ratio-of-ratios, one per blood draw
%   pig    (double vector) -, melanin volume fraction, one per blood draw
%   lut    (struct) melanin lookup table, with fields:
%       .Mgrid (double vector) -, melanin volume fraction of each row
%       .E     (double matrix) 1/(mm*uM), weighted extinction matrix
%       .rel   (double vector) -, pathlength ratio over bulk model ratio
%   Lratio (double) -, infrared over red pathlength ratio
%   offset (double) SaO2 percent, added to the recovered saturation
% Outputs:
%   sat (double vector) SaO2 percent, recovered, one per draw

    pigC = min(max(pig, lut.Mgrid(1)), lut.Mgrid(end));
    rel = interp1(lut.Mgrid, lut.rel, pigC, "linear");
    Ep = interp1(lut.Mgrid, lut.E,   pigC, "linear");
    sat  = 100*sao2eq(RoR, Ep(:,1), Ep(:,3), Ep(:,2), Ep(:,4), ...
        Lratio*rel) + offset;
end

% -------------------------------------------------------------------------
function sat = sao2eq(R, eOr, eDr, eOi, eDi, Gam)
% sao2eq recovers the saturation from the ratio-of-ratios
% Syntax:
%   sat = sao2eq(R, eOr, eDr, eOi, eDi, Gam)
% Inputs:
%   R   (double vector) -, ratio-of-ratios
%   eOr (double) 1/(mm*uM), oxy-hemoglobin extinction at red
%   eDr (double) 1/(mm*uM), deoxy-hemoglobin extinction at red
%   eOi (double) 1/(mm*uM), oxy-hemoglobin extinction at infrared
%   eDi (double) 1/(mm*uM), deoxy-hemoglobin extinction at infrared
%   Gam (double) -, infrared over red pathlength ratio
% Outputs:
%   sat (double vector) -, oxygen saturation
% Reference: Giles Blaney, Angelo Sassaroli, Sergio Fantini "Critical 
% analysis of the relationship between arterial saturation and the 
% ratio-of-ratios used in pulse oximetry," Journal of Biomedical Optics 
% 29(S3), S33313 (27 Nov 2024) https://doi.org/10.1117/1.JBO.29.S3.S33313

    r = Gam.*R;
    sat = (-eDr + eDi.*r) ./ ((eOr-eDr) + (eDi-eOi).*r);
end

% -------------------------------------------------------------------------
function P0_LED = LEDspec_func(lam, lamPK, lamFWHM)
% LEDspec_func gives the emission spectrum of an LED source
% Syntax:
%   P0_LED = LEDspec_func(lam, lamPK, lamFWHM)
% Inputs:
%   lam     (double vector) nm, wavelength
%   lamPK   (double) nm, peak wavelength
%   lamFWHM (double) nm, full width at half maximum, where zero or less
%           gives a unit impulse at the grid point nearest lamPK
% Outputs:
%   P0_LED (double vector) -, emission, normalized to a peak of one
% Reference: Giles Blaney, Sergio Fantini "Broad-linewidth sources result 
% in a skin-tone bias in noninvasive optical measurement of oxygen 
% saturation," Journal of Biomedical Optics 31(7), 070501 (9 Jul 2026) 
% https://doi.org/10.1117/1.JBO.31.7.070501
% Vendored from https://github.com/gblane/dos-forward-models

    if lamFWHM <= 0
        % Monochromatic / laser-diode limit
        P0_LED = zeros(size(lam));
        [~, iPk] = min(abs(lam - lamPK));
        P0_LED(iPk) = 1;
        return
    end

    % Gaussian (FWHM -> standard deviation), normalized to a unit peak
    P0_LED = normpdf(lam, lamPK, lamFWHM/(2*sqrt(2*log(2))));
    P0_LED = P0_LED/max(P0_LED);

end
