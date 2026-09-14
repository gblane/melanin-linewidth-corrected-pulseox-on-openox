%% Giles Blaney, PhD, Spring 2026
clear; home;

% IMPORTANT: Replace with your path to the openox-repo
% (e.g., ~/physionet.org/files/openox-repo/1.1.1)
dataRoot = "";

% IMPORTANT: Replace with your path to the
% physionet waveform database toolbox
% (e.g., ~/physionet.org/software)
wfdbPath = "";
addpath(wfdbPath);

% ---------------------------- Tuning parameters --------------------------
% Artifact detection
params.artSpikeWin  = 2;      % s    Window for spike detection
params.artSpikeK    = 5;      % SD   Spike threshold
params.artStepWin   = 0.25;   % s    Half-window for step detection
params.artStepK     = 6;      % SD   Step threshold
params.artStepFloor = 0.0015; % frac Min step threshold
params.minDataLen   = 3;      % s    Shortest usable artifact-free segment

% Beat detection
params.hrBand         = [0.8 3.5]; % Hz      Heart-rate search band
params.beatMinSepFrac = 0.5;       % periods Min trough-to-trough spacing
params.beatPromFrac   = 0.2;       % frac    Min trough prominence

% RoR reduction and per-window quality control
params.qc.beatRejK     = 3;    % SD   Per-beat RoR outlier threshold
params.qc.qcMinBeats   = 20;   % beat Min beats in window
params.qc.qcMaxScatter = 0.08; % frac Per-window RoR scatter threshold
params.qc.qcMaxArtFrac = 0.3;  % frac Max samples flagged as artifact

% ABG draw time sync
params.syncWin  = 20;  % s Window length per slow-RoR sample
params.syncStep = 10;  % s Spacing between slow-RoR windows
params.syncGrid = 1.0; % s Resample period for z-score traces
params.rMin     = 0.9; % - Min peak r threshold
params.drawHalf = 15;  % s Half-width of the per-draw plateau window

%% Parse fast PPG and slow 2 Hz files
% Determine waveform paths from header files
heaList = dir(fullfile(dataRoot, "waveforms", "*", "*_ppg.hea"));
ppgEnc = string(erase({heaList.name}, "_ppg.hea"))';
heaPaths = string(fullfile({heaList.folder}, {heaList.name}))';
twoHzPaths = string(fullfile({heaList.folder}, strrep({heaList.name}, ...
    "_ppg.hea", "_2hz.csv")))';

nEnc = numel(ppgEnc); % Number of encounters

%% Process encounters
Res = cell(nEnc,1);
for i = 1:nEnc
    e = buildEncounter(ppgEnc(i), heaPaths(i), twoHzPaths(i));
    Res{i} = processEncounter(e, params);
end
Res = [Res{:}]; % Array of encounters' ratio-of-ratio results

%% Save RoR table
Pts = flattenPoints(Res); % Reshape by each SaO2 vs RoR point

save("RoR.mat", "Pts", "-v7.3");
fprintf("Saved RoR.mat\n");



%% Functions
% =========================================================================
function e = buildEncounter(encId, heaPath, twoHz)
% buildEncounter builds an encounter struct from waveform paths
% Syntax:
%   e = buildEncounter(encId, heaPath, twoHz)
% Inputs:
%   encId   (string) encounter identifier
%   heaPath (string) path to PPG header (.hea) file
%   twoHz   (string) path to 2 Hz (.csv) reference trace file
% Outputs:
%   e - struct of the encounter with fields:
%       .encounter_id (string) encounter identifier
%       .heaPath      (char vector) path to header
%       .ppg_t0       (double) s, PPG start time in 2Hz-time
%       .ref_tsec     (double vector) s, reference SpO2 times in 2Hz-time
%       .ref_spo2     (double vector) percent, reference SpO2 values
%       .draw_sample  (double vector) -, draw sample indices in 2Hz-sample
%       .draw_tsec    (double vector) s, blood-draw times in 2Hz-time

    e.encounter_id = encId;
    e.heaPath = char(heaPath);

    hdr = readHea(heaPath);
    e.ppg_t0 = hdr.t0;

    if isfile(twoHz)
        R = read2hz(twoHz);
    else
        R = struct("tsec",[], "spo2",[], "sampleNum",[], "sampleTsec",[]);
    end
    e.ref_tsec = R.tsec;
    e.ref_spo2 = R.spo2;

    e.draw_sample = R.sampleNum(:);
    e.draw_tsec = R.sampleTsec(:);
end

% =========================================================================
function R = processEncounter(e, P)
% processEncounter computes RoR results per blood-draw sample
% Syntax:
%   R = processEncounter(e, P)
% Inputs:
%   e - struct of the encounter, as built by buildEncounter, with fields:
%       .encounter_id (string) encounter identifier
%       .heaPath      (char vector) path to header
%       .ppg_t0       (double) s, PPG record start in 2Hz-time
%       .ref_tsec     (double vector) s, reference SpO2 times in 2Hz-time
%       .ref_spo2     (double vector) percent, reference SpO2 values
%       .draw_sample  (double vector) -, draw sample indices in 2Hz-sample
%       .draw_tsec    (double vector) s, blood-draw times in 2Hz-time
%   P - struct of the tuning parameters with fields:
%       .artSpikeWin    (double) s, window for spike detection
%       .artSpikeK      (double) SD, spike threshold
%       .artStepWin     (double) s, half-window for step detection
%       .artStepK       (double) SD, step threshold
%       .artStepFloor   (double) frac, min step threshold
%       .minDataLen     (double) s, shortest usable artifact-free segment
%       .hrBand         (double vector) Hz, heart-rate search band
%       .beatMinSepFrac (double) periods, min trough-to-trough spacing
%       .beatPromFrac   (double) frac, min trough prominence
%       .qc             (struct) quality control, with fields:
%           .beatRejK     (double) SD, per-beat RoR outlier threshold
%           .qcMinBeats   (double) beat, min beats in window
%           .qcMaxScatter (double) frac, per-window RoR scatter threshold
%           .qcMaxArtFrac (double) frac, max samples flagged as artifact
%       .syncWin        (double) s, window length per slow-RoR sample
%       .syncStep       (double) s, spacing between slow-RoR windows
%       .syncGrid       (double) s, resample period for z-score traces
%       .rMin           (double) -, min peak r threshold
%       .drawHalf       (double) s, half-width of per-draw plateau window
% Outputs:
%   R - struct of the per-draw RoR results and sync info with fields:
%       .encounter_id (string) encounter identifier
%       .draw_sample  (double vector) -, draw sample numbers
%       .RoRpp        (double vector) -, per-draw ratio-of-ratios
%       .nBeats_pp    (double vector) beat, beats kept per draw
%       .scatter_pp   (double vector) frac, relative RoR scatter per draw
%       .qcGood_pp    (logical vector) draw passes the quality control
%       .tdrawPPG     (double vector) s, draw times in PPG-time
%       .sync_dt      (double) s, header start minus the synced start
%       .sync_r       (double) -, peak correlation of the sync
%       .sync_offset  (double) s, 2Hz-time to PPG-time offset
%       .nDraw        (double) draw, number of blood draws

    R = struct();
    R.encounter_id = e.encounter_id;
    R.draw_sample = e.draw_sample(:);
    nD = numel(R.draw_sample);

    R.RoRpp = nan(nD,1);
    R.nBeats_pp = zeros(nD,1);
    R.scatter_pp = nan(nD,1);
    R.qcGood_pp = false(nD,1);
    R.tdrawPPG = nan(nD,1);
    R.sync_dt = 0;
    R.sync_r = NaN;
    R.sync_offset = NaN;
    R.nDraw = nD;

    if nD == 0 || isempty(e.ref_spo2) || isempty(e.ref_tsec)
        return;
    end

    % Load PPG
    try
        rec = readPPG(e.heaPath);
        Ired = rec.pickAny(["Red Signal","RED","Red"]);
        Iir = rec.pickAny(["IR Signal","IR"]);
    catch ME
        warning("PPG read failed for %s: %s", e.encounter_id, ME.message);
        return;
    end
    fs = rec.fs;
    t = rec.t; % relative time
    Ired = fillmissing(Ired,"linear","EndValues","nearest");
    Iir = fillmissing(Iir, "linear","EndValues","nearest");

    % Detect Artifacts
    valid = detectArtifacts(Ired, Iir, fs, P.artSpikeWin, P.artSpikeK, ...
        P.artStepWin, P.artStepK, P.artStepFloor);

    % Sync
    [tc, RoRc] = slowRoR(t, Ired, Iir, valid, fs, P);
    [R.sync_offset, R.sync_r, R.sync_dt] = ...
        estimateSync(tc, RoRc, e.ref_tsec, e.ref_spo2, e.ppg_t0, P);

    % Extract RoR samples
    tdraw = e.draw_tsec - R.sync_offset;
    R.tdrawPPG = tdraw(:);
    for i = 1:nD
        c   = tdraw(i);
        sel = t >= (c - P.drawHalf) & ...
            t <= (c + P.drawHalf);
        if nnz(sel) < round(P.minDataLen*fs)
            continue;
        end

        W = pulseRoR(Ired(sel), Iir(sel), valid(sel), fs, ...
            P.hrBand, P.minDataLen, ...
            P.beatMinSepFrac, P.beatPromFrac, P.qc);
        R.RoRpp(i) = W.RoRrec;
        R.nBeats_pp(i) = W.nBeats;
        R.scatter_pp(i) = W.scatter;
        R.qcGood_pp(i) = W.good && isfinite(W.RoRrec);
    end
end

% =========================================================================
function Pts = flattenPoints(Res)
% flattenPoints reshapes the encounter results into one row per draw
% Syntax:
%   Pts = flattenPoints(Res)
% Inputs:
%   Res - struct array of the encounters, as built by processEncounter,
%         with fields:
%       .encounter_id (string) encounter identifier
%       .draw_sample  (double vector) -, draw sample numbers
%       .RoRpp        (double vector) -, per-draw ratio-of-ratios
%       .nBeats_pp    (double vector) beat, beats kept per draw
%       .scatter_pp   (double vector) frac, relative RoR scatter per draw
%       .qcGood_pp    (logical vector) draw passes the quality control
%       .sync_dt      (double) s, header start minus the synced start
%       .sync_r       (double) -, peak correlation of the sync
% Outputs:
%   Pts - table of the kept draws with one row each and variables:
%       encounter_id (string) encounter identifier
%       draw_sample  (double) -, draw sample index in 2Hz-sample
%       RoR_pp       (double) -, ratio-of-ratios for the draw
%       nBeats_pp    (double) beat, beats kept for the draw
%       scatter_pp   (double) frac, relative RoR scatter for the draw
%       sync_dt      (double) s, header start minus the synced start
%       sync_r       (double) -, peak correlation of the sync

    enc = strings(0,1);
    samp = [];
    RoRpp = [];
    nBeats = [];
    scat = [];
    syncDt = [];
    syncR = [];
    for i = 1:numel(Res)
        R = Res(i);
        keep = R.qcGood_pp;
        n = nnz(keep);
        if n==0
            continue;
        end

        enc = [enc; ...
            repmat(R.encounter_id, n, 1)]; %#ok<AGROW>
        samp = [samp; ...
            R.draw_sample(keep)]; %#ok<AGROW>
        RoRpp = [RoRpp; ...
            R.RoRpp(keep)]; %#ok<AGROW>
        nBeats = [nBeats; ...
            R.nBeats_pp(keep)]; %#ok<AGROW>
        scat = [scat; ...
            R.scatter_pp(keep)]; %#ok<AGROW>
        syncDt = [syncDt; ...
            repmat(R.sync_dt, n, 1)]; %#ok<AGROW>
        syncR = [syncR; ...
            repmat(R.sync_r,  n, 1)]; %#ok<AGROW>
    end
    Pts = table( ...
        enc, samp, RoRpp, nBeats, scat, syncDt, syncR, ...
        'VariableNames', ...
        ["encounter_id","draw_sample","RoR_pp", ...
         "nBeats_pp","scatter_pp","sync_dt","sync_r"]);
end

% -------------------------------------------------------------------------
function H = readHea(heaPath)
% readHea reads the base time and signal names from a WFDB header
% Syntax:
%   H = readHea(heaPath)
% Inputs:
%   heaPath (char vector) path to the PPG header (.hea) file
% Outputs:
%   H - struct of the header info with fields:
%       .t0    (double) s, PPG start time in 2Hz-time
%       .names (string vector) signal names, sigN if a line has none

    arguments
        heaPath (1,:) char
    end
    txt = readlines(heaPath);
    txt = txt(strlength(strip(txt)) > 0); % blank lines
    txt = txt(~startsWith(strip(txt), "#")); % comment lines

    % Header line: "<name> <nSig> <fs> <nSamp> [<base time>] [<base date>]"
    rl = split(strip(txt(1)));
    nSig = str2double(rl(2));
    fs = str2double(rl(3));
    nSamp = str2double(rl(4));

    assert(nSig >= 1 && nSamp >= 1 && fs > 0, ...
        "readHea:hea", "Bad record line in %s.", heaPath);
    assert(numel(txt) >= (1 + nSig), ...
        "readHea:short", "%s: fewer signal lines than expected.", ...
        heaPath, nSig);

    % PPG start time
    H.t0 = NaN;
    if numel(rl) >= 5
        hms = sscanf(char(rl(5)), "%d:%d:%f"); % HH MM SS.fff
        if numel(hms) == 3
            H.t0 = hms(1)*3600 + hms(2)*60 + hms(3);
        end
    end

    % Signal names
    H.names = strings(1, nSig);
    for i = 1:nSig
        tk = split(strip(txt(i+1)));
        if numel(tk) >= 9
            H.names(i) = strjoin(string(tk(9:end)), " ");
        else
            H.names(i) = sprintf("sig%d", i);
        end
    end
end

% -------------------------------------------------------------------------
function R = read2hz(path)
% read2hz reads the reference trace and draw markers from a 2 Hz file
% Syntax:
%   R = read2hz(path)
% Inputs:
%   path (string) path to the 2 Hz (.csv) reference trace file
% Outputs:
%   R - struct of the reference info with fields:
%       .tsec       (double vector) s, reference SpO2 times in 2Hz-time
%       .spo2       (double vector) percent, reference SpO2 values
%       .sampleNum  (double vector) -, draw sample numbers in 2Hz-sample
%       .sampleTsec (double vector) s, blood-draw times in 2Hz-time

    T = readtable(path, "VariableNamingRule","preserve");
    vn = string(T.Properties.VariableNames);

    % Time
    tsCol = vn(strcmpi(vn,"Timestamp"));
    tsCol = tsCol(1);
    raw = T.(tsCol);
    if isdatetime(raw)
        dt = raw;
    else
        ts = string(raw);
        dt = datetime(ts, "InputFormat","yyyy-MM-dd HH:mm:ss.SSS");
        bad = isnat(dt);
        if any(bad)
            dt(bad) = datetime(ts(bad), ...
                "InputFormat","yyyy-MM-dd HH:mm:ss");
        end
    end
    R.tsec = hour(dt)*3600 + minute(dt)*60 + second(dt);

    % Blood-draw markers
    smpCol = vn(strcmpi(vn,"Sample"));
    smpCol = smpCol(1);
    smp = T.(smpCol);
    if ~isnumeric(smp)
        smp = str2double(string(smp));
    end
    mk = find(~isnan(smp));
    [u, ia] = unique(round(smp(mk)), "first");
    R.sampleNum = u(:);
    R.sampleTsec = R.tsec(mk(ia));
    R.sampleTsec = R.sampleTsec(:);

    % Reference SpO2 trace
    spCols = vn(contains(vn,"SpO2","IgnoreCase",true));
    bestN = -1;
    bestVec = [];
    for c = spCols
        v = T.(c);
        if ~isnumeric(v)
            v = str2double(string(v));
        end

        n = nnz(isfinite(v));
        if n > bestN
            bestN = n;
            bestVec = v;
        end
    end
    if bestN <= 0 && any(strcmpi(vn,"ScalcO2"))
        col = vn(strcmpi(vn,"ScalcO2"));
        col = col(1);
        bestVec = T.(col);
        if ~isnumeric(bestVec)
            bestVec = str2double(string(bestVec));
        end
    end
    fin = isfinite(bestVec) & isfinite(R.tsec);
    R.spo2 = bestVec(fin);
    R.tsec = R.tsec(fin);
end

% -------------------------------------------------------------------------
function rec = readPPG(heaPath)
% readPPG reads the PPG waveforms and signal names for one record
% Syntax:
%   rec = readPPG(heaPath)
% Inputs:
%   heaPath (char vector) path to the PPG header (.hea) file
% Outputs:
%   rec - struct of the waveform record with fields:
%       .sig     (double matrix) arb, raw samples, one column per signal
%       .names   (string vector) signal names, one per column
%       .fs      (double) Hz, sampling rate
%       .t       (double vector) s, sample times in PPG-time
%       .pickAny (function handle) returns sig column with matching name

    arguments
        heaPath (1,:) char
    end
    H = readHea(heaPath);
    [folder, base] = fileparts(heaPath);

    oldDir = cd(folder);
    cleanup = onCleanup(@() cd(oldDir));

    [signal, Fs] = rdsamp(char(base));

    rec.sig = signal;
    rec.names = H.names;
    rec.fs = Fs(1);
    rec.t = (0:size(signal,1)-1).' / rec.fs; % relative time
    rec.pickAny = @(names) pickAnyChannel(rec, names);
end

% -------------------------------------------------------------------------
function valid = detectArtifacts( ...
    Ir, Ii, fs, baseWin, K, stepWin, stepK, stepFloor)
% detectArtifacts flags samples spoiled by a spike or a baseline step
% Syntax:
%   valid = detectArtifacts(Ir, Ii, fs, baseWin, K, stepWin, stepK, ...
%       stepFloor)
% Inputs:
%   Ir        (double vector) arb, red signal
%   Ii        (double vector) arb, IR signal
%   fs        (double) Hz, sampling rate
%   baseWin   (double) s, window for spike detection
%   K         (double) SD, spike threshold
%   stepWin   (double) s, half-window for step detection
%   stepK     (double) SD, step threshold
%   stepFloor (double) frac, min step threshold
% Outputs:
%   valid (logical vector) sample is free of artifacts in both signals

    Ir = Ir(:);
    Ii = Ii(:);

    w  = max(3, round(baseWin*fs));
    br = movmedian(Ir, w);
    bi = movmedian(Ii, w);

    % Spikes
    xr = (Ir - br) ./ br;
    xi = (Ii - bi) ./ bi;

    sr = mad(xr, 1)/norminv(0.75);
    si = mad(xi, 1)/norminv(0.75);

    spike = (abs(xr) >= K*sr) | (abs(xi) >= K*si);

    % Steps
    sw = max(2, round(stepWin*fs));
    jr = abs(movmedian(Ir,[sw 0]) - movmedian(Ir,[0 sw])) ./ br;
    ji = abs(movmedian(Ii,[sw 0]) - movmedian(Ii,[0 sw])) ./ bi;

    sjr = mad(jr,1)/norminv(0.75);
    sji = mad(ji,1)/norminv(0.75);

    step = (jr >= max(stepK*sjr, stepFloor)) | ...
        (ji >= max(stepK*sji, stepFloor));

    % Combined mask
    valid = ~(spike | step);
end

% -------------------------------------------------------------------------
function [tc, RoRc] = slowRoR(t, Ir, Ii, valid, fs, P)
% slowRoR tracks the ratio-of-ratios across the record in slow windows
% Syntax:
%   [tc, RoRc] = slowRoR(t, Ir, Ii, valid, fs, P)
% Inputs:
%   t     (double vector) s, sample times in PPG-time
%   Ir    (double vector) arb, red signal
%   Ii    (double vector) arb, IR signal
%   valid (logical vector) sample is free of artifacts in both signals
%   fs    (double) Hz, sampling rate
%   P     (struct) tuning parameters, with the fields used here:
%       .syncWin        (double) s, window length per slow-RoR sample
%       .syncStep       (double) s, spacing between slow-RoR windows
%       .minDataLen     (double) s, shortest usable artifact-free segment
%       .hrBand         (double vector) Hz, heart-rate search band
%       .beatMinSepFrac (double) periods, min trough-to-trough spacing
%       .beatPromFrac   (double) frac, min trough prominence
%       .qc             (struct) quality control, with fields:
%           .beatRejK     (double) SD, per-beat RoR outlier threshold
%           .qcMinBeats   (double) beat, min beats in window
%           .qcMaxScatter (double) frac, per-window RoR scatter threshold
%           .qcMaxArtFrac (double) frac, max samples flagged as artifact
% Outputs:
%   tc   (double vector) s, window center times in PPG-time
%   RoRc (double vector) -, median per-beat RoR per window

    w = P.syncWin;
    step = P.syncStep;

    centers = (t(1)+w/2):step:(t(end)-w/2);
    tc = centers(:);
    RoRc = nan(numel(tc),1);
    for i = 1:numel(tc)
        sel = t >= (tc(i)-w/2) & t <= (tc(i)+w/2);
        if nnz(sel) < round(P.minDataLen*fs)
            continue;
        end

        W = pulseRoR(Ir(sel), Ii(sel), valid(sel), fs, ...
            P.hrBand, P.minDataLen, ...
            P.beatMinSepFrac, P.beatPromFrac, P.qc);
        if numel(W.RoR) >= 2
            RoRc(i) = median(W.RoR);
        end
    end
end

% -------------------------------------------------------------------------
function [offset, r, dtHeader] = estimateSync( ...
    tc, RoRc, refTsec, S, ppg_t0, P)
% estimateSync aligns the slow RoR trace with the reference SpO2 trace
% Syntax:
%   [offset, r, dtHeader] = estimateSync(tc, RoRc, refTsec, S, ...
%       ppg_t0, P)
% Inputs:
%   tc      (double vector) s, window center times in PPG-time
%   RoRc    (double vector) -, slow RoR trace
%   refTsec (double vector) s, reference SpO2 times in 2Hz-time
%   S       (double vector) percent, reference SpO2 values
%   ppg_t0  (double) s, PPG start time in 2Hz-time
%   P       (struct) tuning parameters, with the fields used here:
%       .syncGrid (double) s, resample period for z-score traces
%       .rMin     (double) -, min peak r threshold
% Outputs:
%   offset   (double) s, 2Hz-time to PPG-time offset
%   r        (double) -, peak correlation
%   dtHeader (double) s, PPG start time minus the synced start

    dg = P.syncGrid;
    offset = NaN;
    r = NaN;
    dtHeader = NaN;
    okR = isfinite(tc) & isfinite(RoRc);
    okS = isfinite(refTsec) & isfinite(S);
    if nnz(okR) < 5 || nnz(okS) < 5
        return;
    end

    monStart = min(refTsec(okS));

    % RoR on syncGrid with raw PPG limits
    [tcu, Rcu] = dedupT(tc(okR), RoRc(okR));
    gR = (0:dg:max(tcu))';
    Rz = interp1(tcu, zscore0(Rcu), gR, "linear", NaN);

    % SpO2 on syncGrid with 2 Hz limits
    tMon = refTsec(okS) - monStart;
    [tMu, Smu] = dedupT(tMon, S(okS));
    gM = (0:dg:max(tMu))';
    Sz = interp1(tMu, zscore0(-Smu), gM, "linear", NaN);

    Rz0 = Rz;
    Rz0(~isfinite(Rz0)) = 0;
    Sz0 = Sz;
    Sz0(~isfinite(Sz0)) = 0;
    if numel(Rz0) < 10 || numel(Sz0) < 10
        return
    end

    % Max cross-corr finds shift
    [c, lags] = xcorr(Rz0, Sz0);
    [~, im] = max(c);
    k = lags(im);
    shift = k*dg;

    % Sync quality
    SzOnR = interp1(gM + shift, Sz, gR, "linear", NaN);
    m = isfinite(Rz) & isfinite(SzOnR);
    if nnz(m) >= 10
        r = corr(Rz(m), SzOnR(m));
    else
        r = NaN;
    end

    % Calc offset
    if isfinite(r) && r >= P.rMin
        offset = monStart - shift;
    else
        offset = NaN;
    end
    dtHeader = ppg_t0 - offset; % correction vs header
end

% -------------------------------------------------------------------------
function R = pulseRoR(Ir, Ii, valid, fs, hrBand, minDataLen, ...
        beatMinSepFrac, beatPromFrac, qcP)
% pulseRoR computes the peak-to-peak ratio-of-ratios for one window
% Syntax:
%   R = pulseRoR(Ir, Ii, valid, fs, hrBand, minDataLen, ...
%       beatMinSepFrac, beatPromFrac, qcP)
% Inputs:
%   Ir             (double vector) arb, red signal
%   Ii             (double vector) arb, IR signal
%   valid          (logical vector) sample is free of artifacts
%   fs             (double) Hz, sampling rate
%   hrBand         (double vector) Hz, heart-rate search band
%   minDataLen     (double) s, shortest usable artifact-free segment
%   beatMinSepFrac (double) periods, min trough-to-trough spacing
%   beatPromFrac   (double) frac, min trough prominence
%   qcP            (struct) quality control, with fields:
%       .beatRejK     (double) SD, per-beat RoR outlier threshold
%       .qcMinBeats   (double) beat, min beats in window
%       .qcMaxScatter (double) frac, per-window RoR scatter threshold
%       .qcMaxArtFrac (double) frac, max samples flagged as artifact
% Outputs:
%   R - struct of the window result with fields:
%       .RoR     (double vector) -, per-beat RoR
%       .RoRrec  (double) -, median of RoR RoR
%       .nBeats  (double) beat, beats kept
%       .scatter (double) frac, relative scatter of RoR values
%       .good    (logical) window passes the quality control

    R.RoR = [];
    R.RoRrec = NaN;
    R.nBeats = 0;
    R.scatter = NaN;
    R.good = false;
    artFrac = 1 - mean(valid);

    % Keep artifact-free segment
    segB = diff([0; valid(:); 0]);
    i1 = find(segB==1);
    i2 = find(segB==-1)-1;
    keep = (i2-i1+1) >= round(minDataLen*fs);
    i1 = i1(keep);
    i2 = i2(keep);
    if isempty(i1) % No usable artifact-free segment
        return;
    end

    % Estimate fHR using IR signal
    Fg = (hrBand(1):0.005:hrBand(2))';
    Acc = zeros(size(Fg));
    for k = 1:numel(i1)
        idx = i1(k):i2(k);
        xk = Ii(idx) - mean(Ii(idx)); %IR
        mk = numel(xk);
        if mk < 4
            continue;
        end

        Fk = ((0:mk-1)*(fs/mk))';
        Xk = abs(fft(xk.*hann(mk)));
        sel = Fk < fs/2;
        Acc = Acc + interp1(Fk(sel), Xk(sel), Fg, "linear", 0) * (mk/fs);
    end
    if ~any(Acc>0) % No usable FFT spectrum
        return;
    end

    [pkv,pkl] = findpeaks(Acc);
    if isempty(pkv)
        [~,im] = max(Acc);
    else
        [~,o] = max(pkv);
        im = pkl(o);
    end
    fHR = Fg(im);

    % Peak-to-peak RoR estimator
    RoRpp = ppBeats(Ir, Ii, i1, i2, fHR, fs, beatMinSepFrac, beatPromFrac);
    [R.RoRrec, R.RoR, R.scatter] = reduceRoR(RoRpp, qcP.beatRejK);

    R.nBeats = numel(R.RoR);
    R.good = R.nBeats >= qcP.qcMinBeats && ...
        R.scatter <= qcP.qcMaxScatter && ...
        artFrac <= qcP.qcMaxArtFrac;
    if ~R.good % No trustworthy RoR value
        R.RoRrec = NaN;
    end
end

% .........................................................................
function v = pickAnyChannel(rec, names)
% pickAnyChannel returns the first channel matching one of the names
% Syntax:
%   v = pickAnyChannel(rec, names)
% Inputs:
%   rec   (struct) record, with the fields used here:
%       .sig   (double matrix) arb, one column per signal
%       .names (string vector) signal names, one per column
%   names (string vector) candidate names, first match picked
% Outputs:
%   v (double vector) arb, first matching channel

    names = string(names);
    for i = 1:numel(names)
        idx = find(strcmpi(rec.names, names(i)), 1);
        if ~isempty(idx)
            v = rec.sig(:, idx);
            return;
        end
    end
    error("readPPG:pickAny", ...
        "None of {%s} found. Available: %s", ...
        strjoin(names, ", "), strjoin(rec.names, ", "));
end

% .........................................................................
function [tu, vu] = dedupT(t, v)
% dedupT sorts by time and averages the values at duplicate times
% Syntax:
%   [tu, vu] = dedupT(t, v)
% Inputs:
%   t (double vector) s, sample times, in any order
%   v (double vector) values at those times
% Outputs:
%   tu (double vector) s, unique sample times, ascending
%   vu (double vector) mean value at each unique time

    [ts, o] = sort(t(:));
    vs = v(:);
    vs = vs(o);

    [tu, ~, ic] = unique(ts);
    vu = accumarray(ic, vs, [], @mean);
end

% .........................................................................
function z = zscore0(x)
% zscore0 z-scores a trace and tolerates a zero or undefined spread
% Syntax:
%   z = zscore0(x)
% Inputs:
%   x (double vector) values to normalize
% Outputs:
%   z (double vector) -, x centered on its mean, in SD units

    s = std(x);
    if s==0 || ~isfinite(s)
        s = 1;
    end
    z = (x - mean(x)) / s;
end

% .........................................................................
function RoR = ppBeats(Ir, Ii, i1, i2, fHR, fs, ...
    beatMinSepFrac, beatPromFrac)
% ppBeats measures the peak-to-peak ratio-of-ratios beat by beat
% Syntax:
%   RoR = ppBeats(Ir, Ii, i1, i2, fHR, fs, beatMinSepFrac, ...
%       beatPromFrac)
% Inputs:
%   Ir             (double vector) arb, red signal
%   Ii             (double vector) arb, IR signal
%   i1             (double vector) -, first index of each segment
%   i2             (double vector) -, last index of each segment
%   fHR            (double) Hz, heart rate
%   fs             (double) Hz, sampling rate
%   beatMinSepFrac (double) periods, min trough-to-trough spacing
%   beatPromFrac   (double) frac, min trough prominence
% Outputs:
%   RoR (double vector) -, one ratio-of-ratios per accepted beat

    % Detrend (used only for beat segmentation)
    n = numel(Ir);
    W = max(3, round(3 / fHR * fs));
    I0red = nan(n,1);
    I0ir  = nan(n,1);
    for k = 1:numel(i1)
        idx = i1(k):i2(k);
        I0red(idx) = movmedian(Ir(idx), W);
        I0ir(idx)  = movmedian(Ii(idx), W);
    end
    dIred = Ir - I0red;
    dIir = Ii - I0ir;
    dIavg = (dIred + dIir)/2;

    RoR=[];
    for k = 1:numel(i1)
        idx = i1(k):i2(k);

        % Find troughs
        da = dIavg(idx(:));
        robPP = quantile(da,0.95) - quantile(da,0.05);
        [~,tr0] = findpeaks(-da, ...
            "MinPeakDistance", max(1,round(beatMinSepFrac/fHR*fs)), ...
            "MinPeakProminence", beatPromFrac*robPP);
        tr  = idx(1)-1 + tr0;

        % Find ratio-of-ratios
        for b = 1:numel(tr)-1
            bI = tr(b):tr(b+1);
            rSeg = Ir(bI);
            iSeg = Ii(bI);
            mxR = max(rSeg);
            mnR = min(rSeg);
            mxI = max(iSeg);
            mnI = min(iSeg);

            ppr = mxR-mnR;
            ppi = mxI-mnI;
            DCr = (mxR+mnR)/2;
            DCi = (mxI+mnI)/2;
            if ppr<=0 || ppi<=0 || DCr<=0 || DCi<=0
                continue;
            end

            RoR(end+1,1) = (ppr/DCr)/(ppi/DCi); %#ok<AGROW>
        end
    end
end

% .........................................................................
function [med, kept, scat, ok] = reduceRoR(x, K)
% reduceRoR rejects per-beat outliers and reduces to one RoR value
% Syntax:
%   [med, kept, scat, ok] = reduceRoR(x, K)
% Inputs:
%   x (double vector) -, per-beat ratio-of-ratios
%   K (double) SD, per-beat RoR outlier threshold
% Outputs:
%   med  (double) -, median of the kept values, NaN if x is empty
%   kept (double vector) -, values that survive the rejection
%   scat (double) frac, robust spread of kept over the median
%   ok   (logical vector) value is kept

    med = NaN;
    scat = NaN;
    x = x(:);
    ok = false(size(x));
    kept = [];
    if isempty(x)
        return
    end

    % Outlier check
    s = mad(x,1)/norminv(0.75);
    if s==0
        ok = true(size(x));
    else
        ok = ~(abs(x-median(x)) > K*s);
    end

    kept = x(ok);
    if ~isempty(kept)
        med = median(kept);
        scat = (mad(kept,1)/norminv(0.75))/abs(med);
    end
end
