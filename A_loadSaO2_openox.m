%% Giles Blaney, PhD; Spring 2026
clear; home;

% IMPORTANT: Replace with your path to the openox-repo 
% (e.g., ~/physionet.org/files/openox-repo/1.1.1)
dataRoot = "";

%% Load blood gas data
bgOpts = detectImportOptions(fullfile(dataRoot,"bloodgas.csv"), ...
    "VariableNamingRule","preserve");
bgOpts.SelectedVariableNames = ...
    ["patient_id","encounter_id","sample","so2"];
bg = readtable(fullfile(dataRoot,"bloodgas.csv"), bgOpts);
bg.encounter_id = string(bg.encounter_id);
bg.patient_id = string(bg.patient_id);

% Use encounter table as ground truth patient-encounter key
en = readtable(fullfile(dataRoot,"encounter.csv"), ...
    "VariableNamingRule","preserve");
bg = bg( ...
    ~isnan(bg.so2) & ...
    ~isnan(bg.sample) & ...
    (strlength(bg.encounter_id) > 0) & ...
    (bg.so2 <= 100) & ... Exclude SaO2 from ABG above 100%
    ismember(bg.encounter_id + "|" + bg.patient_id, ...
    string(en.encounter_id) + "|" + string(en.patient_id)), ...
    :);

% Group blood-gas data taking SaO2 median over samples
bgG = groupsummary(bg, ["patient_id","encounter_id","sample"], ...
    "median", "so2");
bgG = renamevars(bgG, "median_so2", "so2");

%% Save SaO2 table
SaO2 = table(bgG.encounter_id, bgG.patient_id, bgG.sample, bgG.so2, ...
    'VariableNames', ["encounter_id","patient_id","draw_sample","SaO2"]);

save("SaO2.mat", "SaO2", "-v7.3");
fprintf("Saved SaO2.mat\n");