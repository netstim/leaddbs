function [cfile, connLabel] = ea_resolve_patient_ftr(subjDir, connName, useNativeSeed, fallbackPrefs)
% Resolve patient-specific fiber tract (.mat) path and BIDS conn label.
% Supports multi-session BIDS layout (connectomics/dMRI/) as well as legacy
% locations (connectomes/dMRI/wFTR.mat and subject root).

cfile = '';
reqSes = '';

if startsWith(connName, 'Patient''s fiber tracts - ')
    sesPart = strtrim(erase(connName, 'Patient''s fiber tracts - '));
    reqSes = regexprep(sesPart, '^ses-', '');
end

patOpts = ea_getptopts(subjDir);
if useNativeSeed
    ftrField = 'ftrAnat';
else
    ftrField = 'ftrNorm';
end

if isfield(patOpts, 'subj') && isfield(patOpts.subj, 'connectomics') && ...
        isfield(patOpts.subj.connectomics, 'dwi') && isstruct(patOpts.subj.connectomics.dwi)
    dwiStruct = patOpts.subj.connectomics.dwi;
    dwiKeys = fieldnames(dwiStruct);
    if ~isempty(reqSes)
        for k = 1:numel(dwiKeys)
            if strcmp(dwiKeys{k}, reqSes) || strcmpi(dwiKeys{k}, reqSes)
                cand = dwiStruct.(dwiKeys{k}).(ftrField);
                if isfile(cand)
                    cfile = cand;
                    break;
                end
            end
        end
    else
        for k = 1:numel(dwiKeys)
            cand = dwiStruct.(dwiKeys{k}).(ftrField);
            if isfile(cand)
                cfile = cand;
                break;
            end
        end
    end
end

% Fallback for direct relative paths or legacy folder layouts
if isempty(cfile)
    if ~startsWith(connName, 'Patient''s fiber tracts') && isfile(fullfile(subjDir, connName))
        cfile = fullfile(subjDir, connName);
    elseif useNativeSeed
        if isfield(patOpts.prefs, 'FTR_anat') && isfile(fullfile(subjDir, patOpts.prefs.FTR_anat))
            cfile = fullfile(subjDir, patOpts.prefs.FTR_anat);
        elseif nargin >= 4 && isfield(fallbackPrefs, 'FTR_unnormalized')
            cand = fullfile(subjDir, strrep(fallbackPrefs.FTR_unnormalized, '.mat', '_anat.mat'));
            if isfile(cand)
                cfile = cand;
            end
        end
    else
        legacyCandidates = { ...
            fullfile(subjDir, 'connectomes', 'dMRI', 'wFTR.mat')};
        if nargin >= 4 && isfield(fallbackPrefs, 'FTR_normalized')
            legacyCandidates = [ ...
                {fullfile(subjDir, fallbackPrefs.FTR_normalized), ...
                 fullfile(subjDir, 'connectomes', 'dMRI', fallbackPrefs.FTR_normalized)}, ...
                legacyCandidates];
        end
        for k = 1:numel(legacyCandidates)
            if isfile(legacyCandidates{k})
                cfile = legacyCandidates{k};
                break;
            end
        end
    end
end

if ~isempty(reqSes)
    connLabel = ['patientFTR', regexprep(reqSes, '[\W_]', '')];
else
    connLabel = 'patientFTR';
end
