function [fMRI_CM,gmtc] = ea_createCM_fmri(options)

directory = [options.root, options.patientname, filesep];
expfolder = [directory, 'connectomics', filesep, options.lc.general.parcellation, filesep];
overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;

isBIDS = isfield(options, 'subj') && isfield(options.subj, 'activeFuncKey') && ...
    isfield(options.subj, 'preproc') && isfield(options.subj.preproc, 'func') && ...
    isfield(options.subj.preproc.func, options.subj.activeFuncKey);

if isBIDS
    fp = options.subj.preproc.func.(options.subj.activeFuncKey);
    needsPreproc = overwrite || ~isfile(fp.smoothed) || ~isfile(fp.boldref) || ...
        ~isfile(fp.rp) || ~isfile(fp.gmMask) || ~isfile(fp.wmMask) || ~isfile(fp.csfMask);
else
    rest_sr = ea_prependFilename(options.prefs.rest, 'sr');
    rest_r  = ea_prependFilename(options.prefs.rest, 'r');
    needsPreproc = overwrite || (~isfile(fullfile(directory, rest_sr)) && ~isfile(fullfile(directory, rest_r)));
end

if needsPreproc
    disp('No (approved) preprocessed fMRI-images found, processing...');
    options = ea_preprocess_fmri(options);
    disp('Done preprocessing fMRI data.');
else
    disp('Preprocessed fMRI files found, skipping preprocessing.');
end

% Check if timecourses exist
tcFile = fullfile(expfolder, options.prefs.gmtc);
if overwrite || ~isfile(tcFile)
    disp('No timecourses found, processing...');
    gmtc = ea_extract_timecourses(options);
else
    disp('Loading existing timecourses...');
    load(tcFile, 'gmtc');
end

fMRI_CM = corrcoef(gmtc);
