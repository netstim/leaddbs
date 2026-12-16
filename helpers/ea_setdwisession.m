function options = ea_setdwisession(options, sesKey)
% Populate options.prefs.* relative paths for a specific DWI session key
% registered under options.subj.preproc.dwi.(sesKey).

if ~isfield(options, 'subj') || ~isfield(options.subj, 'preproc') || ...
        ~isfield(options.subj.preproc, 'dwi') || ~isfield(options.subj.preproc.dwi, sesKey)
    return;
end

subjDirPrefix = [options.subj.subjDir, filesep];
p = options.subj.preproc.dwi.(sesKey);

options.prefs.dti          = erase(p.dwi, subjDirPrefix);
options.prefs.bval         = erase(p.bval, subjDirPrefix);
options.prefs.bvec         = erase(p.bvec, subjDirPrefix);
options.prefs.b0           = erase(p.b0, subjDirPrefix);
options.prefs.fa           = erase(p.fa, subjDirPrefix);
options.prefs.trackingmask = erase(p.mask, subjDirPrefix);

if isfield(options.subj, 'coreg') && isfield(options.subj.coreg, 'dwi') && ...
        isfield(options.subj.coreg.dwi, sesKey)
    options.prefs.fa2anat = erase(options.subj.coreg.dwi.(sesKey).fa, subjDirPrefix);
end

if isfield(options.subj, 'connectomics') && isfield(options.subj.connectomics, 'dwi') && ...
        isfield(options.subj.connectomics.dwi, sesKey)
    c = options.subj.connectomics.dwi.(sesKey);
    options.prefs.FTR_unnormalized = erase(c.ftrDWI, subjDirPrefix);
    options.prefs.FTR_anat         = erase(c.ftrAnat, subjDirPrefix);
    options.prefs.FTR_normalized   = erase(c.ftrNorm, subjDirPrefix);
end
