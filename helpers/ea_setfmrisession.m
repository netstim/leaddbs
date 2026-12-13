function options = ea_setfmrisession(options, funcKey)
% Populate options.prefs.* relative paths for a specific fMRI run key
% registered under options.subj.preproc.func.(funcKey).

if ~isfield(options, 'subj') || ~isfield(options.subj, 'preproc') || ...
        ~isfield(options.subj.preproc, 'func') || ~isfield(options.subj.preproc.func, funcKey)
    return;
end

subjDirPrefix = [options.subj.subjDir, filesep];
p = options.subj.preproc.func.(funcKey);

options.subj.activeFuncKey   = funcKey;
options.prefs.rest           = erase(p.bold, subjDirPrefix);
options.prefs.rest_realigned = erase(p.realigned, subjDirPrefix);
options.prefs.rest_boldref   = erase(p.boldref, subjDirPrefix);
options.prefs.rest_rp        = erase(p.rp, subjDirPrefix);
options.prefs.pprest         = erase(p.smoothed, subjDirPrefix);
options.prefs.rest_json      = erase(p.json, subjDirPrefix);
options.prefs.gmtc           = [p.prefix, 'desc-fmri_tc.mat'];
