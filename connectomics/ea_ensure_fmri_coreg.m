function options = ea_ensure_fmri_coreg(options)
% Ensure the active fMRI run has a boldref image and a BOLD <-> anchorNative
% coregistration transform saved in BIDS layout (mirroring ea_coregpreopmr).

if ~isfield(options, 'subj') || ~isfield(options.subj, 'preproc') || ...
        ~isfield(options.subj.preproc, 'func') || ~isstruct(options.subj.preproc.func)
    return;
end

funcKey = '';
if isfield(options.subj, 'activeFuncKey') && isfield(options.subj.preproc.func, options.subj.activeFuncKey)
    funcKey = options.subj.activeFuncKey;
else
    keys = fieldnames(options.subj.preproc.func);
    if ~isempty(keys)
        funcKey = keys{1};
        options = ea_setfmrisession(options, funcKey);
    end
end
if isempty(funcKey)
    return;
end

p = options.subj.preproc.func.(funcKey);
overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;

% Ensure realigned BOLD and boldref exist
if ~isfile(p.boldref) || ~isfile(p.realigned) || ~isfile(p.rp)
    ea_realign_fmri(options);
end
if ~isfile(p.boldref)
    return;
end

boldrefCoreg = options.subj.coreg.func.(funcKey).boldref;
modBoldref = ea_getmodality(p.boldref);
hasInvXfm = false;
if isfield(options.subj.coreg, 'transform') && isfield(options.subj.coreg.transform, modBoldref)
    invBase = options.subj.coreg.transform.(modBoldref).inverseBaseName;
    d = dir([invBase, '*.mat']);
    d = d(~endsWith({d.name}, '44.mat'));
    hasInvXfm = ~isempty(d);
end

if ~overwrite && isfile(boldrefCoreg) && hasInvXfm
    return;
end

% Isolate only anchor + current fMRI run and delegate to ea_coregpreopmr
funcOpts = options;
if isfield(funcOpts.subj.preproc, 'anat') && isfield(funcOpts.subj.preproc.anat, 'preop')
    anatFields = setdiff(fieldnames(funcOpts.subj.preproc.anat.preop), {funcOpts.subj.AnchorModality});
    for f = 1:numel(anatFields)
        funcOpts.subj.preproc.anat.preop = rmfield(funcOpts.subj.preproc.anat.preop, anatFields{f});
        if isfield(funcOpts.subj.coreg.anat.preop, anatFields{f})
            funcOpts.subj.coreg.anat.preop = rmfield(funcOpts.subj.coreg.anat.preop, anatFields{f});
        end
    end
end
funcOpts.subj.preproc.dwi = struct();
funcOpts.subj.coreg.dwi   = struct();

otherFunc = setdiff(fieldnames(funcOpts.subj.preproc.func), {funcKey});
for f = 1:numel(otherFunc)
    funcOpts.subj.preproc.func = rmfield(funcOpts.subj.preproc.func, otherFunc{f});
    if isfield(funcOpts.subj.coreg.func, otherFunc{f})
        funcOpts.subj.coreg.func = rmfield(funcOpts.subj.coreg.func, otherFunc{f});
    end
end

% If coregistration is missing even though previously approved, force run
if ~isfile(boldrefCoreg) || ~hasInvXfm
    funcOpts.overwriteapproved = 1;
end

done = ea_coregpreopmr(funcOpts);
if done && isfile(boldrefCoreg)
    anchorImage = options.subj.coreg.anat.preop.(options.subj.AnchorModality);
    figPath = options.subj.coreg.checkreg.func.(funcKey).boldref;
    ea_mkdir(fileparts(figPath));
    ea_gencheckregpair(boldrefCoreg, anchorImage, figPath);
end
