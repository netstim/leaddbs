function [redo, options]=ea_prepare_dti(options)
% general DTI preprocessing goes here

redo = 0;  % Initialize return value
directory=[options.root,options.patientname,filesep];

% BIDS: If DWI files don't exist, copy from rawdata with BIDS-compliant names
if ~exist([directory, options.prefs.dti], 'file')
    options = ea_prepare_dti_bids(options);
end

if ~exist([options.root,options.patientname,filesep,options.prefs.b0],'file')
    disp('Building DTI files...');
    try %unring
        dti=ea_load_untouch_nii([options.root,options.patientname,filesep,options.prefs.dti]);
        dti.img=ea_unring(dti.img);
        ea_save_untouch_nii(dti,[options.root,options.patientname,filesep,options.prefs.dti]);
    end

    % export B0
    ea_exportb0(options);

    % export FA
    if ~exist([options.root,options.patientname,filesep,options.prefs.fa],'file')
        ea_isolate_fa(options);
    end
else
    disp('B0 found, no need to rebuild.');
end

% BIDS: If anchorNative exists and B0->anchor transform is missing for this
% session (e.g. DWI added after initial anatomical coregistration),
% incrementally coregister this session's B0.
if contains(directory, ['derivatives', filesep, 'leaddbs']) && ...
        isfile(fullfile(directory, options.prefs.b0))
    b0Mod = ea_getmodality(options.prefs.b0);
    anatFile = fullfile(directory, options.prefs.prenii_unnormalized);
    if isfile(anatFile) && isfield(options, 'subj') && isfield(options.subj, 'coreg') && ...
            isfield(options.subj.coreg, 'transform') && ...
            isfield(options.subj.coreg.transform, b0Mod)
        xfmDir = fullfile(directory, 'coregistration', 'transformations');
        invBase = options.subj.coreg.transform.(b0Mod).inverseBaseName;
        hasB0Xfm = ~isempty(dir([invBase, '*.mat']));
        if ~hasB0Xfm && isfolder(xfmDir) && strcmpi(b0Mod, 'preop_b0')
            legacyInv = regexprep(invBase, '_ses-[^_]+(?=_from-)', '');
            hasB0Xfm = ~isempty(dir([legacyInv, '*.mat']));
        end
        if ~hasB0Xfm
            fprintf('B0->anchor coregistration not found (%s). Running incremental B0 coregistration...\n', b0Mod);
            b0Opts = options;
            b0Opts.overwriteapproved = 0; % keep approved anatomical registrations untouched
            % Restrict to the current DWI session only
            sesTok = regexp(options.prefs.b0, '(?<=_ses-)[^_]+', 'match', 'once');
            if isempty(sesTok)
                sesKey = 'default';
            else
                sesKey = matlab.lang.makeValidName(sesTok);
            end
            if isfield(b0Opts.subj.preproc, 'dwi') && isfield(b0Opts.subj.preproc.dwi, sesKey)
                otherSes = setdiff(fieldnames(b0Opts.subj.preproc.dwi), {sesKey});
                for k = 1:numel(otherSes)
                    b0Opts.subj.preproc.dwi = rmfield(b0Opts.subj.preproc.dwi, otherSes{k});
                    if isfield(b0Opts.subj.coreg, 'dwi') && isfield(b0Opts.subj.coreg.dwi, otherSes{k})
                        b0Opts.subj.coreg.dwi = rmfield(b0Opts.subj.coreg.dwi, otherSes{k});
                    end
                end
            end
            ea_coregpreopmr(b0Opts);
            options = ea_ensure_fa_and_fa2anat(b0Opts);
        end
    end
end

% restore dti
if exist([options.root,options.patientname,filesep,ea_stripext(options.prefs.dti)],'file')
    movefile([options.root,options.patientname,filesep,ea_stripext(options.prefs.dti)],...
        [options.root,options.patientname,filesep,options.prefs.dti]);
    redo=1; % apparently prior run crashed - redo to be safe.
end
% restore b0
if exist([options.root,options.patientname,filesep,ea_stripext(options.prefs.b0)],'file')
    movefile([options.root,options.patientname,filesep,ea_stripext(options.prefs.b0)],...
        [options.root,options.patientname,filesep,options.prefs.b0]);
    redo=1; % apparently prior run crashed - redo to be safe.
end
