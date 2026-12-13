function options = ea_getptopts(directory,options)
% Generate minimal options struct from a patient directory.

if isempty(directory)
    directory = pwd;
end

directory = GetFullPath(directory);

% BIDS FIX: Remove trailing filesep for consistent path handling
if endsWith(directory, filesep)
    directory = directory(1:end-1);
end

options.earoot = ea_getearoot;
if ~isfield(options, 'native')
    options.native = 0;
end

if contains(directory, ['derivatives', filesep, 'leaddbs'])
    % Construct BIDS class, get subjId
    BIDSRoot = regexp(directory, ['^.*(?=\', filesep, 'derivatives)'], 'match', 'once');
    bids = BIDSFetcher(BIDSRoot);
    subjId = regexp(directory, ['(?<=leaddbs\', filesep, 'sub-)[^\', filesep, ']+'], 'match', 'once');

    % Set prefs (will be overridden with BIDS paths later)
    options.prefs = ea_prefs(['sub-', subjId]);

    % Set modality field
    uiPrefsFile = bids.getPrefs(subjId, 'uiprefs', 'mat');
    if isfile(uiPrefsFile)
        uiprefs = load(uiPrefsFile);
        options.modality = uiprefs.modality;
        options.sides = uiprefs.sides;
    else
        options.modality = bids.settings.preferMRCT;
        options.sides = [1,2];
    end

    % Set subj BIDS struct
    try
        options.subj = bids.getSubj(subjId, options.modality);

        % --- Register submarine folder (if it exists) ---
        submarineBase = fullfile(options.subj.subjDir, 'submarine');

        if exist(submarineBase, 'dir')

            % Ensure submarine struct exists
            if ~isfield(options.subj, 'submarine') || isempty(options.subj.submarine)
                options.subj.submarine = struct();
            end

            % Store base submarine directory
            options.subj.submarineDir = submarineBase;

            % Ensure atlases container exists
            if ~isfield(options.subj.submarine, 'atlases') || isempty(options.subj.submarine.atlases)
                options.subj.submarine.atlases = struct();
            end

            % List atlas subfolders
            d = dir(submarineBase);
            d = d([d.isdir] & ~ismember({d.name}, {'.','..'}));

            for k = 1:numel(d)
                atlas_name  = d(k).name;
                atlasField = matlab.lang.makeValidName(atlas_name);

                % Register atlas directory
                options.subj.submarine.atlases.(atlasField).dir = ...
                    fullfile(submarineBase, atlas_name);
            end
        end


        % Set primary template
        subjAnchor = regexprep(options.subj.AnchorModality, '[^\W_]+_', '');
        if ismember(subjAnchor, fieldnames(bids.spacedef.norm_mapping))
            options.primarytemplate = bids.spacedef.norm_mapping.(subjAnchor);
        else
            options.primarytemplate = bids.spacedef.misfit_template;
        end

        % Set elmodel and elspec
        recon = bids.getRecon(subjId);
    catch
        options.subj.subjId = subjId;
        options.subj.subjDir = directory;

        reconFile = ea_regexpdir(fullfile(directory, 'reconstruction'), '_desc-reconstruction\.mat$', 0);
        if ~isempty(reconFile)
            recon.recon = reconFile{1};
            options.subj.recon = recon;
        else
            recon.recon = '';
        end

        options.subj.stimDir = fullfile(directory, 'stimulations');

        statsFile = ea_regexpdir(directory, '_desc-stats\.mat$', 0);
        if ~isempty(statsFile)
            options.subj.stats = statsFile{1};
        end
    end

    % Set elmodel and elspec
    if isfile(recon.recon)
        load(recon.recon);
        try
            options.elmodel = ea_get_first_notempty_elmodel(reco.props);
        catch
            options.elmodel = 'Medtronic 3389';
        end
        options = ea_resolve_elspec(options);
    end

    options.bids=bids; % store bidsfetcher obj within options.

    % Provide classic fields for Lead-Connectome compatibility
    try
        options.root = [fileparts(options.subj.subjDir), filesep];
        [~, options.patientname] = fileparts(options.subj.subjDir);
    catch
    end

    % Point to preprocessed BIDS files if they exist
    try
        preprocFuncDir = fullfile(options.subj.subjDir, 'preprocessing', 'func');
        preprocDwiDir = fullfile(options.subj.subjDir, 'preprocessing', 'dwi');
        preprocAnatDir = fullfile(options.subj.subjDir, 'preprocessing', 'anat');

        % --- Register preprocessing dirs in options.subj.preproc ---
        if ~isfield(options.subj,'preproc') || isempty(options.subj.preproc)
            options.subj.preproc = struct();
        end

        % keep any existing anat field (often set by bids.getSubj)
        if ~isfield(options.subj.preproc,'anat')
            options.subj.preproc.anat = struct();
        end
        options.subj.preproc.anat.dir = preprocAnatDir;

        % add missing ones
        options.subj.preproc.dwi  = struct();
        options.subj.preproc.func = struct();

        rawDataDir = fullfile(BIDSRoot, 'rawdata', ['sub-', options.subj.subjId]);

        % rs-fMRI: Read-only multi-run discovery (preprocessing/func + rawdata)
        boldBaseNames = discover_func_basenames(preprocFuncDir, rawDataDir);
        if ~isempty(boldBaseNames)
            coregFuncDir      = fullfile(options.subj.subjDir, 'coregistration', 'func');
            coregTransformDir = fullfile(options.subj.subjDir, 'coregistration', 'transformations');
            coregCheckregDir  = fullfile(options.subj.subjDir, 'coregistration', 'checkreg');

            if ~isfield(options.subj, 'coreg') || isempty(options.subj.coreg)
                options.subj.coreg = struct();
            end
            if ~isfield(options.subj.coreg, 'func')
                options.subj.coreg.func = struct();
            end
            if ~isfield(options.subj.coreg, 'transform')
                options.subj.coreg.transform = struct();
            end
            if ~isfield(options.subj.coreg, 'checkreg')
                options.subj.coreg.checkreg = struct();
            end
            if ~isfield(options.subj.coreg.checkreg, 'func')
                options.subj.coreg.checkreg.func = struct();
            end

            % Detect collisions when acq/dir are omitted
            nBold = numel(boldBaseNames);
            baseKeys = cell(1, nBold);
            for fi = 1:nBold
                [~, baseKeys{fi}] = ea_getfmriprefix(options.subj.subjId, boldBaseNames{fi}, false);
            end

            firstFuncKey = '';
            for fi = 1:nBold
                boldBaseName = boldBaseNames{fi};
                needsAcqDir = sum(strcmp(baseKeys, baseKeys{fi})) > 1;
                [funcPrefix, funcKey] = ea_getfmriprefix(options.subj.subjId, boldBaseName, needsAcqDir);
                if isfield(options.subj.preproc.func, funcKey)
                    % Fallback disambiguation if even acq/dir match
                    funcKey = matlab.lang.makeValidName(sprintf('%s_%d', funcKey, fi));
                end
                if isempty(firstFuncKey)
                    firstFuncKey = funcKey;
                end

                sesTok = regexp(boldBaseName, '(?<=_ses-)[^_]+', 'match', 'once');
                boldPath       = fullfile(preprocFuncDir, [boldBaseName, '.nii']);
                jsonPath       = fullfile(preprocFuncDir, [boldBaseName, '.json']);
                realignedPath  = fullfile(preprocFuncDir, [funcPrefix, 'desc-realigned_bold.nii']);
                boldrefPath    = fullfile(preprocFuncDir, [funcPrefix, 'boldref.nii']);
                rpPath         = fullfile(preprocFuncDir, [funcPrefix, 'desc-confounds_motion.txt']);
                smoothedPath   = fullfile(preprocFuncDir, [funcPrefix, 'desc-preproc_bold.nii']);
                gmMaskPath     = fullfile(preprocFuncDir, [funcPrefix, 'space-BOLD_label-GM_mask.nii']);
                wmMaskPath     = fullfile(preprocFuncDir, [funcPrefix, 'space-BOLD_label-WM_mask.nii']);
                csfMaskPath    = fullfile(preprocFuncDir, [funcPrefix, 'space-BOLD_label-CSF_mask.nii']);

                boldrefCoregPath = fullfile(coregFuncDir, [funcPrefix, 'space-anchorNative_boldref.nii']);
                [~, boldrefCoregName] = fileparts(boldrefCoregPath);
                modBoldref = ea_getmodality(boldrefPath);

                options.subj.preproc.func.(funcKey) = struct( ...
                    'key',       funcKey, ...
                    'ses',       sesTok, ...
                    'prefix',    funcPrefix, ...
                    'bold',      boldPath, ...
                    'json',      jsonPath, ...
                    'realigned', realignedPath, ...
                    'boldref',   boldrefPath, ...
                    'rp',        rpPath, ...
                    'smoothed',  smoothedPath, ...
                    'gmMask',    gmMaskPath, ...
                    'wmMask',    wmMaskPath, ...
                    'csfMask',   csfMaskPath);

                options.subj.coreg.func.(funcKey) = struct( ...
                    'boldref', boldrefCoregPath);

                options.subj.coreg.transform.(modBoldref) = struct( ...
                    'forwardBaseName', fullfile(coregTransformDir, [funcPrefix, 'from-BOLD_to-anchorNative_desc-']), ...
                    'inverseBaseName', fullfile(coregTransformDir, [funcPrefix, 'from-anchorNative_to-BOLD_desc-']));

                options.subj.coreg.checkreg.func.(funcKey) = struct( ...
                    'boldref', fullfile(coregCheckregDir, [boldrefCoregName, '.png']));
            end

            if ~isempty(firstFuncKey)
                options = ea_setfmrisession(options, firstFuncKey);
            end
        end

        % DWI: Read-only multi-session discovery (preprocessing/dwi + rawdata)
        derivDwiDir = fullfile(options.subj.subjDir, 'preprocessing', 'dwi');
        dwiBaseNames = discover_dwi_basenames(derivDwiDir, rawDataDir);

        if ~isempty(dwiBaseNames)
            try
                templateSpace = ea_getspace;
            catch
                templateSpace = 'MNI152NLin2009bAsym';
            end

            coregAnatDir      = fullfile(options.subj.subjDir, 'coregistration', 'anat');
            coregTransformDir = fullfile(options.subj.subjDir, 'coregistration', 'transformations');
            coregCheckregDir  = fullfile(options.subj.subjDir, 'coregistration', 'checkreg');
            connDmriDir       = fullfile(options.subj.subjDir, 'connectomics', 'dMRI');

            if ~isfield(options.subj, 'coreg') || isempty(options.subj.coreg)
                options.subj.coreg = struct();
            end
            if ~isfield(options.subj.coreg, 'dwi')
                options.subj.coreg.dwi = struct();
            end
            if ~isfield(options.subj.coreg, 'transform')
                options.subj.coreg.transform = struct();
            end
            if ~isfield(options.subj.coreg, 'checkreg')
                options.subj.coreg.checkreg = struct();
            end
            if ~isfield(options.subj.coreg.checkreg, 'dwi')
                options.subj.coreg.checkreg.dwi = struct();
            end
            if ~isfield(options.subj, 'connectomics') || isempty(options.subj.connectomics)
                options.subj.connectomics = struct();
            end
            options.subj.connectomics.dwi = struct();

            firstSesKey = '';
            for di = 1:numel(dwiBaseNames)
                dwiBaseName = dwiBaseNames{di};
                sesTok = regexp(dwiBaseName, '(?<=_ses-)[^_]+', 'match', 'once');
                if isempty(sesTok)
                    sesKey = 'default';
                else
                    sesKey = matlab.lang.makeValidName(sesTok);
                end
                % Keep first run if multiple runs share the same session key
                if isfield(options.subj.preproc.dwi, sesKey)
                    continue;
                end
                if isempty(firstSesKey)
                    firstSesKey = sesKey;
                end

                sesPrefix = ea_getdwiprefix(subjId, dwiBaseName);
                b0Path    = fullfile(derivDwiDir, [sesPrefix, 'b0.nii']);
                faPath    = fullfile(derivDwiDir, [sesPrefix, 'fa.nii']);
                maskPath  = fullfile(derivDwiDir, [sesPrefix, 'space-DWI_label-Brain_mask.nii']);

                modB0 = ea_getmodality(b0Path);
                modFA = ea_getmodality(faPath);

                coregDwiDir = fullfile(options.subj.subjDir, 'coregistration', 'dwi');
                b0CoregPath = fullfile(coregDwiDir, [sesPrefix, 'space-anchorNative_b0.nii']);
                faCoregPath = fullfile(coregDwiDir, [sesPrefix, 'space-anchorNative_fa.nii']);
                fwdBase     = fullfile(coregTransformDir, [sesPrefix, 'from-DWI_to-anchorNative_desc-']);
                invBase     = fullfile(coregTransformDir, [sesPrefix, 'from-anchorNative_to-DWI_desc-']);
                [~, b0CoregName] = fileparts(b0CoregPath);
                [~, faCoregName] = fileparts(faCoregPath);

                options.subj.preproc.dwi.(sesKey) = struct( ...
                    'ses',    sesTok, ...
                    'prefix', sesPrefix, ...
                    'modB0',  modB0, ...
                    'modFA',  modFA, ...
                    'dwi',    fullfile(derivDwiDir, [dwiBaseName, '.nii']), ...
                    'bval',   fullfile(derivDwiDir, [dwiBaseName, '.bval']), ...
                    'bvec',   fullfile(derivDwiDir, [dwiBaseName, '.bvec']), ...
                    'b0',     b0Path, ...
                    'fa',     faPath, ...
                    'mask',   maskPath);

                options.subj.coreg.dwi.(sesKey) = struct( ...
                    'b0', b0CoregPath, ...
                    'fa', faCoregPath);

                options.subj.coreg.transform.(modB0) = struct( ...
                    'forwardBaseName', fwdBase, ...
                    'inverseBaseName', invBase);

                options.subj.coreg.checkreg.dwi.(sesKey) = struct( ...
                    'b0', fullfile(coregCheckregDir, [b0CoregName, '.png']), ...
                    'fa', fullfile(coregCheckregDir, [faCoregName, '.png']));

                options.subj.connectomics.dwi.(sesKey) = struct( ...
                    'ftrDWI',  fullfile(connDmriDir, [sesPrefix, 'space-DWI_FTR.mat']), ...
                    'ftrAnat', fullfile(connDmriDir, [sesPrefix, 'space-anchorNative_FTR.mat']), ...
                    'ftrNorm', fullfile(connDmriDir, [sesPrefix, 'space-', templateSpace, '_FTR.mat']));
            end

            if ~isempty(firstSesKey)
                options = ea_setdwisession(options, firstSesKey);
            end
        end

        % Anatomical anchor: Use coregistered anchorNative image from BIDSFetcher
        anatPath = '';
        if isfield(options, 'subj') && isfield(options.subj, 'AnchorModality') && ...
                isfield(options.subj, 'preopAnat') && ...
                isfield(options.subj.preopAnat, options.subj.AnchorModality) && ...
                isfield(options.subj.preopAnat.(options.subj.AnchorModality), 'coreg')
            anatPath = options.subj.preopAnat.(options.subj.AnchorModality).coreg;
        end

        % Fallback when BIDSFetcher preopAnat is unavailable (e.g. derivatives-only folder)
        if isempty(anatPath)
            coregAnatDir = fullfile(options.subj.subjDir, 'coregistration', 'anat');
            candPatterns = {'*space-anchorNative*desc-preproc*T1w.nii', '*space-anchorNative*T1w.nii', ...
                            '*space-anchorNative*desc-preproc*T2w.nii', '*space-anchorNative*T2w.nii'};
            if isfolder(coregAnatDir)
                for pIdx = 1:numel(candPatterns)
                    hits = dir(fullfile(coregAnatDir, candPatterns{pIdx}));
                    for hIdx = 1:numel(hits)
                        [~, base] = fileparts(hits(hIdx).name);
                        if isempty(regexp(base, '^(c[1-5]|w|r|sr|mean)', 'once')) && ...
                                ~contains(base, 'dwi', 'IgnoreCase', true) && ...
                                ~contains(base, {'b02', '2c1', '2c2', '2c3', '2sub-'})
                            anatPath = fullfile(hits(hIdx).folder, hits(hIdx).name);
                            break;
                        end
                    end
                    if ~isempty(anatPath), break; end
                end
            end
        end

        if ~isempty(anatPath)
            options.prefs.prenii_unnormalized = erase(anatPath, [options.subj.subjDir, filesep]);
        end
    catch ME
        warning('Failed to set BIDS anatomical path: %s', ME.message);
    end

    % Final check: Ensure b0 path is set correctly (fallback if above logic failed)
    if ~isfield(options.prefs, 'b0') || strcmp(options.prefs.b0, 'b0.nii')
        b0Files = dir(fullfile(options.subj.subjDir, 'preprocessing', 'dwi', '*_b0.nii'));
        if ~isempty(b0Files)
            options.prefs.b0 = fullfile('preprocessing', 'dwi', b0Files(1).name);
        end
    end
else
    error('Not a BIDS dataset!')
end


function baseNames = discover_dwi_basenames(derivDwiDir, rawDataDir)
% Collect unique normalized DWI base names across preprocessing/dwi and rawdata,
% ordering ses-preop first and the remaining sessions alphabetically.
baseNames = {};

if isfolder(derivDwiDir)
    dwiFiles = dir(fullfile(derivDwiDir, '*_dwi.nii'));
    dwiFiles = dwiFiles(~strncmp({dwiFiles.name}, '._', 2));
    for i = 1:numel(dwiFiles)
        [~, nm] = fileparts(dwiFiles(i).name);
        baseNames{end+1} = nm;
    end
end

if isfolder(rawDataDir)
    rawDwiFiles = [dir(fullfile(rawDataDir, '**', '*_dwi.nii.gz')); ...
                   dir(fullfile(rawDataDir, '**', '*_DTI.nii.gz')); ...
                   dir(fullfile(rawDataDir, '**', '*_dwi.nii')); ...
                   dir(fullfile(rawDataDir, '**', '*_DTI.nii'))];
    rawDwiFiles = rawDwiFiles(~strncmp({rawDwiFiles.name}, '._', 2));
    for i = 1:numel(rawDwiFiles)
        [~, nm, ext] = fileparts(rawDwiFiles(i).name);
        if strcmp(ext, '.gz')
            [~, nm] = fileparts(nm);
        end
        nm = regexprep(nm, '_DTI$', '_dwi');
        baseNames{end+1} = nm;
    end
end

if isempty(baseNames)
    return;
end

baseNames = unique(baseNames, 'stable');
% Sort with ses-preop first, then alphabetical
isPreop = cellfun(@(s) ~isempty(regexp(s, '_ses-preop_', 'once')), baseNames);
preopNames = sort(baseNames(isPreop));
otherNames = sort(baseNames(~isPreop));
baseNames = [preopNames, otherNames];


function baseNames = discover_func_basenames(derivFuncDir, rawDataDir)
% Collect unique raw BOLD base names across preprocessing/func and rawdata,
% excluding derived files (desc-realigned, desc-preproc, legacy r/sr/mean/hdmean).
baseNames = {};

if isfolder(derivFuncDir)
    boldFiles = dir(fullfile(derivFuncDir, '*_bold.nii'));
    boldFiles = boldFiles(~strncmp({boldFiles.name}, '._', 2));
    boldFiles = boldFiles(~startsWith({boldFiles.name}, {'mean', 'r', 'sr', 'hdmean'}));
    for i = 1:numel(boldFiles)
        [~, nm] = fileparts(boldFiles(i).name);
        if endsWith(nm, {'_desc-realigned_bold', '_desc-preproc_bold'})
            continue;
        end
        baseNames{end+1} = nm;
    end
end

if isfolder(rawDataDir)
    rawBoldFiles = [dir(fullfile(rawDataDir, '**', '*_bold.nii.gz')); ...
                    dir(fullfile(rawDataDir, '**', '*_bold.nii'))];
    rawBoldFiles = rawBoldFiles(~strncmp({rawBoldFiles.name}, '._', 2));
    for i = 1:numel(rawBoldFiles)
        [~, nm, ext] = fileparts(rawBoldFiles(i).name);
        if strcmp(ext, '.gz')
            [~, nm] = fileparts(nm);
        end
        baseNames{end+1} = nm;
    end
end

if isempty(baseNames)
    return;
end

baseNames = unique(baseNames, 'stable');
isPreop = cellfun(@(s) ~isempty(regexp(s, '_ses-preop_', 'once')), baseNames);
preopNames = sort(baseNames(isPreop));
otherNames = sort(baseNames(~isPreop));
baseNames = [preopNames, otherNames];