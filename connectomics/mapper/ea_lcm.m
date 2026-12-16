function ea_lcm(options)

% the order may be crucial since VAT-seeds are resliced in fMRI
if options.lcm.struc.do
    % main wrapper for lead connectome mapper runs
    if strcmp(options.lcm.seeddef,'vats')
        originalseeds=options.lcm.seeds;
        options.lcm.seeds=ea_resolvevatseeds(options,'dMRI');
        if ~isempty(options.lcm.odir) && ~exist(options.lcm.odir,'dir')
            mkdir(options.lcm.odir);
        end
    elseif strcmp(options.lcm.seeddef,'parcellation')
        options=ea_resolveparcseeds(options,'dMRI');
    end

    ea_lcm_struc(options);
end

if options.lcm.func.do
    if strcmp(options.lcm.seeddef,'vats')
        if exist('originalseeds','var')
            options.lcm.seeds=originalseeds;
        end
        options.lcm.seeds=ea_resolvevatseeds(options,'fMRI');
        if ~isempty(options.lcm.odir) && ~exist(options.lcm.odir,'dir')
        	mkdir(options.lcm.odir);
        end
    elseif strcmp(options.lcm.seeddef,'parcellation')
        options=ea_resolveparcseeds(options,'fMRI');
    end

    % check if patient specific connectome used:
    patientspecific=0;
    try
        if regexp(options.lcm.func.connectome, '^Patient''s', 'once')
            patientspecific=1;
        end
    end

    if ~patientspecific
        ea_lcm_func(options);
    else % need to supply each patient on its own since each uses different connectome.
        allseeds=options.lcm.seeds;
        allvatdirs=options.uivatdirs;
        for seed=1:length(allseeds)
            options.lcm.seeds=allseeds(seed);
            options.uivatdirs=allvatdirs(seed);
            ea_lcm_func(options);
        end
        options.lcm.seeds=allseeds;
        options.uivatdirs=allvatdirs;
    end
end

% convert VTA seeds also if neither func or struc conn is chosen.
if ~options.lcm.func.do && ~options.lcm.struc.do
    if strcmp(options.lcm.seeddef,'vats')
        try
            ea_resolvevatseeds(options,'dMRI');
        catch ME
            ea_cprintf('CmdWinWarnings', '\nFailed to create dMRI seed!\n%s\n\n', ME.message);
        end
        try
            ea_resolvevatseeds(options,'fMRI');
        catch ME
            ea_cprintf('CmdWinWarnings', '\nFailed to create fMRI seed!\n%s\n\n', ME.message);
        end
    end
end


function options=ea_resolveparcseeds(options,modality)

tmp = ea_getleadtempdir;
uuid = ea_generate_uuid;

[pth,fn,ext]=ea_niifileparts(options.lcm.seeds{1});
options.lcm.parcSeedFolder = fullfile(fileparts(pth), filesep);
options.lcm.parcSeedName = regexprep(strrep(fn, ' ', '_'), '\W', '');

switch modality
    case 'fMRI'
        copyfile(options.lcm.seeds{1}, fullfile(tmp,[uuid,ext]));
        if strcmp(ext,'.nii.gz')
            gunzip(fullfile(tmp,[uuid,ext]));
            delete(fullfile(tmp,[uuid,ext]));
        end

        [~,~,ext]=ea_niifileparts(ea_niigz([ea_getearoot,'templates',filesep,'spacedefinitions',filesep,'222']));
        copyfile(ea_niigz([ea_getearoot,'templates',filesep,'spacedefinitions',filesep,'222']),[tmp,'222',ext]);
        if strcmp(ext,'.nii.gz')
            gunzip([tmp,'222',ext]);
            delete([tmp,'222',ext]);
        end

        ea_conformspaceto([tmp,'222','.nii'],ea_niigz(fullfile(tmp,uuid)),...
            0,[],fullfile(tmp,[uuid,'.nii']),0);
        options.lcm.seeds={fullfile(tmp,[uuid,'.nii'])};
    case 'dMRI'
        copyfile(options.lcm.seeds{1}, fullfile(tmp,[uuid,ext]));
        if strcmp(ext,'.nii.gz')
            gunzip(fullfile(tmp,[uuid,ext]));
            delete(fullfile(tmp,[uuid,ext]));
        end

        parctxt=[pth, '.txt'];
        fid=fopen(parctxt);
        A=textscan(fid,'%f %s');
        fclose(fid);
        parcels=A{1};

        parc=ea_load_nii(fullfile(tmp,[uuid,'.nii']));
        parc.img=round(parc.img);
        cnt=1;
        for p=parcels'
            pnii=parc;
            pnii.dt(1) = 2;
            pnii.img=parc.img==p;
            pnii.fname=fullfile(tmp,[uuid,sprintf('%05.0f',cnt),'.nii']);
            ea_write_nii(pnii);
            options.lcm.seeds{cnt}=pnii.fname;
            cnt=cnt+1;
        end
end


function seeds=ea_resolvevatseeds(options,modality)
disp('Preparing VATs as seedfiles...');

vtaType = options.prefs.lcm.vatseed;

if strcmp(vtaType, 'binary')
    dinterp=0;
else
    dinterp=1;
end

% prepare for dMRI
switch modality
    case 'dMRI'
        seeds=cell(0);
        useNativeSeed = options.prefs.lcm.struc.patienttracts.nativeseed;
        for pt=1:length(options.uivatdirs)
            [~, subPrefix] = fileparts(options.uivatdirs{pt});
            if useNativeSeed
                vatdir = [options.uivatdirs{pt}, filesep, 'stimulations', filesep, ea_nt(1), options.lcm.seeds, filesep];
                copyfile([ea_space,'bb.nii'], vatdir);
                options = ea_getptopts(options.uivatdirs{pt});
                ea_apply_normalization_tofile(options, {[vatdir,'bb.nii']}, {[vatdir,'bb.nii']}, 1);
                bbfile = [vatdir,'bb.nii'];
            else
                vatdir=[options.uivatdirs{pt},filesep,'stimulations',filesep,ea_nt(0),options.lcm.seeds,filesep];
                bbfile = [ea_space,'bb.nii'];
            end

            stimParams = ea_regexpdir(vatdir, 'stimparameters\.mat$', 0);
            S = ea_loadstimulation(stimParams{1});
            modelLabel = ea_simModel2Label(S.model);

            seedFile = [vatdir, subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_seed-dMRI.nii'];
            if ~isfile(seedFile)
                cnt=1;
                for side=1:2
                    switch side
                        case 1
                            sidec='R';
                        case 2
                            sidec='L';
                    end

                    vtaFile = ea_regexpdir(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', sidec, '\.nii$'], 0);
                    if ~isempty(vtaFile)
                        vtaFile = vtaFile{1};
                        copyfile(vtaFile,[vatdir,'tmp_',sidec,'.nii']);
                        warning('off');
                        ea_conformspaceto(bbfile,[vatdir,'tmp_',sidec,'.nii'],dinterp);
                        warning('on');
                        nii(cnt)=ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
                        nii(cnt).img(isnan(nii(cnt).img))=0;
                        cnt=cnt+1;
                    end
                end
                if cnt == 1
                    error('No VTA seed files found in %s!', vatdir);
                end

                Cnii=nii(1);

                for n=2:length(nii)
                    Cnii.img=Cnii.img+nii(n).img;
                end
                Cnii.fname = seedFile;
                ea_write_nii(Cnii);
                ea_crop_nii(Cnii.fname);
                delete([vatdir,'tmp_*']);

                ea_split_nii_lr(Cnii.fname);
                disp('Done.');
            end
            seeds{end+1} = seedFile;
        end
    case 'fMRI'
        % prepare for fMRI
        seeds=cell(0);
        for pt=1:length(options.uivatdirs)
            [~, subPrefix] = fileparts(options.uivatdirs{pt});
            vatdir=[options.uivatdirs{pt},filesep,'stimulations',filesep,ea_nt(options),options.lcm.seeds,filesep];
            cname=options.lcm.func.connectome;

            if ismember('>',cname)
                delim=strfind(cname,'>');
                subset=cname(delim+1:end);
                cname=cname(1:delim-1);
            end

            if ~strcmp(cname,'No functional connectome found.') && ~isfile([ea_getconnectomebase('fMRI'),cname,filesep,'dataset_volsurf.mat']) % patient specific rs-fMRI
                [~, ~, ~, seedLabel] = ea_resolve_patient_fmri(options.uivatdirs{pt}, cname, options);
            else
                seedLabel = 'fMRI';
            end

            stimParams = ea_regexpdir(vatdir, 'stimparameters\.mat$', 0);
            S = ea_loadstimulation(stimParams{1});
            modelLabel = ea_simModel2Label(S.model);

            seedFile = [vatdir, subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_seed-', seedLabel, '.nii'];
            % if ~isfile(seedFile)
            if 1 % for now always recreate
                cnt=1;
                for side=1:2
                    switch side
                        case 1
                            sidec='R';
                        case 2
                            sidec='L';
                    end

                    vtaFile = ea_regexpdir(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', sidec, '\.nii$'], 0);
                    if ~isempty(vtaFile)
                        vtaFile = vtaFile{1};
                        if ~strcmp(cname,'No functional connectome found.')
                            if ~exist([ea_getconnectomebase('fMRI'),cname,filesep,'dataset_volsurf.mat'],'file') && ~isfield(options.lcm,'onlygenvats') % patient specific rs-fMRI
                                copyfile(vtaFile, [vatdir, 'tmp_', sidec, '.nii']);
                                nii(cnt) = ea_warp_vat2rest(cname,vatdir,sidec,options);
                            else
                                nii(cnt) = ea_conformseedtofmri([ea_getconnectomebase('fMRI'),cname,filesep,'dataset_volsurf.mat'], vtaFile);
                            end

                            nii(cnt).img(isnan(nii(cnt).img))=0;
                            nii(cnt).img(nii(cnt).img<0)=0; % safety measure: VTAs should not have negative entries

                            if strcmp(vtaType,'efield')
                                nii(cnt).img(nii(cnt).img<multithresh(nii(cnt).img)) = 0; % remove small electric field values.
                            end

                            if ~any(nii(cnt).img(:))
                                msgbox(['Created empty VTA for ',subPrefix,' (',options.lcm.seeds,', ',sidec,' hemisphere).']);
                            end
                        end
                        cnt=cnt+1;
                    end
                end
                Cnii=nii(1);
                for n=2:length(nii)
                    Cnii.img=Cnii.img+nii(n).img;
                end

                Cnii.fname = seedFile;
                ea_write_nii(Cnii);
                delete([vatdir,'tmp_*']);

                ea_split_nii_lr(Cnii.fname);
                disp('Done.');
            end
            seeds{end+1} = seedFile;
        end
end


function vatseed = ea_warp_vat2rest(cname,vatdir,sidec,options)

directory=[fileparts(fileparts(fileparts(fileparts(vatdir)))),filesep];
[restPath, funcKey, ~, ~, options] = ea_resolve_patient_fmri(directory, cname, options);
[~, restfname] = fileparts(restPath);
restfname = regexprep(restfname, '\.nii$', '');
options.prefs.rest=[restfname,'.nii']; % make sure the proper rest_* is used

% warp VTA to native subject space (anchor modality):
ea_apply_normalization_tofile(options,{[vatdir,'tmp_',sidec,'.nii']},{[vatdir,'tmp_',sidec,'.nii']},1,1);

% get peak coordinate for if empty image results when downsampling to
% resting state file
anat_vat = ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
[~,ix] = max(anat_vat.img(:));
[xx,yy,zz] = ind2sub(size(anat_vat.img),ix);
vox_anat = [xx;yy;zz;1];

if ~isempty(funcKey)
    options = ea_prepare_fmri_bids(options);
    funcOpts = ea_setfmrisession(options, funcKey);
    funcOpts = ea_ensure_fmri_coreg(funcOpts);
    fp = funcOpts.subj.preproc.func.(funcKey);
    anchorPath = funcOpts.subj.coreg.anat.preop.(funcOpts.subj.AnchorModality);

    modBoldref = ea_getmodality(fp.boldref);
    invBase = funcOpts.subj.coreg.transform.(modBoldref).inverseBaseName;
    d = dir([invBase, '*.mat']);
    d = d(~endsWith({d.name}, '44.mat'));
    if isempty(d)
        d = dir([invBase, '*.h5']);
    end
    if isempty(d)
        error('Could not find anchorNative-to-BOLD transform for fMRI run "%s"!', restfname);
    end
    transform = fullfile(d(end).folder, d(end).name);
    methodTok = regexp(d(end).name, '(?<=_desc-)[^\.]+', 'match', 'once');
    if isempty(methodTok)
        methodTok = 'spm';
    end

    % Use a temporary 0.7mm reference grid in BOLD space (no persistent hdmean file)
    tmpRef = [tempname, '.nii'];
    cTmp = onCleanup(@() ea_delete(tmpRef));
    ea_reslice_nii(fp.boldref, tmpRef, [0.7, 0.7, 0.7], 0, 0, 1, [], [], 3);

    ea_apply_coregistration(tmpRef, ...
        [vatdir, 'tmp_', sidec, '.nii'], ...
        [vatdir, 'tmp_', sidec, '.nii'], ...
        transform, 'linear');

    rest_vat = ea_load_nii([vatdir, 'tmp_', sidec, '.nii']);
    if ~any(rest_vat.img(:))
        warning('Image empty (potentially due to poor resolution and interpolation), trying to set peak manually');
        [~, vox_rest] = ea_map_coords(vox_anat, anchorPath, transform, tmpRef, upper(methodTok));
        vox_rest = round(vox_rest);
        try
            rest_vat.img(vox_rest(1), vox_rest(2), vox_rest(3)) = 1;
            ea_write_nii(rest_vat);
        catch
            msgbox(['Attempted to manually set peak voxel to ''', rest_vat.fname, ''', but it seems to reside out of bounds.']);
        end
    end

    vatseed = ea_load_nii([vatdir, 'tmp_', sidec, '.nii']);
    return;
end

% Legacy path
% prepare coregistration from anchor modality to rest file
refname = ['r', restfname];
[~,anatfname] = fileparts(options.prefs.prenii_unnormalized);

% The real reference image is 'meanrest_*.nii' rather than 'rrest_*.nii'
reference = ['hdmean', restfname, '.nii'];

% Re-calculate hdmean re-aligned image if not found
if ~exist([directory, reference], 'file')
    % Re-calculate mean re-aligned image if not found
    if ~exist([directory, 'mean', options.prefs.rest],'file')
        ea_meanimage([directory, 'r', options.prefs.rest], ['mean', options.prefs.rest]);
    end
    % Reslice mean re-aligned image to hd re-aligned image
    ea_reslice_nii([directory,'mean', options.prefs.rest],[directory,reference],[0.7,0.7,0.7],0,0,1,[],[],3);
end

% Check coregistration method
coregmethodsused = load([directory,'ea_coregmrmethod_applied.mat']);
coregPrefix = [refname,'_',anatfname];
if isfield(coregmethodsused, coregPrefix) && ~isempty(coregmethodsused.(coregPrefix))
    % Disable Hybrid coregistration
    coregmethod = strrep(coregmethodsused.(coregPrefix), 'Hybrid SPM & ', '');
    fprintf(['For this pair of coregistrations, the user specifically approved the ',coregmethod,' method.\n',...
            'Will overwrite the current global options and use this method.\n']);
else
    coregmethod = 'SPM'; % fallback to SPM coregistration
end
options.coregmr.method = coregmethod;

% Check if the transformation already exists
xfm = [anatfname, '2', ea_stripext(reference), '_', lower(coregmethod), '\d*\.(mat|h5)$'];
transform = ea_regexpdir(directory, xfm, 0);

if numel(transform) == 0
    warning('Transformation not found! Running coregistration now!');
    transform = ea_coregimages(options,[directory,options.prefs.prenii_unnormalized],...
        [directory,reference],...
        [directory,'tmp.nii'],...
        [],1,[],1);
    ea_delete([directory,'tmp.nii']);
    transform = transform{1}; % Forward transformation
else
    if numel(transform) > 1
        warning(['Multiple transformations of the same type found! ' ...
            'Will use the last one:\n%s'], transform{end});
    end
    transform = transform{end};
end

% Apply transformation
ea_apply_coregistration([directory,reference], ...
    [vatdir,'tmp_',sidec,'.nii'], ...
    [vatdir,'tmp_',sidec,'.nii'], ...
    transform, 'linear');

rest_vat=ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
if ~any(rest_vat.img(:)) % image empty, at least set original peak to 1.
    warning('Image empty (potentially due to poor resolution and interpolation), trying to set peak manually');
    [~, vox_rest] = ea_map_coords(vox_anat, ...
        [directory, options.prefs.prenii_unnormalized], ...
        transform, [directory,reference], upper(coregmethod));
    vox_rest=round(vox_rest);
    try
        rest_vat.img(vox_rest(1),vox_rest(2),vox_rest(3))=1;
        ea_write_nii(rest_vat);
    catch
        msgbox(['Attempted to manually set peak voxel to ''',rest_vat.fname,''', but it seems to reside out of bounds.']);
    end
end

vatseed = ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
