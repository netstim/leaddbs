function ea_cvshowvatfmri(resultfig,pX,directory,filesare,handles,pV,selectedparc,mod,options)
%mV=pV; % duplicate labeling handle
%mX=pX; % duplicate labeling data
stims=get(handles.vatseed,'String');
stim=stims{get(handles.vatseed,'Value')};

% check out which vats to use
[usevat,dimensionality,currentseed,sides]=ea_checkvatselection(handles);
if ~dimensionality
    return
end

pX=round(pX);

stimDir = fullfile(directory, 'stimulations', ea_nt(options), stim);
[restPath, funcKey, connLabel, ~, patOpts] = ea_resolve_patient_fmri(directory, mod, options);

% Resolve BIDS vs legacy VAT file paths per side
isBIDS = ~isempty(funcKey) && isfield(patOpts, 'subj') && isfield(patOpts.subj, 'subjId');
vatFiles = cell(1, 2);
if isBIDS
    subPrefix = ['sub-', patOpts.subj.subjId];
    hemiTag = regexprep(usevat, {'right', 'left'}, {'R', 'L'});
    stimParamFile = fullfile(stimDir, [subPrefix, '_desc-stimparameters.mat']);
    if isfile(stimParamFile)
        S = ea_loadstimulation(stimParamFile);
        modelLabel = ea_simModel2Label(S.model);
        for iside = 1:length(options.sides)
            side = options.sides(iside);
            vatFiles{side} = fullfile(stimDir, [subPrefix, '_sim-binary_model-', modelLabel, '_hemi-', hemiTag{side}, '.nii']);
        end
    end
end
for iside = 1:length(options.sides)
    side = options.sides(iside);
    if isempty(vatFiles{side}) || ~isfile(vatFiles{side})
        vatFiles{side} = fullfile(stimDir, ['vat_', usevat{side}, '.nii']);
    end
end

if isBIDS
    vatTcCache = fullfile(stimDir, [subPrefix, '_conn-', connLabel, '_desc-vat_tc.mat']);
    if ~isfile(vatTcCache)
        vat_tc = extract_bids_vat_tc(patOpts, funcKey, vatFiles, options.sides);
        save(vatTcCache, 'vat_tc');
    else
        S_tc = load(vatTcCache, 'vat_tc');
        vat_tc = S_tc.vat_tc;
    end
else
    modLegacy = strrep(mod, 'Patient''s fMRI - ', '');
    options.prefs.rest = [modLegacy, '.nii'];
    vatTcCache = fullfile(stimDir, ['vat_', modLegacy, '.mat']);
    if ~isfile(vatTcCache)
        ea_warp_vat('rest', options, handles);
        vat_tc = ea_extract_timecourses_vat(options, handles, usevat, dimensionality);
        save(vatTcCache, 'vat_tc');
    else
        S_tc = load(vatTcCache, 'vat_tc');
        vat_tc = S_tc.vat_tc;
    end
end

parcs = get(handles.labelpopup, 'String');
parc = parcs{get(handles.labelpopup, 'Value')};
parcDir = fullfile(directory, 'connectomics', parc);
tcPath = '';
if isBIDS
    fmriPrefix = ea_getfmriprefix(patOpts.subj.subjId, restPath);
    cand = fullfile(parcDir, [fmriPrefix, 'desc-fmri_tc.mat']);
    if isfile(cand)
        tcPath = cand;
    end
end
if isempty(tcPath)
    tcPath = fullfile(parcDir, [ea_stripext(options.prefs.rest), '_tc.mat']);
end
tc = load(tcPath);
fn = fieldnames(tc);
tc = tc.(fn{1});
nVatCols = size(vat_tc, 2);
tc = [vat_tc, tc];

timedim=size(tc,1);
tiwindow=get(handles.timewindow,'String');
tiframe=get(handles.timeframe,'String');

if strcmp(tiwindow,'all') || strcmp(tiframe,'all')
    % use whole CM
    cm=corrcoef(tc);
else
    tiframe=str2double(tiframe);         tiwindow=str2double(tiwindow);
    % check if selected time window is possible:
    if (tiframe+tiwindow)>timedim || tiframe<1 % end is reached
        set(handles.timeframe,'String','1'); tiframe=1; % reset timeframe to 1
        if tiwindow>size(tc,1)
            set(handles.timewindow,'String','1'); tiwindow=1;
        end
    end
    cm=corrcoef(tc(tiframe:tiframe+tiwindow,:)); % actual correlation

    if get(handles.timecircle,'Value')
        % make a step to next timeframe (prepare next iteration).
        if (tiframe+tiwindow+1)>timedim
            set(handles.timeframe,'String','1')
        else
            set(handles.timeframe,'String',num2str(tiframe+1))
        end
    end
end

for iside=1:length(options.sides)
    side=options.sides(iside);
    if isempty(vatFiles{side}) || ~isfile(vatFiles{side})
        continue;
    end
    colIdx = min(iside, nVatCols);
    seedcon=cm(colIdx, nVatCols+1:end);
    thresh=get(handles.vatthresh,'String');

    if strcmp(thresh,'auto')
        thresh=nanmean(seedcon)+1*0.5*nanstd(seedcon);
    else
        thresh=str2double(thresh);
    end

    tseedcon=seedcon;
    tseedcon(tseedcon<thresh)=0;
    tseedcon(currentseed)=0;
    pX(pX==0)=nan;
    mX=pX;
    for cs=1:length(tseedcon) % assign each voxel of the corresponding cluster with the entries in tseedcon. Fixme, this should be doable wo forloop..
        mX(ismember(round(pX),cs))=tseedcon(cs);
    end

    Vvat=spm_vol([vatFiles{side}, ',1']);
    Xvat=spm_read_vols(Vvat);
    vatseedsurf{side}=ea_showseedpatch(resultfig,Vvat,Xvat,options);

    %sX=ismember(round(pX),currentseed);
    set(0,'CurrentFigure',resultfig)
    set(handles.vatthreshis,'String',num2str(thresh));
    vatsurf{side}=ea_showconnectivitypatch(resultfig,pV,mX,thresh,[],[],[],1,0);
end

setappdata(resultfig,'vatsurf',vatsurf);
setappdata(resultfig,'vatseedsurf',vatseedsurf);


function vat_tc = extract_bids_vat_tc(patOpts, funcKey, vatFiles, sides)
patOpts = ea_prepare_fmri_bids(patOpts);
funcOpts = ea_setfmrisession(patOpts, funcKey);
funcOpts = ea_ensure_fmri_coreg(funcOpts);
fp = funcOpts.subj.preproc.func.(funcKey);

if isfile(fp.smoothed)
    bold4d = fp.smoothed;
elseif isfile(fp.realigned)
    bold4d = fp.realigned;
else
    bold4d = fp.bold;
end

modBoldref = ea_getmodality(fp.boldref);
invBase = funcOpts.subj.coreg.transform.(modBoldref).inverseBaseName;
d = dir([invBase, '*.mat']);
d = d(~endsWith({d.name}, '44.mat'));
if isempty(d)
    d = dir([invBase, '*.h5']);
end
if isempty(d)
    error('Could not find anchorNative-to-BOLD transform for fMRI run "%s"!', funcKey);
end
transform = fullfile(d(end).folder, d(end).name);

V4d = spm_vol(bold4d);
nVol = numel(V4d);
boldData = spm_read_vols(V4d);
bold2d = reshape(boldData, [], nVol);

vat_tc = zeros(nVol, numel(sides));
for iside = 1:numel(sides)
    side = sides(iside);
    if isempty(vatFiles{side}) || ~isfile(vatFiles{side})
        continue;
    end
    tmpVat = [tempname, '.nii'];
    cleanupObj = onCleanup(@() ea_delete(tmpVat));
    copyfile(vatFiles{side}, tmpVat);
    % MNI -> anchorNative -> BOLD
    ea_apply_normalization_tofile(funcOpts, {tmpVat}, {tmpVat}, 1, 1);
    ea_apply_coregistration(fp.boldref, tmpVat, tmpVat, transform, 'linear');
    v = ea_load_nii(tmpVat);
    mask = v.img(:) > 0.5;
    if ~any(mask)
        [~, peakIdx] = max(v.img(:));
        mask(peakIdx) = true;
    end
    vat_tc(:, iside) = mean(bold2d(mask, :), 1, 'omitnan')';
    clear cleanupObj;
end
