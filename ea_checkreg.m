function varargout = ea_checkreg(varargin)
% EA_CHECKREG MATLAB code for ea_checkreg.fig
%      EA_CHECKREG, by itself, creates a new EA_CHECKREG or raises the existing
%      singleton*.
%
%      H = EA_CHECKREG returns the handle to a new EA_CHECKREG or the handle to
%      the existing singleton*.
%
%      EA_CHECKREG('CALLBACK',hObject,eventData,handles,...) calls the local
%      function named CALLBACK in EA_CHECKREG.M with the given input arguments.
%
%      EA_CHECKREG('Property','Value',...) creates a new EA_CHECKREG or raises the
%      existing singleton*.  Starting from the left, property value pairs are
%      applied to the GUI before ea_checkreg_OpeningFcn gets called.  An
%      unrecognized property name or invalid value makes property application
%      stop.  All inputs are passed to ea_checkreg_OpeningFcn via varargin.
%
%      *See GUI Options on GUIDE's Tools menu.  Choose "GUI allows only one
%      instance to run (singleton)".
%
% See also: GUIDE, GUIDATA, GUIHANDLES

% Edit the above text to modify the response to help ea_checkreg

% Last Modified by GUIDE v2.5 03-Sep-2021 19:47:16

% Begin initialization code - DO NOT EDIT
gui_Singleton = 0;
gui_State = struct('gui_Name',       mfilename, ...
    'gui_Singleton',  gui_Singleton, ...
    'gui_OpeningFcn', @ea_checkreg_OpeningFcn, ...
    'gui_OutputFcn',  @ea_checkreg_OutputFcn, ...
    'gui_LayoutFcn',  [] , ...
    'gui_Callback',   []);
if nargin && ischar(varargin{1})
    gui_State.gui_Callback = str2func(varargin{1});
end

if nargout
    [varargout{1:nargout}] = gui_mainfcn(gui_State, varargin{:});
else
    gui_mainfcn(gui_State, varargin{:});
end
% End initialization code - DO NOT EDIT


% --- Executes just before ea_checkreg is made visible.
function ea_checkreg_OpeningFcn(hObject, eventdata, handles, varargin)
% This function has no output args, see OutputFcn.
% hObject    handle to figure
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
% varargin   command line arguments to ea_checkreg (see VARARGIN)

options = varargin{1};

handles.leadfigure.Name = [options.subj.subjId, ': Check Coregistration'];
handles.patientname.String = options.subj.subjId;

set(handles.normsettings, 'Visible', 'off');

% Determine which checkreg scopes were requested (anatomical, dMRI, fMRI)
hasScopedFlags = isfield(options, 'checkreganat') || ...
    isfield(options, 'checkregdmri') || isfield(options, 'checkregfmri');
if hasScopedFlags
    doAnat = isfield(options, 'checkreganat') && logical(options.checkreganat);
    doDmri = isfield(options, 'checkregdmri') && logical(options.checkregdmri);
    doFmri = isfield(options, 'checkregfmri') && logical(options.checkregfmri);
else
    % Direct ea_checkreg(options) calls default to anatomical review
    doAnat = true;
    doDmri = false;
    doFmri = false;
end

% Get coregistered pre-op anatomical images (except anchor), DWI, and fMRI images separately
anatPreopStruct = rmfield(options.subj.coreg.anat.preop, options.subj.AnchorModality);
anatPreopCoregImages = struct2cell(anatPreopStruct);
dmriCoregImages = get_ordered_dwi_coreg_images(options);
fmriCoregImages = get_ordered_func_coreg_images(options);

% Get coregistered post-op images
if strcmp(options.subj.postopModality, 'CT')
    postopCoregImages = {options.subj.coreg.anat.postop.tonemapCT};
elseif strcmp(options.subj.postopModality, 'MRI')
    postopCoregImages = struct2cell(options.subj.coreg.anat.postop);
else
    postopCoregImages = {};
end

% Get normalized pre-op anchor image
preopNormImage = {options.subj.norm.anat.preop.(options.subj.AnchorModality)};

% Get brain shift corrected image
if isfield(options.subj, 'brainshift')
    brainshiftImage = {options.subj.brainshift.anat.scrf};
else
    brainshiftImage = {};
end

% Assemble list of images for checkreg according to requested scopes
checkregImages = {};
if doAnat
    anatImages = [anatPreopCoregImages; postopCoregImages; preopNormImage; brainshiftImage];
    if isfield(options, 'overwriteapproved') && options.overwriteapproved
        anatImages = anatImages(cellfun(@isfile, anatImages));
    else
        anatImages = anatImages(cellfun(@(f) ea_reglocked(options, f)~=1 & isfile(f), anatImages));
    end
    checkregImages = [checkregImages; anatImages];
end

if doDmri
    dmriImages = dmriCoregImages(cellfun(@isfile, dmriCoregImages));
    checkregImages = [checkregImages; dmriImages];
end

% fMRI
if doFmri
    fmriImages = fmriCoregImages(cellfun(@isfile, fmriCoregImages));
    checkregImages = [checkregImages; fmriImages];
end

b0restanchor = cell(length(checkregImages), 1);
if doFmri && isempty(fmriCoregImages) && isfield(options.prefs, 'rest_searchstring')
    restfiles = dir([options.root,options.patientname,filesep,options.prefs.rest_searchstring]);
    options.prefs.n_rest = numel(restfiles);
    for irest = 1:options.prefs.n_rest
        % Set filenames for this iteration
        if exist(['r',ea_stripext(restfiles(irest).name),'_t1'],'file')
            if ~ea_reglocked(options,['r',ea_stripext(restfiles(irest).name),'_t1'])
                checkregImages = [checkregImages;{['r',ea_stripext(restfiles(irest).name),'_t1']}];
                b0restanchor{length(checkregImages)} = ['mean',restfiles(irest).name];
            end
        end
    end
end

if isempty(checkregImages)
    evalin('base','checkregempty=1;');
    close(handles.leadfigure)
    return
else
    evalin('base','checkregempty=0;');
end

options.overwriteapproved = 0;

%set(handles.previous,'visible','off'); set(handles.next,'visible','off');
setappdata(handles.leadfigure, 'checkregImages', checkregImages)
setappdata(handles.leadfigure, 'b0restanchor', b0restanchor)
setappdata(handles.leadfigure, 'activevolume', 1);
setappdata(handles.leadfigure, 'options', options);

set(handles.checkatl, 'Visible', 'off');

ea_mrcview(handles);

if isvalid(hObject)
    % Choose default command line output for ea_checkreg
    handles.output = hObject;

    % Update handles structure
    guidata(hObject, handles);
end
% UIWAIT makes ea_checkreg wait for user response (see UIRESUME)


function ea_mrcview(handles)

options = getappdata(handles.leadfigure, 'options');
checkregImages = getappdata(handles.leadfigure, 'checkregImages');
activevolume = getappdata(handles.leadfigure, 'activevolume');
b0restanchor = getappdata(handles.leadfigure, 'b0restanchor');

if activevolume==length(checkregImages)
    set(handles.disapprovebutn, 'String', 'Disapprove & Close');
    set(handles.approvebutn, 'String', 'Approve & Close');
else
    set(handles.approvebutn, 'String', 'Approve & Next >>');
    set(handles.disapprovebutn, 'String', 'Disapprove & Next >>');
end

currvol = checkregImages{activevolume};

% Brain shift corrected image
if isfield(options.subj, 'brainshift') && strcmp(currvol, options.subj.brainshift.anat.scrf)
    ea_subcorticalrefine(options);
    close(handles.leadfigure);
    return
end

if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
    handles.checkatl.Visible='off';
    anchor = options.primarytemplate;

    ea_init_normpopup(handles, options.prefs.normalize.default, 'coregmrmethod');

    if ~isfile(options.subj.norm.log.method)
        json.approval = 0;
        ea_mkdir(fileparts(options.subj.norm.log.method));
        savejson('', json, options.subj.norm.log.method);
    end

    checkregFig = options.subj.norm.checkreg.preop.(options.subj.AnchorModality);

    set(handles.anchortxt, 'String', 'Template (red wires):');
    set(handles.coregresultstxt, 'String', 'Normalization results');
    set(handles.normsettings, 'Visible', 'on');
    set(handles.recomputebutn, 'String', '(Re-) compute normalization using...');
    set(handles.coregmrmethod, 'TooltipString', 'Choose a normalization method');
    set(handles.leadfigure, 'Name', [options.subj.subjId, ': Check Normalization']);
else
    handles.checkatl.Visible = 'off';
    anchor = options.subj.AnchorModality;
    set(handles.anchortxt, 'String', 'Anchor modality (red wires):');
    set(handles.coregresultstxt, 'String', 'Coregistration results');
    set(handles.leadfigure, 'Name', [options.subj.subjId, ': Check Coregistration']);

    ea_mkdir(fileparts(options.subj.coreg.log.method));

    if strcmp(options.subj.postopModality, 'CT') && strcmp(currvol, options.subj.coreg.anat.postop.tonemapCT)
        ea_init_coregctpopup(handles, options.prefs.ctcoreg.default, 'coregmrmethod');

        if ~isfile(options.subj.coreg.log.method)
            json.approval.CT = 0;
            savejson('', json, options.subj.coreg.log.method);
        end

        checkregFig = options.subj.coreg.checkreg.postop.tonemapCT;
    else % MR
        ea_init_coregmrpopup(handles, options.prefs.mrcoreg.default);

        % Extract image modality
        modality = ea_getmodality(currvol);

        if ~isfile(options.subj.coreg.log.method)
            json.approval.(modality) = 0;
            savejson('', json, options.subj.coreg.log.method);
        end

        if is_dmri_modality(currvol)
            checkregFig = find_dwi_checkreg_fig(options, currvol);
        elseif is_fmri_modality(currvol)
            checkregFig = find_func_checkreg_fig(options, currvol);
        else
            % Determine session from filename when possible; fall back to
            % probing which checkreg sub-struct actually contains this modality
            if contains(currvol, 'ses-preop')
                session = 'preop';
            elseif contains(currvol, 'ses-postop')
                session = 'postop';
            elseif isfield(options.subj.coreg.checkreg, 'preop') && ...
                   isfield(options.subj.coreg.checkreg.preop, modality)
                session = 'preop';
            elseif isfield(options.subj.coreg.checkreg, 'postop') && ...
                   isfield(options.subj.coreg.checkreg.postop, modality)
                session = 'postop';
            else
                session = 'preop'; % safe default
            end
            checkregFig = options.subj.coreg.checkreg.(session).(modality);
        end
    end

    set(handles.normsettings, 'Visible', 'off');
    set(handles.recomputebutn, 'String', '(Re-) compute coregistration using...');
    set(handles.coregmrmethod, 'TooltipString', 'Choose a coregistration method');
end

% show result:
if ~isempty(b0restanchor) && ~isempty(b0restanchor{activevolume}) % rest or b0 registration
    set(handles.substitute, 'Visible', 'on');
    set(handles.substitute, 'String', ea_getsubstitutes(options));
    checkregFig = [directory, 'checkreg', filesep,ea_stripext(currvol),'2',strrep(ea_stripext(b0restanchor{activevolume}),'mean','r'),'_',method,'.png'];
    set(handles.anchormod,'String',ea_stripext(b0restanchor{activevolume}));
else % normal anatomical 2 anatomical registration
    if isfile(options.subj.coreg.log.method) && ~contains(currvol, options.subj.normDir)
        % Get all coreg modalities
        coregLog = loadjson(options.subj.coreg.log.method);
        modalities = fieldnames(coregLog.approval);
        % Exclude postop modalities, DWI-derived (b0/fa), and fMRI-derived (boldref)
        modalities(endsWith(modalities, {'CT', '_MRI'}) | ...
            ismember(lower(modalities), {'b0', 'fa', 'boldref'}) | ...
            endsWith(lower(modalities), {'_b0', '_fa', '_boldref'})) = [];
        % Exclude current modalities
        currentModality = ea_getmodality(currvol);
        modalities(ismember(modalities, currentModality)) = [];
        % Only keep approved modalities
        approval = cellfun(@(x) coregLog.approval.(x), modalities);
        modalities(~approval) = [];
    else
        modalities = {};
    end

    if ~isempty(modalities)
        modalities = strcat('Substitute anchor image with "', modalities, '"');
        modalities = [['Use default anchor image "' options.subj.AnchorModality '"']; modalities];
        set(handles.substitute, 'Visible', 'on');
        set(handles.substitute, 'String', modalities);
        set(handles.substitute, 'Value', 1);
        set(handles.anchormod, 'String', options.subj.AnchorModality);
    else
        set(handles.substitute, 'Visible', 'off');
        set(handles.anchormod, 'String', anchor);
    end
end

set(handles.imgfn, 'Visible', 'on');
set(handles.imgfn, 'String', strrep(checkregFig, [fileparts(options.subj.subjDir), filesep], ''));
set(handles.imgfn, 'TooltipString', strrep(checkregFig, [fileparts(options.subj.subjDir), filesep], ''));

switch currvol
    case options.subj.norm.anat.preop.(options.subj.AnchorModality)
        anchorPath = [ea_space, options.primarytemplate];
    otherwise
        if ~isempty(b0restanchor) && ~isempty(b0restanchor{activevolume}) % rest or b0 registration
            anchorPath = ea_stripext(b0restanchor{activevolume});
        else
            anchorPath = options.subj.coreg.anat.preop.(options.subj.AnchorModality);
        end
end

if ~isfile(checkregFig)
    ea_gencheckregpair(currvol, anchorPath, checkregFig);

    if ~isfile(checkregFig)
        checkregFig = fullfile(ea_getearoot,'helpers','gui','coreg_msg.png');
        set(handles.imgfn, 'String', '');
        set(handles.imgfn, 'Visible', 'off');
    end
end

im = imread(checkregFig);
set(0,'CurrentFigure',handles.leadfigure);
set(handles.leadfigure,'CurrentAxes',handles.standardax);

imagesc(im);
axis off
axis equal

% textfields:
set(handles.depvolume, 'String', [ea_stripext(currvol),'.nii']);
set(handles.depvolume, 'Tooltip', [ea_stripext(currvol),'.nii']);


function [pretras]=ea_getsubstitutes(options)

[~, checkregImages] = ea_assignpretra(options);
for fi=1:length(checkregImages)
    if fi==1
        pretras{fi} = ['Use default anchor image "',checkregImages{fi}, '"'];
    else
        pretras{fi} = ['Substitute anchor image with "' checkregImages{fi} '"'];
    end
end


% --- Outputs from this function are returned to the command line.
function varargout = ea_checkreg_OutputFcn(hObject, eventdata, handles)
% varargout  cell array for returning output args (see VARARGOUT);
% hObject    handle to figure
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Get default command line output from handles structure
%varargout{1} = handles.output;


% --- Executes on selection change in methodbutton.
function methodbutton_Callback(hObject, eventdata, handles)
% hObject    handle to methodbutton (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: contents = cellstr(get(hObject,'String')) returns methodbutton contents as cell array
%        contents{get(hObject,'Value')} returns selected item from methodbutton


% --- Executes during object creation, after setting all properties.
function methodbutton_CreateFcn(hObject, eventdata, handles)
% hObject    handle to methodbutton (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: popupmenu controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end


% --- Executes on button press in recomputebutn.
function recomputebutn_Callback(hObject, eventdata, handles)
% hObject    handle to recomputebutn (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
ea_busyaction('on', handles.leadfigure, 'coreg');

options = getappdata(handles.leadfigure, 'options');
options.overwriteapproved = 1;

checkregImages = getappdata(handles.leadfigure, 'checkregImages');
activevolume = getappdata(handles.leadfigure, 'activevolume');
currvol = checkregImages{activevolume};

anchorImage = options.subj.coreg.anat.preop.(options.subj.AnchorModality);

if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
    ea_delete(struct2cell(options.subj.norm.anat.preop));
    if isfield(options.subj.norm.anat, 'postop')
        ea_delete(struct2cell(options.subj.norm.anat.postop));
    end

    % Get normalization method
    options.normalize.method = handles.coregmrmethod.String{handles.coregmrmethod.Value};

    % Re-run normlization
    ea_normalize(options);

    % Create checkreg fig
    fprintf('\nRegenerating checkreg figure...\n\n');
    ea_gencheckregfigs(options, 'norm');

    % Disapprove after recompute
    json = loadjson(options.subj.norm.log.method);
    json.approval = 0;
    savejson('', json, options.subj.norm.log.method);

    % Clean up segmask
    ea_segmask_cleanup(options);

    if isfolder(options.subj.brainshiftDir)
        ea_cprintf('CmdWinWarnings', 'Normalization has been rerun. Please also rerun brain shift correction!\n');
    end

elseif strcmp(options.subj.postopModality, 'CT') && strcmp(currvol, options.subj.coreg.anat.postop.tonemapCT)
    % Get CT coregistration method
    options.coregct.method = handles.coregmrmethod.String{handles.coregmrmethod.Value};

    % Override anchormodality
    options.subj.AnchorModality = handles.anchormod.String;

    % Run CT coregistration
    ea_coregpostopct(options);

    % Create checkreg fig
    fprintf('\nRegenerating checkreg figure...\n\n');
    ea_gencheckregpair(currvol, anchorImage, options.subj.coreg.checkreg.postop.tonemapCT);

    % Disapprove after recompute
    json = loadjson(options.subj.coreg.log.method);
    json.approval.CT = 0;
    savejson('', json, options.subj.coreg.log.method);

    if isfolder(options.subj.brainshiftDir)
        ea_cprintf('CmdWinWarnings', 'CT coregistration has been rerun. Please also rerun brain shift correction!\n');
    end

else % MR (including B0 and FA, see "other images" below)
    options.coregmr.method = handles.coregmrmethod.String{handles.coregmrmethod.Value};

    b0restanchor = getappdata(handles.leadfigure, 'b0restanchor');
    if ~isempty(b0restanchor{activevolume})  % b0 or rest files
        thisrest=strrep(ea_stripext(b0restanchor{activevolume}),'mean','r');

        ea_delete([directory,thisrest,'2',ea_stripext(anchor),'_',ea_matext(options.coregmr.method)]);
        ea_delete([directory,ea_stripext(anchor),'2',thisrest,'_',ea_matext(options.coregmr.method)]);

        substitute=get(handles.substitute,'Value');
        [~,pf]=ea_assignpretra(options);
        useasanchor=pf{substitute};

        % in following line correct that useasanchor is the *moving*
        % image (since we're going from anchor to rest/b0.
        ea_coregimages(options,[directory,useasanchor],[directory,b0restanchor{activevolume}],[directory,checkregImages{activevolume}],{},1);
        if ~isequal([directory,ea_stripext(b0restanchor{activevolume}),'2',ea_stripext(useasanchor),'_',ea_matext(options.coregmr.method)],...
                [directory,thisrest,'2',ea_stripext(anchor),'_',ea_matext(options.coregmr.method)])
            movefile([directory,ea_stripext(b0restanchor{activevolume}),'2',ea_stripext(useasanchor),'_',ea_matext(options.coregmr.method)],...
                [directory,thisrest,'2',ea_stripext(anchor),'_',ea_matext(options.coregmr.method)]);
        end
        if ~isequal([directory,ea_stripext(useasanchor),'2',ea_stripext(b0restanchor{activevolume}),'_',ea_matext(options.coregmr.method)],...
                [directory,ea_stripext(anchor),'2',thisrest,'_',ea_matext(options.coregmr.method)])
            movefile([directory,ea_stripext(useasanchor),'2',ea_stripext(b0restanchor{activevolume}),'_',ea_matext(options.coregmr.method)],...
                [directory,ea_stripext(anchor),'2',thisrest,'_',ea_matext(options.coregmr.method)]);
        end
        ea_cleandownstream(directory,thisrest);
    else  % other images
        % Override anchormodality
        options.subj.AnchorModality = handles.anchormod.String;

        if is_dmri_modality(currvol)
            sesKey = resolve_dwi_session_key(options, currvol);
            if is_fa_volume(currvol, options) && ~isempty(sesKey) && ...
                    isfield(options.subj.coreg, 'dwi') && isfield(options.subj.coreg.dwi, sesKey)
                fprintf('\nFA follows the B0 coregistration: recomputing the B0 coregistration instead.\n');
                currvol = options.subj.coreg.dwi.(sesKey).b0;
            end

            dwiOpts = options;
            if ~isempty(sesKey)
                dwiOpts = ea_setdwisession(dwiOpts, sesKey);
                % Keep only anchor in anat.preop and only the target session in dwi
                anatFields = setdiff(fieldnames(dwiOpts.subj.preproc.anat.preop), {dwiOpts.subj.AnchorModality});
                for f = 1:numel(anatFields)
                    dwiOpts.subj.preproc.anat.preop = rmfield(dwiOpts.subj.preproc.anat.preop, anatFields{f});
                    dwiOpts.subj.coreg.anat.preop = rmfield(dwiOpts.subj.coreg.anat.preop, anatFields{f});
                end
                otherSes = setdiff(fieldnames(dwiOpts.subj.preproc.dwi), {sesKey});
                for f = 1:numel(otherSes)
                    dwiOpts.subj.preproc.dwi = rmfield(dwiOpts.subj.preproc.dwi, otherSes{f});
                    if isfield(dwiOpts.subj.coreg.dwi, otherSes{f})
                        dwiOpts.subj.coreg.dwi = rmfield(dwiOpts.subj.coreg.dwi, otherSes{f});
                    end
                end
            end
            if isfield(dwiOpts.subj.preproc, 'func')
                dwiOpts.subj.preproc.func = struct();
            end
            if isfield(dwiOpts.subj.coreg, 'func')
                dwiOpts.subj.coreg.func = struct();
            end
            ea_coregpreopmr(dwiOpts);

            [dwiOpts, faCoreg] = refresh_fa_after_b0_coreg(dwiOpts, sesKey);
            if ~isempty(faCoreg) && isfile(faCoreg)
                checkregImages = getappdata(handles.leadfigure, 'checkregImages');
                if ~any(strcmp(checkregImages, faCoreg))
                    b0Idx = find(strcmp(checkregImages, currvol), 1);
                    if isempty(b0Idx)
                        b0Idx = activevolume;
                    end
                    checkregImages = [checkregImages(1:b0Idx); {faCoreg}; checkregImages(b0Idx+1:end)];
                    b0restanchor = getappdata(handles.leadfigure, 'b0restanchor');
                    b0restanchor = [b0restanchor(1:b0Idx); {[]}; b0restanchor(b0Idx+1:end)];
                    setappdata(handles.leadfigure, 'checkregImages', checkregImages);
                    setappdata(handles.leadfigure, 'b0restanchor', b0restanchor);
                end
            end

            fprintf('\nRegenerating checkreg figure...\n\n');
            ea_gencheckregpair(currvol, anchorImage, find_dwi_checkreg_fig(options, currvol));
        elseif is_fmri_modality(currvol)
            fKey = resolve_func_key(options, currvol);
            funcOpts = options;
            if ~isempty(fKey)
                funcOpts = ea_setfmrisession(funcOpts, fKey);
                anatFields = setdiff(fieldnames(funcOpts.subj.preproc.anat.preop), {funcOpts.subj.AnchorModality});
                for f = 1:numel(anatFields)
                    funcOpts.subj.preproc.anat.preop = rmfield(funcOpts.subj.preproc.anat.preop, anatFields{f});
                    funcOpts.subj.coreg.anat.preop = rmfield(funcOpts.subj.coreg.anat.preop, anatFields{f});
                end
                otherFunc = setdiff(fieldnames(funcOpts.subj.preproc.func), {fKey});
                for f = 1:numel(otherFunc)
                    funcOpts.subj.preproc.func = rmfield(funcOpts.subj.preproc.func, otherFunc{f});
                    if isfield(funcOpts.subj.coreg.func, otherFunc{f})
                        funcOpts.subj.coreg.func = rmfield(funcOpts.subj.coreg.func, otherFunc{f});
                    end
                end
            end
            if isfield(funcOpts.subj.preproc, 'dwi')
                funcOpts.subj.preproc.dwi = struct();
            end
            if isfield(funcOpts.subj.coreg, 'dwi')
                funcOpts.subj.coreg.dwi = struct();
            end
            ea_coregpreopmr(funcOpts);

            % Clean downstream BOLD-space masks and parcellations for this run
            if ~isempty(fKey) && isfield(options.subj.preproc.func, fKey)
                fp = options.subj.preproc.func.(fKey);
                ea_delete({fp.gmMask, fp.wmMask, fp.csfMask});
                parcdirs = dir(fullfile(directory, 'connectomics'));
                for pd = 1:numel(parcdirs)
                    if parcdirs(pd).isdir && ~startsWith(parcdirs(pd).name, '.') && ...
                            ~ismember(parcdirs(pd).name, {'dMRI', 'log'})
                        parcSubDir = fullfile(directory, 'connectomics', parcdirs(pd).name);
                        ea_delete(fullfile(parcSubDir, [fp.prefix, 'space-BOLD_dseg.*']));
                    end
                end
            end

            fprintf('\nRegenerating checkreg figure...\n\n');
            ea_gencheckregpair(currvol, anchorImage, find_func_checkreg_fig(options, currvol));
        else
            session = regexp(currvol, '(?<=_ses-)(preop|postop)', 'match', 'once');
            modality = ea_getmodality(currvol);

            if isempty(session)
                if isfield(options.subj.coreg.anat, 'preop') && isfield(options.subj.coreg.anat.preop, modality)
                    session = 'preop';
                elseif isfield(options.subj.coreg.anat, 'postop') && isfield(options.subj.coreg.anat.postop, modality)
                    session = 'postop';
                else
                    session = 'preop'; % safe default
                end
            end

            if strcmp(session, 'preop')
                % Override preop preproc and coreg fields and then run coregpreopmr
                anatOpts = options;
                if isfield(anatOpts.subj.preproc, 'dwi')
                    anatOpts.subj.preproc.dwi = struct();
                end
                if isfield(anatOpts.subj.coreg, 'dwi')
                    anatOpts.subj.coreg.dwi = struct();
                end
                if isfield(anatOpts.subj.preproc, 'func')
                    anatOpts.subj.preproc.func = struct();
                end
                if isfield(anatOpts.subj.coreg, 'func')
                    anatOpts.subj.coreg.func = struct();
                end
                preopFields = fieldnames(anatOpts.subj.preproc.anat.preop);
                preopFields = setdiff(preopFields, {anatOpts.subj.AnchorModality, modality});
                for f = 1:length(preopFields)
                    anatOpts.subj.preproc.anat.preop = rmfield(anatOpts.subj.preproc.anat.preop, preopFields{f});
                    anatOpts.subj.coreg.anat.preop = rmfield(anatOpts.subj.coreg.anat.preop, preopFields{f});
                end
                ea_coregpreopmr(anatOpts);
            elseif strcmp(session, 'postop')
                % Override postop preproc and coreg fields and then run coregpostopmr
                postopFields = fieldnames(options.subj.preproc.anat.postop);
                postopFields = setdiff(postopFields, modality);
                for f = 1:length(postopFields)
                    options.subj.postopAnat = rmfield(options.subj.postopAnat, postopFields{f});
                    options.subj.preproc.anat.postop = rmfield(options.subj.preproc.anat.postop, postopFields{f});
                    options.subj.coreg.anat.postop = rmfield(options.subj.coreg.anat.postop, postopFields{f});
                end
                ea_coregpostopmr(options);
            end

            % Create checkreg fig
            fprintf('\nRegenerating checkreg figure...\n\n');
            ea_gencheckregpair(currvol, anchorImage, options.subj.coreg.checkreg.(session).(modality));

            if strcmp(session, 'postop') && isfolder(options.subj.brainshiftDir)
                ea_cprintf('CmdWinWarnings', 'Postop MR coregistration has been rerun. Please also rerun brain shift correction!\n');
            elseif strcmp(session, 'preop')
                ea_segmask_cleanup(options);
                ea_cprintf('CmdWinWarnings', 'Preop MR coregistration has been rerun. Please also rerun normalization!\n');
            end
        end
    end
end

ea_mrcview(handles);
title = get(handles.leadfigure, 'Name');
ea_chirp(options);
ea_busyaction('off', handles.leadfigure, 'coreg');
set(handles.leadfigure, 'Name', title);


function tf = is_fa_volume(currvol, options)
% Returns true when the currently active checkreg volume is a DWI FA map.
mod = lower(ea_getmodality(currvol));
tf = strcmp(mod, 'fa') || endsWith(mod, '_fa');
if ~tf
    [~, name] = fileparts(currvol);
    tf = strcmpi(name, 'FA') || strcmpi(name, 'fa2anat');
end


function [options, fa2anatPath] = refresh_fa_after_b0_coreg(options, sesKey)
% After a B0 recompute: make sure the FA carries the new B0->anchor
% transform, refresh its checkreg figure and mark it for review again.
[~, fa2anatPath] = ea_getfapaths(options);
if isempty(fa2anatPath)
    return;
end

options = ea_ensure_fa_and_fa2anat(options);

if ~isfile(fa2anatPath)
    warning('B0 coregistration was updated, but no FA in anchor space could be created.');
    fa2anatPath = '';
    return;
end

if nargin >= 2 && ~isempty(sesKey) && isfield(options.subj.coreg, 'dwi') && ...
        isfield(options.subj.coreg.dwi, sesKey) && isfile(options.subj.coreg.dwi.(sesKey).b0)
    b0Info = dir(options.subj.coreg.dwi.(sesKey).b0);
    faInfo = dir(fa2anatPath);
    if faInfo.datenum < b0Info.datenum - 2/86400
        warning('B0 coregistration was updated, but the FA still has the OLD transform. Do not approve it; rerun the B0 coregistration.');
    end
end

[~, fa2anatName] = fileparts(fa2anatPath);
faCheckregPath = fullfile(options.subj.coregDir, 'checkreg', [fa2anatName, '.png']);
ea_delete(faCheckregPath);
anchorImage = options.subj.coreg.anat.preop.(options.subj.AnchorModality);
ea_gencheckregpair(fa2anatPath, anchorImage, faCheckregPath);

if isfile(options.subj.coreg.log.method)
    json = loadjson(options.subj.coreg.log.method);
    if isfield(json, 'approval') && isstruct(json.approval)
        faModality = ea_getmodality(fa2anatPath);
        json.approval.(faModality) = 0;
        savejson('', json, options.subj.coreg.log.method);
    end
end

fprintf('FA checkreg figure refreshed for the updated B0->anchor transform.\n');


function tf = is_dmri_modality(imagePath)
% Returns true for DWI-derived modalities (b0, fa, <ses>_b0, <ses>_fa).
mod = lower(ea_getmodality(imagePath));
tf = ismember(mod, {'b0', 'fa'}) || endsWith(mod, '_b0') || endsWith(mod, '_fa');


function images = get_ordered_dwi_coreg_images(options)
% Collect all coregistered DWI images in session order: [b0; fa] per session.
images = {};
if ~isfield(options.subj, 'coreg') || ~isfield(options.subj.coreg, 'dwi') || ...
        ~isstruct(options.subj.coreg.dwi)
    return;
end
dwiSessions = fieldnames(options.subj.coreg.dwi);
for s = 1:numel(dwiSessions)
    ses = options.subj.coreg.dwi.(dwiSessions{s});
    if isfield(ses, 'b0'), images{end+1, 1} = ses.b0; end
    if isfield(ses, 'fa'), images{end+1, 1} = ses.fa; end
end


function sesKey = resolve_dwi_session_key(options, currvol)
sesKey = '';
if isfield(options.subj, 'coreg') && isfield(options.subj.coreg, 'dwi') && ...
        isstruct(options.subj.coreg.dwi)
    dwiSessions = fieldnames(options.subj.coreg.dwi);
    for s = 1:numel(dwiSessions)
        ses = options.subj.coreg.dwi.(dwiSessions{s});
        if (isfield(ses, 'b0') && strcmp(ses.b0, currvol)) || ...
                (isfield(ses, 'fa') && strcmp(ses.fa, currvol))
            sesKey = dwiSessions{s};
            return;
        end
    end
end
sesTok = regexp(currvol, '(?<=_ses-)[^_]+', 'match', 'once');
if ~isempty(sesTok)
    sesKey = matlab.lang.makeValidName(sesTok);
elseif isfield(options.subj, 'coreg') && isfield(options.subj.coreg, 'dwi') && ...
        isfield(options.subj.coreg.dwi, 'default')
    sesKey = 'default';
end


function figPath = find_dwi_checkreg_fig(options, currvol)
sesKey = resolve_dwi_session_key(options, currvol);
kind = 'b0';
if is_fa_volume(currvol, options)
    kind = 'fa';
end
if ~isempty(sesKey) && isfield(options.subj.coreg, 'checkreg') && ...
        isfield(options.subj.coreg.checkreg, 'dwi') && ...
        isfield(options.subj.coreg.checkreg.dwi, sesKey) && ...
        isfield(options.subj.coreg.checkreg.dwi.(sesKey), kind)
    figPath = options.subj.coreg.checkreg.dwi.(sesKey).(kind);
else
    [~, nm] = fileparts(currvol);
    figPath = fullfile(options.subj.coregDir, 'checkreg', [nm, '.png']);
end


function tf = is_fmri_modality(imagePath)
mod = lower(ea_getmodality(imagePath));
tf = strcmp(mod, 'boldref') || endsWith(mod, '_boldref');


function images = get_ordered_func_coreg_images(options)
images = {};
if ~isfield(options.subj, 'coreg') || ~isfield(options.subj.coreg, 'func') || ...
        ~isstruct(options.subj.coreg.func)
    return;
end
funcKeys = fieldnames(options.subj.coreg.func);
for f = 1:numel(funcKeys)
    fn = options.subj.coreg.func.(funcKeys{f});
    if isfield(fn, 'boldref')
        images{end+1, 1} = fn.boldref;
    end
end


function fKey = resolve_func_key(options, currvol)
fKey = '';
if isfield(options.subj, 'coreg') && isfield(options.subj.coreg, 'func') && ...
        isstruct(options.subj.coreg.func)
    funcKeys = fieldnames(options.subj.coreg.func);
    for f = 1:numel(funcKeys)
        fn = options.subj.coreg.func.(funcKeys{f});
        if isfield(fn, 'boldref') && strcmp(fn.boldref, currvol)
            fKey = funcKeys{f};
            return;
        end
    end
end


function figPath = find_func_checkreg_fig(options, currvol)
fKey = resolve_func_key(options, currvol);
if ~isempty(fKey) && isfield(options.subj.coreg, 'checkreg') && ...
        isfield(options.subj.coreg.checkreg, 'func') && ...
        isfield(options.subj.coreg.checkreg.func, fKey) && ...
        isfield(options.subj.coreg.checkreg.func.(fKey), 'boldref')
    figPath = options.subj.coreg.checkreg.func.(fKey).boldref;
else
    [~, nm] = fileparts(currvol);
    figPath = fullfile(options.subj.coregDir, 'checkreg', [nm, '.png']);
end


function ea_cleandownstream(directory, thisrest)
% cleanup fibertracking mask
ea_delete([directory,'trackingmask.nii']);
ea_delete([directory,'ttrackingmask.nii']);

% cleanup /templates/labelings (these need to be recalculated)
ea_delete([directory,'templates',filesep,'labeling',filesep,thisrest,'*.nii']);
parcdirs=dir([directory,'connectomics',filesep]);

% cleanup /connectomics results (these need to be recalculated):
for pd=1:length(parcdirs)
    if ~strcmp(parcdirs(pd).name(1),'.') && parcdirs(pd).isdir && ~ismember(parcdirs(pd).name, {'dMRI', 'log'})
        parcSubDir = fullfile(directory, 'connectomics', parcdirs(pd).name);
        ea_delete(fullfile(parcSubDir, [thisrest(2:end), '*.*']));
        ea_delete(fullfile(parcSubDir, '*_space-DWI_dseg.*'));
    end
end

for tn=0:1
    options.native=tn;
    stimdirs=dir([directory,'stimulations',filesep,ea_nt(options)]);
    % cleanup /connectomics results (these need to be recalculated):
    for pd=1:length(stimdirs)
        if ~strcmp(stimdirs(pd).name(1),'.')
            connfolders=dir([directory,'stimulations',ea_nt(options),filesep,stimdirs(pd).name]);
            for connfolder=1:length(connfolders)
                if ~strcmp(connfolders(connfolder).name(1),'.')

                    if connfolders(connfolder).isdir && contains(connfolders(connfolder).name,thisrest(2:end))
                        rmdir([directory,'stimulations',filesep,ea_nt(options),stimdirs(pd).name,filesep,connfolders(connfolder).name],'s');
                    end

                    ea_delete([directory,'stimulations',filesep,ea_nt(options),stimdirs(pd).name,filesep,'*',thisrest(2:end),'*.nii']);
                end
            end
        end
    end
end


function ext=ea_matext(method)

switch upper(method)
    case 'SPM'
        ext='spm.mat';
    case 'FSL FLIRT'
        ext='flirt1.mat';
    case 'FSL BBR'
        ext='flirtbbr.mat';
    case 'ANTS'
        ext='ants1.mat';
    case 'BRAINSFIT'
        ext='brainsfit.h5';
end


% --- Executes on button press in approvebutn.
function approvebutn_Callback(hObject, eventdata, handles)
% hObject    handle to approvebutn (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
ea_busyaction('on', handles.leadfigure, 'coreg');

options = getappdata(handles.leadfigure, 'options');

checkregImages = getappdata(handles.leadfigure, 'checkregImages');
activevolume = getappdata(handles.leadfigure, 'activevolume');
currvol = checkregImages{activevolume};

% Get coregistered anatomical pre-op images (exclude anchor)
preopCoregImages = struct2cell(options.subj.coreg.anat.preop);
preopCoregImages = preopCoregImages(2:end);

if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
    json = loadjson(options.subj.norm.log.method);
    if all(cellfun(@(f) ea_reglocked(options, f), preopCoregImages))
        json.approval = 1;
    else
        warning('off', 'backtrace');
        warning('You approved normalization before all preoperative co-registrations were approved. Lead-DBS will still override / redo normalization if applying a multispectral method.');
        warning('on', 'backtrace');
        json.approval = 0.5;
    end

    savejson('', json, options.subj.norm.log.method);

elseif strcmp(options.subj.postopModality, 'CT') && strcmp(currvol, options.subj.coreg.anat.postop.tonemapCT)
    json = loadjson(options.subj.coreg.log.method);
    json.approval.CT = 1;
    savejson('', json, options.subj.coreg.log.method);

else
    json = loadjson(options.subj.coreg.log.method);
    modality = ea_getmodality(currvol);

    if ismember(currvol, preopCoregImages)
        try % Field might not exist.
            coregWasApproved = json.approval.(modality);
        catch
            coregWasApproved = 0;
        end

        json.approval.(modality) = 1;
        savejson('', json, options.subj.coreg.log.method);

        if ~coregWasApproved && isfile(options.subj.norm.log.method)
            json = loadjson(options.subj.norm.log.method);
            if isfield(json, 'approval') && json.approval==1
                % In this situation we had the normalization approved before
                % all coregistrations were approved. This could lead to suboptimal
                % normalization when a multispectral normalization method is used.
                % Thus we set the normalization approval flag to 0.5. This way,
                % LeadDBS will redo the normalization when using a multispectral
                % method.
                warning('off', 'backtrace');
                warning('Normalization had been approved before all pre-op coregistrations were approved. Lead-DBS will redo normalization when using a multispectral method.');
                warning('on', 'backtrace');
                json.approval = 0.5;
                savejson('', json, options.subj.norm.log.method);
            end
        end
    else
        json.approval.(modality) = 1;
        savejson('', json, options.subj.coreg.log.method);
    end
end

if ismac
    system(['xattr -wx com.apple.FinderInfo "0000000000000000000400000000000000000000000000000000000000000000" ', ea_path_helper(currvol)]);
end

if activevolume == length(checkregImages)
    close(handles.leadfigure);
    return
elseif activevolume==length(checkregImages)-1 ...
        && isfield(options.subj, 'brainshift') ...
        && strcmp(checkregImages{end}, options.subj.brainshift.anat.scrf)
    close(handles.leadfigure);
    ea_subcorticalrefine(options);
    return
else
    activevolume = activevolume+1;
end

setappdata(handles.leadfigure, 'activevolume', activevolume);

ea_mrcview(handles);
title = get(handles.leadfigure, 'Name');
ea_busyaction('off', handles.leadfigure, 'coreg');
set(handles.leadfigure, 'Name', title);


% --- Executes on selection change in coregmrmethod.
function coregmrmethod_Callback(hObject, eventdata, handles)
% hObject    handle to coregmrmethod (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: contents = cellstr(get(hObject,'String')) returns coregmrmethod contents as cell array
%        contents{get(hObject,'Value')} returns selected item from coregmrmethod

options=getappdata(handles.leadfigure,'options');

checkregImages = getappdata(handles.leadfigure,'checkregImages');
activevolume = getappdata(handles.leadfigure,'activevolume');
currvol = checkregImages{activevolume};

% Set callback and Enable status of normalization setting button
if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
    ea_normsettings(handles, 'coregmrmethod');
end


% --- Executes during object creation, after setting all properties.
function coregmrmethod_CreateFcn(hObject, eventdata, handles)
% hObject    handle to coregmrmethod (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: popupmenu controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end


% --- Executes on button press in openviewer.
function openviewer_Callback(hObject, eventdata, handles)
% hObject    handle to openviewer (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
options = getappdata(handles.leadfigure,'options');
checkregImages = getappdata(handles.leadfigure,'checkregImages');
activevolume = getappdata(handles.leadfigure,'activevolume');
b0restanchor = getappdata(handles.leadfigure,'b0restanchor');

currvol = checkregImages{activevolume};
if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
	ea_show_normalization(options);
else
    options.moving = checkregImages{activevolume};
    if ~isempty(b0restanchor{activevolume})
        options.fixed = b0restanchor{activevolume};
        options.tag = [checkregImages{activevolume},' & ',b0restanchor{activevolume}];
    else
        options.fixed = options.subj.coreg.anat.preop.(options.subj.AnchorModality);
        options.tag = [ea_getmodality(options.moving), ' & ', ea_getmodality(options.fixed)];
    end

    ea_show_coregistration(options);
end


% --- Executes on button press in normsettings.
function normsettings_Callback(hObject, eventdata, handles)
% hObject    handle to normsettings (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
normsettingsfunc = getappdata(handles.normsettings,'normsettingsfunc');
feval(normsettingsfunc, handles);


% --- Executes on button press in disapprovebutn.
function disapprovebutn_Callback(hObject, eventdata, handles)
% hObject    handle to disapprovebutn (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
% hObject    handle to approvebutn (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
ea_busyaction('on',handles.leadfigure,'coreg');

options = getappdata(handles.leadfigure,'options');

checkregImages = getappdata(handles.leadfigure,'checkregImages');
activevolume = getappdata(handles.leadfigure,'activevolume');
currvol = checkregImages{activevolume};

% Get coregistered anatomical pre-op images (exclude anchor)
preopCoregImages = struct2cell(options.subj.coreg.anat.preop);
preopCoregImages = preopCoregImages(2:end);

if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
    json = loadjson(options.subj.norm.log.method);
    if all(cellfun(@(f) ea_reglocked(options, f), preopCoregImages))
        json.approval = 0.5;
    else
        json.approval = 0;
    end

    savejson('', json, options.subj.norm.log.method);

elseif strcmp(options.subj.postopModality, 'CT') && strcmp(currvol, options.subj.coreg.anat.postop.tonemapCT)
    json = loadjson(options.subj.coreg.log.method);
    json.approval.CT = 0;
    savejson('', json, options.subj.coreg.log.method);

else
    json = loadjson(options.subj.coreg.log.method);
    modality = ea_getmodality(currvol);

    if ismember(currvol, preopCoregImages)
        try % Field might not exist.
            coregWasApproved = json.approval.(modality);
        catch
            coregWasApproved = 0;
        end

        json.approval.(modality) = 0;
        savejson('', json, options.subj.coreg.log.method);

        if coregWasApproved && isfile(options.subj.norm.log.method)
            json = loadjson(options.subj.norm.log.method);
            if isfield(json, 'approval') && json.approval==1
                % In this situation we had the normalization approved but the
                % coregistration is disapproved. This could lead to suboptimal
                % normalization when a multispectral normalization method is
                % used. Thus we set the normalization approval flag to 0.5.
                % This way, LeadDBS will redo the normalization when using
                % a multispectral method.
                warning('off', 'backtrace');
                warning('Normalization had been approved but pre-op coregistration is disapproved now. Lead-DBS will redo normalization when using a multispectral method.');
                warning('on', 'backtrace');
                json.approval = 0.5;
                savejson('', json, options.subj.norm.log.method);
            end
        end
    else
        json.approval.(modality) = 0;
        savejson('', json, options.subj.coreg.log.method);
    end
end

if ismac
    system(['xattr -wx com.apple.FinderInfo "0000000000000000000C00000000000000000000000000000000000000000000" ', ea_path_helper(currvol)]);
end

b0restanchor = getappdata(handles.leadfigure,'b0restanchor');
if ~isempty(b0restanchor{activevolume})
    thisrest = strrep(ea_stripext(b0restanchor{activevolume}),'mean','r');
    ea_cleandownstream(directory,thisrest)
end

checkregImages = getappdata(handles.leadfigure,'checkregImages');
activevolume = getappdata(handles.leadfigure,'activevolume');

if activevolume == length(checkregImages)
    close(handles.leadfigure);
    return
else
    activevolume = activevolume+1;
end

setappdata(handles.leadfigure, 'activevolume', activevolume);
ea_mrcview(handles);
try
    title = get(handles.leadfigure, 'Name');
    ea_busyaction('off',handles.leadfigure,'coreg');
    set(handles.leadfigure, 'Name', title);
end


% --- Executes on button press in back.
function back_Callback(hObject, eventdata, handles)
% hObject    handle to back (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
ea_busyaction('on', handles.leadfigure, 'coreg');

activevolume = getappdata(handles.leadfigure, 'activevolume');

if activevolume==1
    ea_busyaction('off',handles.leadfigure, 'coreg');
    return
else
    activevolume = activevolume-1;
    setappdata(handles.leadfigure, 'activevolume', activevolume);
end

ea_mrcview(handles);
title = get(handles.leadfigure, 'Name');
ea_busyaction('off', handles.leadfigure, 'coreg');
set(handles.leadfigure, 'Name', title);


% --- Executes on button press in refreshview.
function refreshview_Callback(hObject, eventdata, handles)
% hObject    handle to refreshview (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

ea_busyaction('on',handles.leadfigure,'coreg');

options = getappdata(handles.leadfigure, 'options');

checkregImages = getappdata(handles.leadfigure, 'checkregImages');
activevolume = getappdata(handles.leadfigure, 'activevolume');
currvol = checkregImages{activevolume};

anchorImage = options.subj.coreg.anat.preop.(options.subj.AnchorModality);

if strcmp(currvol, options.subj.norm.anat.preop.(options.subj.AnchorModality))
     % Create checkreg fig
    fprintf('\nRegenerating checkreg figure...\n\n');
    ea_gencheckregfigs(options, 'norm');

elseif strcmp(options.subj.postopModality, 'CT') && strcmp(currvol, options.subj.coreg.anat.postop.tonemapCT)
    % Create checkreg fig
    fprintf('\nRegenerating checkreg figure...\n\n');
    ea_gencheckregpair(currvol, anchorImage, options.subj.coreg.checkreg.postop.tonemapCT);
else
    b0restanchor = getappdata(handles.leadfigure,'b0restanchor');
    if ~isempty(b0restanchor{activevolume})
       anchorImage = b0restanchor{activevolume};
    end

    session = regexp(currvol, '(?<=_ses-)(preop|postop)', 'match', 'once');
    modality = ea_getmodality(currvol);

    % Create checkreg fig
    fprintf('\nRegenerating checkreg figure...\n\n');
    ea_gencheckregpair(currvol, anchorImage, options.subj.coreg.checkreg.(session).(modality));
end

ea_mrcview(handles);
title = get(handles.leadfigure, 'Name');
ea_busyaction('off', handles.leadfigure, 'coreg');
set(handles.leadfigure, 'Name', title);


% --- Executes on button press in checkatl.
function checkatl_Callback(hObject, eventdata, handles)
% hObject    handle to checkatl (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
options=getappdata(handles.leadfigure,'options');

ea_checkstructures(options);


% --- Executes on button press in openpatientdir.
function openpatientdir_Callback(hObject, eventdata, handles)
% hObject    handle to openpatientdir (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
options = getappdata(handles.leadfigure, 'options');
ea_opendir(options.subj.subjDir);


% --- Executes on selection change in substitute.
function substitute_Callback(hObject, eventdata, handles)
% hObject    handle to substitute (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: contents = cellstr(get(hObject,'String')) returns substitute contents as cell array
%        contents{get(hObject,'Value')} returns selected item from substitute
handles.anchormod.String = regexp(handles.substitute.String{handles.substitute.Value}, '(?<=")(\w+)(?=")', 'match', 'once');


% --- Executes during object creation, after setting all properties.
function substitute_CreateFcn(hObject, eventdata, handles)
% hObject    handle to substitute (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: popupmenu controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end
