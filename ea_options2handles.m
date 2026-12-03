function ea_options2handles(options,handles)

if  isempty(handles.patientlist.Data.subjId) || isempty(handles.patientlist.Selection) || ~isfield(options, 'modality')
    arrayfun(@(x) set(x, 'Enable', 'off'), handles.registrationtab.Children);
    arrayfun(@(x) set(x, 'Enable', 'off'), handles.localizationtab.Children);
    arrayfun(@(x) set(x, 'Enable', 'off'), handles.optionaltab.Children);
    set(handles.overwriteapproved, 'Enable', 'off');
elseif options.modality == 3
    arrayfun(@(x) set(x, 'Enable', 'on'), handles.registrationtab.Children);
    set(handles.coregctmethod, 'Enable', 'off');
    set(handles.scrf, 'Enable', 'off');
    set(handles.scrfmask, 'Enable', 'off');
    arrayfun(@(x) set(x, 'Enable', 'off'), handles.localizationtab.Children);
    arrayfun(@(x) set(x, 'Enable', 'on'), handles.optionaltab.Children);
    set(handles.overwriteapproved, 'Enable', 'on');
else
    arrayfun(@(x) set(x, 'Enable', 'on'), handles.registrationtab.Children);
    arrayfun(@(x) set(x, 'Enable', 'on'), handles.localizationtab.Children);
    arrayfun(@(x) set(x, 'Enable', 'on'), handles.optionaltab.Children);
    set(handles.overwriteapproved, 'Enable', 'on');
end

if isfield(options, 'coregct')
    if ~isfield(options.coregct, 'method') || isempty(options.coregct.method)
        index = [];
    else
        index = find(ismember(handles.coregctmethod.String, options.coregct.method), 1);
    end

    if ~isempty(index)
        set(handles.coregctmethod, 'Value', index);
    else
        set(handles.coregctmethod, 'Value', 1);
    end
end

if isfield(options, 'normalize')
    if ~isfield(options.normalize, 'method') || isempty(options.normalize.method)
        index = [];
    else
        index = find(ismember(handles.normmethod.String, options.normalize.method), 1);
    end

    if ~isempty(index)
        set(handles.normmethod,'Value',index);
    else
        set(handles.normmethod,'Value',1);
    end
end

if isfield(handles, 'normsettings') && isfield(handles, 'normmethod')
    ea_normsettings(handles, 'normmethod');
end

if isfield(options, 'modality')
    set(handles.MRCT,'Value',options.modality);
end

if isfield(options, 'sides')
    for i=1:15
        if ismember(i,options.sides)
            set(handles.(['side', num2str(i)]), 'Value', 1);
        else
            set(handles.(['side', num2str(i)]), 'Value', 0);
        end
    end
end

if isfield(options, 'automask') && options.automask
    set(handles.maskwindow_txt,'String','auto')
elseif isfield(options, 'maskwindow') && ~isempty(options.maskwindow)
    set(handles.maskwindow_txt,'String',num2str(options.maskwindow));
end

if isfield(options, 'entrypoint')
    set(handles.targetpopup, 'Value', find(ismember(handles.targetpopup.String, options.entrypoint)));
else
    set(handles.targetpopup, 'Value', 1);
end

if isfield(options, 'elmodel')
    if strcmpi(options.elmodel, 'SEEG')
        % SEEG does not use the DBS electrode-model dropdown

    else
        value = find(ismember(handles.electrode_model_popup.String, ...
            options.elmodel));

        if ~isempty(value)
            set(handles.electrode_model_popup, 'Value', value);
        else
            ea_cprintf('CmdWinWarnings', 'Specified electrode not found: %s\n', options.elmodel);
        end
    end
end

if isfield(options, 'atlasset')
    value = find(ismember(handles.atlassetpopup.String, options.atlasset));
    if ~isempty(value)
        set(handles.atlassetpopup, 'Value',  value);
    else
        ea_cprintf('CmdWinWarnings', 'Specified atlas not found: %s\n', options.atlasset);
    end
end

% SEEG / reconstruction method state
isSEEG = false;

% Read the saved SEEG flag directly from this patient's uiprefs
try
    bids = getappdata(handles.leadfigure, 'bids');
    subjId = getappdata(handles.leadfigure, 'subjId');

    if isscalar(subjId)
        uiprefsFile = bids.getPrefs(subjId{1}, 'uiprefs', 'mat');

        if isfile(uiprefsFile)
            prefs = load(uiprefsFile);

            if isfield(prefs, 'seeg')
                isSEEG = logical(prefs.seeg);
            end
        end
    end
end

if isSEEG
    % Saved SEEG patient: LeGUI only
    set(handles.SEEGCheckBox, 'Value', 1);
else
    set(handles.SEEGCheckBox, 'Value', 0);
end

% Setup of recon related controls goes to ea_switchctmr
