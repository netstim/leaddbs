function ea_busyaction(varargin)
% function displays or hides a spinning wheel on top right corner (default)
% of figure.

if isa(varargin{2}, 'matlab.ui.control.Image')
    switch varargin{1}
        case 'on'
            varargin{2}.ImageSource = fullfile(ea_getearoot, 'icons', 'busy.gif');
            varargin{2}.Tooltip = 'Busy';
            varargin{2}.Visible = 'on';
        case 'off'
            varargin{2}.ImageSource = fullfile(ea_getearoot, 'icons', 'idle.png');
            varargin{2}.Tooltip = 'Idle';
            varargin{2}.Visible = 'on';
        case 'del'
            varargin{2}.ImageSource = fullfile(ea_getearoot, 'icons', 'idle.png');
            varargin{2}.Tooltip = 'Idle';
            varargin{2}.Visible = 'off';
    end
    drawnow;
    return;
end

% For figure handles
try
    onoff = varargin{1};
    fighandle = varargin{2};

    if isempty(fighandle) || ~ishghandle(fighandle)
        return;
    end

    sz = getpixelposition(fighandle);
    isPresetPos = false;

    if nargin > 2
        pos = varargin{3};
    else
        pos = [sz(3)-80-10 sz(4)-10-80 50 50];
    end

    if ischar(pos) || (isstring(pos) && isscalar(pos))
        isPresetPos = true;
        switch char(pos)
            case {'dbs', 'lead'}
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Lead DBS (busy...)';
                offfigtit = 'Lead DBS';
            case 'coreg'
                pos = [sz(3)-50-2 sz(4)-42-2 50 50];
                onfigtit = 'Check Coregistration (busy...)';
                offfigtit = 'Check Coregistration';
            case 'anatomy'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Lead Anatomy (busy...)';
                offfigtit = 'Lead Anatomy';
            case 'mapper'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Lead Connectome Mapper (busy...)';
                offfigtit = 'Lead Connectome Mapper';
            case 'connectome'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Lead Connectome (busy...)';
                offfigtit = 'Lead Connectome';
            case 'predict'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Lead Predict (busy...)';
                offfigtit = 'Lead Predict';
            case 'acpc'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'ACPC/MNI-space conversions (busy...)';
                offfigtit = 'ACPC/MNI-space conversions';
            case 'group'
                pos = [sz(3)-50-5 sz(4)-50 50 50];
                onfigtit = 'Lead Group Analysis (busy...)';
                offfigtit = 'Lead Group Analysis';
            case 'reco'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Manual reconstruction (busy...)';
                offfigtit = 'Manual reconstruction';
            case 'stim'
                pos = [sz(3)-50 sz(4)-39 50 50];
                onfigtit = 'Stimulation Parameters (busy...)';
                offfigtit = 'Stimulation Parameters';
            case 'wavelet'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Wavelet-Based Image Fusion (busy...)';
                offfigtit = 'Wavelet-Based Image Fusion';
            case 'normcheck'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
            case 'normcheckstructures'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Check registration of specific structures (busy...)';
                offfigtit = 'Check registration of specific structures';
            case 'trajectory'
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
                onfigtit = 'Edit Trajectory (busy...)';
                offfigtit = 'Edit Trajectory';
            otherwise
                pos = [sz(3)-50-2 sz(4)-50-2 50 50];
        end
    end

    useWebSpinner = isMatlabVer('>=', [25, 1]) || matlab.ui.internal.isUIFigure(fighandle);

    switch onoff
        case 'on'
            if ~exist('onfigtit','var')
                figtit = get(fighandle,'Name');
                if ~endsWith(figtit, ' (busy...)')
                    set(fighandle,'Name',[figtit,' (busy...)']);
                end
            else
                set(fighandle,'Name',onfigtit);
            end

            if useWebSpinner
                imgSz = min([26, 26], pos(3:4));
                imgPos = [pos(1) + round((pos(3) - imgSz(1)) / 2), ...
                          pos(2) + round((pos(4) - imgSz(2)) / 2), ...
                          imgSz];
                if isPresetPos
                    imgPos(1) = min(imgPos(1), sz(3) - imgSz(1) - 6);
                    imgPos(2) = min(imgPos(2), sz(4) - imgSz(2) - 6);
                end

                spinner = getappdata(fighandle, 'spinner');
                if isempty(spinner) || ~isa(spinner, 'matlab.ui.control.Image') || ~isvalid(spinner)
                    spinner = uiimage(fighandle);
                end
                spinner.Position = imgPos;
                spinner.ImageSource = fullfile(ea_getearoot, 'icons', 'busy.gif');
                spinner.Tooltip = 'Busy';
                spinner.Visible = 'on';
                setappdata(fighandle, 'spinner', spinner);
            else
                spinner = getappdata(fighandle, 'spinner');
                spinnerContainer = getappdata(fighandle, 'spinnerContainer');
                if isempty(spinner)
                    iconsClassName = 'com.mathworks.widgets.BusyAffordance$AffordanceSize';
                    iconsSizeEnums = javaMethod('values',iconsClassName);
                    SIZE_32x32 = iconsSizeEnums(2);  % (1) = 16x16,  (2) = 32x32
                    spinner = com.mathworks.widgets.BusyAffordance(SIZE_32x32, 'Busy');  % icon, label
                    spinner.getComponent.setBackground(java.awt.Color(1, 1, 1));
                    spinner.setPaintsWhenStopped(true);  % default = false
                    spinner.useWhiteDots(false);         % default = false (true is good for dark backgrounds)
                end
                if isempty(spinnerContainer) || ~ishghandle(spinnerContainer)
                    [~, spinnerContainer] = ea_javacomponent(spinner.getComponent, pos, fighandle);
                else
                    set(spinnerContainer, 'Position', pos, 'Visible', 'on');
                end
                spinner.setBusyText('Busy');
                spinner.start;

                setappdata(fighandle, 'spinner', spinner);
                setappdata(fighandle, 'spinnerContainer', spinnerContainer);
            end

            % lock mouse pointer in non-dev environment:
            prefs = ea_prefs;
            if ~prefs.env.dev
                set(fighandle, 'Pointer', 'watch');
            end

            drawnow;

        case 'off'
            if ~exist('offfigtit','var')
                figtit = get(fighandle,'Name');
                set(fighandle,'Name',strrep(figtit,' (busy...)', ''));
            else
                set(fighandle,'Name',offfigtit);
            end

            spinner = getappdata(fighandle, 'spinner');
            if useWebSpinner
                if ~isempty(spinner) && isa(spinner, 'matlab.ui.control.Image') && isvalid(spinner)
                    spinner.ImageSource = fullfile(ea_getearoot, 'icons', 'idle.png');
                    spinner.Tooltip = 'Idle';
                    spinner.Visible = 'on';
                end
            else
                if ~isempty(spinner)
                    spinner.stop;
                    spinner.setBusyText('Idle');
                end
            end

            % change mousewheel, too:
            set(fighandle, 'Pointer', 'arrow');
            drawnow;

            disp('** Process done.');

        case 'del'
            if ~exist('offfigtit','var')
                figtit = get(fighandle,'Name');
                set(fighandle,'Name',strrep(figtit,' (busy...)', ''));
            else
                set(fighandle,'Name',offfigtit);
            end

            spinner = getappdata(fighandle, 'spinner');
            if useWebSpinner
                if ~isempty(spinner) && isa(spinner, 'matlab.ui.control.Image') && isvalid(spinner)
                    delete(spinner);
                end
                setappdata(fighandle, 'spinner', []);
            else
                spinnerContainer = getappdata(fighandle, 'spinnerContainer');
                if ~isempty(spinner)
                    spinner.stop;
                    spinner.setBusyText('Idle');
                    spinner.getComponent.setBackground(java.awt.Color(0,0,0));
                    spinner.getComponent.setVisible(false);
                end
                if ~isempty(spinnerContainer) && ishghandle(spinnerContainer)
                    delete(spinnerContainer);
                end
                setappdata(fighandle, 'spinner', []);
                setappdata(fighandle, 'spinnerContainer', []);
            end

            % change mousewheel, too:
            set(fighandle, 'Pointer', 'arrow');
            drawnow;
            disp('** Process done.');
    end
end
