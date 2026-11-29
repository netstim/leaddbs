function fig = ea_isolated_figure(varargin)
% Create a classic MATLAB figure hosted in an isolated CEF window on R2025a+.
%
% On MATLAB R2025a and later with Desktop enabled, standard figures use
% DivFigurePlatformHost by default, which does not expose an independent
% CEF webwindow for native OS file drag-and-drop. Setting the transient
% ForceIndependentlyHostedFigures flag on groot while temporarily disabling
% ScalableIndependentlyHostedFigures routes this figure directly to a
% standalone CEFFigurePlatformHost webwindow (instead of a shared factory
% popup proxy) without affecting subsequent figures.

if isMatlabVer('<', [25, 1]) || isHiddenRequest(varargin{:})
    fig = figure(varargin{:});
    return;
end

cleanupScalable = [];
try
    prevScalable = feature('ScalableIndependentlyHostedFigures', 0);
    cleanupScalable = onCleanup(@() restoreScalableFeature(prevScalable));
catch
    % Feature flag may not exist on all MATLAB releases.
end

cleanupProp = [];
try
    if ~isprop(groot, 'ForceIndependentlyHostedFigures')
        p = addprop(groot, 'ForceIndependentlyHostedFigures');
        p.Transient = true;
        p.Hidden = true;
        cleanupProp = onCleanup(@() safeDeleteProp(p));
    end
catch
    % Fall back to a regular figure if groot does not allow dynamic props.
end

fig = figure(varargin{:});

if strcmpi(fig.Visible, 'on') && (~isempty(cleanupProp) || ~isempty(cleanupScalable))
    % Ensure FigureController and standalone CEF webwindow are instantiated
    % before restoring the transient flags.
    for k = 1:60
        drawnow;
        if isHostReady(fig)
            break;
        end
        pause(0.02);
    end
end

if ~isempty(cleanupProp)
    delete(cleanupProp);
end
if ~isempty(cleanupScalable)
    delete(cleanupScalable);
end
end


function tf = isHiddenRequest(varargin)
tf = false;
for i = 1:2:(numel(varargin) - 1)
    key = varargin{i};
    if (ischar(key) || (isstring(key) && isscalar(key))) && strcmpi(key, 'Visible')
        val = varargin{i + 1};
        if (ischar(val) || isstring(val)) && strcmpi(val, 'off')
            tf = true;
        elseif (islogical(val) || isnumeric(val)) && isscalar(val) && ~logical(val)
            tf = true;
        end
    end
end
end


function tf = isHostReady(fig)
tf = false;
ws = warning('off', 'all');
warnCleanup = onCleanup(@() warning(ws));
try
    sfig = struct(fig);
    if isfield(sfig, 'Controller') && ~isempty(sfig.Controller)
        sc = struct(sfig.Controller);
        if isfield(sc, 'PlatformHost') && ~isempty(sc.PlatformHost)
            sph = struct(sc.PlatformHost);
            if ~isfield(sph, 'CEF')
                % Headless or non-CEF host: no CEF window will be created.
                tf = true;
            elseif isa(sph.CEF, 'matlab.internal.cef.webwindow') && sph.CEF.isWindowValid
                tf = true;
            end
        end
    end
catch
    tf = false;
end
end


function restoreScalableFeature(prevVal)
try
    feature('ScalableIndependentlyHostedFigures', prevVal);
catch
end
end


function safeDeleteProp(p)
if ~isempty(p) && isvalid(p)
    delete(p);
end
end
