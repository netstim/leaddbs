function ea_synctree(target)
% Synchronize Atlas Control checkbox tree and surfaces from toolbar toggles.

if nargin < 1 || isempty(target)
    return
end

app = [];
if isa(target, 'ea_atlasselect')
    app = target;
elseif isstruct(target) && isfield(target, 'atlasselect')
    if isa(target.atlasselect, 'ea_atlasselect')
        app = target.atlasselect;
    elseif isgraphics(target.atlasselect)
        app = getappdata(target.atlasselect, 'app');
    end
elseif isgraphics(target)
    app = getappdata(target, 'app');
end

if ~isempty(app) && isvalid(app)
    app.syncFromToggles();
end
