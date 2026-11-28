function bound = ea_bind_toggle_rightclick(fig, toggleH, callbackSpec)
% Bind a right-click callback to a toolbar uitoggletool handle.
%
% Uses findjobj on Java-based figures (< R2025a) and a self-deleting
% off-canvas uihtml bootstrap with MessageService on web-based figures
% (R2025a+).

bound = false;
if isempty(fig) || ~isgraphics(fig) || ~strcmp(fig.Visible, 'on')
    return;
end
if isempty(toggleH) || ~isgraphics(toggleH)
    return;
end

if isMatlabVer('<', [25, 1])
    jtoggle = findjobj(toggleH);
    set(jtoggle, 'MouseReleasedCallback', @(src, evt) javaRightClick(src, evt, callbackSpec));
    bound = true;
    return;
end

try
    if ~isappdata(fig, 'ea_toggle_rc_installed')
        chan = ['/leaddbs/toggle_rc/', char(matlab.lang.internal.uuid())];
        sub = message.subscribe(chan, @(id) dispatchRightClick(fig, id));
        addlistener(fig, 'ObjectBeingDestroyed', @(~, ~) message.unsubscribe(sub));

        % Use a temporary off-canvas uihtml to register a contextmenu
        % listener in the host window, then immediately delete the uihtml
        % so figure printing/export (print / export_fig) remains unaffected.
        h = uihtml(fig, 'Position', [-10 -10 1 1], 'HandleVisibility', 'off', ...
            'Data', chan, 'HTMLEventReceivedFcn', @(src, ~) delete(src));
        h.HTMLSource = [ ...
            '<!DOCTYPE html><html><head><script>', ...
            'function setup(htmlComponent) {', ...
            '  let el = window.frameElement, curWin = window.parent, figEl = null, hostWin = null;', ...
            '  while (curWin) {', ...
            '    while (el) {', ...
            '      if (el.classList && el.classList.contains("gbtFigureLayoutContainer")) {', ...
            '        figEl = el; hostWin = curWin; break;', ...
            '      }', ...
            '      el = el.parentElement;', ...
            '    }', ...
            '    if (figEl) break;', ...
            '    try { el = curWin.frameElement; curWin = curWin.parent; if (!el) break; } catch (e) { break; }', ...
            '  }', ...
            '  if (hostWin && figEl) {', ...
            '    const jsBody = "require([''mw-messageservice/MessageService''], function(ms) {" +', ...
            '      "const onCtx = function(e) {" +', ...
            '        "if (!figEl.isConnected) { document.removeEventListener(''contextmenu'', onCtx, true); return; }" +', ...
            '        "const btn = e.target.closest && e.target.closest(''.gbtToggleTool'');" +', ...
            '        "if (btn && figEl.contains(btn) && window.dijit && dijit.byNode(btn)) {" +', ...
            '          "e.preventDefault(); e.stopPropagation();" +', ...
            '          "ms.publish(chan, dijit.byNode(btn).dataTag);" +', ...
            '        "}" +', ...
            '      "};" +', ...
            '      "document.addEventListener(''contextmenu'', onCtx, true);" +', ...
            '    "});";', ...
            '    const install = new hostWin.Function("figEl", "chan", jsBody);', ...
            '    install(figEl, htmlComponent.Data);', ...
            '  }', ...
            '  htmlComponent.sendEventToMATLAB("Done", 1);', ...
            '}', ...
            '</script></head><body></body></html>'];
        setappdata(fig, 'ea_toggle_rc_installed', true);
    end

    entries = getappdata(fig, 'ea_toggle_rc_entries');
    if isempty(entries)
        entries = {};
    end

    % Prune deleted handles and update existing entry if re-bound.
    keep = true(1, numel(entries));
    updated = false;
    for k = 1:numel(entries)
        if ~isgraphics(entries{k}{1})
            keep(k) = false;
        elseif entries{k}{1} == toggleH
            entries{k}{2} = callbackSpec;
            updated = true;
        end
    end
    entries = entries(keep);
    if ~updated
        entries{end+1} = {toggleH, callbackSpec};
    end
    setappdata(fig, 'ea_toggle_rc_entries', entries);
    bound = true;
catch
    % Fail gracefully if undocumented web figure internals change.
end
end


function javaRightClick(src, evt, callbackSpec)
if evt.getButton() == 3
    invokeCallback(callbackSpec, src, evt);
end
end


function dispatchRightClick(fig, targetId)
if ~isgraphics(fig)
    return;
end
entries = getappdata(fig, 'ea_toggle_rc_entries');
if isempty(entries)
    return;
end
targetId = char(targetId);
[lwMsg, lwId] = lastwarn;
warnState = warning('off', 'MATLAB:structOnObject');
cleanupWarn = onCleanup(@() restoreWarningState(warnState, lwMsg, lwId));
for k = 1:numel(entries)
    toggleH = entries{k}{1};
    if isgraphics(toggleH)
        tc = struct(toggleH).Controller;
        if ~isempty(tc)
            vm = struct(tc).ViewModel;
            if ~isempty(vm) && strcmp(char(vm.Id), targetId)
                clear cleanupWarn
                invokeCallback(entries{k}{2}, toggleH, []);
                return;
            end
        end
    end
end
end


function restoreWarningState(warnState, lwMsg, lwId)
warning(warnState);
lastwarn(lwMsg, lwId);
end


function invokeCallback(callbackSpec, src, evt)
if iscell(callbackSpec)
    feval(callbackSpec{1}, src, evt, callbackSpec{2:end});
elseif isa(callbackSpec, 'function_handle')
    callbackSpec(src, evt);
end
end
