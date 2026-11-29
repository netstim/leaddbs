function dndobj = ea_bind_dragndrop(target, DropFileFcn, DropStringFcn)
% Bind MATLAB uicontrol or figure with drag-and-drop events.
%
% Uses Java dndcontrol on Java-based figures (< R2025a) and CEF webwindow
% drag-and-drop plus MessageService on isolated figures in R2025a+.

dndobj = [];

if nargin < 2
    DropFileFcn = [];
end
if nargin < 3
    DropStringFcn = [];
end

if isempty(target) || ~ishghandle(target)
    return;
end

if isMatlabVer('>=', [25, 1])
    if isa(target, 'matlab.ui.Figure')
        dndobj = bindCefFigureDragDrop(target, DropFileFcn, DropStringFcn);
    end
    return;
end

% Legacy Java figure / uicontrol path (< R2025a)
if isa(target, 'matlab.ui.Figure')
    target = ea_getJavaContentPane(target);
end

dndcontrol.initJava();
dndobj = dndcontrol(target);

if ~isempty(DropFileFcn)
    dndobj.DropFileFcn = DropFileFcn;
end

if ~isempty(DropStringFcn)
    dndobj.DropStringFcn = DropStringFcn;
end
end


function dndobj = bindCefFigureDragDrop(fig, dropFileFcn, dropStringFcn)
dndobj = [];

if ~strcmpi(fig.Visible, 'on')
    return;
end

try
    cef = resolveCefWebWindow(fig);
    if isempty(cef)
        return;
    end

    % Clean up any previous subscription or retry timer on this figure
    prevSub = getappdata(fig, 'ea_dnd_sub');
    if ~isempty(prevSub)
        safeUnsubscribe(prevSub);
    end
    prevTimer = getappdata(fig, 'ea_dnd_retry_timer');
    safeDeleteTimer(prevTimer);
    prevListener = getappdata(fig, 'ea_dnd_destroy_listener');
    if ~isempty(prevListener) && isvalid(prevListener)
        delete(prevListener);
    end

    setappdata(fig, 'ea_dnd_pending_files', {});
    cef.FileDragDropCallback = @(~, draggedFiles) setappdata(fig, 'ea_dnd_pending_files', cellstr(draggedFiles));
    cef.enableDragAndDropAll();

    channel = ['/ea_fig_dnd/', char(matlab.lang.internal.uuid)];
    sub = message.subscribe(channel, @(msg) handleCefDropMessage(fig, msg, dropFileFcn, dropStringFcn));
    destroyListener = addlistener(fig, 'ObjectBeingDestroyed', @(~, ~) cleanupFigureDnd(fig, sub));

    setappdata(fig, 'ea_dnd_sub', sub);
    setappdata(fig, 'ea_dnd_destroy_listener', destroyListener);

    js = buildCefDropScript(channel);

    % Re-inject drop listeners automatically if the CEF page finishes loading later.
    prevPageLoadFcn = cef.PageLoadFinishedCallback;
    cef.PageLoadFinishedCallback = @(src, evt) onCefPageLoaded(src, evt, prevPageLoadFcn, cef, js);

    installed = false;
    for k = 1:20
        if tryInstallCefDropScript(cef, js)
            installed = true;
            break;
        end
        pause(0.03);
        drawnow;
    end

    if ~installed
        % When invoked inside nested UI callbacks (e.g., App Designer button
        % callbacks), AMD modules in the new CEF window may finish loading
        % only after the current callback yields. Retry asynchronously.
        retryTimer = timer( ...
            'ExecutionMode', 'fixedSpacing', ...
            'Period', 0.1, ...
            'TasksToExecute', 50, ...
            'ObjectVisibility', 'off', ...
            'TimerFcn', @(tmr, ~) retryInstallTimerFcn(tmr, fig, cef, js), ...
            'StopFcn', @(tmr, ~) safeDeleteTimer(tmr));
        setappdata(fig, 'ea_dnd_retry_timer', retryTimer);
        start(retryTimer);
    end

    dndobj = struct('Channel', channel, 'Target', fig);
catch
    % Gracefully skip drag-and-drop if internal CEF hooks are unavailable.
    dndobj = [];
end
end


function js = buildCefDropScript(channel)
js = sprintf([ ...
    '(function(){', ...
    '  if (typeof window.require !== "function") return false;', ...
    '  window.__eaDndChannel = "%s";', ...
    '  try {', ...
    '    if (window.cefclient && typeof window.cefclient.sendMessage === "function") {', ...
    '      window.cefclient.sendMessage("enable-dragndrop-all");', ...
    '    }', ...
    '  } catch (err) {}', ...
    '  if (window.__eaDndInstalled) return true;', ...
    '  window.__eaDndInstalled = true;', ...
    '  function acceptDrag(e) {', ...
    '    e.preventDefault();', ...
    '    e.stopPropagation();', ...
    '    e.stopImmediatePropagation();', ...
    '    if (e.dataTransfer) {', ...
    '      try { e.dataTransfer.effectAllowed = "all"; } catch (err) {}', ...
    '      try { e.dataTransfer.dropEffect = "copy"; } catch (err) {}', ...
    '    }', ...
    '  }', ...
    '  window.addEventListener("dragenter", acceptDrag, true);', ...
    '  window.addEventListener("dragover", acceptDrag, true);', ...
    '  window.addEventListener("drop", function(e){', ...
    '    e.preventDefault();', ...
    '    e.stopPropagation();', ...
    '    e.stopImmediatePropagation();', ...
    '    var ch = window.__eaDndChannel;', ...
    '    if (!ch) return;', ...
    '    var hasFiles = !e.dataTransfer || !e.dataTransfer.types || ', ...
    '      Array.from(e.dataTransfer.types).indexOf("Files") !== -1;', ...
    '    var files = (hasFiles && window.cefclient && window.cefclient.fileDragList)', ...
    '      ? Array.from(window.cefclient.fileDragList) : [];', ...
    '    var text = "";', ...
    '    if (!hasFiles && e.dataTransfer) {', ...
    '      text = e.dataTransfer.getData("text/plain") || "";', ...
    '    }', ...
    '    require(["mw-messageservice/MessageService"], function(ms){', ...
    '      ms.publish(ch, {', ...
    '        hasFiles: Boolean(hasFiles),', ...
    '        files: files,', ...
    '        text: text,', ...
    '        x: Math.round(e.clientX || 0),', ...
    '        y: Math.round(e.clientY || 0)', ...
    '      });', ...
    '    });', ...
    '  }, true);', ...
    '  function getFigContainer() {', ...
    '    return document.querySelector(".gbtFigureLayoutContainer");', ...
    '  }', ...
    '  function isTextInput(el) {', ...
    '    if (!el || !el.tagName) return false;', ...
    '    var tag = el.tagName.toUpperCase();', ...
    '    return tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || Boolean(el.isContentEditable);', ...
    '  }', ...
    '  function focusFigContainer() {', ...
    '    if (isTextInput(document.activeElement)) return;', ...
    '    var c = getFigContainer();', ...
    '    if (c && document.activeElement !== c) {', ...
    '      try { c.focus({preventScroll: true}); } catch (err) { try { c.focus(); } catch (e2) {} }', ...
    '    }', ...
    '  }', ...
    '  focusFigContainer();', ...
    '  setTimeout(focusFigContainer, 50);', ...
    '  setTimeout(focusFigContainer, 200);', ...
    '  window.addEventListener("focus", focusFigContainer, true);', ...
    '  window.addEventListener("mousedown", function(){ setTimeout(focusFigContainer, 0); }, true);', ...
    '  window.addEventListener("mouseup", function(){ setTimeout(focusFigContainer, 0); }, true);', ...
    '  window.addEventListener("keydown", function(e){', ...
    '    var c = getFigContainer();', ...
    '    if (!c || isTextInput(document.activeElement)) return;', ...
    '    if (e.altKey && !e.ctrlKey && !e.metaKey && /^Digit[0-9]$/.test(e.code)) {', ...
    '      var d = e.code.slice(5);', ...
    '      if (e.key !== d) {', ...
    '        e.stopImmediatePropagation();', ...
    '        e.preventDefault();', ...
    '        focusFigContainer();', ...
    '        c.dispatchEvent(new KeyboardEvent("keydown", {', ...
    '          key: d, code: e.code, keyCode: 48 + Number(d), which: 48 + Number(d),', ...
    '          altKey: true, shiftKey: e.shiftKey, bubbles: true, cancelable: true', ...
    '        }));', ...
    '        return;', ...
    '      }', ...
    '    }', ...
    '    if (!document.activeElement || document.activeElement === document.body || ', ...
    '        document.activeElement === document.documentElement || !c.contains(document.activeElement)) {', ...
    '      e.stopImmediatePropagation();', ...
    '      focusFigContainer();', ...
    '      c.dispatchEvent(new KeyboardEvent("keydown", {', ...
    '        key: e.key, code: e.code, keyCode: e.keyCode, which: e.which,', ...
    '        altKey: e.altKey, ctrlKey: e.ctrlKey, shiftKey: e.shiftKey, metaKey: e.metaKey,', ...
    '        repeat: e.repeat, bubbles: true, cancelable: true', ...
    '      }));', ...
    '    }', ...
    '  }, true);', ...
    '  window.addEventListener("keyup", function(e){', ...
    '    var c = getFigContainer();', ...
    '    if (!c || isTextInput(document.activeElement)) return;', ...
    '    if (!document.activeElement || document.activeElement === document.body || ', ...
    '        document.activeElement === document.documentElement || !c.contains(document.activeElement)) {', ...
    '      e.stopImmediatePropagation();', ...
    '      focusFigContainer();', ...
    '      c.dispatchEvent(new KeyboardEvent("keyup", {', ...
    '        key: e.key, code: e.code, keyCode: e.keyCode, which: e.which,', ...
    '        altKey: e.altKey, ctrlKey: e.ctrlKey, shiftKey: e.shiftKey, metaKey: e.metaKey,', ...
    '        bubbles: true, cancelable: true', ...
    '      }));', ...
    '    }', ...
    '  }, true);', ...
    '  return true;', ...
    '})();'], channel);
end


function ok = tryInstallCefDropScript(cef, js)
ok = false;
try
    if ~isempty(cef) && isvalid(cef) && cef.isWindowValid
        cef.enableDragAndDropAll();
        res = cef.executeJS(js);
        ok = strcmp(strtrim(char(res)), 'true');
    end
catch
    ok = false;
end
end


function onCefPageLoaded(src, evt, prevFcn, cef, js)
if ~isempty(prevFcn)
    try
        feval(prevFcn, src, evt);
    catch
    end
end
tryInstallCefDropScript(cef, js);
end


function retryInstallTimerFcn(tmr, fig, cef, js)
if ~ishghandle(fig) || isempty(cef) || ~isvalid(cef) || ~cef.isWindowValid
    stop(tmr);
    return;
end
if tryInstallCefDropScript(cef, js)
    stop(tmr);
end
end


function cef = resolveCefWebWindow(fig)
cef = [];
for k = 1:60
    drawnow;
    ws = warning('off', 'all');
    warnCleanup = onCleanup(@() warning(ws));

    sfig = struct(fig);
    if isfield(sfig, 'Controller') && ~isempty(sfig.Controller)
        sc = struct(sfig.Controller);
        if isfield(sc, 'PlatformHost') && ~isempty(sc.PlatformHost)
            sph = struct(sc.PlatformHost);
            % Non-isolated desktop figures use DivFigurePlatformHost and have
            % no CEF field; return immediately without polling further.
            if ~isfield(sph, 'CEF')
                return;
            end
            if isa(sph.CEF, 'matlab.internal.cef.webwindow') && sph.CEF.isWindowValid
                cef = sph.CEF;
                return;
            end
        end
    end

    clear warnCleanup;
    pause(0.05);
end
end


function handleCefDropMessage(fig, msg, dropFileFcn, dropStringFcn)
if ~ishghandle(fig)
    return;
end

hasFiles = true;
if isfield(msg, 'hasFiles') && ~isempty(msg.hasFiles)
    hasFiles = logical(msg.hasFiles);
end

pendingFiles = getappdata(fig, 'ea_dnd_pending_files');
setappdata(fig, 'ea_dnd_pending_files', {});

jsFiles = {};
if isfield(msg, 'files') && ~isempty(msg.files)
    jsFiles = cellstr(msg.files);
end

files = {};
if hasFiles
    if ~isempty(pendingFiles)
        files = pendingFiles;
    else
        files = jsFiles;
    end
end

text = '';
if isfield(msg, 'text') && ~isempty(msg.text)
    text = char(msg.text);
end

x = 0;
y = 0;
if isfield(msg, 'x') && ~isempty(msg.x)
    x = double(msg.x);
end
if isfield(msg, 'y') && ~isempty(msg.y)
    y = double(msg.y);
end
loc = makeDropLocation(x, y);

% Defer callback execution briefly so the native OS/CEF drag session finishes
% cleanly before user callbacks open modal dialogs (e.g., ea_uisetcolor), and
% so errors are surfaced instead of swallowed by message.subscribe.
if ~isempty(files)
    if ~isempty(dropFileFcn)
        evt = struct('DropType', 'file', 'Data', {files(:)}, 'Location', loc);
        dispatchDropCallbackAsync(dropFileFcn, fig, evt);
    end
elseif ~isempty(text) && ~isempty(dropStringFcn)
    evt = struct('DropType', 'string', 'Data', text, 'Location', loc);
    dispatchDropCallbackAsync(dropStringFcn, fig, evt);
end
end


function dispatchDropCallbackAsync(cb, fig, evt)
tmr = timer( ...
    'ExecutionMode', 'singleShot', ...
    'StartDelay', 0.02, ...
    'ObjectVisibility', 'off', ...
    'TimerFcn', @(~, ~) invokeDropCallback(cb, fig, evt), ...
    'StopFcn', @(t, ~) safeDeleteTimer(t));
start(tmr);
end


function invokeDropCallback(cb, fig, evt)
if ~ishghandle(fig)
    return;
end
try
    feval(cb, fig, evt);
catch ME
    fprintf(2, '%s\n', getReport(ME, 'extended'));
end
end


function loc = makeDropLocation(x, y)
if usejava('jvm')
    loc = java.awt.Point(round(x), round(y));
else
    loc = struct('X', round(x), 'Y', round(y), ...
        'getX', @() round(x), 'getY', @() round(y));
end
end


function cleanupFigureDnd(fig, sub)
safeUnsubscribe(sub);
try
    if ishghandle(fig)
        tmr = getappdata(fig, 'ea_dnd_retry_timer');
        safeDeleteTimer(tmr);
    end
catch
end
end


function safeDeleteTimer(tmr)
if ~isempty(tmr) && isa(tmr, 'timer') && isvalid(tmr)
    ws = warning('off', 'all');
    warnCleanup = onCleanup(@() warning(ws));
    try
        if strcmpi(tmr.Running, 'on')
            stop(tmr);
        end
    catch
    end
    try
        delete(tmr);
    catch
    end
end
end


function safeUnsubscribe(sub)
try
    message.unsubscribe(sub);
catch
end
end
