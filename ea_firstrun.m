function ea_firstrun(handles,options)

% check if a newer version is available (24h local cache + async background refresh)
local = ea_getvsn('local', 1);
if strcmp(local, 'Unknown')
    ea_apply_update_btn(handles, true);
elseif ~isdeployed
    cacheFile = fullfile(ea_prefsdir, 'ea_vsn_cache.json');
    vcheck = false;
    needRefresh = true;

    if isfile(cacheFile)
        try
            c = jsondecode(fileread(cacheFile));
            webNum = NaN;
            if isfield(c, 'webVersion') && ~isempty(c.webVersion)
                webNum = ea_parse_vsn_num(c.webVersion);
                if ~isnan(webNum)
                    vcheck = (local < webNum);
                end
            end
            if ~isnan(webNum) && local <= webNum && ...
                    isfield(c, 'checkedAtEpoch') && isnumeric(c.checkedAtEpoch) && isscalar(c.checkedAtEpoch)
                nowEpoch = posixtime(datetime('now', 'TimeZone', 'UTC'));
                if (nowEpoch - c.checkedAtEpoch) >= 0 && (nowEpoch - c.checkedAtEpoch) < 86400
                    needRefresh = false;
                end
            end
        catch
        end
    end

    ea_apply_update_btn(handles, vcheck);

    if needRefresh
        ea_schedule_async_vsn_check(handles, local, cacheFile);
    end
end

% if ~strcmp(handles.prod, 'dbs_connectome')
%     ea_schedule_async_stats(handles.prod);
% end

if ~isfield(options.prefs,'firstrun') % first run.
    fprintf(['Welcome to LEAD-DBS.\n \n',...
        'This seems to be your first run of the toolbox.\n\n',...
        'Check out the online manual at https://netstim.gitbook.io/leaddbs \n \n',...
        'Join our Slack community at https://www.lead-dbs.org/slack-invite \n \n',...
        'We hope that you enjoy using the Lead-DBS toolbox. \n \n',...
        'Any suggestions are more than welcome (andreas.horn@charite.de). \n'
        ]);

    if isdeployed % init .json file. This file has preferences that depend on directories
        fid = fopen([ea_getearoot,'common',filesep,'ea_prefs_default.json'],'wt');
        fwrite(fid, jsonencode(ea_prefs_default('')), 'char'); fclose(fid);
    end

    copyfile([ea_getearoot,'common',filesep,'ea_prefs_default', ea_prefsext], ea_prefspath(ea_prefsext), 'f');

    ea_setprefs('firstrun', 'off', 'user');

    if ~isdeployed && ismac
        ea_clear_xattr;
    end

    % check dataset isntallation
    if ~exist([ea_space,'bb.nii'], 'file')
        ea_cprintf('CmdWinWarnings', ['\nIt seems that you don''t have LEAD dataset installed.\n' ...
                 'You can either install it via ''Install'' --> ''Redownload Data Files'' menu,\n' ...
                 'or download it from https://www.lead-dbs.org/release/download.php?id=data_pcloud or\n' ...
                 'https://www.lead-dbs.org/release/download.php?id=data_onedrive and then extract it into LEAD folder.\n\n']);

        msg = sprintf(['It seems that you don''t have LEAD dataset installed.\nDo you wish to download it now?\n' ...
                       'Alternatively, please check the command window for more information.']);
        choice = questdlg(msg, 'Download Dataset?', 'Yes', 'No', 'No');
        if strcmp(choice, 'Yes')
            ea_update_data('full');
        end
    end
end


function ea_schedule_async_vsn_check(handles, localNum, cacheFile)
try
    t = timer('ExecutionMode', 'singleShot', ...
        'StartDelay', 1.5, ...
        'ObjectVisibility', 'off', ...
        'TimerFcn', @(~, ~) ea_start_bg_vsn_fetch(handles, localNum, cacheFile), ...
        'StopFcn', @(tObj, ~) delete(tObj), ...
        'ErrorFcn', @(~, ~) []);
    start(t);
catch
end


function ea_start_bg_vsn_fetch(handles, localNum, cacheFile)
try
    if ~isfield(handles, 'leadfigure') || ~isvalid(handles.leadfigure)
        return;
    end
    f = parfeval(backgroundPool, @ea_fetch_web_vsn_str, 1);
    afterEach(f, @(webStr) ea_on_web_vsn_fetched(webStr, localNum, handles, cacheFile), 0);
catch
end


function webStr = ea_fetch_web_vsn_str
webopts = weboptions('Timeout', 5);
webStr = webread('https://www.lead-dbs.org/release/sw_version.txt', webopts);


function ea_on_web_vsn_fetched(webStr, localNum, handles, cacheFile)
try
    webVsnStr = strtrim(char(webStr));
    if isempty(webVsnStr) || strcmp(webVsnStr, 'Unknown')
        return;
    end
    nowUTC = datetime('now', 'TimeZone', 'UTC');
    cacheData = struct( ...
        'webVersion', webVsnStr, ...
        'checkedAtUTC', char(datetime(nowUTC, 'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
        'checkedAtEpoch', posixtime(nowUTC));
    try
        jsonText = jsonencode(cacheData, 'PrettyPrint', true);
        fid = fopen(cacheFile, 'wt');
        if fid >= 0
            fwrite(fid, jsonText, 'char');
            fclose(fid);
        end
    catch
    end
    webNum = ea_parse_vsn_num(webVsnStr);
    if ~isnan(webNum)
        ea_apply_update_btn(handles, localNum < webNum);
    end
catch
end


function num = ea_parse_vsn_num(version)
version = strtrim(char(version));
if isempty(version) || strcmp(version, 'Unknown')
    num = NaN;
    return;
end
parts = ea_strsplit(version, '.');
joined = ea_strjoin(cellfun(@(x) num2str(str2double(x), '%02d'), parts, 'UniformOutput', 0), '');
if numel(joined) < 8
    joined = [joined, repmat('0', 1, 8 - numel(joined))];
end
num = str2double(joined);


function ea_apply_update_btn(handles, vcheck)
try
    if ~isfield(handles, 'updatebutn') || ~isvalid(handles.updatebutn)
        return;
    end
    visState = 'off';
    if vcheck
        visState = 'on';
    end
    if isfield(handles, 'leadfigure') && isvalid(handles.leadfigure) && ...
            ~isempty(getappdata(handles.leadfigure, 'updateStatus')) && ...
            ~strcmp(get(handles.updatebutn, 'String'), 'Update')
        setappdata(handles.leadfigure, 'updateStatus', visState);
    else
        if vcheck
            set(handles.updatebutn, 'Visible', 'on');
            set(handles.updatebutn, 'BackgroundColor', [0.2, 0.8, 0.2]);
        else
            set(handles.updatebutn, 'Visible', 'off');
        end
    end
catch
end


function ea_schedule_async_stats(prodId)
try
    relVer = ['R', version('-release')];
    t = timer('ExecutionMode', 'singleShot', ...
        'StartDelay', 2.0, ...
        'ObjectVisibility', 'off', ...
        'TimerFcn', @(~, ~) ea_start_bg_stats_send(prodId, relVer), ...
        'StopFcn', @(tObj, ~) delete(tObj), ...
        'ErrorFcn', @(~, ~) []);
    start(t);
catch
end


function ea_start_bg_stats_send(prodId, relVer)
try
    parfeval(backgroundPool, @ea_send_stats, 0, prodId, relVer);
catch
end


function ea_send_stats(prodId, relVer)
try
    webopts = weboptions('Timeout', 5);
    webread('https://www.lead-dbs.org/release/stats.php', 'id', prodId, 'ver', relVer, webopts);
catch
end
