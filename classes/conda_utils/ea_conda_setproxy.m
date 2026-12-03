function ea_conda_setproxy(proxy)
arguments
    proxy {mustBeTextScalar} = ''   % proxy URL to set, or 'unset' to clear
end

if isempty(proxy)
    answer = inputdlg('Set proxy for conda and pip (enter "unset" to clear):', '', 1, {'http://'});
    if isempty(answer)
        return;
    end
    proxy = answer{1};
end

proxy = strtrim(char(proxy));
if isempty(proxy) || strcmp(proxy, 'http://')
    return;
end

if ismember(lower(proxy), {'unset', 'none', 'off', 'clear'})
    ea_cprintf('*Comments', 'Unset proxy for pip...\n');
    ea_conda.run('pip config unset global.proxy');
    ea_cprintf('*Comments', 'Unset proxy for conda...\n');
    ea_conda.run('conda config --remove-key proxy_servers');
    return;
end

ea_cprintf('*Comments', 'Set proxy for pip...\n');
ea_conda.run(['pip config set global.proxy ' proxy]);
ea_cprintf('*Comments', 'Set proxy for conda...\n');
ea_conda.run(['conda config --set proxy_servers.http ' proxy]);
ea_conda.run(['conda config --set proxy_servers.https ' proxy]);
