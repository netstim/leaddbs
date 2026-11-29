function [list, isdir] = ea_regexpdir(rootdir, expstr, recursive, type, listHidden)
% Wrapper for regexpdir (need to clear the persistent variable)
arguments
    rootdir     {mustBeTextScalar}
    expstr      {mustBeTextScalar}
    recursive   {mustBeNumericOrLogical} = true     % Recursive search by default
    type        {mustBeTextScalar}       = 'file'   % Search file or folder
    listHidden  {mustBeNumericOrLogical} = false    % Do not list hidden files by default
end

% Rewrite pattern when '^STR$' used
if startsWith(expstr, '^')
    if endsWith(expstr, '$')
        expstr = ['(^|.+\', filesep, ')', expstr(2:end-1), '\', filesep, '?$'];
    else
        expstr = ['(^|.+\', filesep, ')', expstr(2:end)];
    end
end

if ~recursive
    rootdir = char(rootdir);
    if ~isempty(rootdir) && rootdir(end) ~= filesep
        rootdir = [rootdir, filesep];
    end
    d = dir(rootdir);
    d(ismember({d.name}, {'.', '..'})) = [];
    d = [d([d.isdir]); d(~[d.isdir])];
    if isempty(d)
        list = {};
    else
        candNames = {d.name}';
        isDirMask = [d.isdir]';
        if any(isDirMask)
            candNames(isDirMask) = append(candNames(isDirMask), filesep);
        end
        matched = ~cellfun('isempty', regexpi(candNames, expstr, 'once'));
        if any(matched)
            list = append(rootdir, candNames(matched));
        else
            list = {};
        end
    end
else
    list = regexpdir(rootdir, expstr, recursive);
end

switch type
    case {'f', 'file'}
        list = list(isfile(list));
        isdir = 0;
    case {'d', 'dir', 'folder'}
        % Remove filesep from the end of the folder path
        list = fileparts(list(isfolder(list)));
        isdir = 1;
    case {'a', 'all'}
        % Remove filesep from the end of the folder path
        list(isfolder(list)) = erase(list(isfolder(list)), filesep + textBoundary('end'));
        isdir = zeros(size(list));
        isdir(isfolder(list)) = 1;
end

if ischar(list)
    list = {list};
end

if ~listHidden
    [~, fname] = fileparts(list);
    list(startsWith(fname, '.')) = [];
    if ismember(type, {'a', 'all'})
        isdir(startsWith(fname, '.')) = [];
        if isempty(isdir)
            isdir = 0;
        end
    end
end
