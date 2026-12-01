function [filename, pathname, extension] = ea_uigetfile(start_path, dialog_title)
% Pick file(s) using native file dialog with multiselection enabled
%
% Syntax: 
%       [filename, pathname, extension] = ea_uigetfile(start_path, dialog_title)

if nargin < 1 || isempty(start_path)
    start_path = pwd;
end
if nargin < 2 || isempty(dialog_title)
    dialog_title = 'Select File(s)';
end

[files, path] = uigetfile({'*.*', 'All Files (*.*)'}, dialog_title, start_path, 'MultiSelect', 'on');

if isequal(files, 0)
    filename = [];
    pathname = [];
    extension = [];
    return;
end

if ischar(files)
    files = {files};
end

fullpaths = fullfile(path, files);
[pathname, filename, extension] = cellfun(@fileparts, fullpaths, 'UniformOutput', false);

end
