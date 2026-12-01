function pathname = ea_uigetdir(start_path, dialog_title)
% Use native/Java window for folder selection with multiselection enabled.
% It tries MATLAB's MJFileChooserPerPlatform first, falls back to native
% java.awt.FileDialog on macOS, or javax.swing.JFileChooser otherwise.

if nargin == 0 || isempty(start_path) % Allow a null argument.
    start_path = pwd;
end

try
    jchooser = javaObjectEDT('com.mathworks.mwswing.MJFileChooserPerPlatform');
    is_legacy_swing = false;
catch
    if ismac
        java.lang.System.setProperty('apple.awt.fileDialogForDirectories', 'true');
        propCleanup = onCleanup(@() java.lang.System.setProperty('apple.awt.fileDialogForDirectories', 'false'));
        parent = javaObjectEDT('javax.swing.JFrame');
        frameCleanup = onCleanup(@() parent.dispose());
        fd = javaObjectEDT('java.awt.FileDialog', parent);
        fd.setDirectory(start_path);
        if nargin > 1
            fd.setTitle(dialog_title);
        end
        fd.setMultipleMode(true);
        fd.setVisible(true);
        drawnow;
        jFile_list = fd.getFiles();
        if ~isempty(jFile_list)
            pathname{size(jFile_list, 1)} = [];
            for i = 1:size(jFile_list, 1)
                pathname{i} = char(jFile_list(i).getAbsolutePath);
                if isfile(pathname{i})
                    pathname{i} = fileparts(pathname{i});
                end
            end
        else
            pathname = [];
        end
        return;
    end
    jchooser = javaObjectEDT('javax.swing.JFileChooser');
    is_legacy_swing = true;
end

jchooser.setCurrentDirectory(java.io.File(start_path));
jchooser.setFileSelectionMode(javax.swing.JFileChooser.DIRECTORIES_ONLY);
if nargin > 1
    jchooser.setDialogTitle(dialog_title);
end

jchooser.setMultiSelectionEnabled(true);

if ~is_legacy_swing
    jchooser.showOpenDialog([]);
    drawnow; % force drawing to avoid Java rendering bug/hangs
    status = jchooser.getState();
else
    % javax.swing.JFileChooser has a slight different output/call
    status = jchooser.showOpenDialog([]);
    drawnow; % force drawing to avoid Java rendering bug/hangs
end

if status == javax.swing.JFileChooser.APPROVE_OPTION
    jFile_list = jchooser.getSelectedFiles();
    pathname{size(jFile_list, 1)} = [];
    for i = 1:size(jFile_list, 1)
        pathname{i} = char(jFile_list(i).getAbsolutePath);
        if isfile(pathname{i})
            pathname{i} = fileparts(pathname{i});
        end
    end
elseif status == javax.swing.JFileChooser.CANCEL_OPTION
    pathname = [];
else
    error('Error occured while picking file.');
end
