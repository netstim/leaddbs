function [itk_fwd_field, itk_inv_field] = ea_synthmorph(target_image, source_image)
    % Wrapper to run SynthMorph and get ANTs-like transforms

    %
    % SynthMorph
    %

    fs_fwd_field = strrep(source_image, '.nii', '_fs_fwd_field.nii');

    % Check Conda environment
    condaenv = ea_conda_env('SynthMorph');
    if ~condaenv.is_created
        ea_cprintf('*Comments', 'Initializing SynthMorph conda environment...\n')
        condaenv.create;
        ea_cprintf('*Comments', 'SynthMorph conda environment initialized.\n')
    elseif ~condaenv.is_up_to_date
        ea_cprintf('*Comments', 'Updating SynthMorph conda environment...\n')
        condaenv.update;
        ea_cprintf('*Comments', 'SynthMorph conda environment initialized.\n')
    end

    % Run SynthMorph
    synthmorph_exe = fullfile(ea_getearoot, 'ext_libs', 'SynthMorph', 'mri_synthmorph');
    synthmorph_cmd = {'python', ea_path_helper(synthmorph_exe), 'register'};

    [gpuStatus, ~] = condaenv.system('python -c "import os, sys; os.environ[''TF_CPP_MIN_LOG_LEVEL'']=''3''; import tensorflow as tf; sys.exit(0 if tf.config.list_physical_devices(''GPU'') else 1)"');
    if gpuStatus == 0
        synthmorph_cmd = [synthmorph_cmd, '-g'];
    end

    synthmorph_cmd = [synthmorph_cmd, ...
        '-t', ea_path_helper(fs_fwd_field), ...
        ea_path_helper(source_image), ...
        ea_path_helper(target_image)];

    status = condaenv.system(strjoin(synthmorph_cmd, ' '));
    if status ~= 0
        ea_error(sprintf('Registration using SynthMorph failed (exit code %d)!', status), showdlg=false, simpleStack=true);
    end

    %
    % Convert transform
    %

    % Freesurfer to ITK displacement field (SynthMorph uses disp_ras format)
    % Write uncompressed .nii first so inversion skips gzip decompression
    ea_cprintf('*Comments', 'Converting forward transform to ITK format...\n');
    itk_fwd_nii = strrep(source_image, '.nii', '_itk_fwd_field.nii');
    ea_delete(itk_fwd_nii);
    freesurfer_nii_to_itk_nii(fs_fwd_field, itk_fwd_nii);

    % Invert transform directly to .nii.gz
    ea_cprintf('*Comments', 'Inverting forward transform...\n');
    itk_inv_field = strrep(source_image, '.nii', '_itk_inv_field.nii.gz');
    ea_itk_invert_transform(itk_fwd_nii, source_image, itk_inv_field, verbose=true);

    % Compress forward field to .nii.gz
    ea_cprintf('*Comments', 'Compressing forward transform...\n');
    gzip(itk_fwd_nii);
    delete(itk_fwd_nii);
    itk_fwd_field = [itk_fwd_nii, '.gz'];

    ea_delete(fs_fwd_field);

end


function [] = freesurfer_nii_to_itk_nii(warp_file_in, warp_file_out)

% Load RAS displacement for each voxel
n = load_untouch_nii(warp_file_in);
s = double(n.hdr.dime.dim(2:4));
out = apply_nifti_scaling(n);

% RAS -> LPS displacement vector and reshape to 5D [X, Y, Z, 1, 3] float32
out(:,:,:,1:2) = -out(:,:,:,1:2);
n.img = reshape(single(out), [s, 1, 3]);

% Update NIfTI header for ITK displacement field
n.hdr.dime.dim = int16([5, s, 1, 3, 1, 1]);
n.hdr.dime.pixdim(5:8) = 0;
n.hdr.dime.datatype = 16; % FLOAT32
n.hdr.dime.bitpix = 32;
n.hdr.dime.scl_slope = 1;
n.hdr.dime.scl_inter = 0;
n.hdr.dime.intent_code = 1007; % NIFTI_INTENT_VECTOR
n.hdr.dime.xyzt_units = 2;

nii_out = regexprep(warp_file_out, '\.gz$', '');
save_untouch_nii(n, nii_out);
if endsWith(warp_file_out, '.gz')
    gzip(nii_out);
    delete(nii_out);
end

end


function img = apply_nifti_scaling(nii)

img = double(nii.img);
slope = double(nii.hdr.dime.scl_slope);
intercept = double(nii.hdr.dime.scl_inter);

if isfinite(slope) && slope ~= 0
    if ~isfinite(intercept)
        intercept = 0;
    end
    img = img .* slope + intercept;
end

end
