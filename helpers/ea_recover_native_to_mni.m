function ea_recover_native_to_mni(patdirs)

if ischar(patdirs)
    patdirs = {patdirs};
end

mni_reference = fullfile(ea_space, 't1.nii');

for i = 1:length(patdirs)

    pt_options = ea_getptopts(patdirs{i});
    native_to_mni = [pt_options.subj.norm.transform.forwardBaseName 'ants.nii.gz'];
    mni_to_native = [pt_options.subj.norm.transform.inverseBaseName 'ants.nii.gz'];

    if ~isfile(mni_to_native)
        warning(['Transform not available: ' mni_to_native])
        continue
    end

    ea_itk_invert_transform(mni_to_native, mni_reference, native_to_mni, verbose=true);

    if ~isfile(native_to_mni)
        warning(['Apparently something went wrong and the transformation was not recovered: ' native_to_mni]);
    else
        disp(['Finished sub: ' patdirs{i}]);
    end

end
