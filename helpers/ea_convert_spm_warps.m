function ea_convert_spm_warps(subj)
% Convert SPM deformation field into ITK format

forwardBaseName = subj.norm.transform.forwardBaseName;
inverseBaseName = subj.norm.transform.inverseBaseName;

if isfile([forwardBaseName, 'spm.nii'])
    fwd_ants_nii = [forwardBaseName, 'ants.nii'];
    ea_spm_fwd_displacement_field_to_ants([forwardBaseName, 'spm.nii'], fwd_ants_nii);
    ea_itk_invert_transform(fwd_ants_nii, subj.coreg.anat.preop.(subj.AnchorModality), [inverseBaseName, 'ants.nii.gz'], verbose=true);
    gzip(fwd_ants_nii);
    delete(fwd_ants_nii);

    ea_delete({[forwardBaseName, 'spm.nii']; [inverseBaseName, 'spm.nii']});
end
