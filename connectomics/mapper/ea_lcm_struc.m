function ea_lcm_struc(options)

if strcmp(options.lcm.struc.connectome,'No structural connectome found.')
    return
end
disp('Running structural connectivity...');

if strcmp(options.lcm.struc.connectome, 'Patient''s fiber tracts') || ...
        startsWith(options.lcm.struc.connectome, 'Patient''s fiber tracts - ')
    connBaseFolder = 'Patient''s fiber tracts';
else
    connBaseFolder = ea_getconnectomebase();
end

cs_dmri_conseed(connBaseFolder, options);
disp('Done.');
