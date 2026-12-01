function tests = test_ea_atlascontrol_mapping
% Regression for the FOCUS volume/tract basename collisions.
tests = functiontests(localfunctions);
end

function testDuplicateNamesAndReorderedSubgroups(testCase)
lastwarn('');
scene=figure('Visible','off');
cleanupScene=onCleanup(@() deleteIfValid(scene)); %#ok<NASGU>
ax=axes('Parent',scene);
toolbar=uitoolbar(scene);
names={'palhy.nii.gz','palhy.mat','CNIII.nii.gz','CNIII.mat', ...
    'LHonly.nii.gz','midline.nii.gz'};
atlases.names=names;
atlases.types=[3 3 3 3 2 5];
atlases.pixdim={1 1;'fibers' 'fibers';1 1;'fibers' 'fibers';[] 1;1 []};
atlases.colormap=lines(numel(names));
atlases.colors=1:numel(names);
atlases.labelnames={'Display labels'};
atlases.labels={{'Pallidofugal','Pallidofugal','Oculomotor','Oculomotor', ...
    'Left only','Midline'}};
atlases.subgroups(1)=struct('label','Tracts','entries',[2 4 5]);
atlases.subgroups(2)=struct('label','Volumes','entries',[1 3 6]);
atlasmap=[1 1;1 2;2 1;2 2;3 1;3 2;4 1;4 2;5 2;6 1];
surfs=cell(size(atlasmap,1),1);
buttons=gobjects(size(atlasmap,1),1);
labels=gobjects(size(atlasmap,1),1);
for k=1:size(atlasmap,1)
    [~,stem]=fileparts(names{atlasmap(k,1)});
    [~,stem]=fileparts(stem);
    if atlasmap(k,1)==6
        suffix='_midline';
    elseif atlasmap(k,2)==1
        suffix='_right';
    else
        suffix='_left';
    end
    tag=[stem,suffix];
    surfs{k}=patch(ax,'Faces',[1 2 3],'Vertices',[0 0 0;1 0 0;0 1 0], ...
        'Tag',tag,'Visible','on');
    buttons(k)=uitoggletool(toolbar,'Tag',tag,'State','on');
    labels(k)=text(ax,0,0,0,tag,'Visible','off');
end
labelbutton=uitoggletool(toolbar,'State','off');
setappdata(scene,'atlasmap',atlasmap);
options.prefs=ea_prefs;
options.native=0;
options.atlasset='FOCUS mapping regression';
options.d3.verbose='off';
control=ea_atlasselect(buttons,surfs,atlases,options,scene,labelbutton,labels);
cleanupControl=onCleanup(@() deleteIfValid(control)); %#ok<NASGU>

verifyEqual(testCase,char(control.UIFigure.Visible),'off');
verifyEqual(testCase,{control.AtlasTree.Children.Text},{'Tracts','Volumes'});
verifyEqual(testCase,control.sgsubsurf{1}{1},[3 4]);
verifyEqual(testCase,control.sgsubsurf{1}{2},[7 8]);
verifyEqual(testCase,control.sgsubsurf{1}{3},9);
verifyEqual(testCase,control.sgsubsurf{2}{3},10);
verifyEqual(testCase,surfs{1}.Tag,surfs{3}.Tag);
verifyEqual(testCase,surfs{5}.Tag,surfs{7}.Tag);

% The tract preset must select the fibers while hiding same-named volumes.
preset=struct('label','Tracts only','show',[2 4 5],'hide',[1 3 6], ...
    'default','absolute');
applyPreset(control,preset);
expected=repmat({'off'},size(buttons));
expected([3 4 7 8 9])={'on'};
verifyEqual(testCase,arrayfun(@(b) char(b.State),buttons,'UniformOutput',false),expected);
verifyEqual(testCase,cellfun(@(p) char(p.Visible),surfs,'UniformOutput',false),expected);
verifyTrue(testCase,control.isSideChecked(1,1,1));
verifyFalse(testCase,control.isSideChecked(2,1,1));

% Show/hide all must reach all four formerly orphaned tract patches.
preset.show=[];
preset.hide=1:numel(names);
applyPreset(control,preset);
verifyTrue(testCase,all(cellfun(@(p) strcmp(p.Visible,'off'),surfs)));
verifyEmpty(testCase,control.AtlasTree.CheckedNodes);
preset.show=1:numel(names);
preset.hide=[];
applyPreset(control,preset);
verifyTrue(testCase,all(cellfun(@(p) strcmp(p.Visible,'on'),surfs)));

% A checkbox click must hide only the chosen oculomotor tract hemisphere.
control.setSideChecked(1,2,2,false);
verifyEqual(testCase,char(surfs{8}.Visible),'off');
verifyEqual(testCase,char(buttons(8).State),'off');
verifyEqual(testCase,char(surfs{6}.Visible),'on');
verifyEqual(testCase,char(surfs{7}.Visible),'on');
verifyFalse(testCase,control.isSideChecked(1,2,2));
verifyTrue(testCase,control.isSideChecked(1,2,1));

% Synchronizing an individual toolbar change must target that exact tract.
buttons(3).State='off';
ea_synctree(control.UIFigure);
verifyEqual(testCase,char(surfs{3}.Visible),'off');
verifyEqual(testCase,char(surfs{1}.Visible),'on');
verifyFalse(testCase,control.isSideChecked(1,1,1));
verifyTrue(testCase,control.isSideChecked(2,1,1));

% Switching naming scheme updates tree node labels in place while keeping check state.
verifyEqual(testCase,control.structNodes{1}{1}.Text,'Pallidofugal');
control.NamingSchemeDropDown.Value=2;
control.NamingSchemeDropDown.ValueChangedFcn(control.NamingSchemeDropDown,[]);
verifyEqual(testCase,control.structNodes{1}{1}.Text,'palhy');
verifyFalse(testCase,control.isSideChecked(1,1,1));
verifyTrue(testCase,control.isSideChecked(2,1,1));

% Ensure no JAVACOMPONENT deprecation warning was emitted.
[warnMsg,warnId]=lastwarn;
verifyFalse(testCase,contains(warnMsg,'JAVACOMPONENT','IgnoreCase',true), ...
    sprintf('Unexpected warning (%s): %s',warnId,warnMsg));

% Closing the main viewer scene must clean up the satellite app.
delete(scene);
verifyFalse(testCase,isvalid(control));
end

function applyPreset(control,preset)
control.presetActions={preset};
control.PresetsDropDown.Items={preset.label};
control.PresetsDropDown.ItemsData=1;
control.PresetsDropDown.Value=1;
control.PresetsDropDown.ValueChangedFcn(control.PresetsDropDown,[]);
end

function deleteIfValid(h)
if ~isempty(h) && isvalid(h)
    delete(h);
end
end
