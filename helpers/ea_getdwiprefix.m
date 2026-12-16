function prefix = ea_getdwiprefix(subjId, refName)
% Build BIDS filename prefix 'sub-<id>_ses-<ses>_' when a ses entity is
% present in refName, or 'sub-<id>_' otherwise.
%
% subjId may be passed with or without a leading 'sub-'.

subjId = regexprep(subjId, '^sub-', '');
sesTok = '';
if nargin >= 2 && ~isempty(refName)
    sesTok = regexp(refName, '(?<=_ses-)[^_]+', 'match', 'once');
end

if ~isempty(sesTok)
    prefix = ['sub-', subjId, '_ses-', sesTok, '_'];
else
    prefix = ['sub-', subjId, '_'];
end
