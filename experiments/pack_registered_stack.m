function pack_registered_stack(folder)
% Convert staged HDF5 arrays to a native MAT v7.3 workspace and verify it.
source = fullfile(folder, 'arrays.h5');
target = fullfile(folder, 'TF57_PCT_DFXM_registered_isotropic.mat');
pending = fullfile(folder, 'workspace-pending.mat');
assert(~isfile(target) && ~isfile(pending), 'Use a fresh export directory.');
provenance = jsondecode(fileread(fullfile(folder, 'export.json')));
registration = provenance.registration;
provenance = rmfield(provenance, 'registration');
provenance.matlab = version;
% jsondecode legalizes field names. Retain the exact filenames and hashes too.
provenance.exportManifestJSON = fileread(fullfile(folder, 'export.json'));
voxelSize_um = registration.pitch_um;
voxelPitch_um = repmat(voxelSize_um, 1, 3);
save(pending, 'voxelSize_um', 'voxelPitch_um', 'registration', 'provenance', '-v7.3');
pct = readGroup(source, '/pct', provenance.logicalFields);
save(pending, 'pct', '-append');
clear pct;
dfxm = readGroup(source, '/dfxm', provenance.logicalFields);
dfxm.colorKeyPhiLim_deg = dfxm.colorKeyPhi_deg([1 end]);
dfxm.colorKeyMuLim_deg = dfxm.colorKeyMu_deg([1 end]);
dfxm.colorKeyNormalization = 'Global linear axes, floor and clip to the original LUT';
dfxm.angularUnits = 'degree';
save(pending, 'dfxm', '-append');
clear dfxm;

shape = reshape(registration.outputSizeYXZ, 1, []);
S = load(pending, 'pct', 'dfxm', 'registration', 'voxelPitch_um', 'voxelSize_um');
assert(isequal(S.voxelPitch_um,repmat(voxelSize_um,1,3)));
assert(isequal(S.registration.pctCropToCorrectedDfxm, registration.pctCropToCorrectedDfxm));
for item = {S.pct, S.dfxm}
    names = fieldnames(item{1});
    for k = 1:numel(names)
        field = names{k};
        if startsWith(field, 'colorKey') || strcmp(field, 'angularUnits')
            continue;
        end
        values = item{1}.(field);
        if strcmp(field, 'mosa')
            assert(isequal(size(values), [shape 3]) && isa(values, 'uint8'));
        else
            assert(isequal(size(values), shape));
            if any(strcmp(field, provenance.logicalFields))
                assert(islogical(values));
            end
        end
    end
end
assert(isa(S.pct.int,'single') && isa(S.pct.betaScore,'single'));
assert(isa(S.dfxm.muCOM,'double') && isa(S.dfxm.phiCOM,'double'));
assert(isa(S.dfxm.zsum,'single') && isa(S.dfxm.distanceToLayer_um,'single'));
assert(isa(S.dfxm.nearestLayer,'uint8') && isa(S.dfxm.historicalLabel,'int32'));
assert(isequal(S.dfxm.nearestLayer>0,S.dfxm.valid));
assert(isequal(S.dfxm.zsum>0,S.dfxm.beta));
assert(all(isnan(S.dfxm.muCOM(~S.dfxm.valid))));
assert(all(isnan(S.dfxm.phiCOM(~S.dfxm.valid))));
assert(all(isnan(S.dfxm.zsum(~S.dfxm.valid))));
assert(all(isnan(S.dfxm.distanceToLayer_um(~S.dfxm.valid))));
assert(all(S.dfxm.distanceToLayer_um(S.dfxm.valid) <= ...
    max(diff(registration.layerCenterSamz_um))/2 + 1e-5));
assert(isequal(S.dfxm.mosaicValid,S.dfxm.diffractionValid & S.dfxm.comFinite));
assert(isequal(S.pct.betaBinary, S.pct.int>17.25 & S.pct.int<42) || ...
    voxelSize_um~=registration.nativePctPitch_um);
% Exercise axis order on unequal, asymmetric hyperslabs read independently.
for z = unique([2, floor(shape(3)/2), shape(3)-1])
    start = [7 11 z];
    count = [9 13 1];
    assert(isequaln(h5read(source,'/pct/int',start,count),S.pct.int(7:15,11:23,z)));
end
clear S;
assert(movefile(pending,target));
fprintf('Verified MATLAB %s workspace %dx%dx%d, %.9f um\n',version,shape,voxelSize_um);
end

function data = readGroup(source, group, logicalNames)
info = h5info(source, group);
data = struct;
for j = 1:length(info.Datasets)
    name = info.Datasets(j).Name;
    value = h5read(source, group + "/" + name);
    if any(strcmp(name, logicalNames))
        value = logical(value);
    end
    data.(name) = value;
end
end
