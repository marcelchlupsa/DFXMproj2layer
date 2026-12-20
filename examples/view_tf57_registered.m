function view_tf57_registered(matPath, figurePath)
% Display three PCT-Z sections in the fixed tomo3 frame. Pass [] to skip export.
S = load(matPath,'pct','dfxm','registration');
x = S.registration.x_um;
y = S.registration.y_um;
z = S.registration.z_um;
f = S.dfxm;

% Use the occupied stack height, then choose covered axial sections.
weights = squeeze(sum(f.mosaicValid,[1 2]));
active = find(weights>max(4,.03*max(weights)));
assert(~isempty(active), 'No section contains enough valid diffraction.');
planes = active(round(1+(numel(active)-1)*[.12 .50 .88]));
fig = figure('Color','w','Position',[70 70 1440 930]);
layout = tiledlayout(fig,3,5,'TileSpacing','compact','Padding','compact');
for k = reshape(planes,1,[])
    color = rebuild(f.phiCOM(:,:,k),f.muCOM(:,:,k),f.mosaicValid(:,:,k),f);
    stored = f.mosa(:,:,k,:);
    assert(isequal(size(color),size(stored)));
    % MATLAB and NumPy can round half-integer RGB values differently.
    delta = abs(round(color.*255)-double(stored));
    assert(max(delta,[],'all')<=1, 'Color key replay differs by more than one uint8 level.');
    fprintf('Z plane %d RGB replay max difference %g (uint8 levels)\n',k,max(delta,[],'all'));
    color = reshape(color,[numel(y) numel(x) 3]);
    pctImage = S.pct.int(:,:,k);
    gray = min(max((pctImage-17.25)/(52.75-17.25),0),1);
    gray(~isfinite(gray)) = 0;
    overlay = repmat(gray,[1 1 3]);
    % Contours are drawn over calibrated PCT intensity without alpha blending.
    tiles = {pctImage,S.pct.beta(:,:,k),color,f.beta(:,:,k),overlay};
    labels = {sprintf('PCT at Z = %.1f um',z(k)),'PCT candidate beta', ...
              'DFXM mosaicity','Positive diffraction','PCT cyan / diffraction orange'};
    for i = 1:numel(tiles)
        ax = nexttile(layout);
        imagesc(ax,x,y,tiles{i});
        set(ax,'YDir','normal','XColor',[.14 .14 .14],'YColor',[.14 .14 .14]);
        axis(ax,'image');
        colormap(ax,'gray');
        if i==1
            clim(ax,[17.25 52.75]);
        end
        if i==5
            hold(ax,'on');
            contour(ax,x,y,S.pct.beta(:,:,k),[.5 .5],'Color',[.25 .8 1],'LineWidth',.65);
            contour(ax,x,y,f.beta(:,:,k),[.5 .5],'Color',[1 .48 .13],'LineWidth',.65);
            hold(ax,'off');
        end
        xlabel(ax,'X (um)');
        ylabel(ax,'Y (um)');
        title(ax,labels{i},'FontSize',10,'Color',[.14 .14 .14]);
    end
end
title(layout,'Excursion-corrected TF57 in the fixed tomo3 frame','Color',[.14 .14 .14]);
if nargin>1 && ~isempty(figurePath)
    exportgraphics(fig,figurePath,'Resolution',150);
end
end

function color = rebuild(phi,mu,valid,f)
phiAxis = f.colorKeyPhi_deg;
muAxis = f.colorKeyMu_deg;
np = numel(phiAxis);
nm = numel(muAxis);
p = min(max(floor((phi(valid)-phiAxis(1))/(phiAxis(end)-phiAxis(1))*(np-1)),0),np-1)+1;
m = min(max(floor((mu(valid)-muAxis(1))/(muAxis(end)-muAxis(1))*(nm-1)),0),nm-1)+1;
idx = sub2ind([np,nm],p,m);
lut = reshape(f.colorKey,[],3);
flat = zeros(numel(valid),3);
flat(valid(:),:) = lut(idx,:);
color = reshape(flat,[size(valid) 1 3]);
end
