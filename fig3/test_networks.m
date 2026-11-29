


env = run_startup('local');
md_file       = '/Users/jonasterlau/Documents/iEEG_contextA_V/allParcels-MD-HE197.nii';
schaefer_file = '/Users/jonasterlau/Documents/iEEG_contextA_V/Schaefer2018_400Parcels_17Networks_order_FSLMNI152_2mm.nii';


%% --- Load MD atlas (source: https://www.evlab.mit.edu/resources-all/download-parcels)---
nii_mdn  = ft_read_mri(md_file);

%% --- Load Schaefer atlas and build binary masks ---
nii_sch  = ft_read_mri(schaefer_file);

%% load elec network masks and minDiff
subvec  = [];
mask    = [];
minDiff = [];
diffA   = [];
diffV   = [];
mni     = [];
subVal = [];

for iSub = 1:numel(env.subjects)

    subID = env.subjects{iSub};

    % idx of mod-gen channels
    respIdx = get_chIdx(env,subID);
    chIdx   = respIdx.gen;

    % elecs
    elecs = importdata(fullfile(env.path.data, 'contextV', subID, [subID '_reg.mat']));

    % minDiff
    V = importdata(fullfile(env.path.data,'contextV',subID,[subID '_hfa_diff.mat']));
    A = importdata(fullfile(env.path.data,'contextA',subID,[subID '_hfa_diff.mat']));

    diffA{iSub} = A.diff(chIdx);
    diffV{iSub} = V.diff(chIdx);

    minDiff{iSub} = min([diffA{iSub},diffV{iSub}],[],2);

    % md network binary mask
    thresh = 7; % mm
    result = electrodes_in_networks(elecs.elecpos,nii_sch,nii_mdn,thresh);
    mask.mdn{iSub} = result.mdn.inside(chIdx);
    mask.san{iSub} = result.san.inside(chIdx);
    mask.smn{iSub} = result.smn.inside(chIdx);
    mask.dmn{iSub} = result.dmn.inside(chIdx);
 
    % subject ID
    subvec = [subvec; repelem(iSub,sum(chIdx),1)];

    % MNI coordinates
    mni{iSub} = elecs.elecpos(chIdx,:);

    % subject values (in vs. out of network)
    netLabels = {'mdn','san','smn','dmn'};

    for iNet = 1:numel(netLabels)
        net = netLabels{iNet};
        if sum(mask.(net){iSub}) >= 3
            subVal.(net)(iSub,1) = mean(minDiff{iSub}(mask.(net){iSub}));  % in
            subVal.(net)(iSub,2) = mean(minDiff{iSub}(~mask.(net){iSub})); % out
        else
            subVal.(net)(iSub,1) = NaN;  % in
            subVal.(net)(iSub,2) = NaN; % out
        end
    end
end


minDiff   = cell2mat(minDiff(:));
diffA     = cell2mat(diffA(:));
diffV     = cell2mat(diffV(:));
mni       = cell2mat(mni(:));
mask.mdn  = cell2mat(mask.mdn(:));
mask.san  = cell2mat(mask.san(:));
mask.smn  = cell2mat(mask.smn(:));
mask.dmn  = cell2mat(mask.dmn(:));


%% plot scatter
scatter(diffA,diffV,15,minDiff,'filled')
xlabel('Delta HFA aud.')
ylabel('Delta HFA vis.')
axis square
cb = colorbar;
ylabel(cb,'minDiff')
set(gcf,'Position',[792 576 208 122])
c = cbrewer2('YlGnBu');
colormap(c)
lsline

tbl = table(double(diffA),double(diffV),categorical(subvec),'VariableNames',{'diffA','diffV','subject'});

lme = fitlme(tbl,'diffA ~ diffV + (1|subject)');
disp(lme)

%% plot elecs
% make all x coordinates negative to mirror right electrodes to left
% hemisphere

mni_L = mni;
idx_R = mni(:,1) > 0;
mni_L(idx_R,1) = mni(idx_R,1).*-1;

plot_elecs_dfbeta('left','l',mni_L,minDiff)


%% minDiff vs network masks
netNames = {'mdn','san','smn','dmn'};
for iNet = 1:numel(netNames)
    net = netNames{iNet};


    %% LMEs
    tbl = table(double(minDiff),mask.(net),...
        categorical(subvec),'VariableNames',{'minDiff','network','subject'});

    lme = fitlme(tbl,'minDiff ~ network + (1|subject)');
    disp(lme)

    stats.(net).t = lme.Coefficients{2,4};
    stats.(net).beta = lme.Coefficients{2,2};
    stats.(net).p = lme.Coefficients{2,6}*(numel(netNames)); % bonferroni

    %% violin plots
    colors = AVcolors;
    figure
    violinPlot(minDiff(~mask.(net)), 'histOri', 'left', 'widthDiv', [2 1], 'showMM', 0, ...
        'color',  [0.8 0.8 0.8]);
    hold on
    % violinplot predicted
    violinPlot(minDiff(mask.(net)), 'histOri', 'right', 'widthDiv', [2 2], 'showMM', 0, ...
        'color',  colors.gen.seq);

    % plot mean across electrodes
    plot([0.6 1 ],[mean(minDiff(~mask.(net))) mean(minDiff(~mask.(net)))],'r-')
    plot([1 1.4 ],[mean(minDiff(mask.(net))) mean(minDiff(mask.(net)))],'r-')

    % subject means
    subVal.(net)(any(isnan(subVal.(net)),2),:) = NaN;
    scatter(0.4,subVal.(net)(:,2),5,'markerfacecolor','k','MarkerEdgeColor','k','SizeData',3), hold on
    scatter(1.6,subVal.(net)(:,1),5,'markerfacecolor','k','MarkerEdgeColor','k','SizeData',3), hold on

    ax = gca;
    ax.XTick = [0.6 1.4];
    ax.YTick = -2:2;
    ax.XTickLabel = {'out','in'};
    axis square
    set(gcf,'Position',[674 642 140 97])
    ylabel('min(∆HFA)')


end







