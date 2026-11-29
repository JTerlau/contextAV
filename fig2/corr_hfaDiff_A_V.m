

env = run_startup('cluster_local');

diffA = NaN(numel(env.subjects,1));
diffV = NaN(numel(env.subjects,1));

for iSub = 1:numel(env.subjects)

    subID = env.subjects{iSub};

    respV = importdata(fullfile(env.path.data,'contextV',subID,[subID '_hfa_responses.mat']));
    respA = importdata(fullfile(env.path.data,'contextA',subID,[subID '_hfa_responses.mat']));
    
    chIdx = get_chIdx(env,subID);

    V = importdata(fullfile(env.path.data,'contextV',subID,[subID '_hfa_diff.mat']));
    A = importdata(fullfile(env.path.data,'contextA',subID,[subID '_hfa_diff.mat']));

    if sum(chIdx.gen) >= 3

        diffA(iSub,1) = mean(A.diff(chIdx.gen));
        diffV(iSub,1) = mean(V.diff(chIdx.gen));
    end

end


% spearman 
r_obs = corr(diffV,diffA,'type','spearman','rows','complete');

% confidence intervals
ci = bootci(100000,@(x,y) corr(x,y,'type','spearman','rows','complete'),diffV,diffA);


% permutation testing
nPerm = 10000;
r_perm = [];

for iPerm = 1:nPerm

    diffV_shuffled = jt_shuffle(diffV);

    r_perm(iPerm,1) = corr(diffV_shuffled,diffA,'type','spearman','rows','complete');
end

p = mean(r_perm > r_obs);



%% plot
c = AVcolors;


%% gen

% plot rho and CIs
figure
scatter(r_obs,-0.2,20,[0 0 0],'filled'),hold on
ylim([-1 0.1])
xlim([-1 1])
ax = gca;
ax.YAxis.Visible = 'off';
ax.TickDir = 'both';
ax.XTick = [-1 0 1];
ax.XTickLabel = [];
ax.XAxisLocation = 'origin';
errorbar(r_obs,-0.2,r_obs-ci(1),r_obs-ci(2),...
    'horizontal','Color',[0 0 0],'linewidth',1)
set(gcf,'Position',[812 569 100 36])


cd(fullfile(env.path.main,'figures','fig2'))
savename = 'CI_dHFAv_dHFAa.svg';
print(gcf,savename,'-dsvg');


% scatter
figure
scatter(diffV,diffA,20,c.gen.seq,'filled'),hold on
axis square
set(gcf,'Position',[746 586 237 118])
xlabel('\Delta HFA vis. [Z]')
ylabel('\Delta HFA aud. [Z]')
% % fit uncertainty estimates
ax = gca;
mdl   = fitlm(diffV,diffA);
xpred = linspace(ax.XLim(1),ax.XLim(2),100)';

[ypred, yci] = predict(mdl, xpred);

opts={'EdgeAlpha', 0, ...
    'FaceColor', [.5 .5 .5], ...
    'FaceAlpha', 0.2, ...
    'LineStyle', 'none',...
    'MarkerEdgeColor','none'};

fill_between(xpred, yci(:,1), yci(:,2),1,opts{:});
hold on
plot(xpred, ypred, 'k--');

% save
cd(fullfile(env.path.main,'figures','fig2'))

savename = 'scatter_dHFAv_dHFAa.svg';
print(gcf,savename,'-dsvg');





