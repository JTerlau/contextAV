

env = run_startup('cluster_local');

behavdata = iEEG_context_func_behavdata(env.subjects,0);

dRTv = behavdata.RTdiff.visual';
dRTa = behavdata.RTdiff.auditory';

% spearman 
r = corr(dRTv,dRTa,'type','spearman','rows','complete');

% confidence intervals
ci = bootci(100000,@(x,y) corr(x,y,'type','spearman','rows','complete'),dRTv,dRTa);


% permutation testing
nPerm = 10000;
r_perm = [];

for iPerm = 1:nPerm

    dRTv_shuffled = jt_shuffle(dRTv);

    r_perm(iPerm,1) = corr(dRTv_shuffled,dRTa,'type','spearman','rows','complete');
end

p = mean(r_perm > r);


% plot rho and CIs
figure
scatter(r,-0.2,20,'k','filled'),hold on
ylim([-1 0.1])
xlim([-1 1])
ax = gca;
ax.YAxis.Visible = 'off';
ax.TickDir = 'both';
ax.XTick = [-1 0 1];
ax.XTickLabel = [];
ax.XAxisLocation = 'origin';
errorbar(r,-0.2,r-ci(1),r-ci(2),...
    'horizontal','Color','k','linewidth',1)
set(gcf,'Position',[812 569 100 36])


cd(fullfile(env.path.main,'figures','fig1'))
savename = 'CI_dRTv_dRTa.svg';
print(gcf,savename,'-dsvg');


% scatter
figure
scatter(dRTv,dRTa,20,'k','filled'),hold on
axis square
set(gcf,'Position',[746 586 237 118])
xlabel('\Delta RT visual [s]')
ylabel('\Delta RT auditory [s]')
% % fit uncertainty estimates
ax = gca;
mdl   = fitlm(dRTv,dRTa);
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
cd(fullfile(env.path.main,'figures','fig1'))

savename = 'scatter_dRTv_dRTa.svg';
print(gcf,savename,'-dsvg');
