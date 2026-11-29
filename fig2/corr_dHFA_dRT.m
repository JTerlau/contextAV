
env = run_startup('cluster_local');

context = 'contextV';

dHFA_gen = NaN(numel(env.subjects),1);
dHFA_sel = NaN(numel(env.subjects),1);
dRT      = NaN(numel(env.subjects),1);


behavdata = iEEG_context_func_behavdata(env.subjects,0);

for iSub = 1:numel(env.subjects)

    subID = env.subjects{iSub}; disp(subID)

    load(fullfile(env.path.data,context,subID,[subID '_hfa_diff.mat']));

    chIdx = get_chIdx(env,subID);

    if sum(chIdx.gen)>=3
        dHFA_gen(iSub,1) = mean(allData.diff(chIdx.gen));   
    end
    if sum(chIdx.sel.(context))>=3
        dHFA_sel(iSub,1) = mean(allData.diff(chIdx.sel.(context)));
    end

    if strcmp(context,'contextA')
        dRT(iSub,1) = behavdata.RTdiff.auditory(iSub);
    elseif strcmp(context,'contextV')
        dRT(iSub,1) = behavdata.RTdiff.visual(iSub);
    end

end

% spearman 
r_obs.gen = corr(dRT,dHFA_gen,'type','spearman','rows','complete');
r_obs.sel = corr(dRT,dHFA_sel,'type','spearman','rows','complete');

% confidence intervals
ci_gen = bootci(100000,@(x,y) corr(x,y,'type','spearman','rows','complete'),dRT,dHFA_gen);
ci_sel = bootci(100000,@(x,y) corr(x,y,'type','spearman','rows','complete'),dRT,dHFA_sel);




% permutation testing
nPerm = 10000;
r_perm = [];

for iPerm = 1:nPerm

    dRT_shuffled = jt_shuffle(dRT);

    r_perm.gen(iPerm,1) = corr(dRT_shuffled,dHFA_gen,'type','spearman','rows','complete');
    r_perm.sel(iPerm,1) = corr(dRT_shuffled,dHFA_sel,'type','spearman','rows','complete');
end

p_gen = mean(r_perm.gen > r_obs.gen);
p_sel = mean(r_perm.sel > r_obs.sel);


%% plot
c = AVcolors;


%% gen

% plot rho and CIs
figure
scatter(r_obs.gen,-0.2,20,[0 0 0],'filled'),hold on
%yline(0)
ylim([-1 0.1])
xlim([-1 1])
ax = gca;
ax.YAxis.Visible = 'off';
ax.TickDir = 'both';
ax.XTick = [-1 0 1];
ax.XTickLabel = [];
%ax.XTickLabelRotation = 90;
ax.XAxisLocation = 'origin';
errorbar(r_obs.gen,-0.2,r_obs.gen-ci_gen(1),r_obs.gen-ci_gen(2),...
    'horizontal','Color',[0 0 0],'linewidth',1)
%xlabel(['\rho = ' num2str(r_obs.gen,2) ', p = ' num2str(p_gen,4)])
set(gcf,'Position',[812 569 100 36])


cd(fullfile(env.path.main,'figures','fig2'))
savename = ['CI_dRT_dHFA' context '_gen.svg'];
print(gcf,savename,'-dsvg');


% scatter
figure
scatter(dHFA_gen,dRT,20,c.gen.seq,'filled'),hold on
axis square
set(gcf,'Position',[746 586 237 118])
xlabel('\Delta HFA [Z]')
ylabel('\Delta RT [s]')
% fit uncertainty estimates
ax = gca;
mdl   = fitlm(dHFA_gen,dRT);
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

savename = ['scatter_dRT_dHFA' context '_gen.svg'];
print(gcf,savename,'-dsvg');



%% sel
% plot rho and CIs
figure
scatter(r_obs.sel,-0.2,20,[0 0 0],'filled'),hold on
%yline(0)
ylim([-1 0.1])
xlim([-1 1])
ax = gca;
ax.YAxis.Visible = 'off';
ax.TickDir = 'both';
ax.XTick = [-1 0 1];
ax.XTickLabel = {};
ax.XTickLabelRotation = 90;
ax.XAxisLocation = 'origin';
errorbar(r_obs.sel,-0.2,r_obs.sel-ci_sel(1),r_obs.sel-ci_sel(2),...
    'horizontal','Color',[0 0 0],'linewidth',1)
%xlabel(['\rho = ' num2str(r_obs.gen,2) ', p = ' num2str(p_gen,4)])
set(gcf,'Position',[812 569 100 36])


cd(fullfile(env.path.main,'figures','fig2'))
savename = ['CI_dRT_dHFA' context '_sel.svg'];
print(gcf,savename,'-dsvg');


figure
scatter(dHFA_sel,dRT,20,c.(context(end)).seq,'filled'),hold on
axis square
set(gcf,'Position',[746 586 237 118])
xlabel('\Delta HFA [Z]')
ylabel('\Delta RT [s]')
% fit uncertainty estimates
ax = gca;
mdl   = fitlm(dHFA_sel,dRT);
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

savename = ['scatter_dRT_dHFA' context '_sel.svg'];
print(gcf,savename,'-dsvg');


