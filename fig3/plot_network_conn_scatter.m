
env = run_startup('local');
netLabels = {'MD','SalVentAttn','SomMot','Default'};
c = AVcolors;

for iNet = 1:numel(netLabels)

    T = %path/to/network '_7mmradius_network_profile.csv'

    % stats
    y = T.Connectivity;
    x = T.minDiff;
    z = T.Subject;

    tbl = table(double(y),x,...
    categorical(z),'VariableNames',{'minDiff','network','subject'});

    lme = fitlme(tbl,'minDiff ~ network + (1|subject)');
    disp(lme)

    stats.(netLabels{iNet}).t = lme.Coefficients{2,4};
    stats.(netLabels{iNet}).beta = lme.Coefficients{2,2};
    stats.(netLabels{iNet}).p = lme.Coefficients{2,6}*(numel(netLabels)); % bonferroni
end


    % plot
    figure
    h = scatter(T.minDiff,T.Connectivity,5,c.gen.seq,'filled');hold on
    axis square
    xlabel('min(∆HFA)')
    ylabel('Connectivity [Fisher z]')
    ax = gca;
    ax.XTick = [-2 -1 0 1 2];
    %ax.YTick = [-0.1 -0.05 0 0.05 0.1 0.15];
    set(gcf,'Position',[472 592 167 112])
    if iNet == 3
        ylim([-0.1 0.25])
    end

    % fit uncertainty estimates
    mdl   = fitlm(T.minDiff,T.Connectivity);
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
    cd(fullfile(env.path.main,'figures','fig3'))
    
    savename = ['scatter_' netLabels{iNet} '.svg'];
    saveas(gcf,savename);
    
end

