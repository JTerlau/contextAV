


for iSub = 1:numel(env.subjects)

    subID = env.subjects{iSub};disp(subID)

    load(fullfile(env.path.data,'contextA',subID,[subID '_cross_decoding.mat']))

   
    acc_withinV(iSub,1) = allData.acc.within.contextV;
    acc_withinA(iSub,1) = allData.acc.within.contextA;
    acc_crossVA(iSub,1)  = allData.acc.cross.VA;
    acc_crossAV(iSub,1)  = allData.acc.cross.AV;
end


%% stats
n=19
stats.pval.withinV = signrank(acc_withinV,0.5*ones(n,1),'tail','right');
stats.pval.withinA = signrank(acc_withinA,0.5*ones(n,1),'tail','right');
stats.pval.crossVA = signrank(acc_crossVA,0.5*ones(n,1),'tail','right');
stats.pval.crossAV = signrank(acc_crossAV,0.5*ones(n,1),'tail','right');

stats.mu.withinV = mean(acc_withinV);
stats.mu.withinA = mean(acc_withinA);
stats.mu.crossVA = mean(acc_crossVA);
stats.mu.crossAV = mean(acc_crossAV);

stats.se.withinV = sem(acc_withinV);
stats.se.withinA = sem(acc_withinA);
stats.se.crossVA = sem(acc_crossVA);
stats.se.crossAV = sem(acc_crossAV);

%% plot
n = numel(env.subjects);

colors = AVcolors;
c = colors.gen.seq;

% within 

figure
h = boxplot(acc_withinV,'Colors',c,'Symbol','','Positions',0.3),hold on
set(findobj(h,'Tag','Upper Whisker'), 'LineStyle','-');
set(findobj(h,'Tag','Lower Whisker'), 'LineStyle','-');
h = boxplot(acc_withinA,'Colors',c,'Symbol','','Positions',1.1)
set(findobj(h,'Tag','Upper Whisker'), 'LineStyle','-');
set(findobj(h,'Tag','Lower Whisker'), 'LineStyle','-');

scatter(ones(n,1)*0.5,acc_withinV,10,c,'filled')
scatter(ones(n,1)*1.3,acc_withinV,10,c,'filled')

box off
ax = gca;
ylabel('Accuracy [%]')
ax.XTick = [0.3 1.1];
ax.XTickLabel = {'vis','aud'};
%ax.XTickLabelRotation = 320;
yline(0.5)

set(gcf,'Position',[440 605 122 93])


% save
cd(fullfile(env.path.main,'figures','fig3'))

savename = 'boxplot_within.svg';
print(gcf,savename,'-dsvg');

% cross 

figure
h = boxplot(acc_crossVA,'Colors',c,'Symbol','','Positions',0.3),hold on
set(findobj(h,'Tag','Upper Whisker'), 'LineStyle','-');
set(findobj(h,'Tag','Lower Whisker'), 'LineStyle','-');
h = boxplot(acc_crossAV,'Colors',c,'Symbol','','Positions',1.1)
set(findobj(h,'Tag','Upper Whisker'), 'LineStyle','-');
set(findobj(h,'Tag','Lower Whisker'), 'LineStyle','-');

scatter(ones(n,1)*0.5,acc_crossVA,10,c,'filled')
scatter(ones(n,1)*1.3,acc_crossAV,10,c,'filled')

box off
ax = gca;
ylabel('Accuracy [%]')
ax.XTick = [0.3 1.1];
ax.XTickLabel = {'vis','aud'};
yline(0.5)

set(gcf,'Position',[440 605 122 93])

cd(fullfile(env.path.main,'figures','fig3'))

savename = 'boxplot_cross.svg';
print(gcf,savename,'-dsvg');