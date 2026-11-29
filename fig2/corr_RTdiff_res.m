

behavdata = iEEG_context_func_behavdata(env.subjects,0);

for iSub = 1:numel(env.subjects)

    subID = env.subjects{iSub}; disp(subID)

    respIdx = get_chIdx(env,subID);

    chIdx = respIdx.gen;

    load(fullfile(env.path.data,'contextA',subID,[subID '_hfa_diff.mat']));  
    hfa_diff_A(iSub,1) = mean(allData.diff(chIdx));

    load(fullfile(env.path.data,'contextV',subID,[subID '_hfa_diff.mat']));  
    hfa_diff_V(iSub,1) = mean(allData.diff(chIdx));

end

%% regress out HFA diff
%% Regression with intercept
% auditory
dRT_A = behavdata.RTdiff.auditory';

X1 = [ones(numel(hfa_diff_A),1), hfa_diff_A];
b1 = X1 \ dRT_A;  

resA = dRT_A - X1 * b1;

% visual
dRT_V = behavdata.RTdiff.visual';

X1 = [ones(numel(hfa_diff_V),1), hfa_diff_V];
b1 = X1 \ dRT_V;  

resV = dRT_V - X1 * b1;

%% Correlate the adjusted data
[r,p] = corr(dRT_V,dRT_A,'type','spearman');
[r_res, p_res] = corr(resV, resA,'type','spearman');

% true rho diff
r_diff_obs = r-r_res;

% confidence intervals
ci     = bootci(100000,@(x,y) corr(x,y,'type','spearman','rows','complete'),dRT_V,dRT_A);
ci_res = bootci(100000,@(x,y) corr(x,y,'type','spearman','rows','complete'),resV, resA);


%% permutation test
nPerm = 10000;
dRT_A_perm = NaN(size(dRT_A,1),1);
dRT_V_perm = NaN(size(dRT_V,1),1);
resA_perm  = NaN(size(resA,1),1);
resV_perm  = NaN(size(resV,1),1);

for iPerm = 1:nPerm
    
    idx = rand(size(resV,1),1) < 0.5;

    dRT_A_perm(idx)  = dRT_A(idx);
    dRT_V_perm(idx)  = dRT_V(idx);
    dRT_A_perm(~idx) = resA(~idx);
    dRT_V_perm(~idx) = resV(~idx);

    resA_perm(idx)  = resA(idx);
    resV_perm(idx)  = resV(idx);
    resA_perm(~idx) = dRT_A(~idx);
    resV_perm(~idx) = dRT_V(~idx);

    r1 = corr(dRT_V_perm,dRT_A_perm,'type','spearman');
    r2 = corr(resV_perm,resA_perm,'type','spearman');

    r_diff_perm(iPerm,1) = r1-r2;
end

pval = mean(r_diff_perm > r_diff_obs);

%% plot
% plot histogram
figure
h = histogram(r_diff_perm,30), hold on
h.FaceColor = [0.5 0.5 0.5];
h.EdgeColor = [1 1 1];
set(gcf,'Position',[680 776 139 102])
xline(r_diff_obs,'color',[0.78,0.09,0.01],'LineWidth',1)
box off
xlabel('\Delta \rho')
set(gcf,'Position',[810 390 112 118])


cd(fullfile(env.path.main,'figures','fig2'))
savename = 'histogram_r_diff.svg';
print(gcf,savename,'-dsvg');


