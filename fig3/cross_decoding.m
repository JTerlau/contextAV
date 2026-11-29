
function cross_decoding(subID)

env = run_startup('local');

hfaV = importdata(fullfile(env.path.data,'contextV',subID,[subID '_hfa.mat']));
hfaA = importdata(fullfile(env.path.data,'contextA',subID,[subID '_hfa.mat']));

%% get indices

% trIdx
trIdxV = hfaV.trialinfo(:,2)==0|hfaV.trialinfo(:,2)==4;
trIdxA = hfaA.trialinfo(:,2)==0|hfaA.trialinfo(:,2)==4;

%  chIdx
chIdx = get_chIdx(env,subID);

% time interval
t       = dsearchn(hfaV.time',[-0.5 0]');

%% average over time, select channels
trAvgV   = mean(hfaV.trial(trIdxV,chIdx.gen,t(1):t(2)),3);
trAvgA   = mean(hfaA.trial(trIdxA,chIdx.gen,t(1):t(2)),3);
trAvg    = [trAvgV;trAvgA];

allData.data = trAvg; % trial x channel

%% condition and task index
condIdxV = hfaV.trialinfo(trIdxV,2);
condIdxA = hfaA.trialinfo(trIdxA,2);
condIdx = [condIdxV;condIdxA];

taskIdx = [ones(size(trAvgV,1),1);2*ones(size(trAvgA,1),1)];

allData.idx.condIdx = condIdx;
allData.idx.taskIdx = taskIdx;


%% ------------ LDA ----------------
chIdx_int = find(chIdx.gen);


%% contextV within
x = trAvgV;
% CV
cv = cvpartition(size(x,1),'LeaveOut');
    
mdl = fitcdiscr(x,categorical(condIdxV),'DiscrimType','linear', ...
    'Gamma',0.5,'Prior','Uniform','CVPartition',cv);

acc = 1-kfoldLoss(mdl);
allData.acc.within.contextV = acc;

%% contextA within
x = trAvgA;
% CV
cv = cvpartition(size(x,1),'LeaveOut');
    
mdl = fitcdiscr(x,categorical(condIdxA),'DiscrimType','linear', ...
    'Gamma',0.5,'Prior','Uniform','CVPartition',cv);

acc = 1-kfoldLoss(mdl);

allData.acc.within.contextA = acc;


%% cross-decoding 

%% V->A
x_train = trAvgV;
x_test  = trAvgA;
y_train = condIdxV;
y_test  = condIdxA;

mdl = fitcdiscr(x_train,categorical(y_train),'DiscrimType','linear', ...
    'Gamma',0.5,'Prior','Uniform');

% test
[y_pred,score] = predict(mdl,x_test);

% store accuracy
acc = mean(y_test == str2double(cellstr(y_pred)));
allData.acc.cross.VA = acc;

%% A->V
x_train = trAvgA;
x_test  = trAvgV;
y_train = condIdxA;
y_test  = condIdxV;

mdl = fitcdiscr(x_train,categorical(y_train),'DiscrimType','linear', ...
    'Gamma',0.5,'Prior','Uniform');

% test
[y_pred,score] = predict(mdl,x_test);

% store accuracy
acc = mean(y_test == str2double(cellstr(y_pred)));
allData.acc.cross.AV = acc;


%% save
savename = fullfile(env.path.data,'contextV',subID,[subID '_cross_decoding.mat']);
save(savename, 'allData', '-v7.3')

savename = fullfile(env.path.data,'contextA',subID,[subID '_cross_decoding.mat']);
save(savename, 'allData', '-v7.3')



