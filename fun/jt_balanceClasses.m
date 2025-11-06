
%% iEEG_context
% orthogonalize the task variables 'stimID past' and 'stimID present'

function [X,Y,trInfo,onehotvec,idx] = jt_balanceClasses(hfa,trialinfo)

% adjust trialinfo
stim_lab   = [1 2 3 1 2 3];
trInfo.all = sum([cell2mat(trialinfo(1,:)),cell2mat(trialinfo(2,:))].*stim_lab,2);

% categorical response variables: past and present stimID
present_stimID = num2str(trInfo.all);
past_stimID    = circshift(present_stimID,1); % first trial is removed later

% combine past and present response vectors
X.all = str2num([past_stimID,present_stimID]);

Y.all = hfa;

% all combinations of past and present stimuli
combs = unique(X.all);

for Icomb = 1:numel(combs)

    comb = combs(Icomb);
    combidx{Icomb} = find(X.all == comb);
end


%% subsample balanced trials/observations
% minimum number of trials
ntrials = floor(0.8 * min(cell2mat(cellfun(@numel,combidx,'un',0)),[],'all'));

% balance count in trial idx
combidx_bal = cellfun(@(x) datasample(x,ntrials,1,'Replace',false),combidx,'un',0);

combidx_bal = sort(cell2mat(combidx_bal(:)));

%% create training and test set (training set is balanced)
idx.train = false(numel(X.all),1);
idx.train(combidx_bal) = true;

idx.test = ~idx.train;

Y.train = Y.all(idx.train,:,:);
X.train = X.all(idx.train);
trInfo.train = trInfo.all(idx.train,:);

Y.test = Y.all(idx.test,:,:);
X.test = X.all(idx.test);
trInfo.test = trInfo.all(idx.test,:);

%% one-hot encode the target variable
onehotvec.all   = logical(onehotencode(categorical(X.all),2));
onehotvec.train = logical(onehotencode(categorical(X.train),2));
onehotvec.test  = logical(onehotencode(categorical(X.test),2));

%check balance in training set
if numel(unique(sum(onehotvec.train))) == 1
    disp(['classes balanced, ' num2str(unique(sum(onehotvec.train))) ' trials per class'])
else
    warning('check trial balancing')
end

% put into table to identify class type
onehotvec.all   = array2table(onehotvec.all,'VariableNames',{'11','12','13','21','22','23','31','32','33'});
onehotvec.train = array2table(onehotvec.train,'VariableNames',{'11','12','13','21','22','23','31','32','33'});
onehotvec.test  = array2table(onehotvec.test,'VariableNames',{'11','12','13','21','22','23','31','32','33'});


end
















