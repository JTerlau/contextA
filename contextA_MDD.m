

%% computes euclidean distance between random and sequence trials in 5D PC space


% load processed HFA data from example subject (trial x channel x time)
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_hfa.mat')

% load trialinfo
% upper row: sequence trials
% lower row: random trials
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_trialinfo.mat')

% pca
[pcadata,pcainfo] = rh_pca(hfa);

nPC = 5; % keep first 5 components

mdd.expvar = sum(pcainfo.explained(1:nPC));
mdd.time   = linspace(-0.5,1,size(hfa,3));

for iStim = 1:3

    for iTime = 1:size(hfa,3)

        % euclidean distance
        a = mean(pcadata(trialinfo{1,iStim},1:nPC,iTime));
        b = mean(pcadata(trialinfo{2,iStim},1:nPC,iTime));

        mdd.mdd(iStim,iTime) = pdist2(a,b);

    end

    % surrogate distribution
    tmp = [];
    nPerm = 1000;
    for iPerm = 1:nPerm

        stimIdx = any([trialinfo{1,iStim},trialinfo{2,iStim}],2);

        dt      = pcadata(stimIdx,1:nPC,:);

        dt_shuffled = jt_shuffle(dt);
        splitP      = floor(size(dt,1)/2);

        for iTime = 1:size(hfa,3)

            a = mean(dt_shuffled(1:splitP,:,iTime));
            b = mean(dt_shuffled(splitP:end,:,iTime));

            tmp(iPerm,iTime) = pdist2(a,b);
        end
    end

    % average across permutations to obtain subject-specific 'noise-floor'
    % for group-lvl testing
    mdd.mddPerm(iStim,:) = mean(tmp); 

end





