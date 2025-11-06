
%% compare LDA classifier performance for random and sequence trials (S2 vs S3) 

% load processed HFA data from example subject (trial x channel x time)
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_hfa.mat')

% load trialinfo
% upper row: sequence trials
% lower row: random trials
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_trialinfo.mat')

tvec = linspace(-0.5,1,size(hfa,3));
       

%% PCA
nPC = 5;

pcadata = rh_pca(hfa);

%% train and test on rnd/seq trials separately
conds = {'seq';'rnd'};

for iCond = 1:numel(conds)

    cond = conds{iCond};

    pairs = [2,3];

    for iPair = 1:size(pairs,1)

        stim1 = pairs(iPair,1);
        stim2 = pairs(iPair,2);

        trIdx = any([trialinfo{iCond,stim1},trialinfo{iCond,stim2}],2);
        catvec = trialinfo{iCond,stim1}+trialinfo{iCond,stim2}.*2;

        % X and Y
        X = pcadata(trIdx,1:nPC,:);
        Y = categorical(catvec(trIdx));
      
        nRep = 5; % Repetitions of CV
        k = 5; % k-fold CV

        % pre-allocate array             
        tempAcc = NaN(k,size(X,3),nRep);

        for iRep = 1:5

            % train and test set
            cv = cvpartition(size(X,1),'kfold',k);

            for iTime = 1:size(X,3)

                for iFold = 1:k

                    idx_train = cv.training(iFold);
                    idx_test  = cv.test(iFold);

                    % set prior to uniform to account for class imbalance
                    mdl = fitcdiscr(X(idx_train,:,iTime),Y(idx_train),'Prior','uniform','ScoreTransform','logit');

                    label = predict(mdl,X(idx_test,:,iTime));

                    % store accuracy
                    tempAcc(iFold,iTime,iRep) = mean(label == Y(idx_test));

                end
            end
        end      

        allData.(cond).acc(iPair,:) = nanmean(nanmean(tempAcc),3);
        
    end
end












