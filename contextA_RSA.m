
%% Representational Similarity Analysis (RSA)


% load processed HFA data from example subject (trial x channel x time)
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_hfa.mat')

% load trialinfo
% upper row: sequence trials
% lower row: random trials
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_trialinfo.mat')


%% sliding window
nsample = size(hfa,3);
srate = 512;
winsize = 0.05;
stepsize = 0.01;

winsamples = jt_slidingwindow(nsample,srate,winsize,stepsize);

allData.time  = linspace(-0.5,1,size(hfa,3));

%
[X,Y,~,onehotvec] = jt_balanceClasses(hfa,trialinfo);

nRep = 100;

for iRep = 1:nRep

    % random trial split and average in each condition
    split1 = [];
    split2 = [];

    for iCond = 1:size(onehotvec.all,2)

        trIdx = table2array(onehotvec.all(:,iCond));

        tempDat = Y.all(trIdx,:,:);

        c = cvpartition(size(tempDat,1),'kfold',2);
        splitIdx = training(c,1);

        split1(iCond,:,:) = squeeze(mean(tempDat(splitIdx,:,:)));
        split2(iCond,:,:) = squeeze(mean(tempDat(~splitIdx,:,:)));
    end

    %% RSA
    % create model matrices
    mod.past = true(size(onehotvec.all,2),size(onehotvec.all,2));
    mod.pres = true(size(onehotvec.all,2),size(onehotvec.all,2));
    mod.conj = true(size(onehotvec.all,2),size(onehotvec.all,2));

    for iCond = 1:size(onehotvec.all,2)

        for jCond = 1:size(onehotvec.all,2)

            % pairwise combinations of conditions
            test(jCond,iCond) = str2num(strcat(onehotvec.all.Properties.VariableNames{iCond},...
                onehotvec.all.Properties.VariableNames{jCond}));

            digits = num2str(test(jCond,iCond))-'0';

            if digits(1) == digits(3)
                mod.past(jCond,iCond) = false;
            end

            if digits(2) == digits(4)
                mod.pres(jCond,iCond) = false;
            end

            if digits(1) == digits(3) && digits(2) == digits(4)
                mod.conj(jCond,iCond) = false;
            end

        end
    end

    mod.comb = double(mod.past).*0.5 + double(mod.pres).*0.5;

    % vectorize model matrices
    mod.past = mod.past(:);
    mod.pres = mod.pres(:);
    mod.conj = mod.conj(:);
    mod.comb = mod.comb(:);

    % compute RDM at each timepoint
    rdm = [];
    for iWin = 1:size(winsamples,1)

        currentwin = winsamples(iWin,1):winsamples(iWin,2);

        for iCond = 1:size(split1,1)

            for jCond = 1:size(split1,1)

                a = squeeze(mean(split1(iCond,:,currentwin),3));
                b = squeeze(mean(split2(jCond,:,currentwin),3));

                %rdm(jCond,iCond,iTime) = 1 - corr(a',b');
                rdm(jCond,iCond,iWin) = pdist2(a,b);

            end
        end

        % vectorize RDM
        rdmVec = rdm(:,:,iWin);
        rdmVec = rdmVec(:); % include diagonal!!

        % regress all model vectors simultaneously
        x = double([mod.pres,mod.conj]);
        mdl = fitlm(x,rdmVec,'VarNames',{'present','conjunctive','response'},'RobustOpts','on');

        % store beta weight for each predictor
        allData.beta.pres(iRep,iWin) = mdl.Coefficients.Estimate('present');
        allData.beta.conj(iRep,iWin) = mdl.Coefficients.Estimate('conjunctive');


        allData.tstat.pres(iRep,iWin) = mdl.Coefficients.tStat('present');
        allData.tstat.conj(iRep,iWin) = mdl.Coefficients.tStat('conjunctive');

    end

end


% average across repetitions
allData.beta.pres = mean(allData.beta.pres);
allData.beta.conj = mean(allData.beta.conj);

allData.tstat.pres = mean(allData.tstat.pres);
allData.tstat.conj = mean(allData.tstat.conj);







