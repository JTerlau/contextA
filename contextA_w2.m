

% load processed HFA data from example subject (trial x channel x time)
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_hfa.mat')

% load trialinfo
% upper row: sequence trials
% lower row: random trials
load('/Volumes/helfrich_data/Database/iEEG_contextA/code/github/exmpl_trialinfo.mat')

tvec = linspace(-0.5,1,size(hfa,3));
         
for iStim = 1:3

    % restrict to stim trials
    stim_idx = find(any([trialinfo{1,iStim},trialinfo{2,iStim}],2));

    cond = trialinfo{1,iStim}+trialinfo{2,iStim}.*2;
    cond = cond(stim_idx);
    
    dt = hfa(stim_idx,:,:);

    % sliding window (100 ms window size, 20 ms stepsize)
    nsample = size(dt,3);
    srate   = 512;
    winsize = 0.05;
    stepsize = 0.01;

    winsamples = jt_slidingwindow(nsample,srate,winsize,stepsize);

    w2.time = tvec(round(median(winsamples,2)));

    for iChan = 1:size(dt,2)

        for iWin = 1:size(winsamples,1)

            currentsamples = winsamples(iWin,1):winsamples(iWin,2);

            x = mean(dt(:,iChan,currentsamples),3);

            % unbalanced ANOVA
            [~,tbl] = anovan(x,{cond},'display','off','sstype',2);

            % w2
            % [w2 = (SSeffect - (dfeffect*MSerror)) / SStotal + MSerror]
            SS      = tbl{2,2};
            df      = tbl{2,3};
            MSE     = tbl{end-1,5};
            SStotal = tbl{end,2};

            w2.trial{iStim}(iChan,iWin) = (SS - df .* MSE) ./ (SStotal + MSE);
            w2.fstat{iStim}(iChan,iWin) = tbl{2,6};
            w2.pstat{iStim}(iChan,iWin) = tbl{2,7};

        end % iWin

    end % iChan

end







