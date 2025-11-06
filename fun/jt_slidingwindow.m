
% INPUT
    % nsample: number of samples 
    % srate: sampling rate 
    % winsize: window size in seconds
    % stepsize: step size in seconds
    
function winsamples = jt_slidingwindow(nsample,srate,winsize,stepsize)

winsamplesize   = winsize*srate;
stepsamplesize  = stepsize*srate;
nwins           = floor((nsample-winsamplesize)/stepsamplesize);
winsamples(:,1) = round(linspace(1,(nsample-winsamplesize),nwins+1));
winsamples(:,2) = floor(winsamples(:,1)+winsamplesize);

end