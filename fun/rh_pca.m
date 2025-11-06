function [pcadata, pcainfo] = rh_pca(data)

%% function to insert 3D data: tr x CH x time
% returns pca data in dim tr x COMP x time
% plus the pca info field

% get the dims
dims = size(data);

% format the data
data = permute(squeeze(data), [2 3 1]); % turn data into CH x time x trials
data = data(:,:);  % turn data into CH x (time,trial)

% run pca
[pcainfo.coeff, score, pcainfo.latent, pcainfo.tsquared, pcainfo.explained] = pca(data');

% re-format the data, based on the score field
pcadata = reshape(score', [dims(2), dims(3), dims(1)]);
pcadata = permute(pcadata, [3 1 2]);

end

