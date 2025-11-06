
% shuffle data along 1st dimension

function shuffled = jt_shuffle(data)

idx = randperm(size(data,1),size(data,1));

if numel(size(data)) == 1
    
    shuffled = data(idx);
   
elseif numel(size(data)) == 2
    
    shuffled = data(idx,:);

elseif numel(size(data)) == 3
    
    shuffled = data(idx,:,:);
end

end


