% Calculate the past value of a vector

% Notes: 

function X = PastValue(arr, indx)

indxL = floor(indx);
alpha = indx-indxL;
X = arr(indxL) + (arr(indxL+1)-arr(indxL)) * alpha;
