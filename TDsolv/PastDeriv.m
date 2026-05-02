% Calculate the past derivative of a vector

function X = PastDeriv(arr, indx)

global h

indxL = floor(indx);
alpha = indx-indxL;

X  =  alpha * (arr(indxL)-arr(indxL-1))/h +  ...
  (1-alpha) * (arr(indxL+1)-arr(indxL))/h;
