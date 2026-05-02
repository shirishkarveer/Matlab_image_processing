clear all
clc

iResT(6,10)=0;
fResT(3,10)=0;

for qq = 20:20
  TDP
  iResT(:,qq) = iRes';
  fResT(:,qq) = fRes';
end
