% Calculate the past value of the source
 
function X = PastSrcValue(delay)

global h Ttable IStable ip Ntinit;

treal=(ip-(Ntinit+1))*h-delay;

X=0;
for I=1: length(Ttable)-1
    if treal > Ttable(I)
       if treal <= Ttable(I+1)
           SF=treal - Ttable(I);
           X=IStable(I)+(IStable(I+1)-IStable(I))/(Ttable(I+1)-Ttable(I))*SF;
             
       end
    end
end



