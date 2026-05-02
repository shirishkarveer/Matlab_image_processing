clear Lp P DL DP Aa Ab Ac rhsA rhsB rhsC phiA phiB phiC ilA ilB ilC iRes fRes

global h Ttable IStable il ip Ntinit

% Direction representing constants for the input data
% Note that this allows the charater in the data
x = 0;
y = 1;
z = 2;
barVals = [];

% General constants
mu0 = 4.0e-3*pi;
eps0 = 0.08854;
C0 = 1/sqrt(mu0*eps0);

%%%%%%%%% Enter conductor input data %%%%%%%%%%%%%%%%
% --------------------------------------------------------------------------
% Note that bars have a uniform cell distribution
% Enter the data for all sheets
% All cells are along the length only

%                     Axis    Cells    Length   Width    X0   Y0  Z0    Partition
barVals(1,:) = [ 	z      5       4.0      0.01     0    0   0       1 ];
%barVals(2,:) = [ 	z      4       3.0      0.01     0    0   4.0       1 ];

% Enter the time step in ns
h = 0.01;
% Enter the end time in ns
Tmax = 1.0;  

%Table for current excitation
Ttable=  [ 0  0.1  0.2  0.3  Tmax*2 ];
IStable= [ 0  1    1    0    0      ];

% Set to 1 if delays are included, else 0
useDelays=1;
iRes(6) = 0;
fRes(3) = 0;

%
% --------------------------------------------------------------------------
%%%%%%%%%%%%  End input data entry %%%%%%%%%%%%%%%%%

numBars = size(barVals,1)                    % Number of bars
totCells = sum(barVals(:,2))                 % Total number of cells
totPotCoeff = sum(barVals(:,2) + 1);         % Works for single bar  
                                             % Note the two end half cells
Lp(totCells,totCells) = 0.0;  % Seem to set up the total MNA matrix size!
P(totPotCoeff,totPotCoeff) = 0.0;   % Sets zeros for potential coefficients

%%%%%%%%%%%%

disp('Calculating partial inductances');

% Compute all the partial self L for entire problem
% Calculate partial self inductances (zero thickness conductors)
indx = 1;
for i = 1:numBars
  for j = 1:barVals(i,2)                      % For number of cells
      l = barVals(i,3)/barVals(i,2);          % Length of the cells
      w = barVals(i,4);
      u = l/w;
      Lp(indx,indx) = (l*mu0)/(6.0*pi) * ...
         (3 * log(u+sqrt(u^2+1)) + u^2 + 1.0/u + ...
          3*u*log(1.0/u+sqrt(1.0/u^2+1))-(u^(4.0/3.0)+u^(-2.0/3.0))^1.5);
     indx = indx+1;
  end
end


%
% Calculate partial mutual inductances (zero thickness conductors)
indx1 = 1;
for i = 1:numBars
  for j = 1:barVals(i,2)

    indx2 = 1;
    for k = 1:numBars
      for l = 1:barVals(k,2)
         if (indx2 > indx1)

           % mutual is 0 if perpendicular
           if (barVals(i,1) ~= barVals(k,1))
             L(indx1, indx2) = 0.0;
           % calculate mutuals for z bar
           elseif (barVals(i,1)==2)

             x0m = barVals(i,5);
             y0m = barVals(i,6);
             wm = barVals(i,4);
             lm = barVals(i,3)/barVals(i,2);

             x0k = barVals(k,5);
             y0k = barVals(k,6);
	     wk = barVals(k,4);
             lk = barVals(k,3)/barVals(k,2);

             D = (barVals(k,7)+(l-1)*(barVals(k,3)/barVals(k,2))) - ...
                 (barVals(i,7)+(j-1)*(barVals(i,3)/barVals(i,2)));

% disp(sprintf('lmut(%g, %g, %g, %g, %g, %g, %g, %g, %g)', ...
%      x0m, y0m, wm, lm, x0k, y0k, wk, lk, D))

             Lp(indx1,indx2) = lmut(x0m, y0m, wm, lm, x0k, y0k, wk, lk, D);
             Lp(indx2,indx1) = Lp(indx1,indx2);
           end

         end
      indx2 = indx2 + 1;
      end
    end

  indx1 = indx1 + 1;
  end
end


disp('Calculating coefficients of potential');
%
% Calculate coefficients of potential (infinitely thin conductors)
indx1 = 1;
for i = 1:numBars
  for j = 1:barVals(i,2)+1

     indx2 = 1;
     for k = 1:numBars
       for l = 1:barVals(k,2)+1
         if (indx2 >= indx1)

           % z directed bars
           if (barVals(i,1)==2)
             if (barVals(k,1)==2)

              xa = barVals(i,5);
              ya0 = barVals(i,6);
              ya1 = ya0 + barVals(i,4);
              segLength = barVals(i,3)/barVals(i,2);
              za0 = barVals(i,7);
              if (j > 1), za0 = za0 + (j-1.5)*segLength;, end
              if (j==1), segLength = segLength/2;, end
              if (j==barVals(i,2)+1), segLength = segLength/2;, end
              za1 = za0 + segLength;

              xb = barVals(k,5);
              yb0 = barVals(k,6);
              yb1 = yb0 + barVals(k,4);
              segLength = barVals(k,3)/barVals(k,2);
              zb0 = barVals(k,7);
              if (l > 1), zb0 = zb0 + (l-1.5)*segLength;, end
              if (l==1), segLength = segLength/2;, end
              if (l==barVals(k,2)+1), segLength = segLength/2;, end
              zb1 = zb0 + segLength;

              fa = ya1 - ya0;
              fb = za1 - za0;
              sa = yb1 - yb0;
              sb = zb1 - zb0;
              C = abs(xa - xb);
              aij = 0.5*abs((ya1+ya0) - (yb1+yb0));
              bij = 0.5*abs((za1+za0) - (zb1+zb0));

              P(indx1, indx2) = ps(fa, fb, 0, sa, sb, aij, bij, 0, C, 0, 1.0);
              P(indx2, indx1) = P(indx1, indx2);

             end
           end

         end
       indx2 = indx2 + 1;
       end
     end

  indx1 = indx1 + 1;
  end
end


disp('Calculating inductive delays if useDelay == 1')
%
% Inductive delays
DL(totCells,totCells) = 0.0;
indx1 = 1;
if (useDelays == 1)
for i = 1:numBars
  for j = 1:barVals(i,2)

     indx2 = 1;
     for k = 1:numBars
       for l = 1:barVals(k,2)
         if (indx2 >= indx1)

           % z directed bars
           if (barVals(i,1)==2)
             if (barVals(k,1)==2)

               xa = barVals(i,5);
               ya = barVals(i,6) + 0.5*barVals(i,4);
               za = barVals(i,7) + (barVals(i,3)/barVals(i,2))*(j-0.5);

               xb = barVals(k,5);
               yb = barVals(k,6) + 0.5*barVals(k,4);
               zb = barVals(k,7) + (barVals(k,3)/barVals(k,2))*(l-0.5);

               DL(indx1, indx2) = sqrt( (xa-xb)^2 + (ya-yb)^2 + (za-zb)^2 )/C0;
               DL(indx2, indx1) = DL(indx1, indx2);

             end
           end

         end
     
       indx2 = indx2 + 1;
       end
     end

  indx1 = indx1 + 1;
  end
end
end


disp('Calculating capacitive delays if useDelays == 1')
%
% Capacitive delays
DP(totPotCoeff,totPotCoeff) = 0.0;
indx1 = 1;
if (useDelays == 1)
for i = 1:numBars
  for j = 1:barVals(i,2)+1

     indx2 = 1;
     for k = 1:numBars
       for l = 1:barVals(k,2)+1
         if (indx2 > indx1)

           % z directed bars
           if (barVals(i,1)==2)
             if (barVals(k,1)==2)

               xa = barVals(i,5);
               ya = barVals(i,6) + 0.5*barVals(i,4);
               za = barVals(i,7);
               segLength = barVals(i,3)/barVals(i,2);
               if (j > 1), za = za + (j-1)*segLength;, end


               xb = barVals(k,5);
               yb = barVals(k,6) + 0.5*barVals(k,4);
               zb = barVals(k,7);
               segLength = barVals(k,3)/barVals(k,2);
               if (l > 1), zb = zb + (l-1)*segLength;, end

               DP(indx1, indx2) = sqrt( (xa-xb)^2 + (ya-yb)^2 + (za-zb)^2 )/C0;
               DP(indx2, indx1) = DP(indx1, indx2);

             end
           end

         end
     
       indx2 = indx2 + 1;
       end
     end

  indx1 = indx1 + 1;
  end
end
end

%
% ------------------------------- PEEC -------------------------------------
%

disp(' ')
disp('Starting tdPEEC')
    
% Initialize waveforms for negative times
Dmax=max(max(DP));
Ntinit=floor(Dmax/h +1);
Ntpos=floor(Tmax/h +1);
NT=Ntinit+Ntpos+1;       % All time steps
t=h*(0:NT-1) - h*Ntinit; % Time axis 

%
% Unknowns
numVa = totPotCoeff;     % All voltages 
numIa = totCells;     % All segments or currents
numUnkA = numVa + numIa; % All unknowns


disp('All uknowns:')
disp(sprintf('        Voltage  Current   Total'))
disp(sprintf('Case :   %3d      %3d      %3d', numVa, numIa, numUnkA))

phiA(numVa, NT) = 0.0;   % Set potentials to zero
ilA(numIa, NT) = 0.0;    % Set currents to zwero

ilA(numIa, NT) = 0.0;

% vIndx definitions: This index represents potentials in solution vector
vIndxA = [1:numVa];

% iIndx definitions: Output index corresponding to the currents
% in the solution vector; Starts after the potentials in solution vector
iIndxA = [numVa+1:numUnkA];  

% A matrix setup
Aa(numUnkA,numUnkA) = 0.0;

rhsA(numUnkA,1) = 0.0;
StampMNAAa
invAa = inv(Aa);

%%%%%%%%% Start of the time loop %%%%%%%%%5
ipStart = 2 + Ntinit;
ipEnd = NT;
for ip = ipStart:ipEnd

  StampRHSa
	   
  x = invAa*rhsA;
  rhsA = zeros(size(rhsA));
  phiA(:,ip) = x(1:numVa);
ilA(:,ip) = x(numVa+1:numUnkA);
  
end % ip
%%%%%%%%%% End of time loop %%%%%%%%%%%%%%%%%

%%%%%%%%%% Plot the time waveforms %%%%%%%%%%

  noSolut = 5;  
  
  realTime(1) = 0.0;
% PhiRange (eliminate negative time steps}
for timeIndex = 1:ipEnd
    if (timeIndex <= ipStart)
    else
      realIndex = timeIndex - ipStart;
      realTime(realIndex+1)  = realTime(realIndex) + h;
      phiANew(noSolut,realIndex+1) = phiA(noSolut,timeIndex);		  
   end		  
		  
end
	      
subplot(1,2,1)
plot(Ttable,IStable)
xlabel('Time [ns]')
     
subplot(1,2,2)      
plot(realTime,phiANew(noSolut,:)) 
xlabel('Time [ns]')
  
%%%%%%%%%%%%%%%%% End Plots %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
