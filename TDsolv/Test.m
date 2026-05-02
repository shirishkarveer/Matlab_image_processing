z = 2;

barVals = [];

%             Axis    Cells    Length   Width    X0   Y0  Z0    Partition
barVals(1,:) = [ [	z      5       4.0      0.01     0    0   0       1] ];
barVals(2,:) = [ [	z      4       3.0      0.01     0    0   4.0       1] ];


numBars = size(barVals,1)                  % Number of bars
totSegments = sum(barVals(:,2))             % Total number of cells
totPotCoeff = sum(barVals(:,2) + 1)         % Works for single bar  

