% construct MNA matrix from computed elements 

  
% Stamp the Aa(1,1) region of the  MNA matrix 
%---------------------------------------
% node voltages: Vi  (potential)
  
for i = 1:totPotCoeff               % Rows in upper part of matrix
  rowV = vIndxA(i);                 % Row index according to setup 
  pii = P(i,i);                     % Get diagonal part of Potentials
                                    % no delay
  Aa(rowV, rowV) = Aa(rowV, rowV) + 1/(pii*h); % Stamp all diagonal parts
  
  for k = 1:totPotCoeff             % Potential columns             
    if (k ~= i)                     % Not diagonal
      pij = P(i,k);                 % Bring in not diagonal elements 
      tau = DP(i,k);                % Delay for the cells at hand
      alpha = tau/h;                % Compute delay to time step

      
      if (k > 1)                    % Prepare the   
        colI = iIndxA(k-1);         % 

        if (alpha <= 1)
          Aa(rowV, colI) = Aa(rowV, colI) - pij/pii * (1-alpha);
        end
      end
	
      if (k < totPotCoeff)
        colI = iIndxA(k);
 
        if (alpha <= 1)
          Aa(rowV, colI) = Aa(rowV, colI) + pij/pii * (1-alpha);
        end
      end

    end % if
  end % k
end % i


% Stamp the Aa(2,1) region of MNA matrix 
%--------------------------------------
%
% Inductance branch currents: iIndxA corresponds to currents in solution
for i = 1:totCells                    % Entire solution vector
  rowI = iIndxA(i);                   % Select the current rows
  lpii = Lp(i,i);


  Aa(rowI, rowI) = Aa(rowI, rowI) - lpii/h;  % Diagonal entry

  colV = vIndxA(i);                    % Select potential columns
  Aa(rowI, colV) = Aa(rowI, colV) + 1; 
  Aa(colV, rowI) = Aa(colV, rowI) + 1;

  colV = vIndxA(i+1);
  Aa(rowI, colV) = Aa(rowI, colV) - 1;
  Aa(colV, rowI) = Aa(colV, rowI) - 1;


% Stamp the Aa(2,2) region of MNA matrix 
%----------------------------------

  for k = 1:totCells                   % Start wit all columns
    if (k ~= i)                        % Not diagonal
      lpij = Lp(i,k);                  % Copy partial mutual L
      tau = DL(i,k);                   % Delay
      alpha = tau/h;                   % Compute delay size 
      colI = iIndxA(k);                % Select only current columms

      if (alpha <= 1)                  % If delay small, stamp contribution
        Aa(rowI, colI) = Aa(rowI, colI) - lpij/h; 
      end

    end % if                            % Stamped part of Lp corner 
  end % k                               % Leave out "distant"couplings
end % i


