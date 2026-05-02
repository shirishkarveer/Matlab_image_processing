% Stamp the RHS vector information
%------------------------------------
% Notes:
%
% Stamps branch currents. Note that the index only goes for currents?
for i = 1:totCells                    % i over total number of all cells
  rowI = iIndxA(i);
  lpii = Lp(i,i);

  rhsA(rowI) = -lpii/h * ilA(i, ip-1);

  for k = 1:totCells
    if (k ~= i)
      lpij = Lp(i,k);
      tau = DL(i,k);
      alpha = tau/h;
      col = iIndxA(k);

      if (alpha <= 1)
        rhsA(rowI) = rhsA(rowI) - lpij/h * ilA(k, ip-1);
      else
        rhsA(rowI) = rhsA(rowI) + lpij * PastDeriv(ilA(k,:), ip-alpha);
      end

    end % if
  end % k
end % i


%
% Stamps node voltages: Vi
for i = 1:totPotCoeff
  rowV = vIndxA(i);
  pii = P(i,i);

  rhsA(rowV) = 1/(pii*h) * phiA(i,ip-1);
  if (i == 1)
    rhsA(rowV) = rhsA(rowV) + PastSrcValue(0);
  end

  for k = 1:totPotCoeff
    if (k ~= i)
      pij = P(i,k);
      tau = DP(i,k);
      alpha = tau/h;

      if (k > 1)
        if (alpha <= 1)
          rhsA(rowV) = rhsA(rowV) + ...
                      pij/pii * alpha * PastValue(ilA(k-1,:), ip-1);
        else
          rhsA(rowV) = rhsA(rowV) + pij/pii * PastValue(ilA(k-1,:), ip-alpha);
        end
      else
        rhsA(rowV) = rhsA(rowV) + pij/pii * PastSrcValue(tau);
      end

      if (k < totPotCoeff)
        if (alpha <= 1)
          rhsA(rowV) = rhsA(rowV) - ...
                      pij/pii * alpha * PastValue(ilA(k,:), ip-1);
        else
          rhsA(rowV) = rhsA(rowV) - pij/pii * PastValue(ilA(k,:), ip-alpha);
        end
      end

    end % if
  end % k
end % i
