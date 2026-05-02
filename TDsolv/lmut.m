function X = lmut(x0m, y0m, wm, lm,   x0k, y0k, wk, lk, D)

% function lmut(x0m, y0m, wm, lm,   x0k, y0k, wk, lk, D)
%
% Calculates the partial mutual inductance

mu = 4.0e-3*pi;
v = lk/lm;
p = D/lm;
g = [1+p 1+p-v p-v p];
s = [1 -1 1 -1];

segments = 5;
indx = 1;
LpfOld = 0.0;
for i = 1:segments
  xm = x0m;
  ym = y0m + (i-0.5)*(wm/segments);
  
  for j = 1:segments
    xk = x0k;
    yk = y0k + (j-0.5)*(wk/segments);
     
    r = sqrt((xm-xk)^2 + (ym-yk)^2)/lm;
    LpfOld = LpfOld + sum(s.*(g.*log(g+sqrt(g.^2+r^2)+eps) - sqrt(g.^2+r^2)));

  indx = indx + 1;
  end
end
LpfOld = LpfOld*lm*mu/(4*pi*segments^2);


converged = 0;
iter = 0;
while (converged == 0),

  segments = segments + 5;
  indx = 1;
  LpfNew = 0.0;
  for i = 1:segments
    xm = x0m;
    ym = y0m + (i-0.5)*(wm/segments);
  
    for j = 1:segments
      xk = x0k;
      yk = y0k + (j-0.5)*(wk/segments);
     
      r = sqrt((xm-xk)^2 + (ym-yk)^2)/lm;
      LpfNew = LpfNew + sum(s.*(g.*log(g+sqrt(g.^2+r^2)+eps) - sqrt(g.^2+r^2)));

    indx = indx + 1;
    end
  end
  LpfNew = LpfNew*lm*mu/(4*pi*segments^2);

  if ( abs( (LpfNew-LpfOld)/LpfNew ) < 0.001)
    converged = 1;
  end

  LpfOld = LpfNew;
  iter = iter + 1;
end

% disp(sprintf('%d iterations', iter))
X = LpfNew;
