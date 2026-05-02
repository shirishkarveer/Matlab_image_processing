function X = ps(fa, fb, fc, sa, sb, aij, bij, cij, C, orien, epsR)

% function ps(fa, fb, fc, sa, sb, aij, bij, cij, C, orien, epsR)
%
% Calculates the coefficients of potential for parallel(orien=0) and
% perpendicular(orien=1) patches for a dielectric constant epsR.  For
% geometry, refer to: 
%      A.E.Ruehli, P.A.Brennan, "Calculations for Three-Dimensional
%      Multiconductor Systems," IEEE Trans. Microwave Theory Tech.,
%      pp. 76-82, Feb. 1973.
% 

ps = 0;
epsilon = 0.08854 * epsR;
a(4) = 0;
b(4) = 0;

if (orien == 0)
%
% parallel orientation
%

a(1) = aij - fa/2 - sa/2;
a(2) = aij + fa/2 - sa/2;
a(3) = aij + fa/2 + sa/2;
a(4) = aij - fa/2 + sa/2;

b(1) = bij - fb/2 - sb/2;
b(2) = bij + fb/2 - sb/2;
b(3) = bij + fb/2 + sb/2;
b(4) = bij - fb/2 + sb/2;

for k = 1:4
  for m = 1:4

    p = sqrt( a(k)^2 + b(m)^2 + C^2 );

    ps = ps + (-1)^(k+m) * ( (b(m)^2 - C^2)/2 * a(k) * log(a(k) +p+eps) + ...
                             (a(k)^2 - C^2)/2 * b(m) * log(b(m) + p+eps) - ...
                             1./6.*( b(m)^2 - 2*C^2 + a(k)^2)*p - ...
                             b(m)*C*a(k)*atan( (a(k)*b(m)) / ((p*C)+eps) ) );
  end
end

X = ps / (fa*fb*sa*sb*4*pi*epsilon);

else
%
% perpendicular orientation
%

a(1) = aij - fa/2 - sa/2;
a(2) = aij + fa/2 - sa/2;
a(3) = aij + fa/2 + sa/2;
a(4) = aij - fa/2 + sa/2;

b(1) = bij + sb/2;
b(2) = bij - sb/2;

c(1) = cij + fc/2;
c(2) = cij - fc/2;

for k = 1:4
  for m = 1:2
    for l = 1:2

      p = sqrt( a(k)^2 + b(m)^2 + c(l)^2 );

      ps = ps + (-1)^(l+m+k+1) * ...
            ( (a(k)^2/2 - c(l)^2/6)*c(l)*log(b(m)+p+eps) + ...
              (a(k)^2/2 - b(m)^2/6)*b(m)*log(c(l)+p+eps) + ...
              a(k)*b(m)*c(l)*log(a(k)+p+eps) - ....
              b(m)*c(l)*p/3 - ...
              a(k)^3/6*atan( (b(m)*c(l)) / ((a(k)*p)+eps) ) - ...
              b(m)^2*a(k)/2*atan( (a(k)*c(l)) / ((b(m)*p)+eps) ) - ...
              a(k)*c(l)^2/2*atan( (a(k)*b(m)) / ((c(l)*p)+eps) ) );
    end
  end
end

X = ps / (fa*fc*sa*sb*4*pi*epsilon);

end
