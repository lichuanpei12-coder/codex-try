function [rcrv, t] = crvkntremove (crv, u, r, s, num, d)
%% Definition of input and output parameters
%=================================================================================================================%
% crvkntremove: Remove one knot from the knot-vector of a NURBS curve.
%
% Calling Sequence:
%   [rcrv, remflag] = crvkntremove (crv, u, r, s, num, d);
%
% INPUT:
%   crv		: NURBS curve, see NURBSmak.
%   u       : knot to be removed.
%   r       : index of the knot to be removed.
%   s       : multiplicity of the knot to be removed.
%   num     : number of knot removals requested.
%   d       : curve deviation tolerance.
%
% OUTPUT:
%   rcrv        : new NURBS structure for the curve with knot u remuved.
%   t           : actual number of knot removals performed.
%
% DESCRIPTION:  see also NURBSkntins
%
%   Remove knot u from the NURBS curve crv at most num times.
%   Check that the maximum deviation of the curve be less than d.
%   Based on algorithm A5.8 NURBS Book (pag183)
%
% % demo
% crv  = NURBSdegelev (NURBSline(), 3);
% acrv = NURBSkntins (crv, [.11 .11 .11]);
% [rcrv, t] = crvkntremove (acrv, .11, 8, 3, 3, 1e-10);
% assert (crv.knots, rcrv.knots, 1e-10);
% assert (t, 3);
%
% demo
% crv  = NURBSCirc ();
% acrv = NURBSkntins (crv, [.3 .3]);
% [rcrv, t] = crvkntremove (acrv, .3, 7, 2, 2, 1e-10);
% assert (crv.knots, rcrv.knots, 1e-10);
% assert (t, 2);
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
[U, Pw, t] = RemoveCurveKnot (crv.number, crv.order - 1, crv.knots, ...
    crv.coefs, u, r, s, num, d);
rcrv = NURBSmak (Pw, U);
end
function [U, Pw, t] = RemoveCurveKnot (n, p, U, Pw, u, r, s, num, d)
% see algorithm A5.8 NURBS Book (pag183)
w = min (Pw(4,:));
Pmax = max (sqrt (sum (Pw.^2, 1)));
TOL = d*w / (1 + Pmax);
m     = n + p + 1;
ord   = p + 1;
fout  = (2*r - s - p) / 2; % first control point out
last  = r - s;
first = r - p;
temp = zeros (4, 2*p + 1);
for t = 0:num-1
    off = first - 1; % diff in index between temp and P
    temp(:,1) = Pw(:,off);
    temp(:,last+1-off+1) = Pw(:,last+1);
    i   = first;
    j   = last;
    ii  = 1;
    jj  = last - off;
    remflag = 0;
    while (j - i > t)
        % compute new control points for one removal step
        alfi = (u-U(i)) / (U(i+ord+t)-U(i));
        alfj = (u-U(j-t)) / (U(j+ord)-U(j-t));
        temp(:,ii+1) = (Pw(:,i)-(1.0-alfi).*temp(:,ii-1+1))./alfi;
        temp(:,jj+1) = (Pw(:,j)-alfj.*temp(:,jj+1+1))./(1.0-alfj);
        i   = i + 1;
        ii  = ii + 1;
        j   = j - 1;
        jj  = jj - 1;
    end
    if (j - i <= t)
        % check if knot removable
        if (norm (temp(:,ii-1+1) - temp(:,jj+1+1)) <= TOL)
            remflag = 1;
        else
            alfi = (u-U(i)) / (U(i+ord+t)-U(i));
            if (norm (Pw(:,i) - (alfi.*temp(:,ii+t+1+1) + ...
                    (1-alfi).*temp(:,ii-1+1))) <= TOL)
                remflag = 1;
            end%if
        end%if
    end%if
    if (remflag == 0)
        break; % cannot remove any more knots -> get out of for loop
    else
        % successful removal -> save new control points
        i = first;
        j = last;
        while (j - i > t)
            Pw(:,i) = temp(:,i-off+1);
            Pw(:,j) = temp(:,j-off+1);
            i = i + 1;
            j = j - 1;
        end
    end%if
    first = first - 1;
    last = last + 1;
    t = t + 1;
end % end of for loop
if (t == 0)
    return;
end%if
% shift knots
for k = r+1:m
    U(k-t) = U(k);
end
U = U(1:end-t);
j = floor(fout);
i = j;
for k = 1:t-1
    if (mod (k, 2) == 1)
        i = i+1;
    else
        j = j-1;
    end%if
end
% shift points
for k = i+1:n
    Pw(:,j) = Pw(:,k);
    j = j+1;
end
Pw = Pw(:,1:end-t);
return;
end