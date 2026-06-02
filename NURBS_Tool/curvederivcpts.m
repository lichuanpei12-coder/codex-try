function pk = curvederivcpts (n, p, U, P, d, r1, r2)
%% Definition of input and output parameters
%=================================================================================================================%
% Compute control points of n-th derivatives of a B-spline curve.
%
% usage: pk = curvederivcpts (n, p, U, P, d)
%        pk = curvederivcpts (n, p, U, P, d, r1, r2)
%
% If r1, r2 are not given, all the control points are computed.
%
%  INPUT:
%         n+1 = number of control points
%         p   = degree of the spline
%         d   = maximum derivative order (d<=p)
%         U   = knots
%         P   = control points
%         r1  = first control point to compute
%         r2  = auxiliary index for the last control point to compute
%  OUTPUT:
%         pk(k,i) = i-th control point of (k-1)-th derivative, r1 <= i <= r2-k
%
% Adaptation of algorithm A3.3 from the NURBS book, pg98.
%
% % Demo
% line = NURBSmak([0.0 1.5; 0.0 3.0],[0.0 0.0 1.0 1.0]);
% pk   = curvederivcpts (line.number-1, line.order-1, line.knots,line.coefs(1,:), 2);
% assert (pk, [0 3/2; 3/2 0], 100*eps);
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (nargin <= 5)
    r1 = 0;
    r2 = n;
end
r = r2 - r1;
for i=0:r
    pk(1, i+1) = P(r1+i+1);
end
for k=1:d
    tmp = p - k + 1;
    for i=0:r-k
        pk (k+1, i+1) = tmp * (pk(k,i+2)-pk(k,i+1)) / ...
            (U(r1+i+p+2)-U(r1+i+k+1));
    end
end
end