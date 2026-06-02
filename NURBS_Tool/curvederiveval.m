function ck = curvederiveval (n, p, U, P, u, d)
%% Definition of input and output parameters
%=================================================================================================================%
% curvederiveval: Compute the derivatives of a B-spline curve.
%
% usage: ck = curvederiveval (n, p, U, P, u, d)
%
%  INPUT:
%
%        n+1 = number of control points
%        p   = spline order
%        U   = knots
%        P   = control points
%        u   = evaluation point
%        d   = derivative order
%
%  OUTPUT:
%
%        ck (k+1) =  curve differentiated k times
%
% Adaptation of algorithm A3.4 from the NURBS book, pg99
%
% Demo
% k = [0 0 0 1 1 1];
% coefs(:,1) = [0;0;0;1];
% coefs(:,2) = [1;0;1;1];
% coefs(:,3) = [1;1;1;1];
% crv = NURBSmak (coefs, k);
% ck = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(1,:,:)), 0.5, 2);
% assert(ck, [0.75; 1; -2]);
% ck = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(2,:,:)), 0.5, 2);
% assert(ck, [0.25; 1; 2]);
% ck = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(3,:,:)), 0.5, 2);
% assert(ck, [0.75; 1; -2]);
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
ck = zeros (d+1, 1);
du = min (d, p);
span = findspan (p, u, U);
N = zeros (p+1, p+1);
for ip=0:p
    N(1:ip+1,ip+1) = basisfun (span, ip, u, U)';
end
pk = curvederivcpts (n, p, U, P, du, span-p, span);
for k = 0:du
    for j = 0:p-k
        ck(k+1) = ck(k+1) + N(j+1,p-k+1)*pk(k+1,j+1);
    end
end
end