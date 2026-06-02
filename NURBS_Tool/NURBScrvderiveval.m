function ck = NURBScrvderiveval(crv, u, d)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBScrvderiveval: Evaluate n-th order derivatives of a NURBS curve.
%
% usage: skl = NURBScrvderiveval(crv, u, d)
%
%   INPUT:
%
%   crv : NURBS curve structure, see nrbmak
%   u   : parametric coordinate of the points where we compute the derivatives
%   d   : number of partial derivatives to compute
%
%
%   OUTPUT:
%   ck (i, j, l) = i-th component derived j-1 times at the l-th point.
%
% Adaptation of algorithm A4.2 from the NURBS book, pg127
%
% demo
% knots = [0 0 0 1 1 1];
% coefs(:,1) = [0; 0; 0; 1];
% coefs(:,2) = [1; 0; 1; 1];
% coefs(:,3) = [1; 1; 1; 2];
% crv = NURBSmak (coefs, knots);
% u = linspace (0, 1, 100);
% ck = NURBScrvderiveval (crv, u, 2);
% w  = @(x) 1 + x.^2;
% dw = @(x) 2*x;
% F1 = @(x) (2*x - x.^2)./w(x);
% F2 = @(x) x.^2./w(x);
% F3 = @(x) (2*x - x.^2)./w(x);
% dF1 = @(x) (2 - 2*x)./w(x) - 2*(2*x - x.^2).*x./w(x).^2;
% dF2 = @(x) 2*x./w(x) - 2*x.^3./w(x).^2;
% dF3 = @(x) (2 - 2*x)./w(x) - 2*(2*x - x.^2).*x./w(x).^2;
% d2F1 = @(x) -2./w(x) - 2*x.*(2-2*x)./w(x).^2 - (8*x-6*x.^2)./w(x).^2 + 8*x.^2.*(2*x-x.^2)./w(x).^3;
% d2F2 = @(x) 2./w(x) - 4*x.^2./w(x).^2 - 6*x.^2./w(x).^2 + 8*x.^4./w(x).^3;
% d2F3 = @(x) -2./w(x) - 2*x.*(2-2*x)./w(x).^2 - (8*x-6*x.^2)./w(x).^2 + 8*x.^2.*(2*x-x.^2)./w(x).^3;
% assert ([F1(u); F2(u); F3(u)], squeeze(ck(:, 1, :)), 1e2*eps);
% assert ([dF1(u); dF2(u); dF3(u)], squeeze(ck(:, 2, :)), 1e2*eps);
% assert ([d2F1(u); d2F2(u); d2F3(u)], squeeze(ck(:, 3, :)), 1e2*eps);
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
ck = arrayfun (@(x) NURBScrvderiveval__ (crv, x, d), u, 'UniformOutput', false);
ck = cat (3, ck{:});
%-----------------------------------------------------------------------------------------------------------------%
end
function ck = NURBScrvderiveval__ (crv, u, d)
%-----------------------------------------------------------------------------------------------------------------%
persistent nc;
if isempty (nc)
    nc = [0 0 0 0 0;
        1 0 0 0 0;
        2 1 0 0 0;
        3 3 1 0 0;
        4 6 4 1 0];
end
ck = zeros (3, d+1);
wders = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(4, :)), u, d);
for idim = 1:3
    Aders = curvederiveval (crv.number-1, crv.order-1, crv.knots, squeeze (crv.coefs(idim, :)), u, d);
    ck(idim, 1) = Aders(1) / wders(1);
    for k = 1:d
        ck(idim, k+1) = (Aders(k+1) - sum (nc(k+1, 1:k) .* wders(2:k+1).' .* squeeze (ck(idim, k:-1:1))))  / wders(1);
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end