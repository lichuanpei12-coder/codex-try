function srf = NURBScoons(u1, u2, v1, v2)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBScoons: Construction of a Coons patch.
%
% Calling Sequence:
%   srf = nrbcoons(ucrv1, ucrv2, vcrv1, vcrv2)
%
% INPUT:
%   ucrv1	: NURBS curve defining the bottom U direction boundary of the constructed NURBS surface.
%   ucrv2	: NURBS curve defining the top U direction boundary of the constructed NURBS surface.
%   vcrv1	: NURBS curve defining the bottom V direction boundary of the constructed NURBS surface.
%   vcrv2	: NURBS curve defining the top V direction boundary of the constructed NURBS surface.
%
% OUTPUT:
%   srf		: Coons NURBS surface patch.
%
% Description:
%   Construction of a bilinearly blended Coons surface patch from four NURBS
%   curves that define the boundary.
%
%   The orientation of the four NURBS boundary curves.
%
%          ^ V direction
%          |
%          |     ucrv2
%          ------->--------
%          |              |
%          |              |
%    vcrv1 ^   Surface    ^ vcrv2
%          |              |
%          |              |
%          ------->-----------> U direction
%                ucrv1
%
% Example 1: // Define four NURBS curves and construct a Coons surface patch.
% pnts = [ 0.0  3.0  4.5  6.5 8.0 10.0;
%          0.0  0.0  0.0  0.0 0.0  0.0;
%          2.0  2.0  7.0  4.0 7.0  9.0];
% crv1 = NURBSmak(pnts, [0 0 0 1/3 0.5 2/3 1 1 1]);
% pnts= [ 0.0  3.0  5.0  8.0 10.0;
%         10.0 10.0 10.0 10.0 10.0;
%         3.0  5.0  8.0  6.0 10.0];
% crv2 = NURBSmak(pnts, [0 0 0 1/3 2/3 1 1 1]);
% pnts= [ 0.0 0.0 0.0 0.0;
%         0.0 3.0 8.0 10.0;
%         2.0 0.0 5.0 3.0];
% crv3 = NURBSmak(pnts, [0 0 0 0.5 1 1 1]);
% pnts= [ 10.0 10.0 10.0 10.0 10.0;
%         0.0   3.0  5.0  8.0 10.0;
%         9.0   7.0  7.0 10.0 10.0];
% crv4 = NURBSmak(pnts, [0 0 0 0.25 0.75 1 1 1]);
% srf = NURBScoons(crv1, crv2, crv3, crv4);
% NURBSplot(srf,[20 20]);
% title('Construction of a bilinearly blended Coons surface.');
% hold off
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin ~= 4
    error('Incorrect number of input arguments');
end
if (max (abs (NURBSEval (u1, u1.knots(1)) - NURBSEval (v1, v1.knots(1)))) > 1e-10 || ...
        max (abs (NURBSEval (u1, u1.knots(end)) - NURBSEval (v2, v2.knots(1)))) > 1e-10 || ...
        max (abs (NURBSEval (u2, u2.knots(1)) - NURBSEval (v1, v1.knots(end)))) > 1e-10 || ...
        max (abs (NURBSEval (u2, u2.knots(end)) - NURBSEval (v2, v2.knots(end)))) > 1e-10)
    error ('The four curves do not define a closed boundary')
end
r1 = NURBSRuled(u1, u2);
r2 = NURBSTransp(NURBSRuled(v1, v2));
t  = NURBS4surf(u1.coefs(:,1), u1.coefs(:,end), u2.coefs(:,1), u2.coefs(:,end));
% raise all surfaces to a common degree
du = max([r1.order(1), r2.order(1), t.order(1)]);
dv = max([r1.order(2), r2.order(2), t.order(2)]);
r1 = NURBSdegelev(r1, [du - r1.order(1), dv - r1.order(2)]);
r2 = NURBSdegelev(r2, [du - r2.order(1), dv - r2.order(2)]);
t  = NURBSdegelev(t,  [du - t.order(1),  dv - t.order(2)]);
% merge the knot vectors, to obtain a common knot vector
% U knots
k1 = r1.knots{1};
k2 = r2.knots{1};
k3 = t.knots{1};
k = unique([k1 k2 k3]);
n = length(k);
kua = [];
kub = [];
kuc = [];
for i = 1:n
    i1 = length(find(k1 == k(i)));
    i2 = length(find(k2 == k(i)));
    i3 = length(find(k3 == k(i)));
    m = max([i1, i2, i3]);
    kua = [kua k(i)*ones(1,m-i1)];
    kub = [kub k(i)*ones(1,m-i2)];
    kuc = [kuc k(i)*ones(1,m-i3)];
end
% V knots
k1 = r1.knots{2};
k2 = r2.knots{2};
k3 = t.knots{2};
k = unique([k1 k2 k3]);
n = length(k);
kva = [];
kvb = [];
kvc = [];
for i = 1:n
    i1 = length(find(k1 == k(i)));
    i2 = length(find(k2 == k(i)));
    i3 = length(find(k3 == k(i)));
    m = max([i1, i2, i3]);
    kva = [kva k(i)*ones(1,m-i1)];
    kvb = [kvb k(i)*ones(1,m-i2)];
    kvc = [kvc k(i)*ones(1,m-i3)];
end
r1 = NURBSkntins(r1, {kua, kva});
r2 = NURBSkntins(r2, {kub, kvb});
t  = NURBSkntins(t,  {kuc, kvc});
% combine coefficient to construct Coons surface
coefs(1,:,:) = r1.coefs(1,:,:) + r2.coefs(1,:,:) - t.coefs(1,:,:);
coefs(2,:,:) = r1.coefs(2,:,:) + r2.coefs(2,:,:) - t.coefs(2,:,:);
coefs(3,:,:) = r1.coefs(3,:,:) + r2.coefs(3,:,:) - t.coefs(3,:,:);
coefs(4,:,:) = r1.coefs(4,:,:) + r2.coefs(4,:,:) - t.coefs(4,:,:);
srf = NURBSmak(coefs, r1.knots);
%-----------------------------------------------------------------------------------------------------------------%
end