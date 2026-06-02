function srf = NURBSRuled(crv1, crv2)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSRuled: Construct a ruled surface between two NURBS curves.
%
% Calling Sequence:
%   srf = NURBSRuled(crv1, crv2)
%
% INPUT:
%   crv1	: First NURBS curve, see nrbmak.
%   crv2	: Second NURBS curve, see nrbmak.
%
% OUTPUT:
%   srf		: Ruled NURBS surface.
%
% Description:
%
%   Constructs a ruled surface between two NURBS curves. The ruled surface is ruled along the V direction.
%
% Example 1:
%   Construct a ruled surface between a semicircle and a straight line.
%   cir = NURBSCirc(1,[0 0 0],0,pi);
%   line = NURBSline([-1 0.5 1],[1 0.5 1]);
%   srf = NURBSRuled(cir,line);
%   NURBSplot(srf,[60 60]);
%
% Example 2:
%    pnts = [0.5 1.5 4.5 3.0 7.5 6.0 8.5;
%            3.0 5.5 5.5 1.5 1.5 4.0 4.5;
%            0.0 0.0 0.0 0.0 0.0 0.0 0.0];
%    crv1 = NURBSmak(pnts,[0 0 0 1/4 1/2 3/4 3/4 1 1 1]);
%    crv2 = NURBSTransform(NURBSCirc(4,[4.5;0],pi,0.0),vectrans([0.0 4.0 -4.0]));
%    NURBSplot(crv1,100);
%    hold on
%    NURBSplot(crv2,100);
%    srf = NURBSRuled (crv1,crv2);
%    figure
%    NURBSplot(srf,[40 20]);
%    title ('Ruled surface construction from two NURBS curves.');
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (iscell(crv1.knots) || iscell(crv2.knots))
    error('Both NURBS must be curves');
end
% ensure both curves have a common degree
d = max([crv1.order, crv2.order]);
crv1 = NURBSdegelev(crv1, d - crv1.order);
crv2 = NURBSdegelev(crv2, d - crv2.order);
% merge the knot vectors, to obtain a common knot vector
k1 = crv1.knots;
k2 = crv2.knots;
ku = unique([k1 k2]);
n = length(ku);
ka = [];
kb = [];
for i = 1:n
    i1 = length(find(k1 == ku(i)));
    i2 = length(find(k2 == ku(i)));
    m = max(i1, i2);
    ka = [ka ku(i)*ones(1,m-i1)];
    kb = [kb ku(i)*ones(1,m-i2)];
end
crv1 = NURBSkntins(crv1, ka);
crv2 = NURBSkntins(crv2, kb);
coefs(:,:,1) = crv1.coefs;
coefs(:,:,2) = crv2.coefs;
srf = NURBSmak(coefs, {crv1.knots, [0 0 1 1]});
%-----------------------------------------------------------------------------------------------------------------%
end