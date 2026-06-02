function skl = NURBSsurfderiveval(srf, uv, d)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSsurfderiveval: Evaluate n-th order derivatives of a NURBS surface
%
% usage: skl = NURBSsurfderiveval (srf, [u; v], d)
%
%   INPUT:
%   srf   : NURBS surface structure, see NURBSmak
%   u, v  : parametric coordinates of the point where we compute the
%      derivatives
%   d     : number of partial derivatives to compute
%
%   OUTPUT:
%   skl (i, j, k, l) = i-th component derived j-1,k-1 times at the
%     l-th point.
%
% Adaptation of algorithm A4.4 from the NURBS book, pg137
%
%    Copyright (C) 2009 Carlo de Falco
%
% demo
% k = [0 0 1 1];
% c = [0 1];
% coef = zeros(3,2,2);
% [coef(2,:,:), coef(1,:,:)] = meshgrid (c, c);
% coef(3,:,:) = coef(1,:,:);
% srf = NURBSmak (coef, {k, k});
% [u, v] = meshgrid (linspace(0,1,11));
% uv = [u(:)';v(:)'];
% skl = NURBSsurfderiveval (srf, uv, 0);
% aux = NURBSEval(srf,uv);
% assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)
%
% demo
% k = [0 0 1 1];
% c = [0 1];
% [coef(2,:,:), coef(1,:,:)] = meshgrid (c, c);
% coef(3,:,:) = coef(1,:,:);
% srf = NURBSmak (coef, {k, k});
% srf = NURBSkntins (srf, {[], rand(2,1)});
% [u, v] = meshgrid (linspace(0,1,11));
% uv = [u(:)';v(:)'];
% skl = NURBSsurfderiveval (srf, uv, 0);
% aux = NURBSEval(srf,uv);
% assert (squeeze (skl (1:2,1,1,:)), aux(1:2,:), 1e3*eps)
%
% demo
% k = [0 0 0 1 1 1];
% c = [0 1/2 1];
% coef = zeros(3,3,3);
% [coef(1,:,:), coef(2,:,:)] = meshgrid (c, c);
% coef(3,:,:) = coef(1,:,:);
% srf = NURBSmak (coef, {k, k});
% ders= NURBSDeriv (srf);
% [u, v] = meshgrid (linspace(0,1,11));
% uv = [u(:)';v(:)'];
% skl = NURBSsurfderiveval (srf, uv, 1);
% [fun, der] = NURBSDeval (srf, ders, uv);
% assert (squeeze (skl (1:2,1,1,:)), fun(1:2,:), 1e3*eps)
% assert (squeeze (skl (1:2,2,1,:)), der{1}(1:2,:), 1e3*eps)
% assert (squeeze (skl (1:2,1,2,:)), der{2}(1:2,:), 1e3*eps)
% srf = NURBSdegelev (srf, [3, 1]);
% ders= NURBSDeriv (srf);
% [fun, der] = NURBSDeval (srf, ders, uv);
% skl = NURBSsurfderiveval (srf, uv, 1);
% assert (squeeze (skl (1:2,1,1,:)), fun(1:2,:), 1e3*eps)
% assert (squeeze (skl (1:2,2,1,:)), der{1}(1:2,:), 1e3*eps)
% assert (squeeze (skl (1:2,1,2,:)), der{2}(1:2,:), 1e3*eps)
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
skl = zeros (3, d+1, d+1, size (uv, 2));
for iu = 1:size(uv, 2)
    wders = squeeze  (surfderiveval (srf.number(1)-1, srf.order(1)-1,  ...
        srf.knots{1}, srf.number(2)-1,  ...
        srf.order(2)-1, srf.knots{2},  ...
        squeeze (srf.coefs(4, :, :)), uv(1,iu), ...
        uv(2,iu), d));
    for idim = 1:3
        Aders = squeeze  (surfderiveval (srf.number(1)-1, srf.order(1)-1,  ...
            srf.knots{1}, srf.number(2)-1,  ...
            srf.order(2)-1, srf.knots{2},  ...
            squeeze (srf.coefs(idim, :, :)), uv(1,iu),...
            uv(2,iu), d));
        for k=0:d
            for l=0:d-k
                v = Aders(k+1, l+1);
                for j=1:l
                    v = v - nchoosek(l,j)*wders(1,j+1)*skl(idim, k+1, l-j+1,iu);
                end
                for i=1:k
                    v = v - nchoosek(k,i)*wders(i+1,1)*skl(idim, k-i+1, l+1, iu);
                    v2 =0;
                    for j=1:l
                        v2 = v2 + nchoosek(l,j)*wders(i+1,j+1)*skl(idim, k-i+1, l-j+1, iu);
                    end
                    v = v - nchoosek(k,i)*v2;
                end
                skl(idim, k+1, l+1, iu) = v/wders(1,1);
            end
        end
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end