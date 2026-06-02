function crvs = NURBSExtract(srf)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSExtract: construct NURBS curves by extracting the boundaries of a NURBS surface, or NURBS surfaces by
% extracting the boundary of a NURBS volume. It only works for geometries constructed with open knot vectors.
% For a NURBS curve, it returns two structures with the the boundary knots and control points.
%
% Calling Sequence:
%   crvs = NURBSExtract(surf);
%
% INPUT:
%   surf: NURBS surface or volume, see NURBSmak.
%
% OUTPUT:
%   crvs: array of NURBS curves or NURBS surfaces extracted.
%
% Description:
%  Constructs either an array of four NURBS curves, by extracting the boundaries
%  of a NURBS surface, or an array of six surfaces, by extracting the boundaries
%  of a NURBS volume. The new entities are ordered in the following way.
%
%    1: U = 0
%    2: U = 1
%    3: V = 0
%    4: V = 1
%    5: W = 0 (only for volumes)
%    6: W = 1 (only for volumes)
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (~iscell(srf.knots))
    crvs(1).knots = srf.knots(1);
    crvs(1).coefs = srf.coefs(:,1);
    crvs(2).knots = srf.knots(end);
    crvs(2).coefs = srf.coefs(:,end);
    return
end
for idim = 1:numel(srf.knots)
    ord = srf.order(idim);
    if (srf.knots{idim}(1) ~= srf.knots{idim}(ord) || ...
            srf.knots{idim}(end) ~= srf.knots{idim}(end-ord+1))
        error('nrbextract: only working for open knot vectors')
    end
end
if (numel(srf.knots) == 2)
    for ind = 1:2
        ind2 = mod(ind, 2) + 1;    %ind2 = [2 1];
        bnd1 = (ind - 1) * 2 + 1;
        bnd2 = (ind - 1) * 2 + 2;
        if (ind == 1)
            coefs1 = squeeze(srf.coefs(:,1,:));
            coefs2 = squeeze(srf.coefs(:,end,:));
        elseif (ind == 2)
            coefs1 = squeeze(srf.coefs(:,:,1));
            coefs2 = squeeze(srf.coefs(:,:,end));
        end
        crvs(bnd1) = NURBSmak(coefs1, srf.knots{ind2});
        crvs(bnd2) = NURBSmak(coefs2, srf.knots{ind2});
    end
elseif (numel(srf.knots) == 3)
    for ind = 1:3
        inds = setdiff(1:3, ind);
        bnd1 = (ind - 1) * 2 + 1;
        bnd2 = (ind - 1) * 2 + 2;
        if (ind == 1)
            coefs1 = squeeze(srf.coefs(:,1,:,:));
            coefs2 = squeeze(srf.coefs(:,end,:,:));
        elseif (ind == 2)
            coefs1 = squeeze(srf.coefs(:,:,1,:));
            coefs2 = squeeze(srf.coefs(:,:,end,:));
        elseif (ind == 3)
            coefs1 = squeeze(srf.coefs(:,:,:,1));
            coefs2 = squeeze(srf.coefs(:,:,:,end));
        end
        crvs(bnd1) = NURBSmak(coefs1, {srf.knots{inds(1)} srf.knots{inds(2)}});
        crvs(bnd2) = NURBSmak(coefs2, {srf.knots{inds(1)} srf.knots{inds(2)}});
    end
else
    error('The entity is not a surface nor a volume')
end
%-----------------------------------------------------------------------------------------------------------------%
end