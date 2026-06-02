function ccrv = NURBSClamp(crv, k, xdim)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSClamp: Compute the knot vector and control points of the clamped curve/surface.
%
% Calling Sequence:
%
%   ccrv = nrbrclamp (crv)
%   ccrv = nrbrclamp (crv, k)
%   ccrv = nrbrclamp (crv, k, dim)
%
% INPUT:
%   crv	: unclamped NURBS curve or surface, see NURBSmak.
%   k   : continuity desired afterclamping (from -1 up to p-1, -1 by default)
%   dim : dimension in which to clamp (all by default).
%
% OUTPUT:
%
%   ccrv: NURBS curve with clamped knot vector, see NURBSmak
%
% Example 1:
% crv = NURBSdegelev (NURBSCirc (1, [], 0, pi/2), 2);
% crv = NURBSUnclamp (crv, 3);
% xx = linspace (0, 1, 20);
% crv1 = NURBSClamp (crv);
% crv2 = NURBSClamp (crv, 2);
%
% Example 2:
% crv1 = NURBSCirc(1,[],0,pi/4);
% crv2 = NURBSCirc(2,[],0,pi/4);
% srf = NURBSkntins (NURBSdegelev (NURBSRuled(crv1, crv2), [3 2]), {0.25 []});
% srf = NURBSUnclamp (srf, [4 2]);
% srf1 = NURBSClamp (srf);
% xx = linspace(0,1,20);
% srf1 = NURBSClamp (srf, [3 1]);
% srf1 = NURBSClamp (srf, [], 2);
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (iscell (crv.knots))
    knt = crv.knots;
    curve = false;
else
    knt = {crv.knots};
    curve = true;
end
ndim = numel (knt);
if (nargin < 2 || isempty(k))
    k = (-1) * ones (1, ndim);
end
if (nargin < 3)
    xdim = 1:ndim;
end
%if (iscell (crv.knots))
if (numel(k) ~= ndim)
    k = k * ones(1, ndim);
end
new_knots = cell (1, ndim);
for idim = xdim
    p  = crv.order(idim) - 1;
    U  = knt{idim};
    kk = k(idim);
    if (kk >= p)
        warning ('Taking the maximum k allowed, degree - 1')
        kk = p - 1;
    end
    n_ins_start(idim) = max (0, p - sum(U==U(p+1)) - kk);
    n_ins_end(idim) =  max (0, p - sum(U==U(end-p)) - kk);
    new_knots{idim} = [U(p+1)*ones(1,n_ins_start(idim)), U(end-p)*ones(1,n_ins_end(idim))];
end
% Clamp, and remove unused coefficients and knots
if (curve)
    ccrv = NURBSkntins (crv, new_knots{1});
    ccrv.coefs = ccrv.coefs(:, n_ins_start+1 : end - n_ins_end);
    ccrv.knots = ccrv.knots(n_ins_start+1 : end - n_ins_end);
else
    ccrv = NURBSkntins (crv, new_knots);
    for idim = 1:ndim
        ccrv.knots{idim} = ccrv.knots{idim}(n_ins_start(idim)+1 : end - n_ins_end(idim));
        indices{idim} = n_ins_start(idim)+1 : ccrv.number(idim)-n_ins_end(idim);
    end
    ccrv.coefs = ccrv.coefs(1:4,indices{:});
end
ccrv.number = ccrv.number - n_ins_start - n_ins_end;
%-----------------------------------------------------------------------------------------------------------------%
end