function ucrv = NURBSUnclamp(crv, k, xdim)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSUnclamp: Compute the knot vector and control points of the unclamped curve or surface.
%               Adapted from Algorithm A12.1 from 'The NURBS BOOK' pg577.
% Calling Sequence:
%   ucrv = NURBSUnclamp (crv, k)
%   ucrv = NURBSUnclamp (crv, k, dim)
%
% INPUT:
%   crv	: NURBS curve or surface, see NURBSmak.
%   k   : continuity for the unclamping (from 0 up to p-1)
%   dim : dimension in which to unclamp (all by default).
%
% OUTPUT:
%   ucrv: NURBS curve with unclamped knot vector, see NURBSmak
%
% Description:
%
%   Unclamps a curve, removing the open knot vector. Computes the new
%     knot vector and control points of the unclamped curve.
%
% Example 1:
% crv = NURBSCirc (1,[],0,2*pi/3);
% crv = NURBSdegelev (crv, 2);
% figure
% NURBSCtrlplot (crv); hold on
% NURBSCtrlplot (NURBSTransform (NURBSUnclamp (crv, 1), vectrans([-0.4, -0.4])));
% NURBSCtrlplot (NURBSTransform (NURBSUnclamp (crv, 2), vectrans([-0.8, -0.8])));
% NURBSCtrlplot (NURBSTransform (NURBSUnclamp (crv, 3), vectrans([-1.6, -1.6])));
% title ('Original curve and unclamped versions')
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
if (nargin < 3)
    xdim = 1:ndim;
end
%if (iscell (crv.knots))
if (numel(k) ~= ndim)
    k = k * ones(1, ndim);
end
Pw = crv.coefs;
for idim = xdim
    p  = crv.order(idim) - 1;
    U  = knt{idim};
    n  = crv.number(idim);
    m = n + p + 1;
    kk = k(idim);
    if (kk >= p)
        warning ('Taking the maximum k allowed, degree - 1')
        kk = p - 1;
    end
    % Unclamp at left end
    for ii=0:kk
        U(kk-ii+1) = U(kk-ii+2) - (U(n+1-ii) - U(n-ii));
    end
    Pw = permute (Pw, [1, circshift([2 3 4], [0, 1-idim])]);
    for ii = p-kk-1:p-2
        for jj = ii:-1:0
            alpha = (U(p+1) - U(p+jj-ii)) / (U(p+jj+2) - U(p+jj-ii));
            Pw(:,jj+1,:,:) = (Pw(:,jj+1,:,:) - alpha*Pw(:,jj+2,:,:))/(1-alpha);
        end
    end
    % Unclamp at right end
    for ii=0:kk
        U(m-kk+ii) = U(m-kk+ii-1) + U(p+ii+1+1) - U(p+ii+1);
    end
    for ii = p-kk-1:p-2
        for jj = ii:-1:0
            alpha = (U(n+1)-U(n-jj))/(U(n+2-jj+ii)-U(n-jj));
            Pw(:,n-jj,:,:) = (Pw(:,n-jj,:,:) - (1-alpha)*Pw(:,n-jj-1,:,:))/alpha;
        end
    end
    Pw = permute (Pw, [1, circshift([2 3 4], [0, idim-1])]);
    knt{idim} = U;
end
if (~curve)
    ucrv = NURBSmak (Pw, knt);
else
    ucrv = NURBSmak (Pw, knt{:});
%-----------------------------------------------------------------------------------------------------------------%
end