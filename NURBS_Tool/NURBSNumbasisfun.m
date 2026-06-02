function idx = NURBSNumbasisfun(points, NURBS)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSNumbasisfun:  Numbering of basis functions for NURBS at all knot spans subject to 
%                    the given evaluated parametric points 'points', and the numerbering is global.
%
% Calling Sequence:
%   N = NURBSNumbasisfun(u, crv)
%   N = NURBSNumbasisfun({u, v}, srf)
%   N = NURBSNumbasisfun(p, srf)
%   N = NURBSNumbasisfun({u, v, w}, vol)
%   N = NURBSNumbasisfun(p, vol)
%
% INPUT:
%   u or p(1,:,:)  - parametric points along u direction
%   v or p(2,:,:)  - parametric points along v direction
%   w or p(3,:,:)  - parametric points along w direction
%   crv - NURBS curve
%   srf - NURBS surface
%   vol - NURBS volume
%
% OUTPUT:
%   N - Indices of the basis functions that are nonvanishing at each
%   point. size(N) == [npts, prod(nrb.order)]
%
% Example 1
%   p = 2;   q = 3;   m = 4; n = 5;
%   Lx  = 1; Ly  = 1;
%   nrb = NURBS4surf([0 0], [1 0], [0 1], [1 1]);
%   nrb = NURBSdegelev(nrb, [p-1, q-1]);
%   ikx = linspace(0,1,m); iky = linspace(0,1,n);
%   nrb = NURBSkntins(nrb, {ikx(2:end-1), iky(2:end-1)});
%   nrb.coefs (4,:,:) = nrb.coefs (4,:,:) + rand (size (nrb.coefs (4,:,:)));
%   u = rand (1, 5); v = rand (1, 2);
%   u = (u-min (u))/max (u-min (u));
%   v = (v-min (v))/max (v-min (v));
%   N = NURBSNumbasisfun ({u, v}, nrb);
%
% N = 
% the numbers of non-zero basis functions at each evaluated parametric point. (p+1)*(q+1)
% 
%      1     2     3     6     7     8    11    12    13    16    17    18
%      3     4     5     8     9    10    13    14    15    18    19    20
%      1     2     3     6     7     8    11    12    13    16    17    18
%      3     4     5     8     9    10    13    14    15    18    19    20
%      3     4     5     8     9    10    13    14    15    18    19    20
%     16    17    18    21    22    23    26    27    28    31    32    33
%     18    19    20    23    24    25    28    29    30    33    34    35
%     16    17    18    21    22    23    26    27    28    31    32    33
%     18    19    20    23    24    25    28    29    30    33    34    35
%     18    19    20    23    24    25    28    29    30    33    34    35
%     16    17    18    21    22    23    26    27    28    31    32    33
%     18    19    20    23    24    25    28    29    30    33    34    35
%     16    17    18    21    22    23    26    27    28    31    32    33
%     18    19    20    23    24    25    28    29    30    33    34    35
%     18    19    20    23    24    25    28    29    30    33    34    35
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (   (nargin<2) ...
        || (nargout>1) ...
        || (~isstruct(NURBS)) ...
        || (iscell(points) && ~iscell(NURBS.knots)) ...
        || (~iscell(points) && iscell(NURBS.knots) && (size(points,1)~=numel(NURBS.number))) ...
        )
    error('Incorrect input arguments in nrbnumbasisfun');
end
if (~iscell(NURBS.knots))          %% NURBS curve
    iv  = findspan (NURBS.number-1, NURBS.order-1, points, NURBS.knots);
    idx = numbasisfun (iv, points, NURBS.order-1, NURBS.knots);
else
    ndim = numel (NURBS.number);
    if (iscell (points))
        for idim = 1:ndim
            pts_dim = points{idim};
            sp{idim} = findspan(NURBS.order(idim)-1, pts_dim, NURBS.knots{idim});
            %         N{idim} = basisfun(sp{idim}, pts_dim, nrb.order(idim)-1, nrb.knots{idim});
            num{idim} = numbasisfun(sp{idim}, pts_dim, NURBS.order(idim)-1, NURBS.knots{idim}) + 1;
        end
        npts_dim = cellfun (@numel, points);
        cumnpts = cumprod([1 npts_dim]);
        npts = prod (npts_dim);
        numaux = 1;
        cumorder = cumprod ([1 NURBS.order]);
        cumnumber = cumprod ([1 NURBS.number]);
        for idim = 1:ndim
            num_dim = reshape (num{idim}, 1, npts_dim(idim), 1, NURBS.order(idim));
            num_dim = repmat (num_dim, cumnpts(idim), 1, cumorder(idim), 1);
            num_prev = reshape (numaux, cumnpts(idim), 1, cumorder(idim), 1);
            num_prev = repmat (num_prev, 1, npts_dim(idim), 1, NURBS.order(idim));
            numaux = sub2ind ([cumnumber(idim) NURBS.number(idim)], num_prev, num_dim);
            numaux = reshape (numaux, cumnpts(idim+1), cumorder(idim+1));
        end
        idx = reshape (numaux, npts, prod (NURBS.order));
    else
        for idim = 1:ndim
            pts_dim = points(idim,:);
            sp{idim} = findspan(NURBS.order(idim)-1, pts_dim, NURBS.knots{idim});
            %         N{idim} = basisfun(sp{idim}, pts_dim, nrb.order(idim)-1, nrb.knots{idim});
            num{idim} = numbasisfun(sp{idim}, pts_dim, NURBS.order(idim)-1, NURBS.knots{idim}) + 1;
        end
        npts = numel (points(1,:));
        idx = zeros (npts, prod(NURBS.order));
        local_num = cell (ndim, 1);
        for ipt = 1:npts
            for idim = 1:ndim
                local_num{idim} = num{idim}(ipt,:);
            end
            [local_num{:}] = ndgrid (local_num{:});
            idx(ipt,:) = reshape (sub2ind (NURBS.number, local_num{:}), 1, size(idx, 2));
        end
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end