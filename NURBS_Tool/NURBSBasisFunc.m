function [B, id] = NURBSBasisFunc(points, NURBS)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSBasisFunc: Basis functions for NURBS (which evaluate the NURBS basis functions at the given parametric
% knot values, we should note that the parametric knot values are different with control points)
%
% Calling Sequence:
%    B     = NURBSBasisFunc(u, crv)
%    B     = NURBSBasisFunc(u, v}, srf)
%   [B, N] = NURBSBasisFunc(u, v}, srf)
%   [B, N] = NURBSBasisFunc(pts, srf)
%   [B, N] = NURBSBasisFunc(u, v, w}, vol)
%   [B, N] = NURBSBasisFunc(pts, vol)
%
% INPUT:
%      points : indicates the evaluated parametric points;
%      NURBS: the definition of B-NURBS in NURBS.mat;
%      u   - parametric coordinates along u direction
%      v   - parametric coordinates along v direction
%      w   - parametric coordinates along w direction
%      pts - array of scattered points in parametric domain, array size: (ndim,num_points)
%      crv - NURBS curve
%      srf - NURBS surface
%      vol - NURBS volume
%
%    If the parametric coordinates are given in a cell-array, the values
%     are computed in a tensor product set of points
%
% OUTPUT:
%      B - Value of the basis functions at the points size(B)=[npts, prod(nrb.order)]
%      N - Indices of the basis functions that are nonvanishing at each
%          point. size(N) == size(B)
%
% Example 1:
%      U = [0 0 0 0 1 1 1 1];
%      x = [0 1/3 2/3 1] ;
%      y = [0 0 0 0];
%      w = [1 1 1 1];
%      nrb = NURBSmak([x;y;y;w], U);
%      u = linspace(0, 1, 30)';
%      [B, id] = NURBSBasisFunc(u, nrb); or B = NURBSbasisfun(3, u, w, U);
%      xplot = sum(bsxfun(@(x,y) x.*y, B, x),2);
%      title('Cubic Bernstein polynomials')
%      hold off
%
% Example 2:
%      U = [0 0 0 0 1 1 1 1];
%      x = [0 1/3 2/3 1] ;
%      y = [0 0 0 0];
%      w = rand(1,4);
%      nrb = NURBSmak ([x;y;y;w], U);
%      u = linspace(0, 1, 30);
%      B = NURBSBasisFunc (u, nrb);
%      N = NURBSbasisfun(3, u, w, U);
%      xplot = sum(bsxfun(@(x,y) x.*y, B, x),2);
%      plot(xplot,B)
%      plot(xplot,N)
%
% Example 3: (including elevate degree and insert knot)
%      p = 1;   q = 2;   m = 2; n = 3;
%      nrb = NURBS4surf([0 0], [1 0], [0 1], [1 1]);
%      nrb = NURBSdegelev(nrb, [p-1, q-1]);
%      aux1 = linspace(0,1,m); aux2 = linspace(0,1,n);
%      nrb = NURBSkntins(nrb, {aux1(2:end-1), aux2(2:end-1)});
%      u = rand (1, 3); v = rand (1, 2);
%      u = u - min (u); u = u / max (u);
%      v = v - min (v); v = v / max (v);
%      [B, N] = NURBSBasisFunc({u, v}, nrb);
% B =
% 
%     0.7232    0.2768         0         0         0         0
%     1.0000         0         0         0         0         0
%          0    1.0000         0         0         0         0
%          0         0         0         0    0.7232    0.2768
%          0         0         0         0    1.0000         0
%          0         0         0         0         0    1.0000
% 
% 
% N =
%  % all indices of basis functions (non-zero) located at the each knot span which is 
%    subject to the given parametric point. the number of basis function is
%    global ordering.
%      1     2     3     4     5     6 
%      1     2     3     4     5     6
%      1     2     3     4     5     6
%      3     4     5     6     7     8
%      3     4     5     6     7     8
%      3     4     5     6     7     8
%
% Example 4:
%      p1 = 2;   p2 = 3;   p3 = 2;
%      n1 = 4;   n2 = 5;   n3 = 4;
%      Lx = 1;  Ly = 1;   Lz = 1;
%      crv = NURBSline([1 0], [2 0]);
%      nrb = NURBSTransp(NURBSRevolve(crv, [], [0 0 1], pi/2));
%      nrb = NURBSExtrude(nrb, [0 0 1]);
%      nrb = NURBSdegelev(nrb, [p1-1, p2-2, p3-1]);
%      aux1 = linspace(0,1,n1); aux2 = linspace(0,1,n2); aux3 = linspace(0,1,n3);
%      nrb = NURBSkntins(nrb, {aux1(2:end-1), aux2(2:end-1), aux3(2:end-1)});
%      u = rand (1, 12); v = rand (1, 10); w = rand (1, 15);
%      u = u - min (u); u = u / max (u);
%      v = v - min (v); v = v / max (v);
%      w = w - min (w); w = w / max (w);
%      [B, N] = NURBSBasisFunc({u, v, w}, nrb);
%
% plot the NURBS basis functions
% U = [0 0 0 1 2 3 4 4 5 5 5];
% x = [0  1  2 2 4 5 2 1];
% y = [0 -1 -1 1 1 3 4 2];
% z = [0  0  0 0 0 0 0 0];
% w = [1 1 1 1 1 1 1 1];
% NURBS = NURBSmak ([x;y;z;w], U);
% NURBSplot(NURBS, 200, 'light', 'on')
% NURBSKntplot(NURBS)
% NURBSCtrlplot(NURBS)
% u = linspace(0, 5, 3000);
% [B, id] = NURBSBasisFunc (u, NURBS);
% id1 = zeros(size(u,NURBS.number));
% B1 = zeros(size(u,NURBS.number));
% u = linspace(0, 5, 3000);
% xplot1 = cell(NURBS.number,1);
% for i = 1:NURBS.number
%     for j = 1:size(id,2)
%         id1(find(id(:,j) == i),i) = i;
%         B1(find(id(:,j) == i),i) = B(find(id(:,j) == i),j);
%     end
%     xplot1{i} = find(id1(:,i)~=0);
% end
% for i = 1:NURBS.number
%     plot(u(xplot1{i}),B1(xplot1{i},i))
%     hold on
% end
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (   (nargin<2) ...
        || (nargout>2) ...
        || (~isstruct(NURBS)) ...
        || (iscell(points) && ~iscell(NURBS.knots)) ...
        || (~iscell(points) && iscell(NURBS.knots) && (size(points,1)~=numel(NURBS.number))) ...
        )
    error('Incorrect input arguments in nrbbasisfun');
end
if (~iscell(NURBS.knots)) %% NURBS curve
    knt = {NURBS.knots};
else                     %% NURBS surface or volume
    knt = NURBS.knots;
end
ndim = numel(NURBS.number);
w = reshape (NURBS.coefs(4,:), [NURBS.number 1]);
for idim = 1:ndim
    if (iscell(points))
        pts_dim = points{idim};
    else
        pts_dim = points(idim,:);
    end
    sp{idim} = findspan(NURBS.order(idim)-1, pts_dim, knt{idim});
    N{idim} = basisfun(sp{idim}, NURBS.order(idim)-1, pts_dim, knt{idim});
    num{idim} = numbasisfun(sp{idim}, pts_dim, NURBS.order(idim)-1, knt{idim}) + 1;
end
if (ndim == 1)
    id = num{1};
    B = reshape(w(num{1}), size(N{1})) .* N{1};
    B = bsxfun(@(x,y) x./y, B, sum(B,2));
    %      B = B ./ sum(B,2);
else
    if (iscell (points))
        npts_dim = cellfun(@numel, points);
        cumnpts = cumprod([1 npts_dim]);
        npts = prod(npts_dim);
        val_aux = 1;
        numaux = 1;
        cumorder = cumprod([1 NURBS.order]);
        cumnumber = cumprod([1 NURBS.number]);
        for idim = 1:ndim
            val_aux = kron(N{idim}, val_aux);
            num_dim = reshape(num{idim}, 1, npts_dim(idim), 1, NURBS.order(idim));
            num_dim = repmat(num_dim, cumnpts(idim), 1, cumorder(idim), 1);
            num_prev = reshape(numaux, cumnpts(idim), 1, cumorder(idim), 1);
            num_prev = repmat(num_prev, 1, npts_dim(idim), 1, NURBS.order(idim));
            numaux = sub2ind([cumnumber(idim) NURBS.number(idim)], num_prev, num_dim);
            numaux = reshape(numaux, cumnpts(idim+1), cumorder(idim+1));
        end
        B = reshape(val_aux, npts, prod (NURBS.order));
        id = reshape(numaux, npts, prod (NURBS.order));
        W = w(id);
        B = bsxfun(@(x,y) x./y, W.*B, sum (W .* B, 2));
    else
        npts = numel(points(1,:));
        B = zeros(npts, prod(NURBS.order));
        id = zeros(npts, prod(NURBS.order));
        local_num = cell (ndim, 1);
        for ipt = 1:npts
            val_aux = 1;
            for idim = 1:ndim
                val_aux = reshape(val_aux.' * N{idim}(ipt,:), 1, []);
                %           val_aux2 = kron (N{idim}(ipt,:), val_aux);
                local_num{idim} = num{idim}(ipt,:);
            end
            [local_num{:}] = ndgrid(local_num{:});
            id(ipt,:) = reshape(sub2ind (NURBS.number, local_num{:}), 1, size(id, 2));
            W = reshape(w(id(ipt,:)), size(val_aux));
            val_aux = W .* val_aux;
            B(ipt,:) = val_aux/sum (val_aux);
        end
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end