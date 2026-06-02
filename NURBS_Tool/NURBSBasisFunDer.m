function varargout = NURBSBasisFunDer(points, NURBS)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSBasisFunDer:  The derivatives of NURBS basis functions
%
% Calling Sequence:
%   Bu          = NURBSBasisFunDer(u, crv)
%   [Bu, N]     = NURBSBasisFunDer(u, crv)
%   [Bu, Bv]    = NURBSBasisFunDer({u, v}, srf)
%   [Bu, Bv, N] = NURBSBasisFunDer({u, v}, srf)
%   [Bu, Bv, N] = NURBSBasisFunDer(pts, srf)
%   [Bu, Bv, Bw] = NURBSBasisFunDer({u, v, w}, vol)
%   [Bu, Bv, Bw, N] = NURBSBasisFunDer({u, v, w}, vol)
%   [Bu, Bv, Bw, N] = NURBSBasisFunDer(pts, vol)
%
%    INPUT:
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
%    OUTPUT:
%
%      Bu - Basis functions derivatives WRT direction u, size(Bu)=[npts, prod(nrb.order)]
%      Bv - Basis functions derivatives WRT direction v, size(Bv) == size(Bu)
%      Bw - Basis functions derivatives WRT direction w  size(Bw) == size(Bu)
%      N - Indices of the basis functions that are nonvanishing at each point. size(N) == size(Bu)
%          global ordering of basis functions at each knot span subject to the defined each point.
%
% Example 1:
%      U = [0 0 0 0 1 1 1 1];
%      x = [0 1/3 2/3 1] ;
%      y = [0 0 0 0];
%      w = [1 1 1 1];
%      nrb = NURBSmak ([x;y;y;w], U);
%      u = linspace(0, 1, 30);
%      [Bu, id] = NURBSBasisFunDer (u, nrb);
%      plot(u, Bu)
%      title('Derivatives of the cubic Bernstein polynomials')
%      hold off
%
% Example 2:
%      U = [0 0 0 0 1 1 1 1];
%      x = [0 1/3 2/3 1] ;
%      y = [0 0 0 0];
%      w = rand(1,4);
%      nrb = NURBSmak ([x;y;y;w], U);
%      u = linspace(0, 1, 30);
%      [Bu, id] = NURBSBasisFunDer (u, nrb);
%      plot(u, Bu)
%      title('Derivatives of the cubic Bernstein polynomials')
%      hold off
%
% Example 3:
%      p = 2;   q = 3;   m = 4; n = 5;
%      Lx  = 1; Ly  = 1;
%      u = linspace(0, 1, 400);
%      nrb = NURBS4surf([0 0], [1 0], [0 1], [1 1]);
%      nrb = NURBSdegelev(nrb, [p-1, q-1]);
%      aux1 = linspace(0,1,m); aux2 = linspace(0,1,n);
%      nrb = NURBSkntins(nrb, {aux1(2:end-1), aux2(2:end-1)});
%      nrb.coefs (4,:,:) = nrb.coefs(4,:,:) + rand (size (nrb.coefs (4,:,:)));
%      [Bu, Bv, N] = NURBSBasisFunDer({rand(1, 3), rand(1, 2)}, nrb);
%
% Bu = in each row, only one-order derivatives of all non-zero basis functions at each point are computed.
% 
%    -0.1129   -0.0091    0.1396   -0.9605   -0.0566    1.0948   -0.4467   -0.0316    0.3960   -0.0482   -0.0025    0.0377
%    -0.2380    0.0729    0.1281   -1.2160    0.6198    0.7956   -0.8658    0.2883    0.4442   -0.0947    0.0311    0.0346
%    -0.1835    0.1796    0.0488   -1.5612    1.1158    0.3823   -0.7261    0.6229    0.1383   -0.0784    0.0485    0.0132
%    -0.8371   -0.1478    1.0069   -0.5527   -0.0713    0.6127   -0.0360   -0.0056    0.0310   -0.0007   -0.0001    0.0005
%    -1.8312    0.6381    1.0154   -0.7260    0.4213    0.4896   -0.0724    0.0274    0.0383   -0.0013    0.0005    0.0005
%    -1.4393    1.2215    0.3631   -0.9503    0.5890    0.2210   -0.0619    0.0460    0.0112   -0.0011    0.0006    0.0002
% 
% 
% Bv = in each row, only one-order derivatives of all non-zero basis functions at each point are computed.
% 
%    -0.2307   -1.7525   -0.3249   -0.1931   -1.0713   -0.2506    0.3774    2.5137    0.3810    0.0824    0.3953    0.0733
%    -0.4786   -1.3213   -0.3146   -0.2717   -1.2490   -0.2172    0.6852    2.0575    0.4295    0.1543    0.4573    0.0688
%    -0.6866   -1.4983   -0.0415   -0.6073   -0.9678   -0.0339    1.0996    2.1036    0.0477    0.2419    0.3333    0.0092
%    -0.9634   -7.3187   -1.3567    1.0387    5.7632    1.3483    0.1680    1.1188    0.1696    0.0048    0.0230    0.0043
%    -2.2429   -6.1916   -1.4745    1.3029    5.9896    1.0417    0.3310    0.9939    0.2075    0.0096    0.0286    0.0043
%    -3.0089   -6.5658   -0.1820    3.1035    4.9460    0.1730    0.5071    0.9701    0.0220    0.0145    0.0200    0.0006
% 
% 
% N = in each row, the numbers of all non-zero basis functions at each point are given.
% 
%      2     3     4     7     8     9    12    13    14    17    18    19
%      1     2     3     6     7     8    11    12    13    16    17    18
%      2     3     4     7     8     9    12    13    14    17    18    19
%      2     3     4     7     8     9    12    13    14    17    18    19
%      1     2     3     6     7     8    11    12    13    16    17    18
%      2     3     4     7     8     9    12    13    14    17    18    19
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (   (nargin<2) ...
        || (nargout>4) ...
        || (~isstruct(NURBS)) ...
        || (iscell(points) && ~iscell(NURBS.knots)) ...
        || (~iscell(points) && iscell(NURBS.knots) && (size(points,1)~=numel(NURBS.number))) ...
        || (~iscell(NURBS.knots) && (nargout>2)) ...
        )
    error('Incorrect input arguments in nrbbasisfunder');
end
if (~iscell(NURBS.knots)) %% NURBS curve
    knt = {NURBS.knots};
else                     %% NURBS surface or volume
    knt = NURBS.knots;
end
ndim = numel(NURBS.number);
w = reshape(NURBS.coefs(4,:), [NURBS.number 1]);
for idim = 1:ndim
    if (iscell(points))
        pts_dim = points{idim};
    else
        pts_dim = points(idim,:);
    end
    sp{idim} = findspan(NURBS.order(idim)-1, pts_dim, knt{idim});
    Nprime = basisfunDerK(sp{idim}, pts_dim, NURBS.order(idim)-1, knt{idim}, 1);
    N{idim} = reshape(Nprime(:,1,:), numel(pts_dim), NURBS.order(idim));
    Nder{idim} = reshape(Nprime(:,2,:), numel(pts_dim), NURBS.order(idim));
    num{idim} = numbasisfun(sp{idim}, pts_dim, NURBS.order(idim)-1, knt{idim}) + 1;
end
if (ndim == 1)
    B1 = reshape(w(num{1}), size(N{1})) .* N{1};
    W = sum (B1, 2);
    B2 = reshape(w(num{1}), size(N{1})) .* Nder{1};
    Wder = sum (B2, 2);
    B2 = bsxfun(@(x,y) x./y, B2, W);
    B1 = bsxfun(@(x,y) x.*y, B1, Wder./W.^2);
    B = B2 - B1;
    varargout{1} = B;
    varargout{2} = num{1};
else
    id = NURBSNumbasisfun(points, NURBS);
    if (iscell (points))
        npts_dim = cellfun(@numel, points);
        npts = prod (npts_dim);
        val_aux = 1;
        val_ders = repmat({1}, ndim, 1);
        for idim = 1:ndim
            val_aux = kron(N{idim}, val_aux);
            for jdim = 1:ndim
                if (idim == jdim)
                    val_ders{idim} = kron(Nder{jdim}, val_ders{idim});
                else
                    val_ders{idim} = kron(N{jdim}, val_ders{idim});
                end
            end
        end
        B1 = w(id) .* reshape(val_aux, npts, prod(NURBS.order));
        W = sum (B1, 2);
        for idim = 1:ndim
            B2 = w(id) .* reshape(val_ders{idim}, npts, prod(NURBS.order));
            Wder = sum (B2, 2);
            varargout{idim} = bsxfun(@(x,y) x./y, B2, W) - bsxfun (@(x,y) x.*y, B1, Wder ./ W.^2);
        end
    else
        npts = numel(points(1,:));
        B = zeros (npts, prod(NURBS.order));
        Bder = repmat({B}, ndim, 1);
        for ipt = 1:npts
            val_aux = 1;
            val_ders = repmat({1}, ndim, 1);
            for idim = 1:ndim
                val_aux = reshape(val_aux.' * N{idim}(ipt,:), 1, []);
                %           val_aux = kron (N{idim}(ipt,:), val_aux);
                for jdim = 1:ndim
                    if (idim == jdim)
                        val_ders{idim} = reshape(val_ders{idim}.' * Nder{jdim}(ipt,:), 1, []);
                    else
                        val_ders{idim} = reshape(val_ders{idim}.' * N{jdim}(ipt,:), 1, []);
                    end
                end
            end
            wval = reshape(w(id(ipt,:)), size(val_aux));
            val_aux = val_aux .* wval;
            W = sum (val_aux);
            for idim = 1:ndim
                val_ders{idim} = val_ders{idim}.* wval;
                Wder = sum (val_ders{idim});
                Bder{idim}(ipt,:) = bsxfun(@(x,y) x./y, val_ders{idim}, W) - bsxfun (@(x,y) x.*y, val_aux, Wder ./ W.^2);
            end
        end
        varargout(1:ndim) = Bder(1:ndim);
    end
    if (nargout > ndim)
        varargout{ndim+1} = id;
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end