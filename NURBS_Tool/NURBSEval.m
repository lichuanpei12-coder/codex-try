function [p,w] = NURBSEval(NURBS,EvalParPo)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSEval evaluate the NURBS curve/surface/volume at the given parametric points.
%
% Calling Sequences: NURBS including three types: curve, surface and volume;
%   [p,w] = NURBSEval(crv,EvalParPo_u)
%   [p,w] = NURBSEval(srf,{EvalParPo_u,EvalParPo_v})
%   [p,w] = NURBSEval(vol,{EvalParPo_u,EvalParPo_v,EvalParPo_w})
%   [p,w] = NURBSEval(srf,ParPoints)
%
% INPUT:
%
%   NURBS: NURBS curve, surface, volume and the detailed referring to the function 'NURBSmak.m';
%   EvalParPo_u: Parametric evaluation points along U direction.
%   EvalParPo_v: Parametric evaluation points along V direction.
%   EvalParPo_w: Parametric evaluation points along W direction.
%   ParPoints: Array of scattered points in parametric domain
%
% OUTPUT:
%
%   p: Evaluated points on the NURBS curve, surface or volume as Cartesian coordinates (x,y,z).
% 	   If w is included on the lhs argument list the points are returned as homogeneous coordinates
%      (wx,wy,wz).
%   w: Weights of the homogeneous coordinates of the evaluated points. Note inclusion of
% 	   this argument changes the type of coordinates returned in p (see above).
%
% Description:
%
%   Evaluation of NURBS curves, surfaces or volume at parametric points along
%   the U, V and W directions. Either homogeneous coordinates are returned
%   if the weights are requested in the lhs arguments, or as Cartesian coordinates.
%   This function utilises the 'C' interface BsplineCurve.
%
% Example 1:
%   NURBSSurf = NURBStestSurf;
%   p = NURBSEval(NURBSSurf,{linspace(0.0,1.0,20) linspace(0.0,1.0,20)});
%   h = surf(squeeze(p(1,:,:)),squeeze(p(2,:,:)),squeeze(p(3,:,:)));
%   title('Test surface.');
%
% Example 2:
%   knots{1} = [0 0 0 1 1 1];
%   knots{2} = [0 0 0 .5 1 1 1];
%   knots{3} = [0 0 0 0 1 1 1 1];
%   cx = [0 0.5 1]; nx = length(cx);
%   cy = [0 0.25 0.75 1]; ny = length(cy);
%   cz = [0 1/3 2/3 1]; nz = length(cz);
%   coefs(1,:,:,:) = repmat(reshape(cx,nx,1,1),[1 ny nz]);
%   coefs(2,:,:,:) = repmat(reshape(cy,1,ny,1),[nx 1 nz]);
%   coefs(3,:,:,:) = repmat(reshape(cz,1,1,nz),[nx ny 1]);
%   coefs(4,:,:,:) = 1 or 2;
%   NURBS = NURBSmak(coefs, knots);
%   x = rand(5,1); y = rand(5,1); z = rand(5,1);
%   EvalParPo = [x y z]';
%   points = NURBSEval(NURBS,EvalParPo);
%   when w = 1;
%   points =
%       0.7060    0.0318    0.2769    0.0462    0.0971
%       0.8235    0.6948    0.3171    0.9502    0.0344
%       0.4387    0.3816    0.7655    0.7952    0.1869
%   when w = 2;
%   points =
%       the coordinates of points are (w*x,w*y,w*z), each evaluated point
%       has its corresponding weight.
%       0.2449    0.2228    0.3232    0.3547    0.3773
%       0.1380    0.3399    0.3275    0.0813    0.0595
%       0.2492    0.4799    0.1702    0.2926    0.1119
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (nargin < 2)
    error('Not enough input arguments');
end
foption = 1;    % output format 3D cartesian coordinates
if (nargout == 2)
    foption = 0;  % output format 4D homogenous coordinates
end
if (~isstruct(NURBS))
    error('NURBS representation is not structure!');
end
if (~strcmp(NURBS.form,'B-NURBS'))
    error('Not a recognised NURBS representation');
end
if (iscell(NURBS.knots))
    if (size(NURBS.knots,2) == 3) % NURBS structure represents a volume
        num1 = NURBS.number(1);
        num2 = NURBS.number(2);
        num3 = NURBS.number(3);
        degree = NURBS.order-1;
        if (iscell(EvalParPo))
            nt1 = numel(EvalParPo{1});
            nt2 = numel(EvalParPo{2});
            nt3 = numel(EvalParPo{3});
            % evaluate along the w direction
            val = reshape(NURBS.coefs, 4*num1*num2, num3);
            val = BsplineCurve(degree(3), val, NURBS.knots{3}, EvalParPo{3});
            val = reshape(val, [4 num1 num2 nt3]);
            % Evaluate along the v direction
            val = permute(val, [1 2 4 3]);
            val = reshape(val, 4*num1*nt3, num2);
            val = BsplineCurve(degree(2), val, NURBS.knots{2}, EvalParPo{2});
            val = reshape(val, [4 num1 nt3 nt2]);
            val = permute(val, [1 2 4 3]);
            % Evaluate along the u direction
            val = permute(val, [1 3 4 2]);
            val = reshape(val, 4*nt2*nt3, num1);
            val = BsplineCurve(degree(1), val, NURBS.knots{1}, EvalParPo{1});
            val = reshape(val, [4 nt2 nt3 nt1]);
            val = permute(val, [1 4 2 3]);
            pnts = val;
            p = pnts(1:3,:,:,:);
            w = pnts(4,:,:,:);
            if (foption)
                p = p./repmat(w,[3 1 1 1]);
            end
        else
            % Evaluate at scattered points
            % EvalParPo(1,:) represents the u direction
            % EvalParPo(2,:) represents the v direction
            % EvalParPo(3,:) represents the w direction
            st = size(EvalParPo);
            if (st(1) ~= 3 && st(2) == 3 && numel(st) == 2)
                EvalParPo = EvalParPo';
                st = size(EvalParPo);
            end
            nt = prod(st(2:end));
            EvalParPo = reshape(EvalParPo, [3, nt]);
            % evaluate along the w direction
            val = reshape(NURBS.coefs,4*num1*num2,num3);
            val = BsplineCurve(degree(3),val,NURBS.knots{3},EvalParPo(3,:));
            val = reshape(val,[4 num1 num2 nt]);
            % evaluate along the v direction
            val2 = zeros(4*num1,nt);
            for v = 1:nt
                coefs = reshape(val(:,:,:,v),4*num1,num2);
                val2(:,v) = BsplineCurve(degree(2),coefs,NURBS.knots{2},EvalParPo(2,v));
            end
            val2 = reshape(val2,[4 num1 nt]);
            % evaluate along the u direction
            pnts = zeros(4,nt);
            for v = 1:nt
                coefs = reshape(val2(:,:,v), [4 num1]);
                pnts(:,v) = BsplineCurve(degree(1),coefs,NURBS.knots{1},EvalParPo(1,v));
            end
            w = pnts(4,:);
            p = pnts(1:3,:);
            if (foption)
                p = p./repmat(w,[3, 1]);
            end
            if (numel(st) ~= 2)
                w = reshape(w, [st(2:end)]);
                p = reshape(p, [3, st(2:end)]);
            end
        end
    elseif (size(NURBS.knots,2) == 2)
        % NURBS structure represents a surface
        num1 = NURBS.number(1);
        num2 = NURBS.number(2);
        degree = NURBS.order-1;
        if (iscell(EvalParPo))
            % Evaluate over a [u,v] grid
            % EvalParPo{1} represents the u direction
            % EvalParPo{2} represents the v direction
            nt1 = length(EvalParPo{1});
            nt2 = length(EvalParPo{2});
            % Evaluate along the v direction
            val = reshape(NURBS.coefs,4*num1,num2);
            val = BsplineCurve(degree(2),val,NURBS.knots{2},EvalParPo{2});
            val = reshape(val,[4 num1 nt2]);
            % Evaluate along the u direction
            val = permute(val,[1 3 2]);
            val = reshape(val,4*nt2,num1);
            val = BsplineCurve(degree(1),val,NURBS.knots{1},EvalParPo{1});
            val = reshape(val,[4 nt2 nt1]);
            val = permute(val,[1 3 2]);
            w = val(4,:,:);
            p = val(1:3,:,:);
            if (foption)
                p = p./repmat(w,[3 1 1]);
            end
        else
            % Evaluate at scattered points
            % EvalParPo(1,:) represents the u direction
            % EvalParPo(2,:) represents the v direction
            st = size(EvalParPo);
            if (st(1) ~= 2 && st(2) == 2 && numel(st) == 2)
                EvalParPo = EvalParPo';
                st = size(EvalParPo);
            end
            nt = prod(st(2:end));
            EvalParPo = reshape(EvalParPo, [2, nt]);
            val = reshape(NURBS.coefs,4*num1,num2);
            val = BsplineCurve(degree(2),val,NURBS.knots{2},EvalParPo(2,:));
            val = reshape(val,[4 num1 nt]);
            % evaluate along the u direction
            pnts = zeros(4,nt);
            for v = 1:nt
                coefs = reshape(val(:,:,v), [4 num1]);
                pnts(:,v) = BsplineCurve(degree(1),coefs,NURBS.knots{1},EvalParPo(1,v));
            end
            w = pnts(4,:);
            p = pnts(1:3,:);
            if (foption)
                p = p./repmat(w,[3, 1]);
            end
            if (numel(st) ~= 2)
                w = reshape(w, [st(2:end)]);
                p = reshape(p, [3, st(2:end)]);
            end
        end
    end
else
    % NURBS structure represents a curve
    % EvalParPo represent a vector of parametric points in the u direction
    if (iscell(EvalParPo) && numel(EvalParPo) == 1)
        EvalParPo = cell2mat(EvalParPo);
    end
    st = size(EvalParPo);
    val = BsplineCurve(NURBS.order-1,NURBS.coefs,NURBS.knots,EvalParPo(:)');
    w = val(4,:);
    p = val(1:3,:);
    if foption
        p = p./repmat(w,3,1);
    end
    if (st(1) ~= 1 || numel(st) ~= 2)
        w = reshape(w, st);
        p = reshape(p, [3, st]);
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end