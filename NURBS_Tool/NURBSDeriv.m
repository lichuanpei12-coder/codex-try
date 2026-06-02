function varargout = NURBSDeriv(nurbs)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBDERIV: Construct the first and second derivative representation of a NURBS curve, surface or volume.
%
% Calling Sequence:
%   ders = NURBSDeriv(nrb);
%   [ders, ders2] = NURBSDeriv(nrb);
%
% INPUT:
%   nrb		: NURBS data structure, see NURBSmak.
%
% OUTPUT:
%   ders:  A data structure that represents the first derivatives of a NURBS curve, surface or volume.
%   ders2: A data structure that represents the second derivatives of a NURBS curve, surface or volume.
%
% Description:
%   The derivatives of a B-Spline are themselves a B-Spline of lower degree,
%   giving an efficient means of evaluating multiple derivatives. However,
%   although the same approach can be applied to NURBS, the situation for
%   NURBS is more complex. We have followed in this function the same idea
%   that was already used for the first derivative in the function nrbderiv.
%   The second derivative data structure can be evaluated later with the
%   function nrbdeval.
%
% demo 1:
% crv = NURBStestCrv;
% NURBSplot(crv,48);
% title('First derivatives along a test curve.');
% tt = linspace(0.0,1.0,9);
% dcrv = NURBSDeriv(crv);
% [p1, dp] = NURBSDeval(crv,dcrv,tt);
% p2 = vecnorm(dp);
% hold on;
% plot(p1(1,:),p1(2,:),'ro');
% h = quiver(p1(1,:),p1(2,:),p2(1,:),p2(2,:),0);
% set(h,'Color','black');
% hold off;
%
% demo 2
% srf = NURBStestSurf;
% p = NURBSEval(srf,{linspace(0.0,1.0,20) linspace(0.0,1.0,20)});
% h = surf(squeeze(p(1,:,:)),squeeze(p(2,:,:)),squeeze(p(3,:,:)));
% set(h,'FaceColor','blue','EdgeColor','blue');
% title('First derivatives over a test surface.');
% npts = 5;
% tt = linspace(0.0,1.0,npts);
% dsrf = NURBSDeriv(srf);
% [p1, dp] = NURBSDeval(srf, dsrf, {tt, tt});
% up2 = vecnorm(dp{1});
% vp2 = vecnorm(dp{2});
% hold on;
% plot3(p1(1,:),p1(2,:),p1(3,:),'ro');
% h1 = quiver3(p1(1,:),p1(2,:),p1(3,:),up2(1,:),up2(2,:),up2(3,:));
% h2 = quiver3(p1(1,:),p1(2,:),p1(3,:),vp2(1,:),vp2(2,:),vp2(3,:));
% set(h1,'Color','black');
% set(h2,'Color','black');
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (~isstruct(nurbs))
    error('NURBS representation is not structure!');
end
if (~strcmp(nurbs.form,'B-NURBS'))
    error('Not a recognised NURBS representation');
end
% We raise the degree to avoid errors in the computation of the second
% derivative
if (iscell (nurbs.knots))
    ndim = size(nurbs.knots, 2);
else
    ndim = 1;
end
if (nargout == 2)
    degelev  = max (2*ones(1, ndim) - (nurbs.order-1), 0);
    nurbs    = NURBSdegelev(nurbs, degelev);
end
degree = nurbs.order - 1;
if (ndim == 3)
    % NURBS structure represents a volume
    num1 = nurbs.number(1);
    num2 = nurbs.number(2);
    num3 = nurbs.number(3);
    % taking derivatives along the u direction
    dknots = nurbs.knots;
    dcoefs = permute (nurbs.coefs,[1 3 4 2]);
    dcoefs = reshape (dcoefs,4*num2*num3,num1);
    [dcoefs,dknots{1}] = Bsplinederiv (degree(1),dcoefs,nurbs.knots{1});
    dcoefs = permute (reshape (dcoefs,[4 num2 num3 size(dcoefs,2)]),[1 4 2 3]);
    dnurbs{1} = NURBSmak (dcoefs, dknots);
    if (nargout == 2)
        % taking second derivative along the u direction (duu)
        dknots2 = dknots;
        dcoefs2 = permute (dcoefs, [1 3 4 2]);
        dcoefs2 = reshape (dcoefs2, 4*num2*num3, []);
        [dcoefs2, dknots2{1}] = Bsplinederiv (degree(1)-1, dcoefs2, dknots{1});
        dcoefs2 = permute (reshape (dcoefs2, 4, num2, num3, []), [1 4 2 3]);
        dnurbs2{1,1} = NURBSmak (dcoefs2, dknots2);
        % taking second derivative along the v direction (duv and dvu)
        dknots2 = dknots;
        dcoefs2 = permute (dcoefs,[1 2 4 3]);
        dcoefs2 = reshape (dcoefs2, 4*(num1-1)*num3, num2);
        [dcoefs2, dknots2{2}] = Bsplinederiv (degree(2), dcoefs2, dknots{2});
        dcoefs2 = permute (reshape (dcoefs2, 4, num1-1, num3, []), [1 2 4 3]);
        dnurbs2{1,2} = NURBSmak (dcoefs2, dknots2);
        dnurbs2{2,1} = dnurbs2{1,2};
        % taking second derivative along the w direction (duw and dwu)
        dknots2 = dknots;
        dcoefs2 = reshape (dcoefs, 4*(num1-1)*num2, num3);
        [dcoefs2, dknots2{3}] = Bsplinederiv (degree(3), dcoefs2, dknots{3});
        dcoefs2 = reshape (dcoefs2, 4, num1-1, num2, []);
        dnurbs2{1,3} = NURBSmak (dcoefs2, dknots2);
        dnurbs2{3,1} = dnurbs2{1,3};
    end
    % taking derivatives along the v direction
    dknots = nurbs.knots;
    dcoefs = permute (nurbs.coefs,[1 2 4 3]);
    dcoefs = reshape (dcoefs,4*num1*num3,num2);
    [dcoefs,dknots{2}] = Bsplinederiv (degree(2),dcoefs,nurbs.knots{2});
    dcoefs = permute (reshape (dcoefs,[4 num1 num3 size(dcoefs,2)]),[1 2 4 3]);
    dnurbs{2} = NURBSmak (dcoefs, dknots);
    if (nargout == 2)
        % taking second derivative along the v direction (dvv)
        dknots2 = dknots;
        dcoefs2 = permute (dcoefs,[1 2 4 3]);
        dcoefs2 = reshape (dcoefs2, 4*num1*num3, num2-1);
        [dcoefs2, dknots2{2}] = Bsplinederiv (degree(2)-1, dcoefs2, dknots{2});
        dcoefs2 = permute (reshape (dcoefs2, 4, num1, num3, []), [1 2 4 3]);
        dnurbs2{2,2} = NURBSmak (dcoefs2, dknots2);
        % taking second derivative along the w direction (dvw and dwv)
        dknots2 = dknots;
        dcoefs2 = reshape (dcoefs, 4*num1*(num2-1), num3);
        [dcoefs2, dknots2{3}] = Bsplinederiv (degree(3), dcoefs2, dknots{3});
        dcoefs2 = reshape (dcoefs2, 4, num1, num2-1, []);
        dnurbs2{2,3} = NURBSmak (dcoefs2, dknots2);
        dnurbs2{3,2} = dnurbs2{2,3};
    end
    % taking derivatives along the w direction
    dknots = nurbs.knots;
    dcoefs = reshape (nurbs.coefs,4*num1*num2,num3);
    [dcoefs,dknots{3}] = Bsplinederiv (degree(3),dcoefs,nurbs.knots{3});
    dcoefs = reshape (dcoefs,[4 num1 num2 size(dcoefs,2)]);
    dnurbs{3} = NURBSmak (dcoefs, dknots);
    if (nargout == 2)
        % taking second derivative along the w direction (dww)
        dknots2 = dknots;
        dcoefs2 = reshape (dcoefs, 4*num1*num2, num3-1);
        [dcoefs2, dknots2{3}] = Bsplinederiv (degree(3)-1, dcoefs2, dknots{3});
        dcoefs2 = reshape (dcoefs2, 4, num1, num2, []);
        dnurbs2{3,3} = NURBSmak (dcoefs2, dknots2);
    end
elseif (ndim == 2)
    % NURBS structure represents a surface
    num1 = nurbs.number(1);
    num2 = nurbs.number(2);
    % taking first derivative along the u direction
    dknots = nurbs.knots;
    dcoefs = permute (nurbs.coefs,[1 3 2]);
    dcoefs = reshape (dcoefs,4*num2,num1);
    [dcoefs,dknots{1}] = Bsplinederiv (degree(1),dcoefs,nurbs.knots{1});
    dcoefs = permute (reshape (dcoefs,[4 num2 size(dcoefs,2)]),[1 3 2]);
    dnurbs{1} = NURBSmak (dcoefs, dknots);
    if (nargout == 2)
        % taking second derivative along the u direction (duu)
        dknots2 = dknots;
        dcoefs2 = permute (dcoefs, [1 3 2]);
        dcoefs2 = reshape (dcoefs2, 4*num2, []);
        [dcoefs2, dknots2{1}] = Bsplinederiv (degree(1)-1, dcoefs2, dknots{1});
        dcoefs2 = permute (reshape (dcoefs2, 4, num2, []), [1 3 2]);
        dnurbs2{1,1} = NURBSmak (dcoefs2, dknots2);
        % taking second derivative along the v direction (duv and dvu)
        dknots2 = dknots;
        dcoefs2 = reshape (dcoefs, 4*(num1-1), num2);
        [dcoefs2, dknots2{2}] = Bsplinederiv (degree(2), dcoefs2, dknots{2});
        dcoefs2 = reshape (dcoefs2, 4, num1-1, []);
        dnurbs2{1,2} = NURBSmak (dcoefs2, dknots2);
        dnurbs2{2,1} = dnurbs2{1,2};
    end
    % taking first derivative along the v direction
    dknots = nurbs.knots;
    dcoefs = reshape (nurbs.coefs,4*num1,num2);
    [dcoefs,dknots{2}] = Bsplinederiv (degree(2),dcoefs,nurbs.knots{2});
    dcoefs = reshape (dcoefs,[4 num1 size(dcoefs,2)]);
    dnurbs{2} = NURBSmak (dcoefs, dknots);
    if (nargout == 2)
        % taking second derivative along the v direction (dvv)
        dknots2 = dknots;
        dcoefs2 = reshape (dcoefs, 4*num1, num2-1);
        [dcoefs2, dknots2{2}] = Bsplinederiv (degree(2)-1, dcoefs2, dknots{2});
        dcoefs2 = reshape (dcoefs2, 4, num1, []);
        dnurbs2{2,2} = NURBSmak (dcoefs2, dknots2);
    end
else
    % NURBS structure represents a curve
    [dcoefs,dknots] = Bsplinederiv (degree, nurbs.coefs, nurbs.knots);
    dnurbs = NURBSmak (dcoefs, dknots);
    if (nargout == 2)
        [dcoefs2,dknots2] = Bsplinederiv (degree-1, dcoefs, dknots);
        dnurbs2 = NURBSmak (dcoefs2, dknots2);
    end
end
varargout{1} = dnurbs;
if (nargout == 2)
    varargout{2} = dnurbs2;
    if (iscell (dnurbs2))
        dnurbs2 = [dnurbs2{:}];
    end
    if (any (arrayfun(@(x) any(isnan(x.coefs(:)) | isinf(x.coefs(:))), dnurbs2)))
        warning ('nrbderiv:SecondDerivative', ...
            ['The structure for the second derivative contains Inf and/or NaN coefficients, ' ...
            'probably due to low continuity at repeated knots. This should not affect the ' ...
            'computation of the second derivatives, except at those knots.'])
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end