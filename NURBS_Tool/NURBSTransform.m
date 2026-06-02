function NURBS = NURBSTransform(NURBS,tmat)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSTransform: Apply transformation matrix to the NURBS.
%
% Calling Sequence:
%   tnurbs = NURBSTransform(nurbs,tmatrix);
%
% INPUT:
%   NURBS: NURBS data structure (see nrbmak for details).
%   tmatrix: Transformation matrix, a matrix of size (4,4) defining a single or multiple transformations.
%
% OUTPUT:
%   NURBS: The return transformed NURBS data structure.
%
% Description:
%   The NURBS is transform as defined a transformation matrix of size (4,4),
%   such as a rotation, translation or change in scale. The transformation
%   matrix can define a single transformation or multiple series of
%   transformations. The matrix can be simply constructed by the functions
%   vecscale, vectrans and vecrot, and also vecrotx, vecroty, and vecrotz.
%
% Example 1:
%   Rotate a square by 45 degrees about the z axis.
%   rsqr = NURBSTransform(NURBSRect(), vecrotz(45*pi/180));
%   NURBSplot(rsqr, 8);
%
% Example 2:
%   xx = vectrans([2.0 1.0])*vecroty(pi/8)*vecrotx(pi/4)*vecscale([1.0 2.0]);
%   c0 = NURBSTransform(NURBSCirc, xx);
%   NURBSplot(c0,50);
%   grid on
%   title('Construction of an ellipse by transforming a unit circle.');
%   hold off
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin < 2
    error('Not enough input arguments!');
end;
if iscell(NURBS.knots)
    if size(NURBS.knots,2) == 2
        % NURBS is a surface
        [dim,nu,nv] = size(NURBS.coefs);
        NURBS.coefs = reshape(tmat*reshape(NURBS.coefs,dim,nu*nv),[dim nu nv]);
    elseif size(NURBS.knots,2) == 3
        % NURBS is a volume
        [dim,nu,nv,nw] = size(NURBS.coefs);
        NURBS.coefs = reshape(tmat*reshape(NURBS.coefs,dim,nu*nv*nw),[dim nu nv nw]);
    end
else
    % NURBS is a curve
    NURBS.coefs = tmat*NURBS.coefs;
end
%-----------------------------------------------------------------------------------------------------------------%
end