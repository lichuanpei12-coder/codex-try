function curve = NURBSRect(w,h)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBRECT: Construct NURBS representation of a rectangular curve.
% 
% Calling Sequence:
%   crv = NURBSRect()
%   crv = NURBSRect(size)
%   crv = NURBSRect(width, height)
% 
% INPUT:
% 
%   size: Size of the square (width = height).
%   width: Width of the rectangle (along x-axis).
%   height: Height of the rectangle (along y-axis).
%
% OUTPUT:
%   curve: NURBS curve, see NURBSmak. 
%  
% Description:
% 
%   Construct a rectangle or square in the x-y plane with the bottom
%   lhs corner at (0,0,0). If no rhs arguments provided the function
%   constructs a unit square.
%
% Example 1:
% demo
%   NURBSplot(NURBSRect(2,1),4)
%   crv = NURBSTransform(NURBSRect(2,1), vecrotz(35*pi/180));
%   NURBSplot(crv,4);
%   axis equal
%   title('Construction and rotation of a rectangular curve.');
%   hold off
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin < 1
    w = 1;
    h = 1;
end
if nargin < 2
    h = w;
end
coefs  = [0 w w w w 0 0 0;
          0 0 0 h h h h 0;
          0 0 0 0 0 0 0 0;
          1 1 1 1 1 1 1 1];
knots  = [0 0 0.25 0.25 0.5 0.5 0.75 0.75 1 1];
curve = NURBSmak(coefs, knots);
%-----------------------------------------------------------------------------------------------------------------%
end