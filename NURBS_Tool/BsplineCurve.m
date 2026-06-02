function Curve = BsplineCurve(p, ConPoint, knot_U, u)
%% Definition of input and output parameters
%=================================================================================================================%
% Evaluating B-spline Curve at parametric point u; (Algorithm A3.1 from 'The NURBS BOOK' pg82)
% Input parameters:
%   p: the order of basis functions;
%   ConPoint: control points. (dim,nc)
%   knot_U: the knot vector;
%   u: the defined parametric knot value;
% Output parameters:
%   Curpoint: the B-spline curve point at parametric point u. dim*numel(u)
% Example 1:
%   p = 2;
%   u = [1.5 2.5 3.5 4.5];
%   knot_U = [0 0 0 1 2 3 4 4 5 5 5];
%   ConPoint = [0   1   2   3   4   5 6 7
%               0 0.2 0.6 0.9 1.3 0.4 1 2];
%   Curpoint =
% 
%       2.0000    3.0000    4.1250    6.0000
%       0.5875    0.9125    1.0250    1.1000
%   dim*numel(nu): the point located the B-spline curve point at parametric point u;
% Exampe 2:
%   p = 3;
%   u = 0:0.01:1;
%   knot_U = [0 0 0 0 1/4 1/2 3/4 1 1 1 1];
%   ConPoint = [0 1 1 2  2.5 1.6    1
%               0 0 1 1 -0.1  -1 -0.4];
%   Curpoint = BsplineCurve(p, ConPoint, knot_U, u);
%   plot(ConPoint(1,:),ConPoint(2,:))
%   hold on
%   plot(Curpoint(1,:),Curpoint(2,:))
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
nu = numel(u);
dim = size(ConPoint, 1);
Id_knspan = findspan(p, u, knot_U);
B = basisfun(Id_knspan, p, u, knot_U);
temp = Id_knspan + 1 - p;
Curve = zeros (dim, nu);
for i=0:p
    Curve = Curve + repmat (B(:,i+1)', dim, 1).*ConPoint(:,temp+i);
end
%-----------------------------------------------------------------------------------------------------------------%
end