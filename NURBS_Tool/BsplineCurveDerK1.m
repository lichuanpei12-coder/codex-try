function CurveDerK = BsplineCurveDerK1(p, knot_U, ConPoint, u, NumDer)
%% Definition of input and output parameters
%=================================================================================================================%
% Evaluating the derivative of B-spline curve at parametric point u
% from 0-order to NumDer-order; (modified Algorithm A3.4 from 'The NURBS BOOK' pg99)
%
% Input parameters:
%   p: the order of basis functions;
%   knot_U: the knovector;
%   ConPoint: control points
%   u: the defined parametric knot value;
%   NumDer: the derivative orders.
%
% Output parameters:
%   CurveDerK: the detrivative of the B-spline curve point at parametric point u.
%    (NumDer+1).dim*numel(u)
%
% Example:
%   p = 3;
%   u = [0.3 0.4 0.8];
%   knot_U = [0 0 0 0 1/5 3/5 3/5 1 1 1 1];
%   ConPoint = [0 0.3 2.6 3.2   4 5.5   6
%               0 2.1 2.4 2.0   0   0 1.2];
%   NumDer = 1;
% 
% CurveDerK =
% 
%   2¡Á1 cell Êý×é
% 
%     [2¡Á3 double]
%     [2¡Á3 double]
%
% CurveDerK{1}: the 0-order derivative
% 
% ans =
% 
%     2.3812    2.9056    4.7625
%     2.1906    2.0028    0.2750
% 
% CurveDerK{2}: the 1-order derivative
% 
% ans =
% 
%     6.1875    4.4167    7.3125
%    -1.0313   -2.7917    0.3750
%=================================================================================================================%
%% main code
%-----------------------------------------------------------------------------------------------------------------%
CurveDerK = cell(NumDer+1,1);
[CptDerK, KnoDerK, PDerK] = BsplineCurveDerKCpts (p, knot_U, ConPoint, NumDer);
for i = 0:NumDer
    CurveDerK{i+1} = BsplineCurve(PDerK(i+1), CptDerK{i+1}, KnoDerK{i+1}, u);
end
%-----------------------------------------------------------------------------------------------------------------%
end