function CurveDerK = BsplineCurveDerK2(p, knot_U, ConPoint, u, NumDer)
%% Definition of input and output parameters
%=================================================================================================================%
% Evaluating the derivative of B-spline curve at parametric point u
% from 0-order to NumDer-order; (modified Algorithm A3.2 from 'The NURBS BOOK' pg93)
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
dim = size(ConPoint, 1);
CurveDerK = cell(NumDer+1,1);
Id_knspan = findspan(p, u, knot_U);
BasisFunK = basisfunDerK(Id_knspan, u, p, knot_U, NumDer);
for k = 0:NumDer
    CurveDerK{k+1} = zeros(dim,numel(u));
    temp = Id_knspan + 1 - p;
    for i=0:p
        value = BasisFunK(k+1,i+1,:);
        value = value(:)';
        CurveDerK{k+1} = CurveDerK{k+1} + repmat (value, dim, 1).*ConPoint(:,temp+i);
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end