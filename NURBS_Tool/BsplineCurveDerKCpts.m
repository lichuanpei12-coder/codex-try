function [CptDerK, KnoDerK, PDerK] = BsplineCurveDerKCpts (p, knot_U, ConPoint, NumDer)
%% Definition of input and output parameters
%=================================================================================================================%
% Compute control points and knot vector of derivative of a B-spline curve
% from 0-order to NumDer-order; (modified Algorithm A3.3 from 'The NURBS BOOK' pg98)
%
% Input parameters:
%   p: the order of basis functions;
%   knot_U: the knovector;
%   ConPoint: control points
%   NumDer: the derivative orders.
%
% Output parameters:
%   CptDerK: control points of derivative of a B-spline curve from 0-order to NumDer-order;
%   KnoDerK: knot vector of derivative of a B-spline curve from 0-order to NumDer-order;
%   PDerK  : the degree of derivative of a B-spline curve from 0-order to Num-order;
%
% Example:
%   p = 3;
%   knot_U = [0 0 0 0 1/5 3/5 3/5 1 1 1 1];
%   ConPoint = [0 0.3 3.2 3.8 4.5 5.5 6
%               0 3.5   4 3.3   0   0 2];
%   NumDer = 1;

% CptDerK =
% 
%   2¡Á1 cell
% 
%     [2¡Á7 double]
%     [2¡Á6 double]
%    ans = the control points of the 0-order derivative
%          0    0.3000    3.2000    3.8000    4.5000    5.5000    6.0000
%          0    3.5000    4.0000    3.3000         0         0    2.0000
%    ans = the control points of the  1-order derivative
%          4.5000     14.5000    3.0000    2.6250    7.5000    3.7500
%          52.5000    2.5000    -3.5000  -12.3750         0   15.0000
%   
% KnoDerK =
% 
%   2¡Á1 cell
% 
%     [1¡Á11 double]
%     [1¡Á9  double]
%    ans =
%         0         0         0         0    0.2000    0.6000    0.6000    1.0000    1.0000    1.0000    1.0000
%    ans =
%         0         0         0    0.2000    0.6000    0.6000    1.0000    1.0000    1.0000
%
% PDerK =
% 
%      3     2
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
n = size(ConPoint, 2) - 1;
CptDerK = cell(NumDer+1,1);
KnoDerK = cell(NumDer+1,1);
CptDerK{1} = ConPoint;
KnoDerK{1} = knot_U;
if NumDer == 0
    return;
else
    for k = 1:NumDer
        tmp = p - k + 1;
        for i=0:n-k
            CptDerK{k+1}(:,i+1) = tmp * (CptDerK{k}(:,i+2) - CptDerK{k}(:,i+1)) /...
                (knot_U(i+p+2)-knot_U(i+k+1));
        end
        KnoDerK{k+1} = knot_U(1+k:end-k);
    end
end
PDerK = p:-1:p-NumDer;
%-----------------------------------------------------------------------------------------------------------------%
end