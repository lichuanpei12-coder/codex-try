function Curve = NURBSCurve(p, u, w, knot_U, ConPoint)
%% Definition of input and output parameters
%=================================================================================================================%
% Evaluating NURBS Curve at parametric point u; (Algorithm A4.1 from 'The NURBS BOOK' pg124)
% 
% Input parameters:
%   p: the order of basis functions;
%   u: the defined parametric knot value;
%   w: the weight vector of control points; 
%   knot_U: the knot vector;
%   ConPoint: control points. (dim,nc)
%
% Output parameters:
%   Curve: the NURBS curve point at parametric point u. dim*numel(u)
%
% Example 1:
%   p = 3;
%   u = [0.2 0.3 0.4];
%   knot_U = [0 0 0 0 1/4 1/2 3/4 1 1 1 1]; 
%   ConPoint = [0 1 5    3    9 7.8 11
%               0 6 7 -4.2 -4.5   3  4];
%   w = [1 1 1 3 1 1 1];
%   N = NURBSbasisfun(p, u, w, knot_U);
%   Curve = NURBSCurve(p, u, w, knot_U, ConPoint)
% 
%   Curve =
% 
%       3.1071    3.5928    3.4827
%       4.1476    0.8410   -1.9197
%
%   dim*numel(nu): the point located the NURBS curve point at parametric point u;
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
% method 1
% nu = numel(u);
% dim = size(ConPoint, 1);
% Id_knspan = findspan(p, u, knot_U);
% N = NURBSbasisfun(p, u, w, knot_U);
% temp = Id_knspan + 1 - p;
% Curve = zeros (dim, nu);
% for i=0:p
%     Curve = Curve + repmat (N(:,i+1)', dim, 1).*ConPoint(:,temp+i);
% end
%-----------------------------------------------------------------------------------------------------------------%
% method 2
%-----------------------------------------------------------------------------------------------------------------%
nu = numel(u);
dim = size(ConPoint, 1);
ConPointw = zeros(dim+1,size(ConPoint,2));
ConPointw(1:dim,:) = ConPoint.*w;
ConPointw(end,:) = w;
Id_knspan = findspan(p, u, knot_U);
B = basisfun(Id_knspan, p, u, knot_U);
temp = Id_knspan + 1 - p;
CurveW = zeros (dim+1, nu);
for i=0:p
    CurveW = CurveW + repmat (B(:,i+1)', dim+1, 1).*ConPointw(:,temp+i);
end
Curve = CurveW(1:dim,:)./CurveW(end,:);
%-----------------------------------------------------------------------------------------------------------------%
end