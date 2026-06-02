function N = NURBSbasisfun(p, u, w, knot_U)
%% Definition of input and output parameters
%=================================================================================================================%
% Solving the NURBS basis functions at the parametric knot value u;
% 
% Input parameters:
%   p: the order of basis functions;
%   u: the defined parametric knot value;
%   w: the weight vector of control points; 
%   knot_U: the knot vector;
%
% Output parameters:
%   N: NURBS basis function at evaluated parametric point u.
%
% Example:
%   p = 2;
%   u = [0.5 1.2 2.3 2.4];
%   knot_U = [0 0 0 1 2 3 3 3]; 
%   ConPoint = [0 1 3 4  5 
%             0 1 2 1 -1];
%   w = [1 4 1 1 1];
%   N = NURBSbasisfun(p, u, w, knot_U)
% 
%   N =
% 
%       0.0870    0.8696    0.0435
%       0.6531    0.3367    0.0102
%       0.2450    0.6650    0.0900
%       0.1800    0.6600    0.1600
%
%   numel(u) * (p+1): the i-th crow denotes three basis functions at
%   evaluation point u;
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
Id_knspan = findspan(p, u, knot_U);
B = basisfun(Id_knspan, p, u, knot_U);
sum = 0;
for i = 0:p
    B(:,i+1) = B(:,i+1).*w(Id_knspan-p+1+i)';
    sum = sum + B(:,i+1);
end
N = zeros(numel(u),p+1);
for i = 1:numel(u)
    N(i,:) = B(i,:)./sum(i);
end
%-----------------------------------------------------------------------------------------------------------------%
end