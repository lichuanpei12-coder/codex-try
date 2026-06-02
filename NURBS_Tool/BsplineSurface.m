function Surface = BsplineSurface(p, q, knot_U, knot_V, u, v, ConPoint)
%% Definition of input and output parameters
%=================================================================================================================%
% Evaluating B-spline surface at the given knot value (u, v); (Algorithm A3.5 from 'The NURBS BOOK' pg103)
%
% Input parameters:
%   p: the order of basis functions in u direction;
%   q: the order of basis functions in v direction;
%   knot_U: the knot vector in u direction;
%   knot_V: the knot vector in v direction;
%   u: the defined parametric point at the u direction;
%   v: the defined parametric point at the v direction;
%   ConPoint: control points. (dim,numel(knot_U)-(p+1))
%
% Output parameters:
%   Surface: the B-spline surface point at parametric point (u,v). dim*numel(u)
%
% Noticing that: the coordinates of control points should be considered
% sincerely. the input is in the manner (dim, number), in the 2D surface,
% we should transfer into two directions (i,j), where i is the u-direction;
% and j is the v-direction. In the code, the loop is subject to the latter form:
%  for j = 1:(numel(knot_V)-(q+1))
%  for i = 1:(numel(knot_U)-(p+1))
%
% Example 1:
%     p = 2;
%     q = 2;
%     knot_U = [0 0 0 0.5 0.5 1 1 1];
%     knot_V = [0 0 0 1 1 1];
%     u = 0:0.1:1;
%     v = 0:0.1:1;
%     ConPoint = [-1 -1 -1  0  1 -0.6 -0.55 -0.5 0 1 0 0 0 0.5 1;
%                  1  0 -1 -1 -1 1 0 -0.5 -0.55 -0.6 1 0.5 0 0 0];
%
%  calling: Surface = BsplineSurface(p, q, knot_U, knot_V, u, v, ConPoint)
%
% Surface =
% 
%    -1.0000   -0.9144   -0.8192   -0.7168   -0.6096   -0.5000   -0.1584    0.1696    0.4816    0.7656    1.0000
%     1.0000    0.6056    0.2416   -0.0704   -0.3184   -0.5000   -0.4096   -0.3168   -0.2192   -0.1144         0
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
n = numel(knot_U)-(p+1)-1;
nu = numel(u);
dim = size(ConPoint, 1);
uspan = findspan(p, u, knot_U);
B_U = basisfun(uspan, p, u, knot_U);
vspan = findspan(q, v, knot_V);
B_V = basisfun(vspan, q, v, knot_V);
Surface = zeros (dim, nu);
for i = 0:q
    for j = 0:p
        Surface = Surface + repmat(B_U(:,j+1)',dim,1).*ConPoint(:, uspan-p+j+1+(vspan-q+i)*(n+1))...
            .*repmat(B_V(:,i+1)',dim,1); 
        % (i,j): the number of control point (i,j) (two coordinates are transformed into one vector)
        % the (span-p+j+1)-th row, the (vspan-q+i+1)-th column, the number is uspan-p+j+1+(vspan-q+i)*(n+1)
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end