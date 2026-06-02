function SurfaceDerK = BsplineSurfaceDerK1(p, q, knot_U, knot_V, u, v, ConPoint, NumDer)
%% Definition of input and output parameters
%=================================================================================================================%
% Evaluating the derivative of B-spline surface at parametric point (u, v) from 0-oder to NumDer-order
% (Algorithm A3.6 from 'The NURBS BOOK' pg111)
%
% Input parameters:
%   p: the order of basis functions in u direction;
%   q: the order of basis functions in v direction;
%   knot_U: the knot vector in u direction;
%   knot_V: the knot vector in v direction;
%   u: the defined parametric point at the u direction;
%   v: the defined parametric point at the v direction;
%   ConPoint: control points. (dim,numel(knot_U)-(p+1))
%   NumDer: the derivative orders.
%
% Output parameters:
%   SurfaceDerK: the detrivative of the B-spline surface point at parametric point (u,v).
%    (i:NumDer+1)*(j:NumDer+1): the i-order (u) and j-order (v)
%    derivative of B-spline surface at parametric point (u,v)
%
% Example 1:
%     p = 2;
%     q = 2;
%     knot_U = [0 0 0 0.5 0.5 1 1 1];
%     knot_V = [0 0 0 1 1 1];
%     u = [0.1 0.3 0.7 0.8 0.9];
%     v = [0.4 0.5 0.32 0.65 0.78];
%     ConPoint = [-1 -1 -1  0  1 -0.6 -0.55 -0.5 0 1 0 0 0 0.5 1;
%                  1  0 -1 -1 -1 1 0 -0.5 -0.55 -0.6 1 0.5 0 0 0];
%     NumDer = 1;
%
% calling: SurfaceDerK = BsplineSurfaceDerK2(p, q, knot_U, knot_V, u, v, ConPoint, NumDer)
%
% SurfaceDerK =
% 
%   2¡Á2 cell Êý×é
% 
%     [2¡Á5 double](0-order and 0-order)   [2¡Á5 double](0-order and 1-order)
%     [2¡Á5 double](1-order and 0-order)   [2¡Á5 double](1-order and 1-order)
%
% SurfaceDerK2{1,1}: dim*numel(u) the 0-order in u and 0-oder in v
% derivative of B-spline surface at (u,v)
% 
% ans =
% 
%    -0.6384   -0.5200   -0.0602    0.4054    0.7285
%     0.6416    0.0400   -0.6974   -0.3773   -0.2475
%=================================================================================================================%
%% main code
%-----------------------------------------------------------------------------------------------------------------%
n = numel(knot_U)-(p+1)-1;
m = numel(knot_V)-(q+1)-1;
dim = size(ConPoint,1);
SurfaceDerK = cell(NumDer+1,1);
[CptDerK, KnoDerK, PDerK] = BsplineSurfaceDerKCpts (p, q, knot_U, knot_V, ConPoint, NumDer);
for j = 0:NumDer % v-direction
    for i = 0:NumDer % u-direction
        temp = zeros(dim,(m+1-j)*(n-i+1));
        for k = 0:m-j
            for l = 0:n-i
                A = l+1+k*(n+1);
                temp(:,A) = CptDerK{i+1,j+1}{l+1,k+1};
            end
        end
        SurfaceDerK{i+1,j+1} = BsplineSurface(PDerK{i+1,j+1}(1), PDerK{i+1,j+1}(2), ...
            KnoDerK{i+1,j+1}{1}, KnoDerK{i+1,j+1}{2}, u, v, temp);
    end
end%-----------------------------------------------------------------------------------------------------------------%
end