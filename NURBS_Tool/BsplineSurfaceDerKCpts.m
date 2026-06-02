function [CptDerK, KnoDerK, PDerK] = BsplineSurfaceDerKCpts (p, q, knot_U, knot_V, ConPoint, NumDer)
%% Definition of input and output parameters
%=================================================================================================================%
% Compute control points and knot vector of derivative of a B-spline surface
% from 0-order to NumDer-order; (modified Algorithm A3.3 from 'The NURBS BOOK' pg113)
%
% Input parameters:
%   p: the order of basis functions in u direction;
%   q: the order of basis functions in v direction;
%   knot_U: the knot vector in u direction;
%   knot_V: the knot vector in v direction;
%   ConPoint: control points. (dim,(numel(knot_U)-(p+1))*(numel(knot_V)-(q+1)))
%   NumDer: the derivative orders.
%
% Output parameters:
%   CptDerK: control points of derivative of a B-spline surface from 0-order to NumDer-order;
%   KnoDerK: knot vector of derivative of a B-spline surface from 0-order to NumDer-order;
%   PDerK  : the degree of derivative of a B-spline surface from 0-order to Num-order;
%
% Example:
%   p = 2;
%   q = 2;
%   knot_U = [0 0 0 0.5 0.5 1 1 1];
%   knot_V = [0 0 0 1 1 1];
%   u = [0.1 0.3 0.7 0.8 0.9];
%   v = [0.4 0.5 0.32 0.65 0.78];
%   ConPoint = [-1 -1 -1  0  1 -0.6 -0.55 -0.5 0 1 0 0 0 0.5 1;
%                1  0 -1 -1 -1 1 0 -0.5 -0.55 -0.6 1 0.5 0 0 0];
%   NumDer = 1;
%
% calling: [CptDerK, KnoDerK, PDerK] = BsplineSurfaceDerKCpts (p, q, knot_U, knot_V, ConPoint, NumDer)
%
% CptDerK =  (NumDer+1)*(NumDer+1)
%     control points of the k-order in u direction and the l-order in v direction derivative
%     of B-spline surface (k,l = 0:NumDer+1)
%
%   2¡Á2 cell
%      n = numel(knot_U)-(p+1); m = numel(knot_V)-(q+1)
%     {5¡Á3 cell} 0-order*0-order (n+1)*(m+1)   {5¡Á2 cell} 0-order*1-order (n+1)*(m+1)
%     {4¡Á3 cell} 1-order*0-order (n+1)*(m+1)   {4¡Á2 cell} 1-order*1-order (n+1)*(m+1)
%    
% CptDerK{1}
% 
% ans =
% 
%   5¡Á3 cell Êý×é
%     (dim*1): the concrete coordinates of control points
%     [2¡Á1 double]    [2¡Á1 double]    [2¡Á1 double]
%     [2¡Á1 double]    [2¡Á1 double]    [2¡Á1 double]
%     [2¡Á1 double]    [2¡Á1 double]    [2¡Á1 double]
%     [2¡Á1 double]    [2¡Á1 double]    [2¡Á1 double]
%     [2¡Á1 double]    [2¡Á1 double]    [2¡Á1 double]
%
% each sub cell (e.g. CptDerK{1}) contains the control points (n+1)*(m+1)
% 
% KnoDerK = (NumDer+1)*(NumDer+1)
%
%     knot vector of the k-order in u direction and the l-order in v direction derivative
%     of B-spline surface (k,l = 0:NumDer+1)
%
%   2¡Á2 cell
% 
%     {1¡Á2 cell}    {1¡Á2 cell}
%     {1¡Á2 cell}    {1¡Á2 cell}
% 
% each cell contain two vectors corresponding to the u-direction (1) and
% the v-direction vector;
%
% PDerK = (NumDer+1)*(NumDer+1)
% 
%   2¡Á2 cell
% 
%     [1¡Á2 double]    [1¡Á2 double]
%     [1¡Á2 double]    [1¡Á2 double]
%
% each cell contain two numbers corresponding to the u-direction (1) and
% the v-direction degree;
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
n = numel(knot_U)-(p+1)-1;
m = numel(knot_V)-(q+1)-1;
dim = size(ConPoint,1);
ConPoint1 = cell(m+1,1);
% in surface, the control points are netted in a rectangular manner, we
% should transform the initial (dim,(numel(knot_U)-(p+1))*(numel(knot_V)-(q+1))) into
% cell((numel(knot_U)-(p+1))*(numel(knot_V)-(q+1))) with each cell (dim,1) so that
% we can construct each directional control points of the derivative.
for i = 1:m+1
    ConPoint1{i} = zeros(dim,n+1);
    for j = 1:n+1
        A = j + (i-1)*(n+1);
        ConPoint1{i}(:,j) = ConPoint(:,A);
    end
end
CptDerK1 = cell(m+1,1);
temp = cell(NumDer+1,m+1);
for i=0:m
    [CptDerK1{i+1}, ~, ~] = BsplineCurveDerKCpts (p, knot_U, ConPoint1{i+1}, NumDer);
    for j = 0:NumDer
        temp{j+1,i+1} = CptDerK1{i+1}{j+1};
    end
end
temp2 = cell(NumDer+1,1);
for i = 0:NumDer
    temp1 = cell(n-i+1,1);
    for k = 0:n-i
        a = zeros(dim,m+1);
        for j = 0:m
            a(:,j+1) = temp{i+1,j+1}(:,k+1);
        end
        temp1{k+1} = a;
    end
    temp2{i+1} = temp1;
end
time = 0;
CptDerK = cell(NumDer+1);
for k=0:NumDer
    for i=0:n-k
        time = time + 1;
        [CptDerK2, ~, ~] = BsplineCurveDerKCpts(q, knot_V, temp2{k+1}{i+1}, NumDer);
        for l=0:NumDer
            for j=0:m-l
                CptDerK{k+1,l+1}{i+1,j+1} = CptDerK2{l+1}(:,j+1);
            end
        end
    end
end
KnoDerK = cell(NumDer+1);
PDerK = cell(NumDer+1);
for j = 0:NumDer % v-direction
    for i = 0:NumDer % u-direction
        KnoDerK{i+1,j+1}{1} = knot_U(1+i:end-i);
        KnoDerK{i+1,j+1}{2} = knot_V(1+j:end-j);
        PDerK{i+1,j+1}(1) =  p-i;
        PDerK{i+1,j+1}(2) =  q-j;
    end
end
%-----------------------------------------------------------------------------------------------------------------%
end