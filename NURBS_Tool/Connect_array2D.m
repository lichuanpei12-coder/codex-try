function [INC, IEN, ID, LM] = Connect_array2D(n, m, p, q, Dimen)
%% Definition of input and output parameters
%=================================================================================================================%
% Constructing the connecting array 'IEN' for the global and local index of basis functions in each element
% Input parameters:
%   n: the total number of basis functions in parametric direction 1;
%   m: the total number of basis functions in parametric direction 2;
%   l: the total number of basis functions in parametric direction 3;
%   p: the order of basis functions in parametric direction 1;
%   q: the order of basis functions in parametric direction 2;
%   r: the order of basis functions in parametric direction 3;
% Output parameters:
%   INC: the coordinates of the NURBS functions or the control points.
%   IEN: the global basis functions in each element;
%   ID:  the global equations depended on the basis functions and degree of freedoms;
%   LM:  the global equations in each element depended on its global basis functions and degree of freedoms;
% Example:
%   [INN, IEN, ID, LM] = Connect_array(4,3,2,2,2,1,2)
% INN = the coordinates of the NURBS basis functions (number of basis bunctions, 2)
% the first column is the x corridnate, and the second is the y coordinate
%
%      1     1
%      2     1
%      3     1
%      4     1
%      1     2
%      2     2
%      3     2
%      4     2
%      1     3
%      2     3
%      3     3
%      4     3
%
%
% IEN = the global ordering number of basis functions in each element
%
%     11    10     9     7     6     5     3     2     1
%     12    11    10     8     7     6     4     3     2
%
%
% ID = the global ordering number of the elastic equations induced by the basis functions
% considering the degrees of freedom, when the basis functions is located at the Dirlect
% boundary, and the number is equal 0.
%
%      1     2     4     0     7     8    10     0    13    14    16     0
%      0     3     5     6     0     9    11    12     0    15    17    18
%
%
% LM = the global ordering number of the elastic equations in each element.
%     1x    1y    2x    2y  (the degrees of freedom in each control point)
%     16    17    14    15    13     0    10    11     8     9     7     0     4     5     2     3     1     0
%      0    18    16    17    14    15     0    12    10    11     8     9     0     6     4     5     2     3
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
nel = (n-p)*(m-q);        % the total number of elements in physical space;
nnp = n*m;                % the total number of basis functions in parameter space;
nen = (p+1)*(q+1);        % the total number of basis functions in each element;
INC = zeros(nnp,2);       % the NURBS coordinates of basis functions which also corresponds to the index of knot vectors
IEN = zeros(nel,nen);     % the connecting array between the global basis functions and the local basis functions in each element
A = 0;
e = 0;
for j = 1:m
    for i = 1:n
        A = A + 1;
        INC(A,1) = i;
        INC(A,2) = j;
        if i>=p+1 && j>=q+1
            e = e + 1;
            for jloc = 0:q
                for iloc = 0:p
                    B = A - jloc*n - iloc;
                    b = jloc*(p+1) + iloc + 1;
                    IEN(e,b) = B;  % the global number of basis functions in each element
                end
            end
        end
    end
end
ID = reshape(1:Dimen*m*n,Dimen,m*n);
for i = 1:m*n
    if INC(i,1) == 4    % subject to the specific Dirichlet boundary conditions;
        ID(1,i) = 0;    % the number of equations on the Dirichlet boundary is set to be zero;
    elseif INC(i,1) == 1
        ID(2,i) = 0;    % the global number of equations in design domain
    end                 % subject to the basis functions and degree of freedoms
end
pos = find(ID~=0);
for i = 1:numel(pos)
    ID(pos(i)) = i;
end
LM = zeros(nel,nen*Dimen); % the global number of equations in each element
for i = 1:nel              % subject to the basis functions in each element and degree of freedoms
    for j = 1:Dimen
        LM(i,j:Dimen:nen*Dimen) = ID(j,IEN(i,:));
    end
end
end
%-----------------------------------------------------------------------------------------------------------------%
% End the function "Connect_array".