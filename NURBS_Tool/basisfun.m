function B = basisfun(Id_knspan, p, u, knot_U)
%% Definition of input and output parameters
%=================================================================================================================%
% Solving the B-spline basis functions at the parametric knot value u;
% Input parameters:
%   Id_knspan: the number of knot span where the parametric knot value is located in.
%   p: the order of basis functions;
%   u: the defined parametric knot value;
%   knot_U: the knot vector;
% Output parameters:
%   num_knspan: the number of knot span where the parametric knot value is located in.
% Example:
%   p = 2;
%   u = [2.5 3.5]; 
%   knot_U = [0 0 0 1 2 3 4 4 5 5 5];
%   Id_knspan =  [4 5];
%   B = [ 0.1250    0.7500    0.1250
%         0.1250    0.6250    0.2500 ] 
%   numel(u) * (p+1): the i-th crow denotes three basis functions at
%   evaluation point u;
%=================================================================================================================%
%% main codes
% method 1 for the unique knot (Algorithm A2.2 from 'The NURBS BOOK' pg70. )
%-----------------------------------------------------------------------------------------------------------------%
% Id_knspan = Id_knspan + 1;
% left = zeros(p+1,1);
% right = zeros(p+1,1);                           
% B = zeros(1,p+1);
% B(1) = 1;
% for j=1:p
%     left(j+1) = u - knot_U(Id_knspan+1-j);
%     right(j+1) = knot_U(Id_knspan+j) - u;
%     saved = 0;
%     for r=0:j-1
%         temp = B(r+1)/(right(r+2) + left(j-r+1));
%         B(r+1) = saved + right(r+2)*temp;
%         saved = left(j-r+1)*temp;
%     end
%     B(j+1) = saved;
% end
%-----------------------------------------------------------------------------------------------------------------%
% method 2 for many knots
%-----------------------------------------------------------------------------------------------------------------%
B = zeros(numel(u), p+1);                         % each evaluation point corresponds to p+1 numbers of Basis functions;
for i = 1:numel(u)
    Id_knspan_i = Id_knspan(i) + 1;               % findspan uses 0-based numbering, while matlab uses 1-based numbering
    u_i = u(i);
    left = zeros(p+1,1);
    right = zeros(p+1,1);
    B_temp = zeros(1,p+1);
    B_temp(1) = 1;
    for j = 1:p
        left(j+1) = u_i - knot_U(Id_knspan_i+1-j);
        right(j+1) = knot_U(Id_knspan_i+j) - u_i;
        saved = 0;
        for k = 0:j-1
            temp = B_temp(k+1)/(right(k+2) + left(j-k+1));
            B_temp(k+1) = saved + right(k+2)*temp;
            saved = left(j-k+1)*temp;
        end
        B_temp(j+1) = saved;
    end
    B (i, :) = B_temp;
end
%-----------------------------------------------------------------------------------------------------------------%
end