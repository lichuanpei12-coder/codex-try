function Id_knspan = findspan(p, u, knot_U)
%% Definition of input and output parameters
%=================================================================================================================%
% Solving the number of knot span where the parametric knot value is located in ?
% Input parameters:
%   p: the order of basis functions;
%   u: the defined parametric knot value;
%   knot_U: the knovector;
% Output parameters:
%   num_knspan: the number of knot span where the parametric knot value is located in.
% Example:
%   p = 2;
%   u = [2.5 3.5]; 
%   knot_U = [0 0 0 1 2 3 4 4 5 5 5];
%   Id_knspan =  [4 5];
%=================================================================================================================%
%% main code
% method 1: Algorithm A2.1 from 'The NURBS BOOK' pg68
%-----------------------------------------------------------------------------------------------------------------%
% n = numel(knot_U)-(p+1)-1; % the maximal index number of knot span
% if u == knot_U(n+2)
%     Id_knspan = n;
%     return,
% end
% low = p;
% high = n+1;
% mid = floor((low+high)/2);
% while u < knot_U(mid+1) || u >= knot_U(mid+2)
%     if u < knot_U(mid+1)
%         high = mid;
%     else
%         low = mid;
%     end
%     mid = floor((low+high)/2);
% end
% Id_knspan = mid;
%-----------------------------------------------------------------------------------------------------------------%
% method 2
%-----------------------------------------------------------------------------------------------------------------%
n = numel(knot_U)-(p+1)-1;
if (max(u(:))>knot_U(end) || min(u(:))<knot_U(1))
    error('Some value is outside the knot span')
end
Id_knspan = zeros(size(u));
for j = 1:numel(u)
    if (u(j)==knot_U(n+2)), Id_knspan(j)=n; continue, end
    Id_knspan(j) = find(u(j) >= knot_U,1,'last')-1;
end
%-----------------------------------------------------------------------------------------------------------------%
end