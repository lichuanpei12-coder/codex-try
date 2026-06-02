function B = numbasisfun(iv, uv, p, U)
%% Definition of input and output parameters
%=================================================================================================================%
% numbasisfun:  List non-zero Basis functions for B-Spline in a given knot-span
%
% Calling Sequence:
%   N = numbasisfun(i,u,p,U)
%   
%    INPUT:
%      iv - knot span  ( from FindSpan() )
%      uv - parametric point
%      p  - spline degree
%      U  - knot sequence
%   
%    OUTPUT:
%      N - Basis functions (numel(iv)x(p+1))
%   
%=================================================================================================================%
%% main code
%-----------------------------------------------------------------------------------------------------------------%
B = bsxfun(@(a, b) a+b,iv-p, (0:p).').';
%-----------------------------------------------------------------------------------------------------------------%
end