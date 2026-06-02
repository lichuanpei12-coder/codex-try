function srf = NURBS4surf(p11,p12,p21,p22)
%% Definition of input and output parameters
%=================================================================================================================%
% nrb4surf: Constructs a NURBS bilinear surface.
%
% Calling Sequence:
%
%   srf = nrb4surf(p11,p12,p21,p22)
%
% INPUT:
%
%   p11		: Cartesian coordinate of the lhs bottom corner point.
%   p12		: Cartesian coordinate of the rhs bottom corner point.
%   p21		: Cartesian coordinate of the lhs top corner point.
%   p22		: Cartesian coordinate of the rhs top corner point.

% OUTPUT:
%
%   srf		: NURBS bilinear surface, see NURBSmak.
%
% Description:
%
%   Constructs a bilinear surface defined by four coordinates.
%
%   The position of the corner points
%
%          ^ V direction
%          |
%          ----------------
%          |p21        p22|
%          |              |
%          |    SRF       |
%          |              |
%          |p11        p12|
%          -------------------> U direction
%
% Example 1:
%     srf = NURBS4surf([0.0 0.0 0.5],[1.0 0.0 -0.5],[0.0 1.0 -0.5],[1.0 1.0 0.5]);
%     NURBSplot(srf,[100,100]);
%     title('Construction of a bilinear surface.');
%     hold off
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin ~= 4
    error('Four corner points must be defined');
end
coefs = cat (1, zeros (3,2,2), ones (1,2,2));
coefs(1:length(p11),1,1) = p11(:);
coefs(1:length(p12),2,1) = p12(:);
coefs(1:length(p21),1,2) = p21(:);
coefs(1:length(p22),2,2) = p22(:);
knots  = {[0 0 1 1] [0 0 1 1]};
srf = NURBSmak(coefs, knots);
%-----------------------------------------------------------------------------------------------------------------%
end